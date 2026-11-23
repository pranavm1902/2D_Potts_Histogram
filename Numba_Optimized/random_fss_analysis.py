import os
import sys
import warnings
import numpy as np
from Wolff2DHistogram import *
from fss_analysis import fit
from fss_histogram_analysis import analyse_worker, fit_power_background, fit_fixed_nu_shift, n_grid
from tools import bimodal_beta_c

'''
Disorder-averaged finite-size scaling for the bimodal random-bond Potts model, from the saved
histograms of random_simulate.py (one histogram per disorder realization, method C, chi or D).

Two disorder averages are compared at each peak (C, chi or D, each from the run that converged
on it):

    "avg of peaks": each realization's histogram is reweighted over its own window
        beta0 +- 1/sigma_E and its own peak is found (analyse_worker, as for uniform J).
        C, chi, M2 and D are read at that peak and averaged over realizations; error
        std/sqrt(n). Edge-flagged peaks are dropped.
    "peak of avg": every realization is reweighted onto a common beta grid covering the overlap
        of all windows (where every histogram is reliable). The curves C, chi, M2 and D are
        averaged over realizations ([C](beta) etc., each the mean of the per-realization curve),
        and the peak of the averaged curve is found. Errors come from a bootstrap over
        realizations. A peak on the edge of the overlap is flagged.

The first is always >= the second for C and chi: the mean of maxima >= the maximum of the mean.

Fits at each peak, as for uniform J (Lmin cut on the two-parameter fits: 32 for q > 2, none for
q = 2):
    c = C/L^2 vs ln L (slope), L^(alpha/nu) and, for q > 2, A L^(alpha/nu) + B over all L
    L^2 chi ~ L^(gamma/nu), M2 ~ L^(-2 beta/nu), D ~ L^(1/nu)
    T_peak = T_c + a L^(-1/nu) with 1/nu fixed to the D-peak value, vs the exact self-dual T_c
The reference column is the 2D Ising universality class (nu = 1, gamma/nu = 7/4, beta/nu = 1/8).

Normalizations: c = C/L^2 (C total), per-spin chi = L^2 * chi, D uses the total energy.

Usage: python random_fss_analysis.py q J1 J2 out_dir C=<npz> chi=<npz> D=<npz> [Lmin=<L>]
Writes one summary CSV per input file to out_dir (an existing summary is left untouched).
'''

n_boot = 400
rng_seed = 12345
observables = ["beta", "C", "chi", "M2", "D"]
peak_of = {"C": "Cpk", "chi": "chipk", "D": "Dpk"}
ising = {"gamma/nu": 7/4, "beta/nu": 1/8, "1/nu": 1.0}


def averaged_curves(histograms, beta0, central_energies):
    '''Reweights every realization onto the beta grid spanning the overlap of all windows
    beta0_r +- 1/sigma_E,r. Returns (betas, curves {observable: (n_realizations, n_grid)}),
    or (None, None) if the windows do not overlap.'''

    lo, hi = -np.inf, np.inf
    for histogram, b0 in zip(histograms, beta0):
        P_0, _ = reweight_and_extend_histogram(histogram, b0, np.array([b0]), central_energies)
        E, E_square, _ = compute_extended_heat_capacity_and_energy(P_0, central_energies, np.array([b0]))
        window = 1/np.sqrt(E_square[0] - E[0]**2)
        lo, hi = max(lo, b0 - window), min(hi, b0 + window)
    if lo >= hi:
        return None, None

    betas = np.linspace(lo, hi, n_grid)
    curves = {o: [] for o in observables[1:]}
    for histogram, b0 in zip(histograms, beta0):
        P, mag_array = reweight_and_extend_histogram(histogram, b0, betas, central_energies)
        M, M_squared, chi = compute_extended_magnetization(P, mag_array, betas)
        curves["C"].append(compute_extended_heat_capacity_and_energy(P, central_energies, betas)[-1])
        curves["chi"].append(chi)
        curves["M2"].append(M_squared)
        curves["D"].append(compute_extended_log_derivative(P, mag_array, central_energies))
    return betas, {o: np.array(v) for o, v in curves.items()}


def peak_of_average(betas, curves, peaked, sample):
    '''Peak of the realization-averaged curve of `peaked`, over the realizations in sample.
    Returns ({observable: value at the peak}, on_edge).'''
    mean = {o: curves[o][sample].mean(0) for o in curves}
    idx = np.argmax(mean[peaked])
    out = {"beta": betas[idx]}
    out.update({o: mean[o][idx] for o in curves})
    return out, idx in (0, len(betas) - 1)


def analyse_run(q, npz_path, peaked):
    '''Returns (L, avg_of_peaks, peak_of_avg, notes). Each average is
    {observable: (mean array over L, error array over L)}.'''

    data = np.load(npz_path)
    L_values = sorted(int(k[1:].split("_")[0]) for k in data.files if k.endswith("_histograms"))
    point = peak_of[peaked]
    rng = np.random.default_rng(rng_seed)

    avg_peaks = {o: ([], []) for o in observables}
    peak_avg = {o: ([], []) for o in observables}
    notes = []
    for L in L_values:
        histograms = data[f"L{L}_histograms"]
        beta0 = data[f"L{L}_beta0"]
        central_energies = data[f"L{L}_central_energies"]
        n = len(histograms)
        # one worker per realization: (n, 4, n_bins); several: (n, workers, 4, n_bins)
        if histograms.ndim == 3:
            histograms = histograms[:, None]
        n_workers = histograms.shape[1]
        if f"L{L}_converged" in data.files and not data[f"L{L}_converged"].all():
            notes.append(f"L = {L}: {int(np.sum(~data[f'L{L}_converged']))} realizations stopped at max_iters")

        # average of the per-realization peaks (edge-flagged worker peaks dropped). With several
        # workers, each worker's own peak is found, the workers of a realization are averaged,
        # and the realization averages are averaged; the error is their std/sqrt(n).
        per = {o: [] for o in observables}
        within_var = {o: [] for o in observables}
        dropped = 0
        for realization, b0 in zip(histograms, beta0):
            workers = {o: [] for o in observables}
            for histogram in realization:
                out, edges = analyse_worker(histogram, b0, np.nan, central_energies)
                if edges[point]:
                    dropped += 1
                    continue
                for o in observables:
                    workers[o].append(out[f"{o}_{point}"])
            if len(workers["beta"]) == 0:
                continue
            for o in observables:
                per[o].append(np.mean(workers[o]))
                if len(workers[o]) > 1:
                    within_var[o].append(np.var(workers[o], ddof = 1)/len(workers[o]))
        if dropped:
            notes.append(f"L = {L}: {dropped} edge-flagged {'realization' if n_workers == 1 else 'worker'} peaks dropped (avg of peaks)")
        for o in observables:
            v = np.array(per[o])
            avg_peaks[o][0].append(v.mean())
            avg_peaks[o][1].append(v.std()/np.sqrt(len(v)))
        if n_workers > 1:
            # share of the realization-to-realization variance that is thermal noise of the worker average
            share = {o: np.mean(within_var[o])/np.var(per[o], ddof = 1) for o in ("beta", "C", "chi")}
            notes.append(f"L = {L}: thermal share of the variance between realizations: "
                         + ", ".join(f"{o} {v:.2f}" for o, v in share.items()))

        # peak of the averaged curves (all workers of all realizations, equal weight),
        # bootstrap over realizations
        flat_histograms = histograms.reshape((-1,) + histograms.shape[2:])
        flat_beta0 = np.repeat(beta0, n_workers)
        betas, curves = averaged_curves(flat_histograms, flat_beta0, central_energies)
        if betas is None:
            notes.append(f"L = {L}: reweighting windows do not overlap; no peak of avg")
            for o in observables:
                peak_avg[o][0].append(np.nan)
                peak_avg[o][1].append(np.nan)
            continue
        best, on_edge = peak_of_average(betas, curves, peaked, np.arange(n*n_workers))
        if on_edge:
            notes.append(f"L = {L}: peak of averaged {peaked} is on the edge of the window overlap")
        boot = {o: [] for o in observables}
        for _ in range(n_boot):
            realizations = rng.integers(0, n, n)
            sample, _ = peak_of_average(betas, curves, peaked,
                                        (realizations[:, None]*n_workers + np.arange(n_workers)).ravel())
            for o in observables:
                boot[o].append(sample[o])
        for o in observables:
            peak_avg[o][0].append(best[o])
            peak_avg[o][1].append(np.std(boot[o]))

    as_arrays = lambda d: {o: (np.array(m), np.array(e)) for o, (m, e) in d.items()}
    return np.array(L_values, dtype = float), as_arrays(avg_peaks), as_arrays(peak_avg), notes


def exponent_fits(q, L, mean, err, L_min):
    '''Returns {name: (value, error, chi2_red)} for one peak and one averaging scheme.
    Sizes without a value (no window overlap for the peak of avg) are left out of every fit.'''
    finite = np.all([np.isfinite(mean[o]) for o in observables], axis = 0)
    keep = (L >= L_min) & finite
    out = {}
    if keep.sum() < 3:
        # too few sizes left for a fit with a meaningful error
        names = ["c slope vs ln L", "alpha/nu"] + (["alpha/nu (+B)"] if q > 2 else []) + ["gamma/nu", "beta/nu", "1/nu"]
        return {name: (np.nan, np.nan, np.nan) for name in names}
    c, c_err = mean["C"]/L**2, err["C"]/L**2
    out["c slope vs ln L"] = fit(np.log(L[keep]), c[keep], c_err[keep])
    out["alpha/nu"] = fit(np.log(L[keep]), np.log(c[keep]), (c_err/c)[keep])
    if q > 2:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                out["alpha/nu (+B)"] = fit_power_background(L[finite], c[finite], c_err[finite], 0.2)
            except RuntimeError:
                out["alpha/nu (+B)"] = (np.nan, np.nan, np.nan)
    chi_full, chi_err = mean["chi"]*L**2, err["chi"]*L**2
    out["gamma/nu"] = fit(np.log(L[keep]), np.log(chi_full[keep]), (chi_err/chi_full)[keep])
    m, m_err, c2 = fit(np.log(L[keep]), np.log(mean["M2"][keep]), (err["M2"]/mean["M2"])[keep])
    out["beta/nu"] = (-m/2, m_err/2, c2)
    out["1/nu"] = fit(np.log(L[keep]), np.log(mean["D"][keep]), (err["D"]/mean["D"])[keep])
    return out


def save_summary(path, npz_path, q, J1, J2, peaked, L, avg_peaks, peak_avg):
    if os.path.exists(path):
        print(f"{path} already exists; not overwritten")
        return
    columns = ["L"] + [f"{o}_{s}{e}" for s in ("avgpk", "pkavg") for o in observables for e in ("", "_err")]
    table = np.column_stack([L] + [col for d in (avg_peaks, peak_avg) for o in observables for col in d[o]])
    header = "\n".join([
        f"Summary of {os.path.basename(npz_path)} by random_fss_analysis.py",
        f"q = {q}, bimodal J1 = {J1}, J2 = {J2}; values at the {peaked} peak",
        "*_avgpk: average over realizations of each realization's own peak (error std/sqrt(n), edge-flagged peaks dropped)",
        f"*_pkavg: peak of the realization-averaged curves on the window overlap (error: bootstrap over realizations, {n_boot} resamples)",
        "C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta",
        ", ".join(columns),
    ])
    np.savetxt(path, table, delimiter = ",", header = header)
    print(f"saved {path}")


if __name__ == "__main__":
    q = int(sys.argv[1])
    J1, J2 = float(sys.argv[2]), float(sys.argv[3])
    out_dir = sys.argv[4]
    inputs = dict(arg.split("=", 1) for arg in sys.argv[5:])
    L_min = int(inputs.pop("Lmin", 32 if q > 2 else 0))
    T_c_exact = 1/bimodal_beta_c(q, J1, J2)

    fits = {}
    shifts = {}
    for peaked in ("C", "chi", "D"):
        if peaked not in inputs:
            continue
        L, avg_peaks, peak_avg, notes = analyse_run(q, inputs[peaked], peaked)
        for note in notes:
            print(f"NOTE {peaked} run, {note}")
        save_summary(os.path.join(out_dir, os.path.basename(inputs[peaked]).replace("_histograms.npz", "_summary.csv")),
                     inputs[peaked], q, J1, J2, peaked, L, avg_peaks, peak_avg)
        for scheme, d in (("avg of peaks", avg_peaks), ("peak of avg", peak_avg)):
            mean = {o: d[o][0] for o in observables}
            err = {o: d[o][1] for o in observables}
            fits[(peaked, scheme)] = exponent_fits(q, L, mean, err, L_min)
            shifts[(peaked, scheme)] = (mean["beta"], err["beta"])

    keys = list(fits)
    print(f"\nq = {q}, J1 = {J1}, J2 = {J2}; two-parameter fits over L >= {max(L_min, int(L.min()))}"
          f"{'; +B fit over all L' if q > 2 else ''}")
    print("value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]")
    print(f"{'':<17}{'Ising':>7}" + "".join(f"{p + ' / ' + s:>32}" for p, s in keys))
    for name in fits[keys[0]]:
        ref = ising.get(name)
        row = f"{name:<17}{(f'{ref:.4f}' if ref is not None else '-'):>7}"
        for k in keys:
            v, e, c2 = fits[k][name]
            dev = f" ({abs(v - ref)/e:.1f})" if ref is not None and e > 0 else ""
            row += f"{v:.4f} +- {e:.4f}{dev} [{c2:.2f}]".rjust(32)
        print(row)
    nu_row = f"{'nu = 1/(1/nu)':<17}{1.0:>7.4f}"
    for k in keys:
        v, e, _ = fits[k]["1/nu"]
        nu_row += f"{1/v:.4f} +- {e/v**2:.4f} ({abs(1/v - 1)/(e/v**2):.1f})".rjust(32)
    print(nu_row)

    if ("D", "avg of peaks") in fits:
        print(f"\nT_c from peak shift, 1/nu fixed to the D-peak value of the same scheme; exact self-dual T_c = {T_c_exact:.6f}")
        for k in keys:
            inv_nu = fits[("D", k[1])]["1/nu"][0]
            beta, beta_err = shifts[k]
            keep = (L >= L_min) & np.isfinite(beta)
            if keep.sum() < 3 or not np.isfinite(inv_nu):
                print(f"  {k[0] + ' / ' + k[1]:<20} not enough sizes with a value ({int(keep.sum())})")
                continue
            T_c, T_c_err, chi2_red = fit_fixed_nu_shift(L[keep], beta[keep], beta_err[keep], inv_nu)
            print(f"  {k[0] + ' / ' + k[1]:<20} T_c = {T_c:.6f} +- {T_c_err:.6f} "
                  f"({abs(T_c - T_c_exact)/T_c_err:.1f} sig) [{chi2_red:.2f}]")
