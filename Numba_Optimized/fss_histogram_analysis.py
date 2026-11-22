import os
import sys
import warnings
import numpy as np
from scipy.optimize import curve_fit
from Wolff2DHistogram import *
from fss_analysis import exact, fit

'''
Finite-size scaling from saved raw histograms (the *_histograms.npz files written by
fss_simulate.py and fss_critical_point.py).

For each L and each worker, the histogram collected at beta0 is reweighted over
beta0 +- 1/sigma_E (n_grid points, as in seek_transition_temperature) to give the curves
C, chi, <m^2> and D = d ln<m^2>/d beta = <E> - <m^2 E>/<m^2>. All four observables are then
recorded at:
    bc   : the exact beta_c = ln(1 + sqrt(q))
    Cpk  : the C peak
    chipk: the chi peak
    Dpk  : the D peak
A peak that lands on the edge of the window is not a real peak: it is flagged, and that worker is
dropped (set to NaN) for that peak at that L. Means, stds and standard errors use the remaining
workers.

Each peak is analysed from the run that converged on it (fss_simulate.py with method C, chi
or D), so the peak lies inside that run's window. The beta_c values are pooled over the
fss_critical_point.py runs. Fits use the standard error std/sqrt(unflagged workers):
    c = C/L^2              ~ ln L (q = 2) or L^(alpha/nu); for q = 3, 4 also A L^(alpha/nu) + B
                             (constant background B, free exponent), fitted in log-log as
                             ln c = ln(A L^(alpha/nu) + B) over all L regardless of Lmin
    L^2 chi                ~ L^(gamma/nu)
    M2                     ~ L^(-2 beta/nu)
    D                      ~ L^(1/nu)
    T_peak(L) = T_c + a L^(-1/nu), with 1/nu fixed to the D-peak estimate

Normalizations: C total (c = C/L^2), per-spin chi = L^2 * chi, D uses the total energy.

Usage: python fss_histogram_analysis.py q out_dir C=<npz> chi=<npz> D=<npz> bc=<npz>[,<npz>...] [Lmin=<L>]
Writes one summary CSV per input file to out_dir (an existing summary is left untouched).
Lmin restricts the two-parameter fits to L >= Lmin. The default is Lmin = 32 (drop L = 24) for
q = 3, 4 and no cut for q = 2. The three-parameter background fit always uses every L, and so do
the summaries.
'''

n_grid = 401
nu_exact = {2: 1.0, 3: 5/6, 4: 2/3}

observables = ["C", "chi", "M2", "D"]
points = ["bc", "Cpk", "chipk", "Dpk"]
peak_of = {"Cpk": "C", "chipk": "chi", "Dpk": "D"}
quantities = ([f"{o}_bc" for o in observables]
              + [f"{k}_{p}" for p in ("Cpk", "chipk", "Dpk") for k in ["beta"] + observables])


def analyse_worker(histogram, beta0, beta_c, central_energies):
    '''Returns (dict of quantities for one worker, dict of edge flags).'''

    P_0, _ = reweight_and_extend_histogram(histogram, beta0, np.array([beta0]), central_energies)
    E, E_square, _ = compute_extended_heat_capacity_and_energy(P_0, central_energies, np.array([beta0]))
    window = 1/np.sqrt(E_square[0] - E[0]**2)

    betas = np.append(np.linspace(beta0 - window, beta0 + window, n_grid), beta_c)
    P, mag_array = reweight_and_extend_histogram(histogram, beta0, betas, central_energies)
    curves = {"C": compute_extended_heat_capacity_and_energy(P, central_energies, betas)[-1],
              "chi": compute_extended_magnetization(P, mag_array, betas)[2],
              "M2": compute_extended_magnetization(P, mag_array, betas)[1],
              "D": compute_extended_log_derivative(P, mag_array, central_energies)}

    out = {f"{o}_bc": curves[o][-1] for o in observables}
    edges = {"beta_c outside window": abs(beta_c - beta0) > window}
    for p, peaked in peak_of.items():
        idx = np.argmax(curves[peaked][:n_grid])
        out[f"beta_{p}"] = betas[idx]
        for o in observables:
            out[f"{o}_{p}"] = curves[o][idx]
        edges[p] = idx in (0, n_grid - 1)
    return out, edges


def analyse_file(q, npz_path):
    '''Returns (L array, per-worker values {quantity: (n_L, workers)}, edge counts per L).
    Values at an edge-flagged peak are set to NaN.'''

    data = np.load(npz_path)
    L_values = sorted(int(k[1:].split("_")[0]) for k in data.files if k.endswith("_histograms"))
    beta_c = np.log(1 + np.sqrt(q))

    values = {k: [] for k in quantities}
    edge_counts = []
    for L in L_values:
        histograms = data[f"L{L}_histograms"]
        beta0 = float(data[f"L{L}_beta0"])
        central_energies = data[f"L{L}_central_energies"]

        per_worker = {k: [] for k in quantities}
        counts = {}
        for histogram in histograms:
            out, edges = analyse_worker(histogram, beta0, beta_c, central_energies)
            for k in quantities:
                p = k.split("_")[-1]
                per_worker[k].append(np.nan if edges.get(p, False) else out[k])
            for k, flag in edges.items():
                counts[k] = counts.get(k, 0) + int(flag)
        for k in quantities:
            values[k].append(per_worker[k])
        edge_counts.append(counts)

    return np.array(L_values, dtype = float), {k: np.array(v) for k, v in values.items()}, edge_counts


def save_summary(q, npz_path, out_csv, L, values):
    if os.path.exists(out_csv):
        print(f"{out_csv} already exists; not overwritten")
        return
    columns = ["L"] + [f"{k}{s}" for k in quantities for s in ("", "_std")]
    # a peak that is not the one this run converged on can be edge-flagged for every worker (all NaN)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        table = np.column_stack([L] + [col for k in quantities
                                       for col in (np.nanmean(values[k], 1), np.nanstd(values[k], 1))])
    header = "\n".join([
        f"Summary of {os.path.basename(npz_path)} by fss_histogram_analysis.py",
        f"q = {q}, workers = {values[quantities[0]].shape[1]}, reweighting window beta0 +- 1/sigma_E with {n_grid} points",
        "*_bc: at beta_c = ln(1+sqrt(q)); *_Cpk, *_chipk, *_Dpk: at the C, chi or D peak; D = d ln<m^2>/d beta (total energy)",
        "C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>",
        "*_std = std over workers (not standard error); workers whose peak is on the window edge are excluded from that peak",
        "unflagged workers per L: " + "; ".join(f"{p} " + " ".join(str(n) for n in np.sum(~np.isnan(values[f'beta_{p}']), 1))
                                               for p in ("Cpk", "chipk", "Dpk")),
        ", ".join(columns),
    ])
    np.savetxt(out_csv, table, delimiter = ",", header = header)
    print(f"saved {out_csv}")


def fit_fixed_nu_shift(L, beta, beta_err, inv_nu):
    '''T_peak(L) = T_c + a L^(-1/nu) with 1/nu fixed. Returns (T_c, T_c_err, chi2_red).'''
    T, T_err = 1/beta, beta_err/beta**2
    model = lambda L, T_c, a: T_c + a*L**(-inv_nu)
    popt, pcov = curve_fit(model, L, T, p0 = (T[-1], 0.0), sigma = T_err, absolute_sigma = True)
    chi2_red = np.sum(((T - model(L, *popt))/T_err)**2)/(len(L) - 2)
    return popt[0], np.sqrt(pcov[0, 0]), chi2_red


def fit_power_background(L, y, sigma, x0):
    '''Weighted log-log fit of ln y = ln(A L^x + B) (power law plus constant background B),
    with sigma_ln y = sigma/y. Returns (x, x_err, chi2_red).'''
    model = lambda lnL, A, x, B: np.log(A*np.exp(x*lnL) + B)
    lnL, ln_y, ln_sigma = np.log(L), np.log(y), sigma/y
    popt, pcov = curve_fit(model, lnL, ln_y, p0 = (y[-1]/L[-1]**x0, x0, 0.0), sigma = ln_sigma,
                           absolute_sigma = True, maxfev = 20000)
    dof = len(L) - 3
    chi2_red = np.sum(((ln_y - model(lnL, *popt))/ln_sigma)**2)/dof if dof > 0 else np.nan
    return popt[1], np.sqrt(pcov[1, 1]), chi2_red


def exponent_fits(q, L, mean, err, L_min = 0):
    '''Returns {exponent name: (value, error, chi2_red)} for one evaluation point. mean and err
    hold every L; the two-parameter fits use L >= L_min, the background fit uses every L.'''
    c_all, c_all_err = mean["C"]/L**2, err["C"]/L**2
    background = fit_power_background(L, c_all, c_all_err, exact[q][0]) if q > 2 else None
    keep = L >= L_min
    L = L[keep]
    mean = {k: v[keep] for k, v in mean.items()}
    err = {k: v[keep] for k, v in err.items()}
    lnL = np.log(L)
    out = {}
    c, c_err = mean["C"]/L**2, err["C"]/L**2
    if q == 2:
        out["c slope vs ln L"] = fit(lnL, c, c_err)
    else:
        out["alpha/nu"] = fit(lnL, np.log(c), c_err/c)
        out["alpha/nu (+B)"] = background
    out["gamma/nu"] = fit(lnL, np.log(mean["chi"]*L**2), err["chi"]/mean["chi"])
    m, m_err, chi2_red = fit(lnL, np.log(mean["M2"]), err["M2"]/mean["M2"])
    out["beta/nu"] = (-m/2, m_err/2, chi2_red)
    out["1/nu"] = fit(lnL, np.log(mean["D"]), err["D"]/mean["D"])
    return out


if __name__ == "__main__":
    q = int(sys.argv[1])
    out_dir = sys.argv[2]
    inputs = dict(arg.split("=", 1) for arg in sys.argv[3:])
    L_min = int(inputs.pop("Lmin", 32 if q > 2 else 0))

    alpha_nu, gamma_nu, beta_nu = exact[q]
    expected = {"c slope vs ln L": 8/np.pi*np.log(1 + np.sqrt(2))**2/4, "alpha/nu": alpha_nu, "alpha/nu (+B)": alpha_nu,
                "gamma/nu": gamma_nu, "beta/nu": beta_nu, "1/nu": 1/nu_exact[q]}

    # per-point (mean, standard error) of each observable
    results = {}
    beta_peaks = {}
    L = None
    for label, paths in inputs.items():
        pooled = None
        for path in paths.split(","):
            L, values, edge_counts = analyse_file(q, path)
            save_summary(q, path, os.path.join(out_dir, os.path.basename(path).replace("_histograms.npz", "_summary.csv")),
                         L, values)
            for l, counts in zip(L.astype(int), edge_counts):
                relevant = {k: v for k, v in counts.items()
                            if v and (k == f"{label}pk" or (label == "bc" and k == "beta_c outside window"))}
                if relevant:
                    print(f"WARNING {os.path.basename(path)} L = {l}: {relevant}")
            pooled = values if pooled is None else {k: np.concatenate([pooled[k], values[k]], axis = 1) for k in quantities}

        point = "bc" if label == "bc" else f"{label}pk"
        mask = L >= L_min
        workers_all = np.sum(~np.isnan(pooled[f"C_{point}"]), 1)
        workers = workers_all[mask]
        mean = {o: np.nanmean(pooled[f"{o}_{point}"], 1) for o in observables}
        err = {o: np.nanstd(pooled[f"{o}_{point}"], 1)/np.sqrt(workers_all) for o in observables}
        results[point] = exponent_fits(q, L, mean, err, L_min)
        if point != "bc":
            beta_peaks[point] = (np.nanmean(pooled[f"beta_{point}"], 1)[mask],
                                 np.nanstd(pooled[f"beta_{point}"], 1)[mask]/np.sqrt(workers))
    L = L[L >= L_min]

    order = [p for p in points if p in results]
    print(f"\nq = {q}, L = {L.astype(int).tolist()}{' (background fit: all L)' if q > 2 else ''}; columns: value +- error (deviation from exact in sigma) [chi2_red]")
    print(f"{'':<18}{'exact':>9}" + "".join(f"{p:>34}" for p in order))
    for name in results[order[0]]:
        row = f"{name:<18}{expected[name]:>9.4f}"
        for p in order:
            v, e, c2 = results[p][name]
            row += f"{v:.4f} +- {e:.4f} ({abs(v - expected[name])/e:.1f}) [{c2:.2f}]".rjust(34)
        print(row)
    nu_row = f"{'nu = 1/(1/nu)':<18}{nu_exact[q]:>9.4f}"
    for p in order:
        v, e, _ = results[p]["1/nu"]
        nu_row += f"{1/v:.4f} +- {e/v**2:.4f} ({abs(1/v - nu_exact[q])/(e/v**2):.1f})".rjust(34)
    print(nu_row)

    if "Dpk" in results:
        inv_nu = results["Dpk"]["1/nu"][0]
        print(f"\nT_c from peak shift, 1/nu fixed to the D-peak value {inv_nu:.4f}; exact T_c = {1/np.log(1 + np.sqrt(q)):.5f}")
        for p, (beta, beta_err) in beta_peaks.items():
            T_c, T_c_err, chi2_red = fit_fixed_nu_shift(L, beta, beta_err, inv_nu)
            print(f"  {p:<6} T_c = {T_c:.5f} +- {T_c_err:.5f} "
                  f"({abs(T_c - 1/np.log(1 + np.sqrt(q)))/T_c_err:.1f} sig) [{chi2_red:.2f}]")
