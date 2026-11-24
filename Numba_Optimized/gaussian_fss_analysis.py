import os
import sys
import numpy as np
from random_fss_analysis import analyse_run, exponent_fits, observables, n_boot, ising
from fss_histogram_analysis import fit_fixed_nu_shift

'''
Disorder-averaged finite-size scaling for the truncated-Gaussian random-bond Potts model, from the
saved histograms of gaussian_simulate.py (one histogram per realization, method C, chi or D).

The per-run analysis is that of random_fss_analysis.py, unchanged (analyse_run, exponent_fits):
"avg of peaks" (each realization's own peak, averaged; error std/sqrt(n), edge-flagged peaks
dropped) and "peak of avg" (peak of the realization-averaged curves on the window overlap,
bootstrap errors; a cross-check only). Fits at each peak (Lmin cut on the two-parameter fits: 32
for q > 2, none for q = 2):
    c = C/L^2 vs ln L (slope), L^(alpha/nu) and, for q > 2, A L^(alpha/nu) + B over all L
    L^2 chi ~ L^(gamma/nu), M2 ~ L^(-2 beta/nu), D ~ L^(1/nu)
    T_peak = T_c + a L^(-1/nu) with 1/nu fixed to the D-peak value of the same scheme

Differences from random_fss_analysis.py:
    - no exact T_c (the Gaussian model is not self-dual): T_c is reported from each peak's shift
      only, with no comparison;
    - the table carries two reference columns, the 2D Ising class (random fixed point; the sigma
      deviation is from this one, as for bimodal J) and the pure q-state Potts values (q = 2, 3, 4).
    - the summary header names the Gaussian distribution (read from the npz header).

Normalizations: c = C/L^2 (C total), per-spin chi = L^2 * chi, D uses the total energy.

Usage: python gaussian_fss_analysis.py q out_dir C=<npz> chi=<npz> D=<npz> [Lmin=<L>]
Writes one summary CSV per input file to out_dir (an existing summary is left untouched).
'''

pure = {2: {"gamma/nu": 7/4, "beta/nu": 1/8, "1/nu": 1.0},
        3: {"alpha/nu": 2/5, "alpha/nu (+B)": 2/5, "gamma/nu": 26/15, "beta/nu": 2/15, "1/nu": 6/5},
        4: {"alpha/nu": 1.0, "alpha/nu (+B)": 1.0, "gamma/nu": 7/4, "beta/nu": 1/8, "1/nu": 3/2}}


def save_summary(path, npz_path, q, peaked, L, avg_peaks, peak_avg):
    if os.path.exists(path):
        print(f"{path} already exists; not overwritten")
        return
    model = str(np.load(npz_path)["header"]).splitlines()[0]
    columns = ["L"] + [f"{o}_{s}{e}" for s in ("avgpk", "pkavg") for o in observables for e in ("", "_err")]
    table = np.column_stack([L] + [col for d in (avg_peaks, peak_avg) for o in observables for col in d[o]])
    header = "\n".join([
        f"Summary of {os.path.basename(npz_path)} by gaussian_fss_analysis.py (analysis of random_fss_analysis.py)",
        f"{model}; values at the {peaked} peak",
        "*_avgpk: average over realizations of each realization's own peak (error std/sqrt(n), edge-flagged peaks dropped)",
        f"*_pkavg: peak of the realization-averaged curves on the window overlap (error: bootstrap over realizations, {n_boot} resamples)",
        "C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta",
        ", ".join(columns),
    ])
    np.savetxt(path, table, delimiter = ",", header = header)
    print(f"saved {path}")


if __name__ == "__main__":
    q = int(sys.argv[1])
    out_dir = sys.argv[2]
    inputs = dict(arg.split("=", 1) for arg in sys.argv[3:])
    L_min = int(inputs.pop("Lmin", 32 if q > 2 else 0))
    reference = pure.get(q, {})

    fits = {}
    shifts = {}
    for peaked in ("C", "chi", "D"):
        if peaked not in inputs:
            continue
        print(f"input {peaked}: {inputs[peaked]}")
        print("\n".join(f"  {line}" for line in str(np.load(inputs[peaked])["header"]).splitlines()))
        L, avg_peaks, peak_avg, notes = analyse_run(q, inputs[peaked], peaked)
        for note in notes:
            print(f"NOTE {peaked} run, {note}")
        save_summary(os.path.join(out_dir, os.path.basename(inputs[peaked]).replace("_histograms.npz", "_summary.csv")),
                     inputs[peaked], q, peaked, L, avg_peaks, peak_avg)
        for scheme, d in (("avg of peaks", avg_peaks), ("peak of avg", peak_avg)):
            mean = {o: d[o][0] for o in observables}
            err = {o: d[o][1] for o in observables}
            fits[(peaked, scheme)] = exponent_fits(q, L, mean, err, L_min)
            shifts[(peaked, scheme)] = (mean["beta"], err["beta"])

    keys = list(fits)
    print(f"\nq = {q}, Gaussian random bonds; two-parameter fits over L >= {max(L_min, int(L.min()))}"
          f"{'; +B fit over all L' if q > 2 else ''}")
    print("value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]")
    print(f"{'':<17}{'Ising':>7}{f'pure q={q}':>10}" + "".join(f"{p + ' / ' + s:>32}" for p, s in keys))
    for name in fits[keys[0]]:
        ref = ising.get(name)
        ref_pure = reference.get(name)
        row = (f"{name:<17}{(f'{ref:.4f}' if ref is not None else '-'):>7}"
               f"{(f'{ref_pure:.4f}' if ref_pure is not None else '-'):>10}")
        for k in keys:
            v, e, c2 = fits[k][name]
            dev = f" ({abs(v - ref)/e:.1f})" if ref is not None and e > 0 else ""
            row += f"{v:.4f} +- {e:.4f}{dev} [{c2:.2f}]".rjust(32)
        print(row)
    nu_pure = 1/reference["1/nu"] if "1/nu" in reference else None
    nu_row = f"{'nu = 1/(1/nu)':<17}{1.0:>7.4f}{(f'{nu_pure:.4f}' if nu_pure is not None else '-'):>10}"
    for k in keys:
        v, e, _ = fits[k]["1/nu"]
        nu_row += f"{1/v:.4f} +- {e/v**2:.4f} ({abs(1/v - 1)/(e/v**2):.1f})".rjust(32)
    print(nu_row)

    if ("D", "avg of peaks") in fits:
        print("\nT_c from peak shift, 1/nu fixed to the D-peak value of the same scheme (no exact T_c: not self-dual)")
        for k in keys:
            inv_nu = fits[("D", k[1])]["1/nu"][0]
            beta, beta_err = shifts[k]
            keep = (L >= L_min) & np.isfinite(beta)
            if keep.sum() < 3 or not np.isfinite(inv_nu):
                print(f"  {k[0] + ' / ' + k[1]:<20} not enough sizes with a value ({int(keep.sum())})")
                continue
            T_c, T_c_err, chi2_red = fit_fixed_nu_shift(L[keep], beta[keep], beta_err[keep], inv_nu)
            print(f"  {k[0] + ' / ' + k[1]:<20} T_c = {T_c:.6f} +- {T_c_err:.6f} (beta_c = {1/T_c:.6f}) [{chi2_red:.2f}]")
