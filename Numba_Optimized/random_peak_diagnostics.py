import sys
import numpy as np
from fss_analysis import fit
from fss_histogram_analysis import analyse_worker, fit_fixed_nu_shift
from Wolff2DHistogram import (reweight_and_extend_histogram, compute_extended_heat_capacity_and_energy,
                              compute_extended_magnetization)
from tools import bimodal_beta_c

'''
Diagnostics for one bimodal random-bond peak run (random_simulate.py output), read from its
*_histograms.npz and the *_summary.csv written by random_fss_analysis.py:

1. T_c from the peak shift T_peak(L) = T_c + a L^(-1/nu) over L >= Lmin, with 1/nu taken from D at
   the same peak (for runs without a separate D-peak run). Average of peaks, as in the summary.
2. Double-peaked energy histograms: each worker's P(E) is reweighted to its own peak, smoothed
   (Gaussian, width sigma_E/8) and counted as double-peaked if it has two maxima above 5% of the
   top with a dip between them below 80% (loose) or 50% (strict) of the lower maximum.
3. Fluctuation fraction (<m^2> - <m>^2)/<m^2> = (chi/beta)/M2 at the peak, per L. If the peak sits
   at a fixed point of the scaling function this is flat in L, and gamma/nu = 2 - 2 beta/nu.

Usage: python random_peak_diagnostics.py q J1 J2 peak=C|chi|D histograms=<npz> summary=<csv> [Lmin=32]
'''

columns = {"beta": 1, "C": 3, "chi": 5, "M2": 7, "D": 9}     # avg-of-peaks columns in the summary
peak_of = {"C": "Cpk", "chi": "chipk", "D": "Dpk"}


def at_beta(histogram, beta0, beta, ce):
    P, mag = reweight_and_extend_histogram(histogram, beta0, np.array([beta]), ce)
    E, E2, C = compute_extended_heat_capacity_and_energy(P, ce, np.array([beta]))
    return P[0], E[0], E2[0]


def double_peaked(P, sigma_bins, threshold):
    width = max(1.0, sigma_bins/8)
    x = np.arange(-int(4*width), int(4*width) + 1)
    kernel = np.exp(-0.5*(x/width)**2)
    smooth = np.convolve(P, kernel/kernel.sum(), mode = "same")
    top = smooth.max()
    peaks = [i for i in range(1, len(smooth) - 1)
             if smooth[i] >= smooth[i - 1] and smooth[i] > smooth[i + 1] and smooth[i] > 0.05*top]
    if len(peaks) < 2:
        return False
    a, b = peaks[0], peaks[-1]
    return smooth[a:b + 1].min() < threshold*min(smooth[a], smooth[b])


if __name__ == "__main__":
    q, J1, J2 = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    inputs = dict(arg.split("=", 1) for arg in sys.argv[4:])
    peak = inputs["peak"]
    L_min = int(inputs.get("Lmin", 32))
    T_c_exact = 1/bimodal_beta_c(q, J1, J2)

    s = np.loadtxt(inputs["summary"], delimiter = ",")
    L = s[:, 0]
    keep = L >= L_min
    D, D_err = s[:, columns["D"]], s[:, columns["D"] + 1]
    beta, beta_err = s[:, columns["beta"]], s[:, columns["beta"] + 1]
    inv_nu, inv_nu_err, chi2_nu = fit(np.log(L[keep]), np.log(D[keep]), (D_err/D)[keep])
    T_c, T_c_err, chi2_T = fit_fixed_nu_shift(L[keep], beta[keep], beta_err[keep], inv_nu)
    print(f"q = {q}, J1 = {J1}, J2 = {J2}; {peak} peak, average of peaks, fits over L >= {L_min}")
    print(f"histograms = {inputs['histograms']}")
    print(f"summary = {inputs['summary']}")
    print(f"1/nu from D at the {peak} peak = {inv_nu:.4f} +- {inv_nu_err:.4f} [chi2_red {chi2_nu:.2f}]")
    print(f"T_c = {T_c:.6f} +- {T_c_err:.6f}  (exact self-dual T_c = {T_c_exact:.6f}, deviation {abs(T_c - T_c_exact)/T_c_err:.1f} sigma) "
          f"[chi2_red {chi2_T:.2f}]")

    fraction = (s[:, columns["chi"]]/s[:, columns["beta"]])/s[:, columns["M2"]]
    data = np.load(inputs["histograms"])
    print("per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak")
    for Lv, frac in zip(L.astype(int), fraction):
        h = data[f"L{Lv}_histograms"]
        b0 = data[f"L{Lv}_beta0"]
        ce = data[f"L{Lv}_central_energies"]
        if h.ndim == 3:
            h = h[:, None]
        n80 = n50 = total = 0
        for r in range(h.shape[0]):
            for w in range(h.shape[1]):
                out, _ = analyse_worker(h[r, w], b0[r], np.nan, ce)
                P, E, E2 = at_beta(h[r, w], b0[r], out[f"beta_{peak_of[peak]}"], ce)
                sigma_bins = np.sqrt(E2 - E**2)/(ce[1] - ce[0])
                n80 += double_peaked(P, sigma_bins, 0.8)
                n50 += double_peaked(P, sigma_bins, 0.5)
                total += 1
        print(f"  L = {Lv:3d}: fluctuation fraction {frac:.4f}; double-peaked {n80}/{total} (dip < 80%), {n50}/{total} (dip < 50%)")
