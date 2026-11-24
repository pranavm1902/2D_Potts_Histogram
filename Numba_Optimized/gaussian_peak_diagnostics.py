import sys
import numpy as np
from fss_histogram_analysis import analyse_worker
from random_peak_diagnostics import at_beta, double_peaked, columns, peak_of

'''
Double-peak and sampling diagnostics for one Gaussian random-bond peak run (gaussian_simulate.py
output), read from its *_histograms.npz and the *_summary.csv written by gaussian_fss_analysis.py.
The Gaussian counterpart of random_peak_diagnostics.py, without its exact-T_c part (the Gaussian
model is not self-dual; T_c comes from gaussian_fss_analysis.py). Uses that script's at_beta and
double_peaked unchanged.

Per L:
1. Double-peaked energy histograms: each realization's P(E) is reweighted to its own peak (as found
   by analyse_worker, the same peak the analysis uses), smoothed (Gaussian, width sigma_E/8) and
   counted as double-peaked if it has two maxima above 5% of the top with a dip between them below
   80% (loose) or 50% (strict) of the lower maximum. The double-peaked realizations are listed by
   index, with their beta_peak.
2. Fluctuation fraction (<m^2> - <m>^2)/<m^2> = (chi/beta)/M2 at the peak (average of peaks, from
   the summary). Flat in L if the peak sits at a fixed point of the scaling function.
3. Realizations that stopped at max_iters (L{L}_converged) and that were edge-flagged at this peak.

Usage: python gaussian_peak_diagnostics.py peak=C|chi|D histograms=<npz> summary=<csv>
'''


if __name__ == "__main__":
    inputs = dict(arg.split("=", 1) for arg in sys.argv[1:])
    peak = inputs["peak"]
    point = peak_of[peak]

    s = np.loadtxt(inputs["summary"], delimiter = ",")
    L = s[:, 0]
    fraction = (s[:, columns["chi"]]/s[:, columns["beta"]])/s[:, columns["M2"]]
    data = np.load(inputs["histograms"])
    print(f"{peak} peak diagnostics")
    print(f"histograms = {inputs['histograms']}")
    print(f"summary = {inputs['summary']}")
    print("  " + str(data["header"]).splitlines()[0])
    print("per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak (avg of peaks); double-peaked P(E) at each "
          "realization's own peak; realizations at max_iters; edge-flagged peaks")
    for Lv, frac in zip(L.astype(int), fraction):
        h = data[f"L{Lv}_histograms"]
        b0 = data[f"L{Lv}_beta0"]
        ce = data[f"L{Lv}_central_energies"]
        converged = data[f"L{Lv}_converged"]
        double_80, double_50, edge = [], [], []
        peaks = np.zeros(len(h))
        for r in range(len(h)):
            out, edges = analyse_worker(h[r], b0[r], np.nan, ce)
            peaks[r] = out[f"beta_{point}"]
            if edges[point]:
                edge.append(r)
            P, E, E2 = at_beta(h[r], b0[r], peaks[r], ce)
            sigma_bins = np.sqrt(E2 - E**2)/(ce[1] - ce[0])
            if double_peaked(P, sigma_bins, 0.8):
                double_80.append(r)
            if double_peaked(P, sigma_bins, 0.5):
                double_50.append(r)
        print(f"  L = {Lv:3d}: fluctuation fraction {frac:.4f}; double-peaked {len(double_80)}/{len(h)} (dip < 80%), "
              f"{len(double_50)}/{len(h)} (dip < 50%); max_iters {int(np.sum(~converged))}; edge-flagged {len(edge)}")
        for r in double_80:
            print(f"      double-peaked realization {r} (seed {int(data[f'L{Lv}_seeds'][r])}): beta_peak = {peaks[r]:.6f}"
                  f"{', strict' if r in double_50 else ''}{', max_iters' if not converged[r] else ''}"
                  f"{', edge-flagged' if r in edge else ''}")
