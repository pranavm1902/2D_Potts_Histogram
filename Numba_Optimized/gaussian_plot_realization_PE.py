import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Wolff2DHistogram import reweight_and_extend_histogram, compute_extended_heat_capacity_and_energy
from fss_histogram_analysis import analyse_worker
from random_peak_diagnostics import at_beta, double_peaked, peak_of

'''
One realization of a peak run (gaussian_simulate.py or random_simulate.py output, one worker per
realization), for inspecting a realization flagged double-peaked by gaussian_peak_diagnostics.py.

Left panel: c(beta) = C/L^2 from the realization's final-iteration histogram (collected at
beta0 = L{L}_beta0[r]), reweighted over its window beta0 +- 1/sigma_E, with beta0 and the tracked
peak (analyse_worker, as in the analysis) marked.
Right panel: the energy distribution P(E) reweighted to that tracked peak, drawn as a histogram on
the run's own energy bins (delta_E from
the central energies), with the smoothed curve the double-peak test uses (Gaussian, width
max(1, sigma_E/8) bins, as in random_peak_diagnostics.double_peaked). The outermost smoothed
maxima above 5% of the top and the minimum between them are marked; the printed dip ratio is
min/lower maximum (the test flags < 0.8 loose, < 0.5 strict). E is total lattice energy, plotted
per spin (E/L^2).

With at=beta0 the right panel (and the double-peak test) instead uses the raw histogram as collected
at beta0, with no reweighting (P(E) = counts/total).

Usage: python gaussian_plot_realization_PE.py out_png <npz> <peak> <L> <r> [n_points=400] [at=peak|beta0]
The figure is not overwritten if out_png exists.
'''


if __name__ == "__main__":
    out_png, npz_path, peak, L, r = sys.argv[1:6]
    L, r = int(L), int(r)
    options = dict(a.split("=", 1) for a in sys.argv[6:])
    n_points = int(options.pop("n_points", 400))
    at = options.pop("at", "peak")
    if at not in ("peak", "beta0"):
        raise ValueError("at must be peak or beta0")
    if options:
        raise ValueError(f"unknown options {list(options)}")
    if os.path.exists(out_png):
        raise FileExistsError(f"{out_png} already exists; refusing to overwrite.")

    data = np.load(npz_path)
    histogram = data[f"L{L}_histograms"][r]
    b0 = float(data[f"L{L}_beta0"][r])
    ce = data[f"L{L}_central_energies"]
    n_iters = int(data[f"L{L}_n_iters"][r])
    converged = bool(data[f"L{L}_converged"][r])

    P_0, _ = reweight_and_extend_histogram(histogram, b0, np.array([b0]), ce)
    E, E_square, _ = compute_extended_heat_capacity_and_energy(P_0, ce, np.array([b0]))
    window = 1/np.sqrt(E_square[0] - E[0]**2)
    betas = np.linspace(b0 - window, b0 + window, n_points)
    P, _ = reweight_and_extend_histogram(histogram, b0, betas, ce)
    c = compute_extended_heat_capacity_and_energy(P, ce, betas)[-1]/L**2

    out, edges = analyse_worker(histogram, b0, np.nan, ce)
    point = peak_of[peak]
    beta_peak = out[f"beta_{point}"]

    beta_P = beta_peak if at == "peak" else b0
    P_peak, E_peak, E2_peak = at_beta(histogram, b0, beta_P, ce)
    delta_E = ce[1] - ce[0]
    sigma_bins = np.sqrt(E2_peak - E_peak**2)/delta_E
    width = max(1.0, sigma_bins/8)
    x = np.arange(-int(4*width), int(4*width) + 1)
    kernel = np.exp(-0.5*(x/width)**2)
    smooth = np.convolve(P_peak, kernel/kernel.sum(), mode = "same")
    top = smooth.max()
    maxima = [i for i in range(1, len(smooth) - 1)
              if smooth[i] >= smooth[i - 1] and smooth[i] > smooth[i + 1] and smooth[i] > 0.05*top]
    loose, strict = double_peaked(P_peak, sigma_bins, 0.8), double_peaked(P_peak, sigma_bins, 0.5)

    print(f"{npz_path} ({peak} run), L = {L}, realization {r} (seed {int(data[f'L{L}_seeds'][r])}): "
          f"beta0 = {b0:.6f}, window +- {window:.6f}, tracked {peak} peak at beta = {beta_peak:.6f}"
          f"{' (edge-flagged)' if edges[point] else ''}; n_iters = {n_iters}, converged = {converged}")
    print(f"  P(E) {'reweighted to the tracked peak' if at == 'peak' else 'raw, as collected at beta0'} (beta = {beta_P:.6f}): <E>/L^2 = {E_peak/L**2:.5f}, sigma_E = {sigma_bins*delta_E:.2f} "
          f"({sigma_bins:.1f} bins of {delta_E:g}), smoothing width {width:.2f} bins")
    print(f"  smoothed maxima above 5% of top: E/L^2 = {[round(ce[i]/L**2, 5) for i in maxima]}")
    if len(maxima) >= 2:
        a, b = maxima[0], maxima[-1]
        dip = a + int(np.argmin(smooth[a:b + 1]))
        print(f"  dip at E/L^2 = {ce[dip]/L**2:.5f}; dip/lower maximum = {smooth[dip]/min(smooth[a], smooth[b]):.3f}")
    print(f"  double-peaked: loose (< 0.8) {loose}, strict (< 0.5) {strict}")

    fig, (ax_c, ax_P) = plt.subplots(1, 2, figsize = (12, 4.4))
    ax_c.plot(betas, c, color = "C0", lw = 1.8, label = r"$c = C/L^2$ (reweighted)")
    ax_c.axvline(b0, color = "#555555", ls = ":", lw = 1.2, label = rf"$\beta_0 = {b0:.5f}$")
    ax_c.axvline(beta_peak, color = "#c0392b", lw = 1.2,
                 label = rf"{peak} peak $\beta = {beta_peak:.5f}$" + (" (edge)" if edges[point] else ""))
    ax_c.set_xlim(b0 - window, b0 + window)
    ax_c.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    ax_c.set_xlabel(r"$\beta$")
    ax_c.set_ylabel(r"$c = C/L^2$ (per spin)")
    ax_c.set_title(r"heat capacity over the window $\beta_0 \pm 1/\sigma_E$", fontsize = 10)
    ax_c.legend(fontsize = 8)

    sel = P_peak > 1e-4*P_peak.max()
    lo, hi = np.flatnonzero(sel)[[0, -1]]
    e = ce/L**2
    bin_edges = np.append(ce[lo:hi + 1] - delta_E/2, ce[hi] + delta_E/2)/L**2
    ax_P.hist(e[lo:hi + 1], bins = bin_edges, weights = P_peak[lo:hi + 1], histtype = "stepfilled",
              color = "#999999", label = rf"$P(E)$ per bin ($\delta E = {delta_E:g}$)")
    ax_P.plot(e[lo:hi + 1], smooth[lo:hi + 1], color = "C0", lw = 1.8, label = f"smoothed (width {width:.1f} bins)")
    for i in maxima:
        ax_P.plot(e[i], smooth[i], "v", color = "#c0392b", ms = 7)
    if len(maxima) >= 2:
        ax_P.plot(e[dip], smooth[dip], "^", color = "#27ae60", ms = 7,
                  label = f"dip: {smooth[dip]/min(smooth[maxima[0]], smooth[maxima[-1]]):.2f} of lower max")
    ax_P.set_xlabel(r"$E/L^2$ (per spin)")
    ax_P.set_ylabel(r"$P(E)$")
    ax_P.set_title(rf"energy distribution reweighted from $\beta_0$ to the tracked peak $\beta = {beta_peak:.5f}$" if at == "peak"
                   else rf"raw energy histogram as collected at $\beta_0 = {b0:.5f}$ (no reweighting)", fontsize = 10)
    ax_P.legend(fontsize = 8)

    fig.suptitle(f"{peak} run, L = {L}, realization {r}: {n_iters} iterations{'' if converged else ', max_iters'}; "
                 f"double-peak test: {'strict' if strict else 'loose' if loose else 'not flagged'}", fontsize = 11)
    fig.tight_layout()
    fig.savefig(out_png, dpi = 150)
    print(f"saved {out_png}")
