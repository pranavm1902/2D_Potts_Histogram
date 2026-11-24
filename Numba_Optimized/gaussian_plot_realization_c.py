import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Wolff2DHistogram import reweight_and_extend_histogram, compute_extended_heat_capacity_and_energy
from fss_histogram_analysis import analyse_worker
from random_peak_diagnostics import peak_of

'''
Per-realization heat capacity c(beta) = C/L^2 from the saved histogram of one realization of a peak
run (gaussian_simulate.py or random_simulate.py output, one worker per realization), for inspecting
individual realizations (e.g. those flagged by gaussian_peak_diagnostics.py).

Each panel: the realization's final-iteration histogram, collected at beta0 (L{L}_beta0[r]), is
reweighted to n_points betas over its window beta0 +- 1/sigma_E (sigma_E at beta0, as in
seek_transition_temperature) and c = C/L^2 is plotted. Marked: beta0 (grey dotted), the window
edges (grey dashed, the plot range), and the peak the run tracked, as found by analyse_worker (the
same peak the analysis uses; red solid), with its edge flag.

Each panel is given as label=<npz>:<peak>:<L>:<r>, with peak in {C, chi, D} (the run's method).
Printed per panel: the inputs, beta0, window, tracked beta_peak, edge flag, n_iters and converged.

Usage: python gaussian_plot_realization_c.py out_png panel=<npz>:<peak>:<L>:<r> [panel=...] [n_points=400]
The figure is not overwritten if out_png exists.
'''


if __name__ == "__main__":
    out_png = sys.argv[1]
    panels = [a.split("=", 1)[1].split(":") for a in sys.argv[2:] if a.startswith("panel=")]
    options = dict(a.split("=", 1) for a in sys.argv[2:] if not a.startswith("panel="))
    n_points = int(options.pop("n_points", 400))
    if options:
        raise ValueError(f"unknown options {list(options)}")
    if not panels:
        raise ValueError("give at least one panel=<npz>:<peak>:<L>:<r>")
    if os.path.exists(out_png):
        raise FileExistsError(f"{out_png} already exists; refusing to overwrite.")

    n_cols = min(2, len(panels))
    n_rows = int(np.ceil(len(panels)/n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize = (6*n_cols, 4.2*n_rows), squeeze = False)
    for (npz_path, peak, L, r), ax in zip(panels, axes.ravel()):
        L, r = int(L), int(r)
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
        print(f"{npz_path} ({peak} run), L = {L}, realization {r} (seed {int(data[f'L{L}_seeds'][r])}): "
              f"beta0 = {b0:.6f}, window +- {window:.6f}, tracked {peak} peak at beta = {beta_peak:.6f}"
              f"{' (edge-flagged)' if edges[point] else ''}; n_iters = {n_iters}, converged = {converged}")

        ax.plot(betas, c, color = "C0", lw = 1.8, label = r"$c = C/L^2$ (reweighted)")
        ax.axvline(b0, color = "#555555", ls = ":", lw = 1.2, label = rf"$\beta_0 = {b0:.5f}$")
        ax.axvline(beta_peak, color = "#c0392b", lw = 1.2,
                   label = rf"{peak} peak $\beta = {beta_peak:.5f}$" + (" (edge)" if edges[point] else ""))
        for edge in (b0 - window, b0 + window):
            ax.axvline(edge, color = "#555555", ls = "--", lw = 0.8)
        ax.set_xlim(b0 - window, b0 + window)
        ax.set_xlabel(r"$\beta$")
        ax.set_ylabel(r"$c = C/L^2$ (per spin)")
        ax.set_title(f"{peak} run, L = {L}, realization {r}: {n_iters} iterations"
                     f"{'' if converged else ', max_iters'}", fontsize = 10)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
        ax.legend(fontsize = 8)
    for ax in axes.ravel()[len(panels):]:
        ax.axis("off")
    fig.suptitle("Flagged realizations: heat capacity from each realization's own histogram "
                 r"(window $\beta_0 \pm 1/\sigma_E$)", fontsize = 11)
    fig.tight_layout()
    fig.savefig(out_png, dpi = 150)
    print(f"saved {out_png}")
