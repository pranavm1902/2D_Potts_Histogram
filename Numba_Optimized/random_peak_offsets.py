import sys
import numpy as np
from Wolff2DHistogram import reweight_and_extend_histogram, compute_extended_heat_capacity_and_energy

'''
How far each realization's peak lies from the beta its final histogram was collected at, in units
of the reweighting window, for one or more peak runs (random_simulate.py or gaussian_simulate.py
output, one worker per realization).

For realization r at size L: window_r = 1/sigma_E at beta0_r (sigma_E from the histogram at
beta0, as in seek_transition_temperature), and offset_r = |beta_peak_r - beta0_r|/window_r, with
beta_peak_r = L{L}_peaks[r, 0] as stored by the run. offset = 1 is the window edge. Printed per run
and L: median and maximum offset, the number of realizations with offset > 0.5, and
std_r(beta_peak)/mean_r(window), the stopping tolerance of converge_random_transition_temperature
(|delta beta_peak| <= std over realizations) in window units.

Usage: python random_peak_offsets.py label=<npz> [label=<npz> ...]
'''


if __name__ == "__main__":
    runs = [a.split("=", 1) for a in sys.argv[1:]]
    if not runs:
        raise ValueError("give at least one label=<npz>")
    print("offset = |beta_peak - beta0|/(1/sigma_E at beta0), per realization; tolerance = std(beta_peak)/mean(window)")
    for label, path in runs:
        data = np.load(path)
        L_values = sorted(int(k[1:].split("_")[0]) for k in data.files if k.endswith("_histograms"))
        print(f"{label}: {path}")
        for L in L_values:
            histograms = data[f"L{L}_histograms"]
            if histograms.ndim != 3:
                raise ValueError("expected one worker per realization")
            beta0 = data[f"L{L}_beta0"]
            ce = data[f"L{L}_central_energies"]
            beta_peak = data[f"L{L}_peaks"][:, 0]
            window = np.zeros(len(histograms))
            for r, (histogram, b0) in enumerate(zip(histograms, beta0)):
                P_0, _ = reweight_and_extend_histogram(histogram, b0, np.array([b0]), ce)
                E, E_square, _ = compute_extended_heat_capacity_and_energy(P_0, ce, np.array([b0]))
                window[r] = 1/np.sqrt(E_square[0] - E[0]**2)
            offset = np.abs(beta_peak - beta0)/window
            print(f"  L = {L:3d}: offset median {np.median(offset):.2f}, max {offset.max():.2f}, "
                  f"> 0.5: {int(np.sum(offset > 0.5)):2d}/{len(offset)}; tolerance {beta_peak.std()/window.mean():.2f}")
