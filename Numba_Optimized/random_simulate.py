import os
import sys
import datetime
import numba
import numpy as np
from Wolff2DHistogram import compute_histogram_bins
from random_bond import converge_random_transition_temperature, converge_multiworker_transition_temperature
from tools import generate_bimodal_J, compute_bimodal_bins, bimodal_beta_c, bimodal_seed_beta
from fss_simulate import L_array, n_therm, n_meas, meas_steps, max_iters

'''
Disorder-averaged peak finding for the 50/50 bimodal random-bond q-state Potts model,
P(J) = 0.5 delta(J - J1) + 0.5 delta(J - J2), with J2/J1 an integer.

For each L, n_realizations independent J configurations are drawn with generate_bimodal_J
(fixed_fraction = True: exactly half J1, half J2, at random positions). All realizations are
passed to converge_random_transition_temperature (random_bond.py), which runs one worker per
realization in parallel Numba threads, seeded at the exact self-dual beta_c truncated to 2 d.p.
Each realization stops once its peak moves by less than the std of beta_peak over all
realizations, or after max_iters iterations (then flagged as not converged).
At most n_threads threads are used, never all cores.

Realization r at size L uses seed base_seed + 1000*L + r, so the same J configurations are reused
across methods (C, chi, D) and can be regenerated exactly.

Outputs:
    out_path (CSV): per L, the mean and std over realizations of beta_peak, C, chi, M2 and D at
        each realization's own peak (the "average of the peaks").
    <out_path stem>_histograms.npz, with keys per L:
        L{L}_histograms       (n_realizations, 4, n_bins) final-iteration raw histogram of each
                              realization (see collect_histogram)
        L{L}_beta0            (n_realizations,) beta each histogram was collected at
        L{L}_central_energies bin centers (identical for all realizations: fixed fraction)
        L{L}_seeds            (n_realizations,) disorder seeds
        L{L}_peaks            (n_realizations, 5) beta_peak, C, chi, M2, D of each realization
        L{L}_n_iters          (n_realizations,) iterations run
        L{L}_converged        (n_realizations,) False if stopped at max_iters
    and `header`. The "peak of the average" is computed afterwards from these histograms.

Normalizations as in fss_simulate.py: C total (c = C/L^2), per-spin chi = L^2 * chi, M2 = <m^2>,
D = d ln<m^2>/d beta (total energy). With one worker per realization, *_std is the std over
realizations, which includes both the thermal and the disorder (sample-to-sample) fluctuations.

With workers = W > 1, each realization instead gets W parallel workers sharing its couplings, and is
converged by converge_multiworker_transition_temperature (the uniform-J scheme per realization: the
workers move to the mean of their peaks and stop when that move is within the std of the
previous iteration's worker peaks). The npz arrays then carry a worker axis:
        L{L}_histograms (n_realizations, W, 4, n_bins), L{L}_peaks (n_realizations, W, 5).
The CSV then holds the mean and std over realizations of each realization's worker-averaged peak.

n_meas and meas_steps default to the values in fss_simulate.py and can be overridden. As in
histogram_thermalize_and_measure, n_meas is the number of measurement sweeps and the histogram
records every meas_steps-th sweep (n_meas/meas_steps recorded measurements).

Usage: python random_simulate.py q J1 J2 out_path [method=C] [n_realizations=15] [workers=1]
                                 [n_threads=9] [base_seed=0] [L=24,32,64,96,128]
                                 [n_meas=10000] [meas_steps=1]
       method in {C, chi, D}; L defaults to L_array of fss_simulate.py
'''

max_threads = 9
columns = "L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std"


def make_header(q, J1, J2, L_values, beta_0, method, n_realizations, n_workers, n_threads, base_seed):
    return "\n".join([
        f"q = {q}, bimodal random bonds P(J) = 0.5 delta(J - {J1}) + 0.5 delta(J - {J2}), fixed fraction (exactly half J1)",
        "periodic L x L square lattice",
        f"L_array = {list(L_values)}",
        f"n_realizations = {n_realizations}, workers per realization = {n_workers} ({n_threads} threads), disorder seed = {base_seed} + 1000*L + r",
        f"n_therm = {n_therm}, n_meas = {n_meas}, meas_steps = {meas_steps}, max_iters = {max_iters}, method = {method}",
        ("stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)" if n_workers == 1 else
         "stopping: per realization (uniform-J scheme), |delta mean worker beta_peak| <= std of its workers' beta_peak, previous iteration (random_bond.py)"),
        f"exact self-dual beta_c = {bimodal_beta_c(q, J1, J2)!r}; seed beta = {beta_0} (truncated to 2 d.p.)",
        f"histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = {J1}",
        "C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta",
        "values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)",
        f"generated {datetime.date.today().isoformat()}",
        columns,
    ])


if __name__ == "__main__":
    q = int(sys.argv[1])
    J1, J2 = float(sys.argv[2]), float(sys.argv[3])
    out_path = sys.argv[4]
    options = dict(arg.split("=", 1) for arg in sys.argv[5:])
    method = options.pop("method", "C")
    n_realizations = int(options.pop("n_realizations", 15))
    n_workers = int(options.pop("workers", 1))
    n_threads = int(options.pop("n_threads", max_threads))
    base_seed = int(options.pop("base_seed", 0))
    n_meas = int(float(options.pop("n_meas", n_meas)))
    meas_steps = int(options.pop("meas_steps", meas_steps))
    L_values = [int(l) for l in options.pop("L").split(",")] if "L" in options else L_array.tolist()
    if options:
        raise ValueError(f"unknown options {list(options)}")

    if method not in ("C", "chi", "D"):
        raise ValueError(f"unknown method {method}")
    if not 1 <= n_threads <= min(max_threads, os.cpu_count() - 1):
        raise ValueError(f"n_threads must be between 1 and {min(max_threads, os.cpu_count() - 1)}")
    hist_path = os.path.splitext(out_path)[0] + "_histograms.npz"
    for path in (out_path, hist_path):
        if os.path.exists(path):
            raise FileExistsError(f"{path} already exists; refusing to overwrite.")

    numba.set_num_threads(n_threads)
    beta_0 = bimodal_seed_beta(q, J1, J2)
    results_array = np.zeros((len(L_values), 11))
    results_array[:, 0] = L_values
    histograms = {}

    for idx, L in enumerate(L_values):
        seeds = base_seed + 1000*L + np.arange(n_realizations)
        J_realizations = np.array([generate_bimodal_J(L, J1, J2, seed = int(s), fixed_fraction = True)
                                   for s in seeds])
        central_energies = compute_histogram_bins(*compute_bimodal_bins(J1, J2, J_realizations[0]))[1]

        if n_workers == 1:
            peaks, hists, beta0, n_iters, converged = converge_random_transition_temperature(
                L, q, J_realizations, beta_0, central_energies,
                n_therm = n_therm, n_meas = n_meas, meas_steps = meas_steps,
                max_iters = max_iters, method = method)
            realization_peaks = peaks
        else:
            peaks, hists, beta0, n_iters, converged = converge_multiworker_transition_temperature(
                L, q, J_realizations, beta_0, n_workers, central_energies,
                n_therm = n_therm, n_meas = n_meas, meas_steps = meas_steps,
                max_iters = max_iters, method = method)
            realization_peaks = peaks.mean(1)

        results_array[idx, 1::2] = realization_peaks.mean(0)
        results_array[idx, 2::2] = realization_peaks.std(0)
        histograms[f"L{L}_histograms"] = hists
        histograms[f"L{L}_beta0"] = beta0
        histograms[f"L{L}_central_energies"] = central_energies
        histograms[f"L{L}_seeds"] = seeds
        histograms[f"L{L}_peaks"] = peaks
        histograms[f"L{L}_n_iters"] = n_iters
        histograms[f"L{L}_converged"] = converged
        print(f"q = {q}, L = {L}: beta = {realization_peaks[:, 0].mean():.6f} +- {realization_peaks[:, 0].std():.2e} "
              f"(over {n_realizations} realizations); iterations {n_iters.tolist()}; "
              f"not converged: {int(np.sum(~converged))}", flush = True)

    header = make_header(q, J1, J2, L_values, beta_0, method, n_realizations, n_workers, n_threads, base_seed)
    np.savetxt(out_path, results_array, delimiter = ",", header = header)
    np.savez_compressed(hist_path, header = header, **histograms)
    print(f"saved {out_path}\nsaved {hist_path}")
