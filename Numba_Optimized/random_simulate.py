import os

# One Numba thread per process: realizations run in parallel as separate processes, each with
# a single worker, so the prange inside seek_transition_temperature must not spawn threads.
# This must be set before numba is imported (spawned child processes re-run this line).
os.environ["NUMBA_NUM_THREADS"] = "1"

import sys
import datetime
import multiprocessing
import numpy as np
from Wolff2DPotts import *
from Wolff2DHistogram import *
from tools import generate_bimodal_J, compute_bimodal_bins, bimodal_beta_c, bimodal_seed_beta
from fss_simulate import L_array, n_therm, n_meas, meas_steps, max_iters

'''
Disorder-averaged peak finding for the 50/50 bimodal random-bond q-state Potts model,
P(J) = 0.5 delta(J - J1) + 0.5 delta(J - J2), with J2/J1 an integer.

For each L, n_realizations independent J configurations are drawn with generate_bimodal_J
(fixed_fraction = True: exactly half J1, half J2, at random positions). Each realization runs
converge_transition_temperature with a single worker (parallel_workers = 1), seeded at the exact
self-dual beta_c truncated to 2 d.p. Realizations run in parallel, one process each, using at
most n_processes processes (never all cores).

Realization r at size L uses seed base_seed + 1000*L + r, so the same J configurations are reused
across methods (C, chi, D) and can be regenerated exactly.

Outputs:
    out_path (CSV): per L, the mean and std over realizations of beta_peak, C, chi, M2 at each
        realization's own peak (the "average of the peaks").
    <out_path stem>_histograms.npz, with keys per L:
        L{L}_histograms       (n_realizations, 4, n_bins) final-iteration raw histogram of each
                              realization (see collect_histogram)
        L{L}_beta0            (n_realizations,) beta each histogram was collected at
        L{L}_central_energies bin centers (identical for all realizations: fixed fraction)
        L{L}_seeds            (n_realizations,) disorder seeds
        L{L}_peaks            (n_realizations, 4) beta_peak, C, chi, M2 of each realization
    and `header`. The "peak of the average" is computed afterwards from these histograms.

Normalizations as in fss_simulate.py: C total (c = C/L^2), per-spin chi = L^2 * chi, M2 = <m^2>.
With one worker per realization, *_std is the std over realizations, which includes both the
thermal and the disorder (sample-to-sample) fluctuations.

Note: with parallel_workers = 1 the std over workers in converge_transition_temperature is 0, so
its early-stopping test never passes and every realization runs all max_iters iterations.

Usage: python random_simulate.py q J1 J2 out_path [method=C] [n_realizations=15] [n_processes=9]
                                 [base_seed=0] [L=24,32,64,96,128]
       method in {C, chi, D}; L defaults to L_array of fss_simulate.py
'''

max_processes = 9
columns = "L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std"


def run_realization(args):
    '''Runs converge_transition_temperature for one disorder realization (one worker).
    Returns (beta_peak, C, chi, M2, histogram, beta0).'''

    L, q, J1, J2, seed, beta_0, method = args
    J_coupling = generate_bimodal_J(L, J1, J2, seed = seed, fixed_fraction = True)
    central_energies = compute_histogram_bins(*compute_bimodal_bins(J1, J2, J_coupling))[1]

    histograms_out = np.zeros((1, 4, len(central_energies)))
    beta_out = np.zeros(1)
    results = converge_transition_temperature(L, q, J_coupling, beta_0, central_energies,
                                              n_therm = n_therm, n_meas = n_meas,
                                              meas_steps = meas_steps, max_iters = max_iters,
                                              parallel_workers = 1, method = method,
                                              histograms_out = histograms_out, beta_out = beta_out)

    beta, _, C, _, chi, _, M2, _ = results
    return beta, C, chi, M2, histograms_out[0], beta_out[0]


def make_header(q, J1, J2, L_values, beta_0, method, n_realizations, n_processes, base_seed):
    return "\n".join([
        f"q = {q}, bimodal random bonds P(J) = 0.5 delta(J - {J1}) + 0.5 delta(J - {J2}), fixed fraction (exactly half J1)",
        "periodic L x L square lattice",
        f"L_array = {list(L_values)}",
        f"n_realizations = {n_realizations} (one worker each, {n_processes} in parallel), disorder seed = {base_seed} + 1000*L + r",
        f"n_therm = {n_therm}, n_meas = {n_meas}, meas_steps = {meas_steps}, max_iters = {max_iters}, method = {method}",
        f"exact self-dual beta_c = {bimodal_beta_c(q, J1, J2)!r}; seed beta = {beta_0} (truncated to 2 d.p.)",
        f"histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = {J1}",
        "C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>",
        "values at each realization's own peak; *_std = std over realizations (not standard error)",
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
    n_processes = int(options.pop("n_processes", max_processes))
    base_seed = int(options.pop("base_seed", 0))
    L_values = [int(l) for l in options.pop("L").split(",")] if "L" in options else L_array.tolist()
    if options:
        raise ValueError(f"unknown options {list(options)}")

    if method not in ("C", "chi", "D"):
        raise ValueError(f"unknown method {method}")
    if not 1 <= n_processes <= min(max_processes, os.cpu_count() - 1):
        raise ValueError(f"n_processes must be between 1 and {min(max_processes, os.cpu_count() - 1)}")
    hist_path = os.path.splitext(out_path)[0] + "_histograms.npz"
    for path in (out_path, hist_path):
        if os.path.exists(path):
            raise FileExistsError(f"{path} already exists; refusing to overwrite.")

    beta_0 = bimodal_seed_beta(q, J1, J2)
    results_array = np.zeros((len(L_values), 9))
    results_array[:, 0] = L_values
    histograms = {}

    with multiprocessing.get_context("spawn").Pool(n_processes) as pool:
        for idx, L in enumerate(L_values):
            seeds = base_seed + 1000*int(L) + np.arange(n_realizations)
            jobs = [(int(L), q, J1, J2, int(s), beta_0, method) for s in seeds]
            outputs = pool.map(run_realization, jobs)

            peaks = np.array([out[:4] for out in outputs])
            results_array[idx, 1::2] = peaks.mean(0)
            results_array[idx, 2::2] = peaks.std(0)

            J_0 = generate_bimodal_J(int(L), J1, J2, seed = int(seeds[0]), fixed_fraction = True)
            histograms[f"L{L}_histograms"] = np.array([out[4] for out in outputs])
            histograms[f"L{L}_beta0"] = np.array([out[5] for out in outputs])
            histograms[f"L{L}_central_energies"] = compute_histogram_bins(*compute_bimodal_bins(J1, J2, J_0))[1]
            histograms[f"L{L}_seeds"] = seeds
            histograms[f"L{L}_peaks"] = peaks
            print(f"q = {q}, L = {L}: beta = {peaks[:, 0].mean():.6f} +- {peaks[:, 0].std():.2e} "
                  f"(over {n_realizations} realizations)", flush = True)

    header = make_header(q, J1, J2, L_values, beta_0, method, n_realizations, n_processes, base_seed)
    np.savetxt(out_path, results_array, delimiter = ",", header = header)
    np.savez_compressed(hist_path, header = header, **histograms)
    print(f"saved {out_path}\nsaved {hist_path}")
