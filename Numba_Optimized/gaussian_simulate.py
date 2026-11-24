import os
import sys
import datetime
import numba
import numpy as np
from Wolff2DHistogram import compute_histogram_bins
from random_bond import converge_random_transition_temperature
from tools import generate_gaussian_J, compute_gaussian_bins
from fss_simulate import L_array, n_therm, n_meas, meas_steps, max_iters

'''
Disorder-averaged peak finding for the truncated-Gaussian random-bond q-state Potts model:
J_ij ~ N(mu, sigma^2), values outside [J_min, J_max] redrawn.

For each L, the base bond set is drawn with seed base_seed + 1000*L (tools.generate_gaussian_J);
realization 0 is the base set, realization r > 0 a permutation of it with seed
base_seed + 1000*L + r. All realizations share one coupling multiset, hence one ground-state
energy and one bin grid. They are passed to converge_random_transition_temperature
(random_bond.py), one worker per realization in parallel Numba threads, all seeded at beta_seed.
The model is not self-dual, so beta_seed comes from a direct scan (gaussian_seed_scan.py).
Each realization stops once its peak moves by less than the std of beta_peak over all
realizations, or after max_iters iterations (then flagged as not converged).
At most n_threads threads are used, never all cores.

Bins: E_min = -sum(J), E_max = 0, delta_E (default 1.0). Energies are not multiples of delta_E, so
the reweighting at bin centers is approximate (error controlled by delta_E/sigma_E).

Outputs: as random_simulate.py (workers = 1): out_path (CSV) with the mean and std over
realizations of beta_peak, C, chi, M2 and D at each realization's own peak, and
<out_path stem>_histograms.npz with keys L{L}_histograms, L{L}_beta0, L{L}_central_energies,
L{L}_seeds (permutation seeds; base set seed = L{L}_seeds[0]), L{L}_peaks, L{L}_n_iters,
L{L}_converged, plus L{L}_J_base (the base bond set, shape (2, L, L)) and `header`.

Normalizations as in fss_simulate.py: C total (c = C/L^2), per-spin chi = L^2 * chi, M2 = <m^2>,
D = d ln<m^2>/d beta (total energy). *_std is the std over realizations.

Usage: python gaussian_simulate.py q mu sigma J_min J_max beta_seed out_path [method=C]
                                   [n_realizations=45] [n_threads=9] [base_seed=0]
                                   [delta_E=1.0] [L=24,32,64,96,128] [n_meas=10000] [meas_steps=1]
       method in {C, chi, D}; L defaults to L_array of fss_simulate.py
'''

max_threads = 9
columns = "L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std"


def make_header(q, mu, sigma, J_min, J_max, L_values, beta_0, method, n_realizations, n_threads,
                base_seed, delta_E, mean_J):
    return "\n".join([
        f"q = {q}, Gaussian random bonds N({mu}, {sigma}^2) truncated to [{J_min}, {J_max}] (redrawn); realizations are permutations of one base set per L",
        "periodic L x L square lattice",
        f"L_array = {list(L_values)}",
        f"sample mean J of the base set per L = {mean_J}",
        f"n_realizations = {n_realizations}, workers per realization = 1 ({n_threads} threads), base set seed = {base_seed} + 1000*L, permutation seed = {base_seed} + 1000*L + r",
        f"n_therm = {n_therm}, n_meas = {n_meas}, meas_steps = {meas_steps}, max_iters = {max_iters}, method = {method}",
        "stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)",
        f"no exact beta_c (not self-dual); seed beta = {beta_0} (from gaussian_seed_scan.py)",
        f"histogram bins: min_E = -sum(J), max_E = 0, delta_E = {delta_E} (bin-center reweighting approximate)",
        "C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta",
        "values at each realization's own peak; *_std = std over realizations (not standard error)",
        f"generated {datetime.date.today().isoformat()}",
        columns,
    ])


if __name__ == "__main__":
    q = int(sys.argv[1])
    mu, sigma, J_min, J_max = (float(x) for x in sys.argv[2:6])
    beta_0 = float(sys.argv[6])
    out_path = sys.argv[7]
    options = dict(arg.split("=", 1) for arg in sys.argv[8:])
    method = options.pop("method", "C")
    n_realizations = int(options.pop("n_realizations", 45))
    n_threads = int(options.pop("n_threads", max_threads))
    base_seed = int(options.pop("base_seed", 0))
    delta_E = float(options.pop("delta_E", 1.0))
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
    results_array = np.zeros((len(L_values), 11))
    results_array[:, 0] = L_values
    histograms = {}
    mean_J = {}

    for idx, L in enumerate(L_values):
        seeds = base_seed + 1000*L + np.arange(n_realizations)
        J_realizations = np.array([generate_gaussian_J(L, mu, sigma, J_min, J_max, r, int(seeds[0]))
                                   for r in range(n_realizations)])
        central_energies = compute_histogram_bins(*compute_gaussian_bins(J_realizations, delta_E))[1]
        mean_J[L] = float(J_realizations[0].mean())

        peaks, hists, beta0, n_iters, converged = converge_random_transition_temperature(
            L, q, J_realizations, beta_0, central_energies,
            n_therm = n_therm, n_meas = n_meas, meas_steps = meas_steps,
            max_iters = max_iters, method = method)

        results_array[idx, 1::2] = peaks.mean(0)
        results_array[idx, 2::2] = peaks.std(0)
        histograms[f"L{L}_histograms"] = hists
        histograms[f"L{L}_beta0"] = beta0
        histograms[f"L{L}_central_energies"] = central_energies
        histograms[f"L{L}_seeds"] = seeds
        histograms[f"L{L}_peaks"] = peaks
        histograms[f"L{L}_n_iters"] = n_iters
        histograms[f"L{L}_converged"] = converged
        histograms[f"L{L}_J_base"] = J_realizations[0]
        print(f"q = {q}, L = {L}: beta = {peaks[:, 0].mean():.6f} +- {peaks[:, 0].std():.2e} "
              f"(over {n_realizations} realizations); iterations {n_iters.tolist()}; "
              f"not converged: {int(np.sum(~converged))}", flush = True)

    header = make_header(q, mu, sigma, J_min, J_max, L_values, beta_0, method, n_realizations,
                         n_threads, base_seed, delta_E, mean_J)
    np.savetxt(out_path, results_array, delimiter = ",", header = header)
    np.savez_compressed(hist_path, header = header, **histograms)
    print(f"saved {out_path}\nsaved {hist_path}")
