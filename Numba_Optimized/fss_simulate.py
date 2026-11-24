import sys
import os
import math
import datetime
import numpy as np
from Wolff2DPotts import *
from Wolff2DHistogram import *

'''
Finite-size scaling runs for the uniform-J (J_ij = 1) q-state Potts model.

For each L, converge_transition_temperature locates the C peak (method = "C") and
records the values of beta, C, chi and <M^2> at that peak.

Normalizations (same as Wolff2DHistogram.py):
    C   = beta^2 (<E^2> - <E>^2), E the total lattice energy. Per-spin c = C/L^2.
    chi = beta (<m^2> - <m>^2) as returned by the code. Per-spin chi = L^2 * chi.
    M2  = <m^2>
Each *_std column is the standard deviation over the parallel workers (not the standard error).

The raw histograms of each worker's final iteration are saved alongside, to
<out_path stem>_histograms.npz, with keys per L:
    L{L}_histograms       (parallel_workers, 4, n_bins) raw histograms (see collect_histogram)
    L{L}_beta0            inverse temperature the histograms were collected at
    L{L}_central_energies bin centers
and `header` (run parameters).

method selects the peak converged on: "C" (default), "chi" or "D" (d ln<m^2>/d beta).
n_meas (measurement sweeps) and meas_steps (record every meas_steps-th sweep) default to the values
below and can be overridden; the header records the values used.

Usage: python fss_simulate.py q out_path [method] [n_meas=10000] [meas_steps=1]
'''

L_array = np.array([24, 32, 64, 96, 128])

n_therm = int(1e3)
n_meas = int(1e4)
meas_steps = 1
parallel_workers = 8
max_iters = 5
method = "C"
delta_E = 1

columns = "L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std"


def seed_beta(q: int):
    '''Analytical beta_c = ln(1 + sqrt(q)), truncated to 2 decimal places.'''
    return math.floor(100*math.log(1 + math.sqrt(q)))/100


def make_header(q: int, beta_0: float):
    return "\n".join([
        f"q = {q}, J_ij = 1 (uniform), periodic L x L square lattice",
        f"L_array = {L_array.tolist()}",
        f"n_therm = {n_therm}, n_meas = {n_meas}, meas_steps = {meas_steps}",
        f"parallel_workers = {parallel_workers}, max_iters = {max_iters}, method = {method}",
        f"seed beta = {beta_0} (ln(1+sqrt(q)) truncated to 2 d.p.)",
        f"histogram bins: min_E = -2*L*L, max_E = 0, delta_E = {delta_E}",
        "C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>",
        "*_std = std over parallel workers (not standard error)",
        f"generated {datetime.date.today().isoformat()}",
        columns,
    ])


def histogram_path(out_path: str):
    return os.path.splitext(out_path)[0] + "_histograms.npz"


def run_fss(q: int):
    '''Returns an array of shape (len(L_array), 9) with the columns listed in `columns`,
    and a dict of the final-iteration raw histograms (see histogram_path).'''

    beta_0 = seed_beta(q)
    results_array = np.zeros((len(L_array), 9))
    results_array[:, 0] = L_array
    histograms = {}

    for idx, L in enumerate(L_array):
        J_coupling = np.ones((2, L, L), dtype = np.float64)
        min_E = -2*L*L

        central_energies = compute_histogram_bins(min_E, 0, delta_E)[1]

        histograms_out = np.zeros((parallel_workers, 4, len(central_energies)))
        beta_out = np.zeros(1)

        results = converge_transition_temperature(L, q, J_coupling, beta_0, central_energies,
                                                  n_therm = n_therm, n_meas = n_meas,
                                                  meas_steps = meas_steps, max_iters = max_iters,
                                                  parallel_workers = parallel_workers, method = method,
                                                  histograms_out = histograms_out, beta_out = beta_out)

        results_array[idx, 1:] = results
        histograms[f"L{L}_histograms"] = histograms_out
        histograms[f"L{L}_beta0"] = beta_out[0]
        histograms[f"L{L}_central_energies"] = central_energies
        print(f"q = {q}, L = {L}: beta = {results[0]:.6f} +- {results[1]:.2e}, C = {results[2]:.4e}", flush = True)

    return results_array, beta_0, histograms


if __name__ == "__main__":
    q = int(sys.argv[1])
    out_path = sys.argv[2]
    positional = [arg for arg in sys.argv[3:] if "=" not in arg]
    options = dict(arg.split("=", 1) for arg in sys.argv[3:] if "=" in arg)
    if positional:
        method = positional[0]
    n_meas = int(float(options.pop("n_meas", n_meas)))
    meas_steps = int(options.pop("meas_steps", meas_steps))
    if options:
        raise ValueError(f"unknown options {list(options)}")
    if method not in ("C", "chi", "D"):
        raise ValueError(f"unknown method {method}")

    for path in (out_path, histogram_path(out_path)):
        if os.path.exists(path):
            raise FileExistsError(f"{path} already exists; refusing to overwrite.")

    results_array, beta_0, histograms = run_fss(q)
    np.savetxt(out_path, results_array, delimiter = ",", header = make_header(q, beta_0))
    np.savez_compressed(histogram_path(out_path), header = make_header(q, beta_0), **histograms)
    print(f"saved {out_path}\nsaved {histogram_path(out_path)}")
