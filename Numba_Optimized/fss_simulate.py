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

Usage: python fss_simulate.py q out_path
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


def run_fss(q: int):
    '''Returns an array of shape (len(L_array), 9) with the columns listed in `columns`.'''

    beta_0 = seed_beta(q)
    results_array = np.zeros((len(L_array), 9))
    results_array[:, 0] = L_array

    for idx, L in enumerate(L_array):
        J_coupling = np.ones((2, L, L), dtype = np.float64)
        min_E = -2*L*L

        central_energies = compute_histogram_bins(min_E, 0, delta_E)[1]

        results = converge_transition_temperature(L, q, J_coupling, beta_0, central_energies,
                                                  n_therm = n_therm, n_meas = n_meas,
                                                  meas_steps = meas_steps, max_iters = max_iters,
                                                  parallel_workers = parallel_workers, method = method)

        results_array[idx, 1:] = results
        print(f"q = {q}, L = {L}: beta = {results[0]:.6f} +- {results[1]:.2e}, C = {results[2]:.4e}", flush = True)

    return results_array, beta_0


if __name__ == "__main__":
    q = int(sys.argv[1])
    out_path = sys.argv[2]

    if os.path.exists(out_path):
        raise FileExistsError(f"{out_path} already exists; refusing to overwrite.")

    results_array, beta_0 = run_fss(q)
    np.savetxt(out_path, results_array, delimiter = ",", header = make_header(q, beta_0))
    print(f"saved {out_path}")
