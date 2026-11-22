import sys
import os
import math
import datetime
import numpy as np
from numba import njit, prange
from Wolff2DPotts import *
from Wolff2DHistogram import *
from fss_simulate import L_array, n_therm, n_meas, meas_steps, parallel_workers, delta_E

'''
Runs at the analytical critical point beta_c = ln(1 + sqrt(q)) for each L:

1. seek_transition_temperature (one call, method = "C"). Its C, chi and M2 are evaluated at the
   C peak inside the reweighting window beta_c +- 1/sigma_E, not at beta_c itself.
2. measure_at_beta: an independent set of workers whose histograms are evaluated at beta_c
   exactly (no reweighting).

Normalizations as in fss_simulate.py: C total, per-spin chi = L^2 * chi, M2 = <m^2>.
*_std = std over parallel workers.

Both runs are at beta_c, and the raw histograms of each are saved to q{q}_seek_at_beta_c_histograms.npz
and q{q}_at_beta_c_histograms.npz (same keys as fss_simulate.py).

Usage: python fss_critical_point.py q out_dir
'''

columns = "L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std"


@njit(parallel = True)
def measure_at_beta(L: int, q: int,
                    J_coupling: npt.NDArray[np.float64],
                    beta: float,
                    central_energies: npt.NDArray[np.int32],
                    n_therm = int(1e3), n_meas = int(1e3), meas_steps = 1,
                    parallel_workers = 8,
                    histograms_out = None):

    '''Runs <parallel_workers> independent single histograms at beta and returns
    C, chi and <M^2> evaluated at beta itself, as
    (beta, 0, C_mean, C_std, chi_mean, chi_std, M_squared_mean, M_squared_std),
    matching the layout of seek_transition_temperature.
    If histograms_out (shape (parallel_workers, 4, len(central_energies))) is given,
    each worker's raw histogram is written into it.'''

    C_workers = np.ones(parallel_workers)
    chi_workers = np.ones(parallel_workers)
    M_squared_workers = np.ones(parallel_workers)
    beta_array = np.array([beta])

    for worker in prange(parallel_workers):

        lattice = init_spins(L, q)

        histogram = run_single_histogram(
            L, q, J_coupling,
            beta, lattice, central_energies,
            n_therm, n_meas,
            meas_steps
        )

        if histograms_out is not None:
            histograms_out[worker, :, :] = histogram

        P_e, mag_array = reweight_and_extend_histogram(histogram, beta, beta_array, central_energies)
        C = compute_extended_heat_capacity_and_energy(P_e, central_energies, beta_array)[-1]
        M, M_squared, chi = compute_extended_magnetization(P_e, mag_array, beta_array)

        C_workers[worker] = C[0]
        chi_workers[worker] = chi[0]
        M_squared_workers[worker] = M_squared[0]

    return (beta, 0.0,
            np.mean(C_workers), np.std(C_workers),
            np.mean(chi_workers), np.std(chi_workers),
            np.mean(M_squared_workers), np.std(M_squared_workers))


def make_header(q: int, beta_c: float, description: str):
    return "\n".join([
        description,
        f"q = {q}, J_ij = 1 (uniform), periodic L x L square lattice",
        f"L_array = {L_array.tolist()}",
        f"n_therm = {n_therm}, n_meas = {n_meas}, meas_steps = {meas_steps}, parallel_workers = {parallel_workers}",
        f"beta_c = ln(1+sqrt(q)) = {beta_c!r}",
        f"histogram bins: min_E = -2*L*L, max_E = 0, delta_E = {delta_E}",
        "C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>",
        "*_std = std over parallel workers (not standard error)",
        f"generated {datetime.date.today().isoformat()}",
        columns,
    ])


if __name__ == "__main__":
    q = int(sys.argv[1])
    out_dir = sys.argv[2]

    seek_path = os.path.join(out_dir, f"q{q}_seek_at_beta_c.csv")
    exact_path = os.path.join(out_dir, f"q{q}_at_beta_c.csv")
    seek_hist_path = os.path.splitext(seek_path)[0] + "_histograms.npz"
    exact_hist_path = os.path.splitext(exact_path)[0] + "_histograms.npz"
    for path in (seek_path, exact_path, seek_hist_path, exact_hist_path):
        if os.path.exists(path):
            raise FileExistsError(f"{path} already exists; refusing to overwrite.")

    beta_c = math.log(1 + math.sqrt(q))
    seek_results = np.zeros((len(L_array), 9))
    exact_results = np.zeros((len(L_array), 9))
    seek_results[:, 0] = L_array
    exact_results[:, 0] = L_array
    seek_histograms = {}
    exact_histograms = {}

    for idx, L in enumerate(L_array):
        J_coupling = np.ones((2, L, L), dtype = np.float64)
        central_energies = compute_histogram_bins(-2*L*L, 0, delta_E)[1]

        seek_out = np.zeros((parallel_workers, 4, len(central_energies)))
        exact_out = np.zeros((parallel_workers, 4, len(central_energies)))

        seek_results[idx, 1:] = seek_transition_temperature(L, q, J_coupling, beta_c, central_energies,
                                                            n_therm, n_meas, meas_steps,
                                                            parallel_workers, method = "C",
                                                            histograms_out = seek_out)
        exact_results[idx, 1:] = measure_at_beta(L, q, J_coupling, beta_c, central_energies,
                                                 n_therm, n_meas, meas_steps, parallel_workers,
                                                 histograms_out = exact_out)

        for histograms, out in ((seek_histograms, seek_out), (exact_histograms, exact_out)):
            histograms[f"L{L}_histograms"] = out
            histograms[f"L{L}_beta0"] = beta_c
            histograms[f"L{L}_central_energies"] = central_energies
        print(f"q = {q}, L = {L}: seek beta_peak = {seek_results[idx, 1]:.6f}, "
              f"L^2 chi (peak, beta_c) = {seek_results[idx, 5]*L*L:.2f}, {exact_results[idx, 5]*L*L:.2f}", flush = True)

    np.savetxt(seek_path, seek_results, delimiter = ",", header = make_header(q, beta_c,
               "seek_transition_temperature seeded at beta_c, one call, method = C: values at the C peak within beta_c +- 1/sigma_E"))
    np.savetxt(exact_path, exact_results, delimiter = ",", header = make_header(q, beta_c,
               "measure_at_beta: values evaluated exactly at beta_c (no reweighting); beta_std column is 0"))
    np.savez_compressed(seek_hist_path, header = make_header(q, beta_c, "seek_transition_temperature raw histograms at beta_c"),
                        **seek_histograms)
    np.savez_compressed(exact_hist_path, header = make_header(q, beta_c, "measure_at_beta raw histograms at beta_c"),
                        **exact_histograms)
    print(f"saved {seek_path}\nsaved {exact_path}\nsaved {seek_hist_path}\nsaved {exact_hist_path}")
