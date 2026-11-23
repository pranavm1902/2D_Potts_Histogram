import numpy as np
import numpy.typing as npt
from numba import njit, prange
from Wolff2DPotts import *
from Wolff2DHistogram import *

'''Peak finding for random-bond q-state Potts models, one worker per disorder realization.

The logic follows seek_transition_temperature and converge_transition_temperature in
Wolff2DHistogram.py, but each parallel worker carries its own coupling matrix (its own disorder
realization) and its own inverse temperature, and the convergence test is per realization:

    realization r stops once |beta_r(new) - beta_r(old)| <= std_r'(beta_r'),

where the std is taken over ALL realizations, using the latest beta_peak of each (a stopped
realization keeps its last value). The reference spread is the full sample-to-sample spread and
does not shrink as realizations stop, so the last running realization can still pass the test.
A realization that has not passed after max_iters iterations is flagged as not converged.
As in converge_transition_temperature, the test is skipped while std/beta > 0.05.

J_realizations has shape (n_realizations, 2, L, L), each slice in the J_coupling convention of
Wolff2DPotts.py. All realizations share central_energies (true for fixed-fraction bimodal J).
The number of threads is set by the caller (numba.set_num_threads).'''


@njit(parallel = True)
def seek_random_transition_temperature(L: int, q: int,
                                       J_realizations: npt.NDArray[np.float64],
                                       betas: npt.NDArray[np.float64],
                                       active: npt.NDArray[np.int64],
                                       central_energies: npt.NDArray[np.float64],
                                       peaks_out: npt.NDArray[np.float64],
                                       histograms_out: npt.NDArray[np.float64],
                                       n_therm = int(1e3), n_meas = int(1e3), meas_steps = 1,
                                       method = "C"):

    '''Runs one single histogram for each realization index in active, realization r at
    betas[r], and writes:
        peaks_out[r, :]        = (beta_peak, C, chi, M2, D) at the peak of the method variable
                                 ("C", "chi" or "D") inside betas[r] +- 1/sigma_E
        histograms_out[r, :, :] = the raw histogram (see collect_histogram)
    Realizations not in active are left untouched.'''

    for i in prange(len(active)):
        r = active[i]
        beta = betas[r]
        J_coupling = J_realizations[r]

        lattice = init_spins(L, q)

        histogram = run_single_histogram(
            L, q, J_coupling,
            beta, lattice, central_energies,
            n_therm, n_meas,
            meas_steps
        )
        histograms_out[r, :, :] = histogram

        #calculate the std dev of the energy at this temperature
        P_e_0, mag_0 = reweight_and_extend_histogram(
            histogram, beta, np.array([beta]), central_energies
        )
        E, E_square, C = compute_extended_heat_capacity_and_energy(P_e_0, central_energies,
                                                                   np.array([beta]))

        std_E = np.sqrt(E_square[0] - E[0]**2)
        if std_E == 0:
            std_E = 3

        inverse_std_E = 1/std_E

        extended_betas = np.linspace(beta-inverse_std_E, beta+inverse_std_E, 100)

        extended_histogram, mag_array = reweight_and_extend_histogram(
            histogram, beta, extended_betas, central_energies
        )

        average_C = compute_extended_heat_capacity_and_energy(
            extended_histogram, central_energies,
            extended_betas
        )[-1]

        M, M_squared, chi = compute_extended_magnetization(
            extended_histogram, mag_array, extended_betas
        )
        log_derivative = compute_extended_log_derivative(extended_histogram, mag_array, central_energies)

        peak_var = chi
        if method == "C":
            peak_var = average_C
        elif method == "D":
            peak_var = log_derivative

        beta_idx, beta_c = find_critical_temperature(extended_betas, peak_var)

        peaks_out[r, 0] = beta_c
        peaks_out[r, 1] = average_C[beta_idx]
        peaks_out[r, 2] = chi[beta_idx]
        peaks_out[r, 3] = M_squared[beta_idx]
        peaks_out[r, 4] = log_derivative[beta_idx]


@njit
def converge_random_transition_temperature(L: int, q: int,
                                           J_realizations: npt.NDArray[np.float64],
                                           beta: float,
                                           central_energies: npt.NDArray[np.float64],
                                           n_therm = int(1e3), n_meas = int(1e3), meas_steps = 1,
                                           max_iters = 5,
                                           method = "C"):

    '''Iterates seek_random_transition_temperature, all realizations seeded at beta, until every
    realization passes the per-realization test (see module docstring) or max_iters is reached.

    Returns (peaks, histograms, beta0, n_iters, converged), indexed by realization:
        peaks      (n, 5): beta_peak, C, chi, M2, D of the final iteration
        histograms (n, 4, n_bins): final-iteration raw histograms
        beta0      (n,): beta each final histogram was collected at
        n_iters    (n,): iterations run
        converged  (n,): True if the realization passed the test (False: stopped at max_iters)'''

    n = J_realizations.shape[0]
    betas = np.full(n, beta)
    beta0 = np.full(n, beta)
    peaks = np.zeros((n, 5))
    histograms = np.zeros((n, 4, len(central_energies)))
    n_iters = np.zeros(n, dtype = np.int64)
    converged = np.zeros(n, dtype = np.bool_)
    active = np.arange(n)

    for i in range(max_iters):
        for r in active:
            beta0[r] = betas[r]

        seek_random_transition_temperature(L, q, J_realizations, betas, active, central_energies,
                                           peaks, histograms, n_therm, n_meas, meas_steps, method)
        for r in active:
            n_iters[r] += 1

        # spread over all realizations, using each one's latest beta_peak
        beta_std = np.std(peaks[:, 0])

        still_active = [np.int64(x) for x in range(0)]
        for r in active:
            new_beta = peaks[r, 0]
            delta_beta = betas[r] - new_beta
            betas[r] = new_beta

            # If the spread is too high, keep searching.
            if beta_std/new_beta <= 0.05 and -beta_std <= delta_beta <= beta_std:
                converged[r] = True
            else:
                still_active.append(r)

        if len(still_active) == 0:
            break
        active = np.array(still_active, dtype = np.int64)

    return peaks, histograms, beta0, n_iters, converged


@njit
def single_worker_peak(L: int, q: int,
                       J_coupling: npt.NDArray[np.float64],
                       beta: float,
                       central_energies: npt.NDArray[np.float64],
                       histogram_out: npt.NDArray[np.float64],
                       peak_out: npt.NDArray[np.float64],
                       n_therm = int(1e3), n_meas = int(1e3), meas_steps = 1,
                       method = "C"):

    '''One worker: a single histogram at beta for one coupling matrix, as in
    seek_transition_temperature. Writes the raw histogram into histogram_out and
    (beta_peak, C, chi, M2, D) at the peak of the method variable inside beta +- 1/sigma_E
    into peak_out.'''

    lattice = init_spins(L, q)

    histogram = run_single_histogram(
        L, q, J_coupling,
        beta, lattice, central_energies,
        n_therm, n_meas,
        meas_steps
    )
    histogram_out[:, :] = histogram

    #calculate the std dev of the energy at this temperature
    P_e_0, mag_0 = reweight_and_extend_histogram(
        histogram, beta, np.array([beta]), central_energies
    )
    E, E_square, C = compute_extended_heat_capacity_and_energy(P_e_0, central_energies,
                                                               np.array([beta]))

    std_E = np.sqrt(E_square[0] - E[0]**2)
    if std_E == 0:
        std_E = 3

    inverse_std_E = 1/std_E

    extended_betas = np.linspace(beta-inverse_std_E, beta+inverse_std_E, 100)

    extended_histogram, mag_array = reweight_and_extend_histogram(
        histogram, beta, extended_betas, central_energies
    )

    average_C = compute_extended_heat_capacity_and_energy(
        extended_histogram, central_energies,
        extended_betas
    )[-1]

    M, M_squared, chi = compute_extended_magnetization(
        extended_histogram, mag_array, extended_betas
    )
    log_derivative = compute_extended_log_derivative(extended_histogram, mag_array, central_energies)

    peak_var = chi
    if method == "C":
        peak_var = average_C
    elif method == "D":
        peak_var = log_derivative

    beta_idx, beta_c = find_critical_temperature(extended_betas, peak_var)

    peak_out[0] = beta_c
    peak_out[1] = average_C[beta_idx]
    peak_out[2] = chi[beta_idx]
    peak_out[3] = M_squared[beta_idx]
    peak_out[4] = log_derivative[beta_idx]


@njit(parallel = True)
def seek_multiworker_transition_temperature(L: int, q: int,
                                            J_realizations: npt.NDArray[np.float64],
                                            betas: npt.NDArray[np.float64],
                                            active: npt.NDArray[np.int64],
                                            n_workers: int,
                                            central_energies: npt.NDArray[np.float64],
                                            peaks_out: npt.NDArray[np.float64],
                                            histograms_out: npt.NDArray[np.float64],
                                            n_therm = int(1e3), n_meas = int(1e3), meas_steps = 1,
                                            method = "C"):

    '''Runs n_workers independent single histograms for each realization index r in active, all
    at betas[r] with that realization's couplings. The (realization, worker) pairs are spread
    over the parallel threads. Writes peaks_out[r, w, :] = (beta_peak, C, chi, M2, D) and
    histograms_out[r, w, :, :]. Realizations not in active are left untouched.'''

    for t in prange(len(active)*n_workers):
        r = active[t//n_workers]
        w = t % n_workers
        single_worker_peak(L, q, J_realizations[r], betas[r], central_energies,
                           histograms_out[r, w], peaks_out[r, w],
                           n_therm, n_meas, meas_steps, method)


@njit
def converge_multiworker_transition_temperature(L: int, q: int,
                                                J_realizations: npt.NDArray[np.float64],
                                                beta: float,
                                                n_workers: int,
                                                central_energies: npt.NDArray[np.float64],
                                                n_therm = int(1e3), n_meas = int(1e3), meas_steps = 1,
                                                max_iters = 5,
                                                method = "C"):

    '''converge_transition_temperature applied to every realization independently, with
    n_workers workers per realization (all realizations seeded at beta). Per realization r, as
    in the uniform-J scheme:
        - its workers run at a common beta_r; the next beta_r is the mean of their peaks;
        - it stops once |beta_r(old) - beta_r(new)| <= the std of its workers' peaks from the
          previous iteration (0 before the first, so the first iteration never stops), with
          the test skipped while that std/beta_r > 0.05;
        - otherwise it stops after max_iters and is flagged as not converged.
    Only realizations still iterating are re-run, so the threads stay busy.

    Returns (peaks, histograms, beta0, n_iters, converged), indexed by realization:
        peaks      (n, n_workers, 5): beta_peak, C, chi, M2, D of each worker, final iteration
        histograms (n, n_workers, 4, n_bins): final-iteration raw histograms
        beta0      (n,): beta the final histograms of each realization were collected at
        n_iters    (n,): iterations run
        converged  (n,): True if the realization passed the test'''

    n = J_realizations.shape[0]
    betas = np.full(n, beta)
    beta0 = np.full(n, beta)
    beta_std = np.zeros(n)
    peaks = np.zeros((n, n_workers, 5))
    histograms = np.zeros((n, n_workers, 4, len(central_energies)))
    n_iters = np.zeros(n, dtype = np.int64)
    converged = np.zeros(n, dtype = np.bool_)
    active = np.arange(n)

    for i in range(max_iters):
        for r in active:
            beta0[r] = betas[r]

        seek_multiworker_transition_temperature(L, q, J_realizations, betas, active, n_workers,
                                                central_energies, peaks, histograms,
                                                n_therm, n_meas, meas_steps, method)

        still_active = [np.int64(x) for x in range(0)]
        for r in active:
            n_iters[r] += 1
            new_beta = np.mean(peaks[r, :, 0])
            new_beta_std = np.std(peaks[r, :, 0])
            delta_beta = betas[r] - new_beta

            # If the standard deviation of the previous run is too high, keep searching.
            if beta_std[r]/betas[r] <= 0.05 and -beta_std[r] <= delta_beta <= beta_std[r] and i > 0:
                converged[r] = True
            else:
                betas[r] = new_beta
                beta_std[r] = new_beta_std
                still_active.append(r)

        if len(still_active) == 0:
            break
        active = np.array(still_active, dtype = np.int64)

    return peaks, histograms, beta0, n_iters, converged
