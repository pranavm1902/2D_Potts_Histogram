import numpy as np
import matplotlib.pyplot as plt
from numba import jit, prange, njit
import numpy.typing as npt
import math
from Wolff2DPotts import *

'''
An extension of Wolff2DPotts.py.
Contains functions that are suitable for single-histogram statistics and peak finding of phase transitions.
Quantities calcluated here are not averaged per-spin.
Instead, throgh all computations, E denotes the energy of the full 2D lattice. This may be 
normalized later as appropriate.
'''


def compute_bin_size(J: npt.NDArray[np.float64]):
    '''Returns a candidate E_min, E_max and delta_E (bin size)
    for a given random coupling matrix J.
    Here, E_min is the minimum *central* value of 
    all the histogram bins.
    E_max is the maximum *central* value of 
    all the histogram bins.'''

    #E_min is when all spins are aligned:
    E_min = -1*np.sum(J)

    #E_max when all spins anti-aligned:
    E_max = 0.0

    #0.1 * smallest J as a guess:
    delta_E = 0.1*np.min(J)

    return (E_min, E_max, delta_E)

@njit
def compute_histogram_bins(E_min: float, E_max: float, delta_E:float):
    '''Returns 3 arrays in an ordered list:
    index 0: array of bin left-edges
    index 1: array of bin center energies
    index 2: array of bin right-energies

    E_min (E_max) is the min (max) *central* value of the histogram bins.
    '''

    num_edges = int((E_max - E_min)/delta_E) + 1

    steps = delta_E*np.arange(num_edges+1)

    left_edges = (E_min - delta_E/2) + steps
    right_edges = (E_min + delta_E/2) + steps
    center_energies = E_min + steps

    return (left_edges, center_energies, right_edges)

@njit
def reweight_and_extend_histogram(single_histogram: npt.NDArray[np.float64], 
                                  beta_0: float, 
                                  beta_extend: npt.NDArray[np.float64],
                                  central_energies: npt.NDArray[np.float64]):

    '''
    
    Given a 2D, unweighted histogram of energy probabilities and magnetization,
    single_histogram, at the inverse_temperature beta_0, re-weights and extends 
    the histogram to a 2D probability array, where axis 0 is the inverse temperatures 
    beta_i in the same order as the input beta_extend, and
    axis 1 is the re-weighted probability distribution in energy P(E) at that temperature.
    Also returns the unweighted, average magnetization moments.
    
    Re-weighting involves the following normalization procedure:

    Before extension, the single_histogram M, M^2 and M^3 rows are normalized
    by the total count in the energy bucket to extract the fixed energy averages
    <M>_E, <M^2>-E and <M^3>_E respectively. 
    
    Seperately, a 2D probability array is created from the boltzmann weights and
    the energy counts.

    Then, it follows that the average magnetization <M> at a fixed temperature
    is the product of the <M>_E array with this re-weighted probability array at
    that temperature.
    
    '''


    extended_probability = np.zeros((len(beta_extend), 
                                   single_histogram.shape[1]))

    '''Compute the fixed-temperature magnetization averages (unweighted):'''
    mag_array = np.zeros((single_histogram.shape[0]-1, single_histogram.shape[1]))

    for i in range(mag_array.shape[0]):
        for j in range(mag_array.shape[1]):
            count = single_histogram[0, j]
            if count > 0:
                mag_array[i,j] = single_histogram[i+1, j]/count


    '''Compute the probability array'''
    for j in range(len(beta_extend)):
        beta_j = beta_extend[j]

        

        log_boltzmann = -1*(beta_j-beta_0)*central_energies

        #To avoid overflows, I shift all exponent by the maximum exponent in a non-zero energy bin
        non_zero_bins = single_histogram[0, :] > 0
        shift = np.max(log_boltzmann[non_zero_bins])

        boltzmann_j = np.exp(log_boltzmann - shift)
        boltzmann_j[~non_zero_bins] = 0
        
        weighted_sum = boltzmann_j*single_histogram[0,:]
        histogram_beta = weighted_sum/np.sum(weighted_sum)

        extended_probability[j, :] = histogram_beta

    return (extended_probability, mag_array)

@njit
def compute_extended_heat_capacity_and_energy(extended_probability: npt.NDArray[np.float64],
                           central_energies: npt.NDArray[np.float64],
                           beta_extend: npt.NDArray[np.float64]):

    '''Returns a list of 1D list with the energy averages (E, E^2 and C) for
    the temperatures in the extended_probability table.

    The list returned is in the order [average_E, average_E_squared, average_C]'''

    average_E = np.zeros(extended_probability.shape[0])
    average_E_squared = np.zeros(extended_probability.shape[0])
    average_C = np.zeros(extended_probability.shape[0])

    for j in range(len(beta_extend)):

       E_beta_j = np.sum(extended_probability[j,:]*central_energies)
       E_square_beta_j = np.sum(extended_probability[j,:]*central_energies*central_energies)
       
       average_E[j] = E_beta_j
       average_E_squared[j] = E_square_beta_j 
       average_C[j] = (beta_extend[j]**2)*(E_square_beta_j  - E_beta_j*E_beta_j)

    return (average_E, average_E_squared, average_C)

@njit
def compute_extended_magnetization(extended_histogram: npt.NDArray[np.float64],
                           mag_array: npt.NDArray[np.float64],
                           beta_extend: npt.NDArray[np.float64]):

    '''Returns a list of 1D list with the magnetization moments computed from
    the extended_probability table.

    The list returned is in the order [<M>, <M^2>, chi]'''

    average_M = np.zeros(extended_histogram.shape[0])
    average_M_squared = np.zeros(extended_histogram.shape[0])
    chi = np.zeros(extended_histogram.shape[0])

    for j in range(extended_histogram.shape[0]):

       M_beta_j = np.sum(extended_histogram[j,:]*mag_array[0, :])
       M_square_beta_j = np.sum(extended_histogram[j,:]*mag_array[1, :])
       #M_cube_beta_j = np.sum(extended_histogram[j,:]*mag_array[2, :])
       
       average_M[j] = M_beta_j
       average_M_squared[j] = M_square_beta_j 

       #Note, this is not per-spin chi. To get per-spin chi, multiply by L^2
       chi[j] =beta_extend[j]*(M_square_beta_j -  M_beta_j**2)

    return (average_M, average_M_squared, chi)

@njit
def compute_extended_log_derivative(extended_histogram: npt.NDArray[np.float64],
                                    mag_array: npt.NDArray[np.float64],
                                    central_energies: npt.NDArray[np.float64]):

    '''Returns the logarithmic derivative d ln<M^2>/d beta = <E> - <M^2 E>/<M^2>
    for each temperature in the extended_histogram table. At (or at the peak near)
    the transition this scales as L^(1/nu).

    <M^2 E> = sum_E P(E) <M^2>_E E, using the fixed-energy average <M^2>_E from
    mag_array. This is exact when every configuration in a bin has the bin's central
    energy (uniform J with delta_E = 1), and approximate otherwise.

    E is the total lattice energy, so the result is not per-spin.'''

    log_derivative = np.zeros(extended_histogram.shape[0])

    for j in range(extended_histogram.shape[0]):

       E_beta_j = np.sum(extended_histogram[j,:]*central_energies)
       M_square_beta_j = np.sum(extended_histogram[j,:]*mag_array[1, :])
       M_square_E_beta_j = np.sum(extended_histogram[j,:]*mag_array[1, :]*central_energies)

       log_derivative[j] = E_beta_j - M_square_E_beta_j/M_square_beta_j

    return log_derivative

@njit
def find_critical_temperature(beta: npt.NDArray[np.float64], 
                              peak_variable: npt.NDArray[np.float64]):

    '''Returns the index and value of that beta where average_C is maximum'''

    max_var_index = np.argmax(peak_variable)

    return (max_var_index, beta[max_var_index])

@njit
def collect_histogram(q: int,
                      lattice: npt.NDArray[np.int32],
                      J: npt.NDArray[np.float64],
                      min_left_edge: float,
                      delta_E: float,
                      single_histogram: npt.NDArray[np.float64]):
    
    '''For a given lattice, updates single histogram with the energy counts
    and the first 3 magnetization moments. Assumes a potts model with
    zero-field.
    
    In particular, single_histogram must have shape (4, E.shape[0]),
    where E denotes the energy bins. Along axis 0, the statistics are recorded
    as follows:
    
    idx 0: count of the number of configurations with that energy
    idx 1: Running total of the first magnetic moment M
    idx 2: Running total of the second magnetic moment (M^2)
    idx 3: Running total of the second magnetic moment (M^3)'''

    energy = calculate_energy(lattice, J)
    idx = math.floor((energy - min_left_edge)/delta_E)

    single_histogram[0, idx] += 1

    M = calculate_magnetization(q, lattice)
    single_histogram[1, idx] += M
    single_histogram[2, idx] += M**2
    single_histogram[3, idx] += M**3

    return

@njit
def histogram_thermalize_and_measure(L: int, q: int, 
                           J_coupling: npt.NDArray[np.float64], 
                           add_prob: npt.NDArray[np.float64], 
                           lattice: npt.NDArray[np.int32], 
                           central_energies: npt.NDArray[np.int32],
                           n_therm = int(1e3),n_meas = int(1e3), meas_steps = 1):

    '''Measure steps is the spacing between two measurement events.
    
    Here, the wolff_sweep is not useful as measure of time, since we are really looking
    for full lattice sweeps. Hence, the algorithm is modified slightly as follows:
        
    During thermalization, each "sweep" performs wolff sweeps until N ~ 0.7*L^2 spins have
    been flipped (chosen arbitrarily). This adaptive stopping rule biases the state, so it is
    used only to thermalize and to estimate the mean cluster size. Measurement sweeps then
    perform a fixed number of clusters, n_clusters ~ 0.7*L^2/<cluster size>.
    '''

    histogram = np.zeros((4, len(central_energies)))
    delta_E = central_energies[1]-central_energies[0]
    min_left_E = central_energies[0] - delta_E/2

    n_clusters = thermalize(L, q, add_prob, lattice, n_therm)

    for i in range(n_meas):
        lattice_sweep(L, q, add_prob, lattice, n_clusters)
        if (i%meas_steps) == 0:
            collect_histogram(q, lattice, J_coupling, min_left_E, delta_E, histogram)

    return histogram


@njit
def run_single_histogram(L: int, q: int, 
        J_coupling: npt.NDArray[np.float64], 
        beta: float,  
        lattice: npt.NDArray[np.int32], 
        central_energies: npt.NDArray[np.int32],
        n_therm = int(1e3), n_meas = int(1e3), meas_steps = 1):
    
    '''Does a single, cluster monte carlo run at a given inverse temperature beta,
    while measuring the probability histogram.
    '''

    K = J_coupling*beta

    add_prob = 1-np.exp(-1*K)

    histogram = histogram_thermalize_and_measure(L, q, J_coupling, add_prob, 
                                               lattice, central_energies,
                                               n_therm, n_meas, meas_steps)

    return histogram

@njit(parallel=True)
def seek_transition_temperature(
    L: int, q: int, 
    J_coupling: npt.NDArray[np.float64], 
    beta: float,  
    central_energies: npt.NDArray[np.int32],
    n_therm = int(1e3), n_meas = int(1e3), meas_steps = 1,
    parallel_workers = 5,
    method = "chi",
    histograms_out = None
):

    ''' Runs single histogram on n <parallel_workers>,
    and returns the mean temperature where C is maximum,
    along with the mean and variaces in C and temperature.

    Return a tuple of the form (mean(beta_max), std(beta_max),
    mean(C_max), std(C_max))

    method selects the peak: "chi" (default), "C", or "D" (d ln<M^2>/d beta,
    see compute_extended_log_derivative). C, chi and M^2 are returned at that peak.

    If histograms_out (shape (parallel_workers, 4, len(central_energies))) is given,
    each worker's raw histogram at beta is written into it.'''

    beta_workers = np.ones(parallel_workers)
    C_workers = np.ones(parallel_workers)
    chi_workers = np.ones(parallel_workers)
    M_squared_workers = np.ones(parallel_workers)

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
        peak_var = chi

        if method == "C":
            peak_var = average_C
        elif method == "D":
            peak_var = compute_extended_log_derivative(extended_histogram, mag_array, central_energies)

        beta_idx, beta_c = find_critical_temperature(extended_betas, peak_var)

        beta_workers[worker] = beta_c
        C_workers[worker] = average_C[beta_idx]
        chi_workers[worker] = chi[beta_idx]
        M_squared_workers[worker] = M_squared[beta_idx]

    beta_mean = np.mean(beta_workers)
    beta_std = np.std(beta_workers)
    C_mean = np.mean(C_workers)
    C_std = np.std(C_workers)
    chi_mean = np.mean(chi_workers)
    chi_std = np.std(chi_workers)
    M_squared_mean = np.mean(M_squared_workers)
    M_squared_std = np.std(M_squared_workers)

    return (beta_mean, beta_std, 
            C_mean, C_std,
            chi_mean, chi_std,
            M_squared_mean,
            M_squared_std)

@njit
def converge_transition_temperature(
        L: int, q: int, 
        J_coupling: npt.NDArray[np.float64], 
        beta: float,  
        central_energies: npt.NDArray[np.int32],
        n_therm = int(1e3), n_meas = int(1e3), meas_steps = 1,
        parallel_workers = 5,
        max_iters = 10,
        method = "chi",
        histograms_out = None,
        beta_out = None
):

    '''Launches seek_transition_temperature and iteratively
    moves towards beta_c until the beta_c of the current run
    lies under the variance of the previous run,
    or max_iters is reached, whichever comes first.

    If histograms_out (shape (parallel_workers, 4, len(central_energies))) and
    beta_out (shape (1,)) are given, they are filled with the raw worker histograms
    of the final iteration and the inverse temperature they were collected at.'''

    beta_std = 0

    for i in range(max_iters):
        if beta_out is not None:
            beta_out[0] = beta

        current_stats = seek_transition_temperature(
            L, q, J_coupling,
            beta, central_energies, n_therm,
            n_meas, meas_steps,
            parallel_workers,
            method=method,
            histograms_out=histograms_out
        )

        new_beta = current_stats[0]
        new_beta_std = current_stats[1]

        delta_beta = beta - new_beta

        # If the standard deviation of the previous run is too high,
        # continue searching for a new minimum.

        if beta_std/beta > 0.05:
            beta = new_beta
            beta_std = new_beta_std
            continue

        if -beta_std <= delta_beta <= beta_std:
            print(f"Stopped at iteration {i}")
            return current_stats
        else:
            beta = new_beta
            beta_std = new_beta_std
        
            
    return current_stats