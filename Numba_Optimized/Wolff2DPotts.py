import numpy as np
import matplotlib.pyplot as plt
from numba import jit, prange, njit
import numpy.typing as npt
import math

'''Computes various thermodynamic properties of the zero-field, q-state, ferromagnetic Potts model
using a Wolff cluster algorithm. Histogram techniques to be introduced later. A 2D square lattice with periodic boundary conditions
is assumed. N = L^2 is the number of spins.

Each spin is allowed to take values in {1, 2, ... ,q}. The interaction term is a kronecker delta function.

J_coupling is a coupling matrix of the following shape:
(2, L, L) format, where layer 0 stores horizontal bonds, layer 1 stores vertical bonds in 2D.
The bond between ((a, b), (a+1, b)) is stored at the index [0, a, b], and ( (a, b), (a, b+1) ) stands at [1, a, b]

J_coupling is allowed to be random, but each entry is required to be ferromagentic (J_ij >0).

T is the temperature (scalar).

Working in units where k_B = 1, and the energy units are set by J. Temperature is then in units of J as well.

The physical quantity of interest is really K = J/T. However, since
J is allowed to be a random distribution, the definition K = K_c is less clear, and
can be defined arbitrarily (to be the mean of a gaussian K for example). So I introduce the
extra degree of freedom T for now.

q is the number of potts states in the lattice.
'''


'''Helper functions'''

@njit
def init_spins(L: int, q: int):
    '''Create a random spin array of size L for step 0.
    Spins are labelled 1...q (integers)'''
    lattice = np.ones((L,L), dtype = np.int32)

    for i in range(L):
        for j in range(L):
            lattice[i, j] = np.random.randint(1, q+1)

    return lattice

@njit
def flip(seed: int, q: int):
    ''' Helper function for the wolff sweep.
    Chooses uniformly from the remaining q-1 states to flip seed to:
    draws k in {0, ..., q-2} and skips over seed.'''

    k = np.random.randint(0, q-1)
    if k + 1 < seed:
        return k + 1
    return k + 2

@njit
def flip_cluster(L: int,
                 stack: npt.NDArray[np.int64],
                 seed_value: int,
                 to_flip: int,
                 add_prob: npt.NDArray[np.float64],
                 lattice: npt.NDArray[np.int32]):
    '''
    Recursive step for the Wolff cluster algorithm.
    Adds neighbours to a cluster, then flips, until the stack is exhausted.

    stack is a pre-allocated array of length L^2 holding flat indices row*L + col of the
    spins still to be processed. On entry stack[0] holds the (already flipped) seed. Every spin
    is flipped as it is pushed, so it can never be pushed twice and L^2 entries always suffice.

    to_flip is the value to flip the spins to.

    Returns the number of spin flips performed, cluster_size (int)'''

    cluster_size = 0
    n_stack = 1

    while n_stack > 0:
        n_stack -= 1
        spin_index = stack[n_stack]
        cluster_size += 1

        row = spin_index//L
        col = spin_index - row*L
        row_up = row - 1 if row > 0 else L - 1
        row_down = row + 1 if row < L - 1 else 0
        col_left = col - 1 if col > 0 else L - 1
        col_right = col + 1 if col < L - 1 else 0

        #add aligned row neighbours first. The bond (a, b)-(a+1, b) is stored at [0, a, b]
        if lattice[row_up, col] == seed_value:
            if np.random.uniform() < add_prob[0, row_up, col]:
                lattice[row_up, col] = to_flip
                stack[n_stack] = row_up*L + col
                n_stack += 1

        if lattice[row_down, col] == seed_value:
            if np.random.uniform() < add_prob[0, row, col]:
                lattice[row_down, col] = to_flip
                stack[n_stack] = row_down*L + col
                n_stack += 1

        #then add aligned column neighbours. The bond (a, b)-(a, b+1) is stored at [1, a, b]
        if lattice[row, col_left] == seed_value:
            if np.random.uniform() < add_prob[1, row, col_left]:
                lattice[row, col_left] = to_flip
                stack[n_stack] = row*L + col_left
                n_stack += 1

        if lattice[row, col_right] == seed_value:
            if np.random.uniform() < add_prob[1, row, col]:
                lattice[row, col_right] = to_flip
                stack[n_stack] = row*L + col_right
                n_stack += 1

    return cluster_size

@njit
def wolff_sweep(L: int, q: int, add_prob: npt.NDArray[np.float64], lattice: npt.NDArray[np.int32],
                stack: npt.NDArray[np.int64]):
    '''
    Does a single sweep (finding one cluster and flipping it) using the Wolff cluster method.
    Note that all changes to the array are made in-place. Also returns a cluster size cluster_size (int)

    stack is a work array of length L^2 (see flip_cluster), allocated once by the caller and reused.
    '''

    # Choose a random spin site.
    row, col = np.random.randint(L), np.random.randint(L)
    seed = lattice[row, col]
    to_flip = flip(seed, q)

    lattice[row, col] = to_flip
    stack[0] = row*L + col

    cluster_size = flip_cluster(L, stack, seed, to_flip, add_prob, lattice)
    return cluster_size

@njit
def adaptive_sweep(L, q, add_prob, lattice):
    '''Repeats wolff sweeps until at least 70% of the full lattice is swept.
    Returns (number of clusters flipped, number of spins flipped).

    The stopping point depends on the cluster sizes drawn, so the state at the end of an
    adaptive sweep is NOT Boltzmann distributed (it is biased towards order).
    Use only for thermalization; measure after lattice_sweep instead.'''

    stack = np.empty(L*L, dtype = np.int64)
    num_spins_flipped = 0
    num_clusters = 0
    while num_spins_flipped < 0.7*L**2:
        num_spins_flipped += wolff_sweep(L, q, add_prob, lattice, stack)
        num_clusters += 1

    return (num_clusters, num_spins_flipped)

@njit
def thermalize(L, q, add_prob, lattice, n_therm):
    '''Performs n_therm adaptive sweeps. Returns n_clusters, the fixed number of
    wolff sweeps that flips 0.7*L^2 spins on average, estimated from the mean
    cluster size over the second half of thermalization.'''

    total_clusters = 0
    total_spins_flipped = 0

    for i in range(n_therm):
        (num_clusters, num_spins_flipped) = adaptive_sweep(L, q, add_prob, lattice)
        if i >= n_therm//2:
            total_clusters += num_clusters
            total_spins_flipped += num_spins_flipped

    if total_spins_flipped == 0:
        return 1

    mean_cluster_size = total_spins_flipped/total_clusters
    return max(1, math.ceil(0.7*L**2/mean_cluster_size))

@njit
def lattice_sweep(L, q, add_prob, lattice, n_clusters):
    '''Performs a fixed number n_clusters of wolff sweeps (n_clusters from thermalize).
    Because n_clusters does not depend on the clusters drawn, measuring after
    each lattice_sweep samples the Boltzmann distribution.'''

    stack = np.empty(L*L, dtype = np.int64)
    for i in range(n_clusters):
        wolff_sweep(L, q, add_prob, lattice, stack)

    return

@njit
def calculate_energy(lattice: npt.NDArray[np.int32], 
                     J: npt.NDArray[np.float64]):
    '''Helper function for measure_sweep. Calculates the energy of a given lattice.'''

    L = lattice.shape[0]
    E = 0.0

    for i in range(L):
        for j in range(L):
            spin = lattice[i,j]
            row_neighbour = lattice[(i+1)%L, j]

            if spin == row_neighbour:
                E += -1*J[0, i, j]
                
            col_neighbour = lattice[i, (j+1)%L]
            
            if spin == col_neighbour:
                E += -1*J[1, i, j]


    return E

@njit
def calculate_magnetization(q: int, 
                            lattice: npt.NDArray[np.int32]):
    '''Helper function for measure_sweep. Calculates the order parameter of a given lattice.'''

    L = lattice.shape[0]

    M_i = np.zeros(q, dtype = np.float64)

    # Loop through and store different q-values
    for i in range(L):
        for j in range(L):
            M_i[lattice[i,j]-1] += 1.0


    rho = 1/(L**2)*np.max(M_i)
    return (q*rho-1)/(q-1)

@njit
def measure_energy_and_magnetization(q: int,
                                     lattice: npt.NDArray[np.int32],
                                     J: npt.NDArray[np.float64]):
    '''Master measurement: computes the energy (as calculate_energy) and the order parameter
    (as calculate_magnetization) of a given lattice in a single pass over the spins.
    Returns (E, m).'''

    L = lattice.shape[0]
    E = 0.0
    M_i = np.zeros(q, dtype = np.float64)

    for i in range(L):
        i_next = i + 1 if i < L - 1 else 0
        for j in range(L):
            spin = lattice[i, j]
            M_i[spin-1] += 1.0

            if spin == lattice[i_next, j]:
                E += -1*J[0, i, j]

            j_next = j + 1 if j < L - 1 else 0
            if spin == lattice[i, j_next]:
                E += -1*J[1, i, j]

    rho = 1/(L**2)*np.max(M_i)
    return (E, (q*rho-1)/(q-1))

@njit
def measure_sweep(E: float, E_square: float, M:float,
                  lattice:npt.NDArray[np.int32],
                  J: npt.NDArray[np.float64],
                  q: int):
    ''' Calculate stats for a single sweep and updates
    E, E_square and M'''

    (Es, Ms) = measure_energy_and_magnetization(q, lattice, J)

    E += Es
    E_square += Es**2
    M += Ms

    return (E, E_square, M)

'''Main functions'''

@njit
def thermalize_and_measure(L: int, q: int, 
                           J_coupling: npt.NDArray[np.float64], 
                           add_prob: npt.NDArray[np.float64], 
                           T: float, 
                           lattice: npt.NDArray[np.int32], 
                           n_therm = int(1e3),n_meas = int(1e3), meas_steps = 5):

    '''Measure steps is the spacing between two measurement events'''

    E, E_square, M = 0, 0, 0
    num_measurements = 0

    n_clusters = thermalize(L, q, add_prob, lattice, n_therm)

    for i in range(n_meas):
        lattice_sweep(L, q, add_prob, lattice, n_clusters)
        if (i%meas_steps) == 0:
            num_measurements += 1
            (E, E_square, M) = measure_sweep(E, E_square, M, lattice, J_coupling, q)
    
    average_energy_per_spin = E/(num_measurements*L*L)   # in units of J
    average_mag_per_spin = M/(num_measurements)      # dimensionless
    average_E_square_per_spin = E_square/(num_measurements*L*L)
    average_C_per_spin = (1/(T**2))*(average_E_square_per_spin - L*L*(average_energy_per_spin**2))  # dimensionless


    to_return = (average_energy_per_spin, average_mag_per_spin, average_C_per_spin, lattice)

    return to_return

@njit
def run(L: int, q: int, 
        J_coupling: npt.NDArray[np.float64], 
        T: float,  
        lattice: npt.NDArray[np.int32], 
        n_therm = int(1e3), n_meas = int(1e3), meas_steps = 5):
    '''
    This is the main function that runs many wolff sweeps and computes important
    thermodynamic quantities.
    n_therm is the number of thermalization sweeeps to perform
    n_meas is the number of measurement sweeeps to perform
    '''
    K = J_coupling/T

    add_prob = 1-np.exp(-1*K)

    results = thermalize_and_measure(L, q, J_coupling, add_prob, T, lattice, n_therm, n_meas, meas_steps = meas_steps)

    return results

@njit(parallel = True, cache = False)
def compute_temperature_dependence(q: int, 
                                   inverse_T: npt.NDArray[np.float64], 
                                   J_coupling: npt.NDArray[np.float64], 
                                   L: int, 
                                   n_therm = int(1e3),n_meas = int(1e3), meas_steps = 1):
    t_length = len(inverse_T)
    C = np.zeros(t_length, dtype = np.float64)
    E = np.zeros(t_length, dtype = np.float64)
    M = np.zeros(t_length, dtype = np.float64)
    for i in prange(len(inverse_T)):
        lattice = init_spins(L, q)
        beta = inverse_T[i]
        (e, m, c, lat) = run(L, q, J_coupling, 1/beta, lattice, n_therm ,n_meas, meas_steps)
    
        C[i] = c
        E[i]= e
        M[i] = m

    return (inverse_T, C, E, M)
