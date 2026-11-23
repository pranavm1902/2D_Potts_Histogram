'''
Regression check: compares Wolff sampling against exact enumeration of the L = 4, q = 2 Potts
model (2^16 states) at beta_c = ln(1 + sqrt(2)), measuring after every lattice_sweep and after
every single cluster. Also prints e at beta_c for L = 64, 128 vs Onsager's infinite-volume value.

Usage (from Numba_Optimized/): python test_exact_L4.py
'''
import numpy as np
from numba import njit
from Wolff2DPotts import *

q = 2; beta = np.log(1 + np.sqrt(2))

@njit
def enumerate_exact(L, q, beta):
    J = np.ones((2, L, L))
    N = L*L
    Z = 0.0; E1 = 0.0; E2 = 0.0; M2 = 0.0; M1 = 0.0
    lat = np.ones((L, L), dtype=np.int32)
    for s in range(q**N):
        x = s
        for k in range(N):
            lat[k//L, k%L] = x % q + 1
            x //= q
        E = calculate_energy(lat, J)
        m = calculate_magnetization(q, lat)
        w = np.exp(-beta*(E + 2*N))
        Z += w; E1 += w*E; E2 += w*E*E; M1 += w*m; M2 += w*m*m
    E1 /= Z; E2 /= Z; M1 /= Z; M2 /= Z
    return E1/N, beta**2*(E2 - E1**2)/N, M1, M2

@njit
def wolff_stats(L, q, beta, n_therm, n_meas, single_cluster):
    J = np.ones((2, L, L)); add_prob = 1 - np.exp(-beta*J)
    lat = init_spins(L, q); stack = np.empty(L*L, dtype=np.int64)
    E1 = 0.0; E2 = 0.0; M1 = 0.0; M2 = 0.0
    n_clusters = thermalize(L, q, add_prob, lat, n_therm)
    for i in range(n_meas):
        if single_cluster:
            wolff_sweep(L, q, add_prob, lat, stack)
        else:
            lattice_sweep(L, q, add_prob, lat, n_clusters)
        E = calculate_energy(lat, J); m = calculate_magnetization(q, lat)
        E1 += E; E2 += E*E; M1 += m; M2 += m*m
    E1 /= n_meas; E2 /= n_meas; M1 /= n_meas; M2 /= n_meas
    N = L*L
    return E1/N, beta**2*(E2 - E1**2)/N, M1, M2

L = 4
ex = enumerate_exact(L, q, beta)
print("L=4 exact        e=%.5f c=%.5f <m>=%.5f <m2>=%.5f" % ex)
np.random.seed(1)
print("L=4 fixed sweep  e=%.5f c=%.5f <m>=%.5f <m2>=%.5f" % wolff_stats(L, q, beta, 10000, 2000000, False))
print("L=4 Wolff 1clus  e=%.5f c=%.5f <m>=%.5f <m2>=%.5f" % wolff_stats(L, q, beta, 10000, 2000000, True))
for L in (64, 128):
    print(f"L={L} fixed sweep  e=%.5f (Onsager inf-vol -1.70711)" % wolff_stats(L, q, beta, 1000, 20000, False)[0])
