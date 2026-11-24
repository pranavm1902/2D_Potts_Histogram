import os
import sys
import datetime
import numba
import numpy as np
import numpy.typing as npt
from numba import njit, prange
from Wolff2DPotts import init_spins, thermalize, lattice_sweep, measure_energy_and_magnetization
from tools import generate_bimodal_J

'''
Order-of-magnitude autocorrelation times for the bimodal random-bond Potts model at each
realization's own peak, to calibrate n_meas.

For the first n_realizations realizations of a saved random_simulate.py run (same seeds, so the same
couplings: generate_bimodal_J with fixed_fraction = True), the lattice is thermalized as in the
production runs (thermalize: n_therm adaptive sweeps, then n_clusters fixed) at that realization's
beta_peak (L{L}_peaks[:, 0] of the npz), and E (total energy) and m^2 are recorded after every
lattice_sweep for n_meas sweeps (meas_steps = 1). Realizations run in parallel Numba threads
(at most 9, never all cores).

For each series x, the normalized autocorrelation rho(t) = <dx(s) dx(s+t)>/<dx^2> is computed with
np.correlate (unbiased: each lag divided by its number of pairs). Reported, in units of sweeps:
    tau_exp: first lag at which rho drops below 1/e (linear interpolation between lags)
    tau_int: 1/2 + sum_{t=1}^{W} rho(t), with the self-consistent window W >= 6 tau_int (Sokal)
A run of N sweeps has about N/(2 tau_int) independent measurements.

Outputs: printed table; out_npz with the time series (E, M2: (n_realizations, n_meas)), beta,
seeds, n_clusters, tau_exp and tau_int per realization, and `header`.

Usage: python random_autocorrelation.py q J1 J2 peaks_npz out_npz [L=128] [n_realizations=9]
                                         [n_therm=1000] [n_meas=10000] [n_threads=9]
'''

max_threads = 9


@njit(parallel = True)
def record_time_series(L: int, q: int, J_realizations: npt.NDArray[np.float64],
                       betas: npt.NDArray[np.float64], n_therm: int, n_meas: int):
    '''Returns (E, M2, n_clusters): E and m^2 after each of n_meas lattice sweeps, one row per
    realization, and the fixed number of clusters per sweep from thermalize.'''

    n = len(betas)
    E = np.zeros((n, n_meas))
    M2 = np.zeros((n, n_meas))
    n_clusters = np.zeros(n, dtype = np.int64)
    for r in prange(n):
        J = J_realizations[r]
        add_prob = 1 - np.exp(-betas[r]*J)
        lattice = init_spins(L, q)
        n_clusters[r] = thermalize(L, q, add_prob, lattice, n_therm)
        for i in range(n_meas):
            lattice_sweep(L, q, add_prob, lattice, n_clusters[r])
            energy, m = measure_energy_and_magnetization(q, lattice, J)
            E[r, i] = energy
            M2[r, i] = m*m
    return E, M2, n_clusters


def autocorrelation(x):
    '''Normalized, unbiased autocorrelation rho(t), t = 0 .. len(x) - 1.'''
    dx = x - x.mean()
    n = len(dx)
    c = np.correlate(dx, dx, mode = "full")[n - 1:]/np.arange(n, 0, -1)
    return c/c[0]


def tau_exp(rho):
    '''First lag where rho < 1/e, linearly interpolated (nan if never).'''
    below = np.nonzero(rho < np.exp(-1))[0]
    if len(below) == 0:
        return np.nan
    t = below[0]
    return t - 1 + (rho[t - 1] - np.exp(-1))/(rho[t - 1] - rho[t])


def tau_int(rho, c = 6):
    '''Integrated autocorrelation time with the self-consistent window W >= c tau_int(W).'''
    running = 0.5 + np.cumsum(rho[1:])
    for W in range(1, len(running)):
        if W >= c*running[W - 1]:
            return running[W - 1]
    return np.nan


if __name__ == "__main__":
    q = int(sys.argv[1])
    J1, J2 = float(sys.argv[2]), float(sys.argv[3])
    peaks_npz, out_npz = sys.argv[4], sys.argv[5]
    options = dict(arg.split("=", 1) for arg in sys.argv[6:])
    L = int(options.pop("L", 128))
    n_realizations = int(options.pop("n_realizations", 9))
    n_therm = int(float(options.pop("n_therm", 1000)))
    n_meas = int(float(options.pop("n_meas", 10000)))
    n_threads = int(options.pop("n_threads", max_threads))
    if options:
        raise ValueError(f"unknown options {list(options)}")
    if not 1 <= n_threads <= min(max_threads, os.cpu_count() - 1):
        raise ValueError(f"n_threads must be between 1 and {min(max_threads, os.cpu_count() - 1)}")
    if os.path.exists(out_npz):
        raise FileExistsError(f"{out_npz} already exists; refusing to overwrite.")

    data = np.load(peaks_npz)
    peaks = data[f"L{L}_peaks"]
    if peaks.ndim == 3:
        raise ValueError("expected one worker per realization")
    seeds = data[f"L{L}_seeds"][:n_realizations]
    betas = peaks[:n_realizations, 0].copy()
    J_realizations = np.array([generate_bimodal_J(L, J1, J2, seed = int(s), fixed_fraction = True)
                               for s in seeds])

    numba.set_num_threads(n_threads)
    E, M2, n_clusters = record_time_series(L, q, J_realizations, betas, n_therm, n_meas)

    taus = {}
    for name, series in (("E", E), ("M2", M2)):
        rhos = [autocorrelation(x) for x in series]
        taus[name] = (np.array([tau_exp(r) for r in rhos]), np.array([tau_int(r) for r in rhos]))

    header = "\n".join([
        f"q = {q}, bimodal J1 = {J1}, J2 = {J2}, fixed fraction; L = {L}; n_realizations = {n_realizations} ({n_threads} threads)",
        f"couplings and beta_peak from {peaks_npz} (seeds {seeds.tolist()})",
        f"n_therm = {n_therm} (adaptive), then n_meas = {n_meas} lattice sweeps (fixed n_clusters), E and m^2 recorded every sweep",
        "tau in sweeps: tau_exp = first lag with rho < 1/e; tau_int = 1/2 + sum rho(t), window W >= 6 tau_int",
        f"generated {datetime.date.today().isoformat()}",
    ])
    print(header)
    print(" r  seed       beta_peak   n_clusters   tau_exp(E)  tau_int(E)   tau_exp(m2)  tau_int(m2)")
    for r in range(n_realizations):
        print(f"{r:2d}  {seeds[r]:6d}  {betas[r]:.6f}  {n_clusters[r]:10d}  "
              f"{taus['E'][0][r]:10.2f}  {taus['E'][1][r]:10.2f}  {taus['M2'][0][r]:11.2f}  {taus['M2'][1][r]:11.2f}")
    for name in ("E", "M2"):
        for label, values in (("tau_exp", taus[name][0]), ("tau_int", taus[name][1])):
            print(f"{label}({name}): mean {np.nanmean(values):.2f}, min {np.nanmin(values):.2f}, max {np.nanmax(values):.2f} sweeps")
    worst = np.nanmax(np.concatenate([taus["E"][1], taus["M2"][1]]))
    for N in (int(1e4), int(1e5)):
        print(f"independent measurements in N = {N} sweeps, N/(2 tau_int) with the largest tau_int: {N/(2*worst):.0f}")

    np.savez_compressed(out_npz, header = header, E = E, M2 = M2, beta = betas, seeds = seeds,
                        n_clusters = n_clusters, tau_exp_E = taus["E"][0], tau_int_E = taus["E"][1],
                        tau_exp_M2 = taus["M2"][0], tau_int_M2 = taus["M2"][1])
    print(f"saved {out_npz}")
