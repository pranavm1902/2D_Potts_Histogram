import os
import sys
import datetime
import numba
import numpy as np
from random_autocorrelation import record_time_series, autocorrelation, tau_exp, tau_int, max_threads

'''
Autocorrelation times for the uniform-J (J_ij = 1) q-state Potts model at the beta of a saved
fss_simulate.py peak run (L{L}_beta0 of its *_histograms.npz: the beta the final-iteration
histograms were collected at, close to that run's peak). Same procedure as random_autocorrelation.py:
n_independent runs in parallel threads, each thermalized as in production (n_therm adaptive
sweeps, then fixed n_clusters), E and m^2 recorded after every lattice sweep for n_meas sweeps;
tau_exp (first lag where rho < 1/e) and tau_int (window W >= 6 tau_int) in sweeps. The runs differ
only in their thermal noise (independent Numba random streams).

Usage: python uniform_autocorrelation.py q peak_npz out_npz [L=128] [n_independent=9]
                                          [n_therm=1000] [n_meas=10000] [n_threads=9]
'''

if __name__ == "__main__":
    q = int(sys.argv[1])
    peak_npz, out_npz = sys.argv[2], sys.argv[3]
    options = dict(arg.split("=", 1) for arg in sys.argv[4:])
    L = int(options.pop("L", 128))
    n = int(options.pop("n_independent", 9))
    n_therm = int(float(options.pop("n_therm", 1000)))
    n_meas = int(float(options.pop("n_meas", 10000)))
    n_threads = int(options.pop("n_threads", max_threads))
    if options:
        raise ValueError(f"unknown options {list(options)}")
    if not 1 <= n_threads <= min(max_threads, os.cpu_count() - 1):
        raise ValueError(f"n_threads must be between 1 and {min(max_threads, os.cpu_count() - 1)}")
    if os.path.exists(out_npz):
        raise FileExistsError(f"{out_npz} already exists; refusing to overwrite.")

    beta = float(np.load(peak_npz)[f"L{L}_beta0"])
    betas = np.full(n, beta)
    J_realizations = np.ones((n, 2, L, L))

    numba.set_num_threads(n_threads)
    E, M2, n_clusters = record_time_series(L, q, J_realizations, betas, n_therm, n_meas)

    taus = {}
    for name, series in (("E", E), ("M2", M2)):
        rhos = [autocorrelation(x) for x in series]
        taus[name] = (np.array([tau_exp(r) for r in rhos]), np.array([tau_int(r) for r in rhos]))

    header = "\n".join([
        f"q = {q}, uniform J = 1; L = {L}; {n} independent runs ({n_threads} threads)",
        f"beta = L{L}_beta0 of {peak_npz} = {beta!r}",
        f"n_therm = {n_therm} (adaptive), then n_meas = {n_meas} lattice sweeps (fixed n_clusters), E and m^2 recorded every sweep",
        "tau in sweeps: tau_exp = first lag with rho < 1/e; tau_int = 1/2 + sum rho(t), window W >= 6 tau_int",
        f"generated {datetime.date.today().isoformat()}",
    ])
    print(header)
    print(" run  n_clusters   tau_exp(E)  tau_int(E)   tau_exp(m2)  tau_int(m2)")
    for r in range(n):
        print(f"{r:4d}  {n_clusters[r]:10d}  {taus['E'][0][r]:10.2f}  {taus['E'][1][r]:10.2f}  "
              f"{taus['M2'][0][r]:11.2f}  {taus['M2'][1][r]:11.2f}")
    for name in ("E", "M2"):
        for label, values in (("tau_exp", taus[name][0]), ("tau_int", taus[name][1])):
            print(f"{label}({name}): mean {np.nanmean(values):.2f}, min {np.nanmin(values):.2f}, max {np.nanmax(values):.2f} sweeps")
    worst = np.nanmax(np.concatenate([taus["E"][1], taus["M2"][1]]))
    print(f"independent measurements in N = {int(1e4)} sweeps, N/(2 tau_int) with the largest tau_int: {1e4/(2*worst):.0f}")

    np.savez_compressed(out_npz, header = header, E = E, M2 = M2, beta = betas, n_clusters = n_clusters,
                        tau_exp_E = taus["E"][0], tau_int_E = taus["E"][1],
                        tau_exp_M2 = taus["M2"][0], tau_int_M2 = taus["M2"][1])
    print(f"saved {out_npz}")
