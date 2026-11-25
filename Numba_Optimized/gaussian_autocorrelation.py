import os
import sys
import datetime
import numba
import numpy as np
from tools import generate_continuous_J, describe_continuous_J, parse_distribution_args
from random_autocorrelation import record_time_series, autocorrelation, tau_exp, tau_int
from random_peak_diagnostics import double_peaked

'''
Order-of-magnitude autocorrelation times for the truncated-Gaussian random-bond Potts model at a
fixed beta, to check n_meas before the peak runs (the Gaussian counterpart of
random_autocorrelation.py, whose time-series and tau routines it uses).

Realizations 0 .. n_realizations-1 are generated as in gaussian_simulate.py (tools.generate_gaussian_J):
realizations = permuted (default): base set seed base_seed + 1000*L, realization 0 = base set,
    r > 0 a permutation with seed base_seed + 1000*L + r;
realizations = independent: realization r is its own draw with seed base_seed + 1000*L + r. Each is thermalized as in production (thermalize: n_therm adaptive sweeps,
then n_clusters fixed) at the same beta, and E (total energy) and m^2 are recorded after every
lattice_sweep for n_meas sweeps. Realizations run in parallel Numba threads (at most 9).

tau in sweeps, as in random_autocorrelation.py:
    tau_exp: first lag at which rho drops below 1/e (linear interpolation between lags)
    tau_int: 1/2 + sum_{t=1}^{W} rho(t), with the self-consistent window W >= 6 tau_int (Sokal)
A run of N sweeps has about N/(2 tau_int) independent measurements.

Double-peak check: each realization's recorded energies are histogrammed in bins of width 1 and
tested with random_peak_diagnostics.double_peaked (smoothing width sigma_E/8; two maxima above 5% of
the top with a dip below 80% (loose) or 50% (strict) of the lower maximum). This is P(E) at the
common beta, not at each realization's own peak. Also printed: the number of crossings of the
series mean by the energy, smoothed over 2 tau_int, as a rough count of tunnelling events.

Outputs: printed table; out_npz with the time series (E, M2: (n_realizations, n_meas)), beta,
seeds, n_clusters, tau_exp and tau_int per realization, and `header`.

Usage: python gaussian_autocorrelation.py q mu sigma J_min J_max beta out_npz [L=96]
                                          [n_realizations=9] [n_therm=1000] [n_meas=10000]
                                          [n_threads=9] [base_seed=0] [realizations=permuted|independent]
                                          [distribution=gaussian|uniform]  (uniform: mu and sigma given as '-')
'''

max_threads = 9


if __name__ == "__main__":
    q = int(sys.argv[1])
    beta = float(sys.argv[6])
    out_npz = sys.argv[7]
    options = dict(arg.split("=", 1) for arg in sys.argv[8:])
    distribution = options.pop("distribution", "gaussian")
    mu, sigma, J_min, J_max = parse_distribution_args(distribution, sys.argv[2:6])
    L = int(options.pop("L", 96))
    n_realizations = int(options.pop("n_realizations", 9))
    n_therm = int(float(options.pop("n_therm", 1000)))
    n_meas = int(float(options.pop("n_meas", 10000)))
    n_threads = int(options.pop("n_threads", max_threads))
    base_seed = int(options.pop("base_seed", 0))
    mode = options.pop("realizations", "permuted")
    if mode not in ("permuted", "independent"):
        raise ValueError(f"unknown realizations mode {mode}")
    if options:
        raise ValueError(f"unknown options {list(options)}")
    if not 1 <= n_threads <= min(max_threads, os.cpu_count() - 1):
        raise ValueError(f"n_threads must be between 1 and {min(max_threads, os.cpu_count() - 1)}")
    if os.path.exists(out_npz):
        raise FileExistsError(f"{out_npz} already exists; refusing to overwrite.")

    seeds = base_seed + 1000*L + np.arange(n_realizations)
    if mode == "permuted":
        J_realizations = np.array([generate_continuous_J(distribution, L, mu, sigma, J_min, J_max, r, int(seeds[0]))
                                   for r in range(n_realizations)])
    else:
        J_realizations = np.array([generate_continuous_J(distribution, L, mu, sigma, J_min, J_max, 0, int(s))
                                   for s in seeds])
    betas = np.full(n_realizations, beta)

    numba.set_num_threads(n_threads)
    E, M2, n_clusters = record_time_series(L, q, J_realizations, betas, n_therm, n_meas)

    taus = {}
    for name, series in (("E", E), ("M2", M2)):
        rhos = [autocorrelation(x) for x in series]
        taus[name] = (np.array([tau_exp(r) for r in rhos]), np.array([tau_int(r) for r in rhos]))

    double_80 = np.zeros(n_realizations, dtype = np.bool_)
    double_50 = np.zeros(n_realizations, dtype = np.bool_)
    crossings = np.zeros(n_realizations, dtype = np.int64)
    for r in range(n_realizations):
        counts, _ = np.histogram(E[r], bins = np.arange(np.floor(E[r].min()) - 0.5, np.ceil(E[r].max()) + 1.5))
        P = counts/counts.sum()
        double_80[r] = double_peaked(P, E[r].std(), 0.8)
        double_50[r] = double_peaked(P, E[r].std(), 0.5)
        window = max(1, int(round(2*taus["E"][1][r]))) if np.isfinite(taus["E"][1][r]) else 1
        smooth = np.convolve(E[r] - E[r].mean(), np.ones(window)/window, mode = "valid")
        crossings[r] = int(np.sum(np.diff(np.sign(smooth)) != 0))

    header = "\n".join([
        f"q = {q}, {describe_continuous_J(distribution, mu, sigma, J_min, J_max)}; L = {L}; n_realizations = {n_realizations} ({n_threads} threads)",
        (f"realizations as in gaussian_simulate.py: base set seed {seeds[0]}, realization r = permutation with seed {base_seed} + 1000*L + r (seeds {seeds.tolist()}); mean J = {J_realizations[0].mean()!r}"
         if mode == "permuted" else
         f"realizations as in gaussian_simulate.py, independent draws: realization r drawn with seed {base_seed} + 1000*L + r (seeds {seeds.tolist()})"),
        "double-peaked P(E): random_peak_diagnostics.double_peaked on the recorded energies (bins of width 1), dip < 80% / < 50%; crossings: sign changes of E - mean(E) smoothed over 2 tau_int(E)",
        f"all realizations at beta = {beta}",
        f"n_therm = {n_therm} (adaptive), then n_meas = {n_meas} lattice sweeps (fixed n_clusters), E and m^2 recorded every sweep",
        "tau in sweeps: tau_exp = first lag with rho < 1/e; tau_int = 1/2 + sum rho(t), window W >= 6 tau_int",
        "Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)",
        f"command: python gaussian_autocorrelation.py {' '.join(sys.argv[1:])}",
        f"generated {datetime.date.today().isoformat()}",
    ])
    print(header)
    print(" r  seed       beta   n_clusters  mean J  std J   tau_exp(E)  tau_int(E)   tau_exp(m2)  tau_int(m2)  double(80/50)  crossings")
    for r in range(n_realizations):
        print(f"{r:2d}  {seeds[r]:6d}  {betas[r]:.6f}  {n_clusters[r]:10d}  {J_realizations[r].mean():.3f}  {J_realizations[r].std():.3f}  "
              f"{taus['E'][0][r]:10.2f}  {taus['E'][1][r]:10.2f}  {taus['M2'][0][r]:11.2f}  {taus['M2'][1][r]:11.2f}  "
              f"{'yes' if double_80[r] else 'no ':>5}/{'yes' if double_50[r] else 'no ':<5}  {crossings[r]:9d}")
    print(f"double-peaked P(E): {int(double_80.sum())}/{n_realizations} (dip < 80%), {int(double_50.sum())}/{n_realizations} (dip < 50%)")
    for name in ("E", "M2"):
        for label, values in (("tau_exp", taus[name][0]), ("tau_int", taus[name][1])):
            print(f"{label}({name}): mean {np.nanmean(values):.2f}, min {np.nanmin(values):.2f}, max {np.nanmax(values):.2f} sweeps")
    worst = np.nanmax(np.concatenate([taus["E"][1], taus["M2"][1]]))
    for N in (int(1e4), int(1e5)):
        print(f"independent measurements in N = {N} sweeps, N/(2 tau_int) with the largest tau_int: {N/(2*worst):.0f}")

    np.savez_compressed(out_npz, header = header, E = E, M2 = M2, beta = betas, seeds = seeds,
                        n_clusters = n_clusters, double_80 = double_80, double_50 = double_50,
                        crossings = crossings, tau_exp_E = taus["E"][0], tau_int_E = taus["E"][1],
                        tau_exp_M2 = taus["M2"][0], tau_int_M2 = taus["M2"][1])
    print(f"saved {out_npz}")
