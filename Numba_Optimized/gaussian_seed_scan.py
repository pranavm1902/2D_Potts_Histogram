import os
import sys
import math
import datetime
import numba
import numpy as np
from Wolff2DPotts import compute_temperature_dependence
from tools import generate_continuous_J, describe_continuous_J, parse_distribution_args

'''
Seed-beta scan for the truncated-Gaussian random-bond q-state Potts model (no histograms).

Direct Wolff Monte Carlo (compute_temperature_dependence in Wolff2DPotts.py) on one disorder
realization at n_points inverse temperatures, evenly spaced over center*(1 -+ spread). The
default center is the uniform-J beta_c for J = mu, ln(1 + sqrt(q))/mu. The beta of the largest
per-spin heat capacity c, truncated to 2 d.p., is the seed beta for gaussian_simulate.py. If the
grid is too coarse, rerun with center= and spread= around the peak.

distribution=uniform draws uniform couplings on [J_min, J_max] instead (tools.generate_uniform_J; give
mu and sigma as '-', and center= explicitly).
Couplings from tools.generate_continuous_J with base seed base_seed + 1000*L (realization 0 is the
unpermuted base set), as in gaussian_simulate.py.

Output (CSV, columns beta, e, m, c): per-spin energy <E>/L^2, <m> and c = C/L^2 at each beta.
At most n_threads Numba threads (default 9) run at once.

Usage: python gaussian_seed_scan.py q mu sigma J_min J_max L out_path [realization=0]
                                    [n_points=27] [spread=0.1] [center=<beta>] [n_therm=1000]
                                    [n_meas=10000] [meas_steps=1] [n_threads=9] [base_seed=0]
                                    [distribution=gaussian|uniform]
'''

max_threads = 9


if __name__ == "__main__":
    q = int(sys.argv[1])
    L = int(sys.argv[6])
    out_path = sys.argv[7]
    options = dict(arg.split("=", 1) for arg in sys.argv[8:])
    distribution = options.pop("distribution", "gaussian")
    mu, sigma, J_min, J_max = parse_distribution_args(distribution, sys.argv[2:6])
    if distribution == "uniform" and "center" not in options:
        raise ValueError("give center= for distribution=uniform")
    realization = int(options.pop("realization", 0))
    n_points = int(options.pop("n_points", 27))
    spread = float(options.pop("spread", 0.1))
    center = float(options.pop("center", math.log(1 + math.sqrt(q))/mu))
    n_therm = int(float(options.pop("n_therm", 1e3)))
    n_meas = int(float(options.pop("n_meas", 1e4)))
    meas_steps = int(options.pop("meas_steps", 1))
    n_threads = int(options.pop("n_threads", max_threads))
    base_seed = int(options.pop("base_seed", 0))
    if options:
        raise ValueError(f"unknown options {list(options)}")

    if not 1 <= n_threads <= min(max_threads, os.cpu_count() - 1):
        raise ValueError(f"n_threads must be between 1 and {min(max_threads, os.cpu_count() - 1)}")
    if os.path.exists(out_path):
        raise FileExistsError(f"{out_path} already exists; refusing to overwrite.")

    numba.set_num_threads(n_threads)
    J = generate_continuous_J(distribution, L, mu, sigma, J_min, J_max, realization, base_seed + 1000*L)
    betas = np.linspace(center*(1 - spread), center*(1 + spread), n_points)

    _, c, e, m = compute_temperature_dependence(q, betas, J, L, n_therm, n_meas, meas_steps)

    idx = np.argmax(c)
    seed_beta = math.floor(100*betas[idx])/100
    on_edge = idx in (0, n_points - 1)

    header = "\n".join([
        f"q = {q}, {describe_continuous_J(distribution, mu, sigma, J_min, J_max)}, realization {realization}",
        f"coupling sample std of this realization = {J.std()!r}",
        f"periodic L x L square lattice, L = {L}; base seed {base_seed} + 1000*L; mean J = {J.mean()!r}",
        f"direct Wolff MC (compute_temperature_dependence), n_therm = {n_therm}, n_meas = {n_meas}, meas_steps = {meas_steps}, {n_threads} threads",
        f"{n_points} betas in {center!r} * (1 -+ {spread}), evenly spaced (np.linspace)",
        "Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)",
        f"command: python gaussian_seed_scan.py {' '.join(sys.argv[1:])}",
        f"c peak at beta = {betas[idx]!r} (index {idx}{', ON GRID EDGE' if on_edge else ''}); seed beta (2 d.p.) = {seed_beta}",
        "per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2",
        f"generated {datetime.date.today().isoformat()}",
        "beta, e, m, c",
    ])
    np.savetxt(out_path, np.column_stack([betas, e, m, c]), delimiter = ",", header = header)
    print(header)
    print(f"saved {out_path}")
