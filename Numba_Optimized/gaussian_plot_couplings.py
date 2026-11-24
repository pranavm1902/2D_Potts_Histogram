import os
import sys
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from tools import generate_gaussian_J

'''
Histogram of the coupling constants J of the truncated-Gaussian random-bond runs, one panel per L.

All realizations at one L are permutations of one base set (tools.generate_gaussian_J, base set seed
base_seed + 1000*L), so the base set's histogram is that of every realization. Each panel shows the
2L^2 couplings as a density histogram, with the truncated Gaussian N(mu, sigma^2) on [J_min, J_max]
(normalized on that interval) on top. Printed per L: number of bonds, sample mean, std, min and max.

If npz= is given (a gaussian_simulate.py histogram file), the generated base set of every L is also
checked against the stored L{L}_J_base (exact equality), and realizations 0..n_check-1 are
regenerated and checked to share the base set's multiset.

Usage: python gaussian_plot_couplings.py mu sigma J_min J_max out_png [L=24,32,64,96,128]
                                         [base_seed=0] [bins=60] [npz=<histograms.npz>] [n_check=45]
The figure is not overwritten if out_png exists.
'''


def truncated_gaussian_pdf(J, mu, sigma, J_min, J_max):
    '''Density of N(mu, sigma^2) restricted to [J_min, J_max], normalized on that interval.'''
    cdf = lambda x: 0.5*(1 + math.erf((x - mu)/(sigma*math.sqrt(2))))
    norm = cdf(J_max) - cdf(J_min)
    return np.exp(-0.5*((J - mu)/sigma)**2)/(sigma*math.sqrt(2*math.pi)*norm)


if __name__ == "__main__":
    mu, sigma, J_min, J_max = (float(x) for x in sys.argv[1:5])
    out_png = sys.argv[5]
    options = dict(arg.split("=", 1) for arg in sys.argv[6:])
    L_values = [int(l) for l in options.pop("L", "24,32,64,96,128").split(",")]
    base_seed = int(options.pop("base_seed", 0))
    bins = int(options.pop("bins", 60))
    npz_path = options.pop("npz", None)
    n_check = int(options.pop("n_check", 45))
    if options:
        raise ValueError(f"unknown options {list(options)}")
    if os.path.exists(out_png):
        raise FileExistsError(f"{out_png} already exists; refusing to overwrite.")

    data = np.load(npz_path) if npz_path is not None else None
    print(f"Gaussian N({mu}, {sigma}^2) truncated to [{J_min}, {J_max}] (redrawn); base set seed {base_seed} + 1000*L")
    if data is not None:
        print(f"checked against {npz_path}")

    fig, axes = plt.subplots(1, len(L_values), figsize = (3.6*len(L_values), 3.4), sharey = True, squeeze = False)
    x = np.linspace(J_min, J_max, 400)
    for L, ax in zip(L_values, axes[0]):
        seed = base_seed + 1000*L
        J = generate_gaussian_J(L, mu, sigma, J_min, J_max, 0, seed).ravel()
        print(f"L = {L:3d}: {len(J)} bonds, mean {J.mean():.5f}, std {J.std():.5f}, "
              f"min {J.min():.5f}, max {J.max():.5f}")
        if data is not None:
            stored = data[f"L{L}_J_base"].ravel()
            same_base = np.array_equal(stored, J)
            reference = np.sort(J)
            same_multiset = all(
                np.array_equal(np.sort(generate_gaussian_J(L, mu, sigma, J_min, J_max, r, seed).ravel()), reference)
                for r in range(n_check))
            print(f"          stored L{L}_J_base identical: {same_base}; "
                  f"realizations 0..{n_check - 1} share the base multiset: {same_multiset}")

        ax.hist(J, bins = bins, range = (J_min, J_max), density = True, color = "C0", alpha = 0.7,
                label = f"{len(J)} bonds")
        ax.plot(x, truncated_gaussian_pdf(x, mu, sigma, J_min, J_max), color = "C1", lw = 1.5,
                label = "truncated Gaussian")
        ax.set_title(f"L = {L}: mean {J.mean():.3f}, std {J.std():.3f}", fontsize = 9)
        ax.set_xlabel(r"$J_{ij}$")
        ax.legend(fontsize = 7)
    axes[0][0].set_ylabel("density")
    fig.suptitle(rf"Couplings $J \sim N({mu:g}, {sigma:g}^2)$ on $[{J_min:g}, {J_max:g}]$; "
                 "every realization at a given L is a permutation of this set", fontsize = 10)
    fig.tight_layout()
    fig.savefig(out_png, dpi = 150)
    print(f"saved {out_png}")
