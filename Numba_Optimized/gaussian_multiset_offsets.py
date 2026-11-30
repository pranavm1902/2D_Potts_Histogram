import sys
import numpy as np
from scipy.stats import truncnorm
from tools import generate_gaussian_J

'''
Per-L offset of the shared coupling multiset in a permuted-mode Gaussian run (gaussian_simulate.py
realizations=permuted). All realizations at one L are permutations of one base set (seed
base_seed + 1000*L), so its sample mean and std are common to every realization and do not average
out over disorder. Printed per L: the base set's mean and std (regenerated with
tools.generate_gaussian_J), the relative mean offset from the truncated distribution's mean, the
typical size of that offset, std/(sqrt(2 L^2) mean), and T_peak (= 1/beta_avgpk) from the given
summary CSV, for comparison.

Usage: python gaussian_multiset_offsets.py mu sigma J_min J_max summary.csv [base_seed=0]
'''


if __name__ == "__main__":
    mu, sigma, J_min, J_max = (float(x) for x in sys.argv[1:5])
    summary = sys.argv[5]
    options = dict(arg.split("=", 1) for arg in sys.argv[6:])
    base_seed = int(options.pop("base_seed", 0))

    distribution = truncnorm((J_min - mu)/sigma, (J_max - mu)/sigma, loc = mu, scale = sigma)
    mean, std = distribution.mean(), distribution.std()
    print(f"N({mu:g}, {sigma:g}^2) truncated to [{J_min:g}, {J_max:g}]: mean = {mean:.5f}, std = {std:.5f}")
    print(f"T_peak from {summary} (1/beta_avgpk)")
    print("   L   base-set mean J   (mean - mu)/mu   base-set std J   std/(sqrt(2L^2) mean)   T_peak")
    for row in np.loadtxt(summary, delimiter = ","):
        L = int(row[0])
        bonds = generate_gaussian_J(L, mu, sigma, J_min, J_max, 0, base_seed + 1000*L).ravel()
        print(f"{L:4d}   {bonds.mean():15.5f}   {(bonds.mean() - mean)/mean:+14.5f}   {bonds.std():14.4f}   "
              f"{std/np.sqrt(2*L*L)/mean:21.5f}   {1/row[1]:.5f}")
