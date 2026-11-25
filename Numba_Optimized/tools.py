import math
import numpy as np
import numpy.typing as npt
from scipy.optimize import brentq

'''Helper tools for random-coupling (random-bond) runs of the 2D q-state Potts model.

Couplings follow the convention of Wolff2DPotts.py: J_coupling has shape (2, L, L), where
layer 0 stores the bond ((a, b), (a+1, b)) at [0, a, b] and layer 1 stores the bond
((a, b), (a, b+1)) at [1, a, b]. All J_ij > 0 (ferromagnetic).'''


def generate_bimodal_J(L: int, J1: float, J2: float, seed = None,
                       fixed_fraction = False) -> npt.NDArray[np.float64]:
    '''Returns one quenched disorder realization of the coupling matrix J_coupling[2, L, L]
    for the bimodal distribution
        P(J) = 0.5*delta(J - J1) + 0.5*delta(J - J2).

    fixed_fraction = False: each bond is drawn independently, taking J1 if a uniform random
        number in [0, 1) is < 0.5 and J2 otherwise. The J1 fraction fluctuates around 1/2.
    fixed_fraction = True: exactly half of the 2L^2 bonds are J1 and half are J2, at random
        positions (a random permutation). This removes sample-to-sample fluctuations of the
        composition, and every realization has the same ground-state energy -L^2 (J1 + J2).

    seed fixes the realization (an int, or an np.random.Generator); None draws a fresh one.'''

    if J1 <= 0 or J2 <= 0:
        raise ValueError(f"couplings must be ferromagnetic (J1, J2 > 0); got J1 = {J1}, J2 = {J2}")

    rng = np.random.default_rng(seed)

    if fixed_fraction:
        n_bonds = 2*L*L
        bonds = np.full(n_bonds, J2, dtype = np.float64)
        bonds[:n_bonds//2] = J1
        return rng.permutation(bonds).reshape((2, L, L))

    uniform = rng.random((2, L, L))

    return np.where(uniform < 0.5, J1, J2).astype(np.float64)


def compute_bimodal_bins(J1: float, J2: float, J: npt.NDArray[np.float64]):
    '''Returns E_min, E_max and delta_E (bin size) for a bimodal coupling matrix J with
    couplings J1 < J2 and J2/J1 an integer, in the format of compute_bin_size in
    Wolff2DHistogram.py (pass the output to compute_histogram_bins).

    The energy is E = -(n1*J1 + n2*J2), with n1 (n2) the number of satisfied J1 (J2) bonds.
    Since J2 is a multiple of J1, every energy is a multiple of J1 and neighbouring levels
    differ by J1 (one more or one fewer satisfied J1 bond). So delta_E = J1 puts every energy
    exactly on a bin center, and the reweighting is exact.
    E_min is the ground-state energy -sum(J), E_max = 0 (no satisfied bonds), both bin centers.'''

    if not (0 < J1 < J2):
        raise ValueError(f"expected 0 < J1 < J2; got J1 = {J1}, J2 = {J2}")
    ratio = J2/J1
    if not np.isclose(ratio, round(ratio)):
        raise ValueError(f"J2/J1 = {ratio} is not an integer")
    if not np.all(np.isclose(J, J1) | np.isclose(J, J2)):
        raise ValueError("J contains couplings other than J1 and J2")

    # E_min is when all spins are aligned:
    E_min = -1*np.sum(J)

    # E_max when no bond is satisfied:
    E_max = 0.0

    # smallest energy step: one J1 bond
    delta_E = J1

    return (E_min, E_max, delta_E)


def bimodal_beta_c(q: int, J1: float, J2: float) -> float:
    '''Returns the exact inverse critical temperature of the self-dual 50/50 bimodal random-bond
    q-state Potts model on the square lattice, the root of
        (exp(beta J1) - 1)(exp(beta J2) - 1) = q.
    For J1 = J2 = J this reduces to the uniform result beta_c = ln(1 + sqrt(q))/J.
    The left side increases monotonically with beta, so the root is bracketed by the uniform
    results for the larger and smaller coupling.'''

    if J1 <= 0 or J2 <= 0:
        raise ValueError(f"couplings must be ferromagnetic (J1, J2 > 0); got J1 = {J1}, J2 = {J2}")

    duality = lambda beta: (math.exp(beta*J1) - 1)*(math.exp(beta*J2) - 1) - q
    uniform_beta_c = math.log(1 + math.sqrt(q))
    lower, upper = uniform_beta_c/max(J1, J2), uniform_beta_c/min(J1, J2)
    if lower == upper:
        return lower

    return brentq(duality, lower, upper, xtol = 1e-14, rtol = 1e-14)


def bimodal_seed_beta(q: int, J1: float, J2: float) -> float:
    '''Exact bimodal beta_c (bimodal_beta_c), truncated to 2 decimal places, used to seed
    converge_transition_temperature (same convention as the uniform runs).'''
    return math.floor(100*bimodal_beta_c(q, J1, J2))/100


def generate_gaussian_J(L: int, mu: float, sigma: float, J_min: float, J_max: float,
                        realization: int, base_seed: int) -> npt.NDArray[np.float64]:
    '''Returns one quenched disorder realization of the coupling matrix J_coupling[2, L, L]
    for a Gaussian N(mu, sigma^2) truncated to [J_min, J_max].

    The base bond set (2L^2 values) is drawn with seed base_seed: values outside
    [J_min, J_max] are redrawn from the same Gaussian until all lie inside. Its sample mean is
    kept as drawn. realization = 0 is the base set itself, in drawn order; realization r > 0
    is a random permutation of it, with seed base_seed + r. Every realization therefore has
    the same multiset of couplings (the analogue of fixed_fraction = True for bimodal J), and
    the same ground-state energy -sum(J).'''

    if J_min <= 0 or not J_min < J_max:
        raise ValueError(f"expected 0 < J_min < J_max; got J_min = {J_min}, J_max = {J_max}")

    rng = np.random.default_rng(base_seed)
    bonds = rng.normal(mu, sigma, 2*L*L)
    outside = (bonds < J_min) | (bonds > J_max)
    while np.any(outside):
        bonds[outside] = rng.normal(mu, sigma, np.sum(outside))
        outside = (bonds < J_min) | (bonds > J_max)

    if realization > 0:
        bonds = np.random.default_rng(base_seed + realization).permutation(bonds)

    return bonds.reshape((2, L, L))


def generate_uniform_J(L: int, J_min: float, J_max: float,
                       realization: int, base_seed: int) -> npt.NDArray[np.float64]:
    '''Returns one quenched disorder realization of the coupling matrix J_coupling[2, L, L] for
    the uniform distribution on [J_min, J_max] (the sigma -> infinity limit of generate_gaussian_J
    with the same cut-offs). Same seeding as generate_gaussian_J: the base set (2L^2 values) is drawn
    with seed base_seed; realization = 0 is the base set, realization r > 0 a random permutation of
    it with seed base_seed + r.'''

    if J_min <= 0 or not J_min < J_max:
        raise ValueError(f"expected 0 < J_min < J_max; got J_min = {J_min}, J_max = {J_max}")

    bonds = np.random.default_rng(base_seed).uniform(J_min, J_max, 2*L*L)

    if realization > 0:
        bonds = np.random.default_rng(base_seed + realization).permutation(bonds)

    return bonds.reshape((2, L, L))


def generate_continuous_J(distribution: str, L: int, mu: float, sigma: float, J_min: float, J_max: float,
                          realization: int, base_seed: int) -> npt.NDArray[np.float64]:
    '''generate_gaussian_J (distribution = "gaussian") or generate_uniform_J (distribution =
    "uniform"; mu and sigma unused).'''

    if distribution == "gaussian":
        return generate_gaussian_J(L, mu, sigma, J_min, J_max, realization, base_seed)
    if distribution == "uniform":
        return generate_uniform_J(L, J_min, J_max, realization, base_seed)
    raise ValueError(f"unknown distribution {distribution}")


def describe_continuous_J(distribution: str, mu: float, sigma: float, J_min: float, J_max: float) -> str:
    '''One-line description of the coupling distribution, for file headers.'''

    if distribution == "gaussian":
        return f"Gaussian random bonds N({mu}, {sigma}^2) truncated to [{J_min}, {J_max}] (redrawn)"
    if distribution == "uniform":
        return f"uniform random bonds on [{J_min}, {J_max}]"
    raise ValueError(f"unknown distribution {distribution}")


def parse_distribution_args(distribution: str, args):
    '''Parses the positional "mu sigma J_min J_max" of the Gaussian scripts. For distribution =
    "uniform", mu and sigma must be given as "-" and are returned as nan.'''

    mu, sigma, J_min, J_max = args
    if distribution == "uniform":
        if mu != "-" or sigma != "-":
            raise ValueError("for distribution=uniform give mu and sigma as '-'")
        return np.nan, np.nan, float(J_min), float(J_max)
    return float(mu), float(sigma), float(J_min), float(J_max)


def compute_gaussian_bins(J_realizations: npt.NDArray[np.float64], delta_E: float,
                          shared_multiset = True):
    '''Returns E_min, E_max and delta_E for a set of Gaussian coupling realizations
    (generate_gaussian_J), in the format of compute_bin_size in Wolff2DHistogram.py. E_max = 0.

    shared_multiset = True: the realizations are permutations of one base set, so they share the
        ground-state energy; E_min = -sum(J) (checked identical for all realizations).
    shared_multiset = False: independent draws, each with its own ground state -sum(J_r). One grid
        serves all of them: E_min = -max_r sum(J_r), the lowest ground state, so every energy of
        every realization lies inside the grid.

    Energies are not multiples of delta_E, so the reweighting at bin centers is approximate,
    with an error controlled by delta_E/sigma_E.'''

    sums = np.sum(J_realizations, axis = (1, 2, 3))
    if shared_multiset:
        if not np.allclose(sums, sums[0]):
            raise ValueError("realizations do not share a coupling multiset (sum(J) differs)")
        return (-1*sums[0], 0.0, delta_E)

    return (-1*np.max(sums), 0.0, delta_E)
