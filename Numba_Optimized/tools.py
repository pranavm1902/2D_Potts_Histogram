import numpy as np
import numpy.typing as npt

'''Helper tools for random-coupling (random-bond) runs of the 2D q-state Potts model.

Couplings follow the convention of Wolff2DPotts.py: J_coupling has shape (2, L, L), where
layer 0 stores the bond ((a, b), (a+1, b)) at [0, a, b] and layer 1 stores the bond
((a, b), (a, b+1)) at [1, a, b]. All J_ij > 0 (ferromagnetic).'''


def generate_bimodal_J(L: int, J1: float, J2: float, seed = None) -> npt.NDArray[np.float64]:
    '''Returns one quenched disorder realization of the coupling matrix J_coupling[2, L, L],
    drawn independently per bond from the bimodal distribution
        P(J) = 0.5*delta(J - J1) + 0.5*delta(J - J2).
    Each bond takes J1 if a uniform random number in [0, 1) is < 0.5, and J2 otherwise.
    seed fixes the realization (an int, or an np.random.Generator); None draws a fresh one.'''

    if J1 <= 0 or J2 <= 0:
        raise ValueError(f"couplings must be ferromagnetic (J1, J2 > 0); got J1 = {J1}, J2 = {J2}")

    rng = np.random.default_rng(seed)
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
