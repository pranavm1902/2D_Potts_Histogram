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
