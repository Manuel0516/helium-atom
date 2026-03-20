import numpy as np

from helium_atom.spin import (
    SINGLET_ANTISYMMETRIC,
    TRIPLET_DOWN_DOWN,
    TRIPLET_UP_UP,
    TRIPLET_ZERO_SYMMETRIC,
)


def test_spin_states_are_normalized() -> None:
    for state in [
        SINGLET_ANTISYMMETRIC,
        TRIPLET_UP_UP,
        TRIPLET_ZERO_SYMMETRIC,
        TRIPLET_DOWN_DOWN,
    ]:
        norm = np.vdot(state, state)
        assert np.allclose(norm, 1.0)


def test_singlet_orthogonal_to_triplet_zero() -> None:
    overlap = np.vdot(SINGLET_ANTISYMMETRIC, TRIPLET_ZERO_SYMMETRIC)
    assert np.allclose(overlap, 0.0)


def test_exchange_symmetry_labels() -> None:
    # Reshape |up up>, |up down>, |down up>, |down down> into a 2x2 matrix
    singlet_matrix = SINGLET_ANTISYMMETRIC.reshape(2, 2)
    triplet_matrix = TRIPLET_ZERO_SYMMETRIC.reshape(2, 2)

    # Exchange of particles is transpose in this basis
    assert np.allclose(singlet_matrix.T, -singlet_matrix)
    assert np.allclose(triplet_matrix.T, triplet_matrix)
