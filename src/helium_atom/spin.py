from __future__ import annotations

import numpy as np


# Basis ordering: |up up>, |up down>, |down up>, |down down>
TRIPLET_UP_UP = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.complex128)
TRIPLET_ZERO_SYMMETRIC = np.array(
    [0.0, 1.0 / np.sqrt(2.0), 1.0 / np.sqrt(2.0), 0.0], dtype=np.complex128
)
TRIPLET_DOWN_DOWN = np.array([0.0, 0.0, 0.0, 1.0], dtype=np.complex128)

# Antisymmetric singlet spin state
SINGLET_ANTISYMMETRIC = np.array(
    [0.0, 1.0 / np.sqrt(2.0), -1.0 / np.sqrt(2.0), 0.0], dtype=np.complex128
)


def spin_states() -> dict[str, np.ndarray]:
    return {
        "singlet_antisymmetric": SINGLET_ANTISYMMETRIC.copy(),
        "triplet_up_up": TRIPLET_UP_UP.copy(),
        "triplet_zero_symmetric": TRIPLET_ZERO_SYMMETRIC.copy(),
        "triplet_down_down": TRIPLET_DOWN_DOWN.copy(),
    }

