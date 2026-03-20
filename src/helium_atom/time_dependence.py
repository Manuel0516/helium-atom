from __future__ import annotations

from collections.abc import Callable

import numpy as np


def inner_product(
    psi_a: np.ndarray,
    psi_b: np.ndarray,
    dV: float,
) -> complex:
    return complex(np.sum(np.conjugate(psi_a) * psi_b) * dV)


def normalize_state(psi: np.ndarray, dV: float) -> np.ndarray:
    norm = float(np.real(inner_product(psi, psi, dV)))
    if norm <= 0.0:
        raise ValueError("wavefunction norm must be > 0")
    return psi / np.sqrt(norm)


def energy_expectation(
    psi: np.ndarray,
    hamiltonian: Callable[[np.ndarray], np.ndarray] | np.ndarray,
    dV: float,
) -> float:
    """
    Compute <psi|H|psi>/<psi|psi> using a discrete integral measure dV.
    """
    h_psi = hamiltonian(psi) if callable(hamiltonian) else hamiltonian
    numerator = inner_product(psi, h_psi, dV)
    denominator = inner_product(psi, psi, dV)
    if abs(denominator) == 0:
        raise ValueError("wavefunction norm is zero")
    return float(np.real(numerator / denominator))


def time_phase_factor(E: float, t: float, hbar: float = 1.0) -> complex:
    return complex(np.exp(-1j * E * t / hbar))


def apply_time_phase(
    psi: np.ndarray,
    E: float,
    t: float,
    hbar: float = 1.0,
) -> np.ndarray:
    return psi * time_phase_factor(E=E, t=t, hbar=hbar)


def normalized_linear_combination(
    psi_a: np.ndarray,
    psi_b: np.ndarray,
    c_a: complex,
    c_b: complex,
    dV: float,
) -> np.ndarray:
    psi = c_a * psi_a + c_b * psi_b
    return normalize_state(psi=psi, dV=dV)

