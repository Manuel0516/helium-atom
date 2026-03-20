from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy import special


def nuclear_potential(r: np.ndarray | float, z_nucleus: float = 2.0) -> np.ndarray:
    """
    Nuclear attraction potential in atomic units for helium-like systems.

    V_nuc(r) = -Z / r
    """
    r_arr = np.asarray(r, dtype=float)
    return -z_nucleus / r_arr


def electron_electron_potential(r12: np.ndarray | float) -> np.ndarray:
    """
    Electron-electron repulsion potential in atomic units.

    V_ee(r12) = 1 / r12
    """
    r12_arr = np.asarray(r12, dtype=float)
    return 1.0 / r12_arr


def spherical_harmonic(
    theta: np.ndarray | float,
    phi: np.ndarray | float,
    l: int,
    m: int,
) -> np.ndarray:
    """
    Complex spherical harmonic Y_l^m(theta, phi).
    """
    if l < 0:
        raise ValueError("l must be >= 0")
    if abs(m) > l:
        raise ValueError("|m| must be <= l")

    # scipy.special.sph_harm_y is preferred in recent SciPy.
    sph_harm_y = getattr(special, "sph_harm_y", None)
    if sph_harm_y is not None:
        return sph_harm_y(l, m, theta, phi)  # type: ignore[no-any-return]
    return special.sph_harm(m, l, phi, theta)  # type: ignore[no-any-return]


def _log_factorial(n: int) -> float:
    if n < 0:
        raise ValueError("factorial argument must be >= 0")
    return float(special.gammaln(n + 1))


def radial_function(
    r: np.ndarray | float,
    n: int,
    l: int,
    z_eff: float = 2.0,
) -> np.ndarray:
    """
    Hydrogen-like radial function R_{n,l}(r) in atomic units.

    The associated central potential is V(r) = -Z_eff / r.
    """
    if n <= 0:
        raise ValueError("n must be >= 1")
    if l < 0 or l >= n:
        raise ValueError("l must satisfy 0 <= l < n")
    if z_eff <= 0:
        raise ValueError("z_eff must be > 0")

    r_arr = np.asarray(r, dtype=float)
    rho = 2.0 * z_eff * r_arr / float(n)
    k = n - l - 1
    alpha = 2 * l + 1

    log_norm = (
        1.5 * math.log(2.0 * z_eff / float(n))
        + 0.5 * (_log_factorial(k) - math.log(2.0 * n) - _log_factorial(n + l))
    )
    norm = math.exp(log_norm)

    laguerre = special.eval_genlaguerre(k, alpha, rho)
    return norm * np.exp(-rho / 2.0) * np.power(rho, l) * laguerre


def orbital(
    r: np.ndarray | float,
    theta: np.ndarray | float,
    phi: np.ndarray | float,
    n: int,
    l: int,
    m: int,
    z_eff: float = 2.0,
) -> np.ndarray:
    """
    Hydrogen-like orbital psi_{n,l,m}(r,theta,phi) = R_{n,l}(r) Y_l^m(theta,phi).
    """
    return radial_function(r=r, n=n, l=l, z_eff=z_eff) * spherical_harmonic(
        theta=theta, phi=phi, l=l, m=m
    )

