from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Literal, TypeAlias

import numpy as np
from scipy import special


Spin: TypeAlias = Literal[0.5, -0.5]
SpinLike: TypeAlias = Spin | int | float | str


def y_lm(l: int, m: int, theta: np.ndarray | float, phi: np.ndarray | float) -> np.ndarray:
    """
    Complex spherical harmonic Y_l^m(theta, phi) with Condon–Shortley phase.

    Conventions:
      - theta: polar angle in [0, pi]
      - phi: azimuthal angle in [0, 2pi)

    Returns a complex ndarray (broadcasted).
    """
    if l < 0:
        raise ValueError("l must be >= 0")
    if abs(m) > l:
        raise ValueError("|m| must be <= l")
    # SciPy uses sph_harm(m, l, phi, theta).
    return special.sph_harm(m, l, phi, theta)


def y_lm_real(
    l: int, m: int, theta: np.ndarray | float, phi: np.ndarray | float
) -> np.ndarray:
    """
    Real spherical harmonics (common physics convention).

    For m>0:  Y_lm^real = sqrt(2) (-1)^m Re(Y_l^m)
    For m<0:  Y_lm^real = sqrt(2) (-1)^m Im(Y_l^{|m|})
    For m=0:  Y_l0^real = Y_l^0
    """
    if m == 0:
        return np.real(y_lm(l, 0, theta, phi))
    if m > 0:
        return math.sqrt(2.0) * ((-1) ** m) * np.real(y_lm(l, m, theta, phi))
    return math.sqrt(2.0) * ((-1) ** m) * np.imag(y_lm(l, -m, theta, phi))


def _log_factorial(n: int) -> float:
    if n < 0:
        raise ValueError("factorial arg must be >= 0")
    return float(special.gammaln(n + 1))


def r_nl(
    n: int,
    l: int,
    r: np.ndarray | float,
    *,
    z_eff: float = 2.0,
) -> np.ndarray:
    """
    Hydrogenic radial wavefunction R_{n,l}(r) in atomic units (a0 = 1).

    This is a useful basis / starting point for helium modeling (often with an
    effective charge z_eff).

    R_{n,l}(r) = N * exp(-rho/2) * rho^l * L_{n-l-1}^{2l+1}(rho)
      rho = 2 z_eff r / n
      N = (2 z_eff / n)^{3/2} * sqrt((n-l-1)! / (2n (n+l)!))
    """
    if n <= 0:
        raise ValueError("n must be >= 1")
    if l < 0:
        raise ValueError("l must be >= 0")
    if l >= n:
        raise ValueError("l must satisfy l < n")
    if z_eff <= 0:
        raise ValueError("z_eff must be > 0")

    r_arr = np.asarray(r, dtype=float)
    rho = (2.0 * z_eff * r_arr) / float(n)
    k = n - l - 1
    alpha = 2 * l + 1

    # Normalization in log-space for numerical stability.
    log_n = (
        1.5 * math.log(2.0 * z_eff / float(n))
        + 0.5 * (_log_factorial(k) - math.log(2.0 * n) - _log_factorial(n + l))
    )
    nrm = math.exp(log_n)

    lag = special.eval_genlaguerre(k, alpha, rho)
    out = nrm * np.exp(-rho / 2.0) * np.power(rho, l) * lag
    return out


def orbital_nlms(
    *,
    n: int,
    l: int,
    m: int,
    spin: SpinLike,
    r: np.ndarray | float,
    theta: np.ndarray | float,
    phi: np.ndarray | float,
    z_eff: float = 2.0,
) -> np.ndarray:
    """
    Spatial orbital (hydrogenic-like basis) times a simple spin basis label.

    Returns the spatial part psi(r,theta,phi). Spin is carried as metadata to
    help build product states later.
    """
    _ = spin  # kept for API clarity; spin basis is handled separately
    return r_nl(n, l, r, z_eff=z_eff) * y_lm(l, m, theta, phi)


@dataclass(frozen=True)
class Spinor:
    """
    Minimal spin-1/2 basis vector in the {|up>, |down>} basis.
    """

    up: complex
    down: complex

    def as_array(self) -> np.ndarray:
        return np.array([self.up, self.down], dtype=np.complex128)


def spinor(spin: Spin) -> Spinor:
    s = _parse_spin(spin)
    if s == 0.5:
        return Spinor(1.0 + 0j, 0.0 + 0j)
    if s == -0.5:
        return Spinor(0.0 + 0j, 1.0 + 0j)
    raise ValueError("unreachable")


def _parse_spin(spin: SpinLike) -> Spin:
    """
    Accepts spin as +1/2 or -1/2.

    Convenience: also accepts 'up'/'down' and +/-1 (interpreted as +/-1/2).
    """
    if isinstance(spin, str):
        s = spin.strip().lower()
        if s in {"+1/2", "1/2", "+0.5", "0.5", "up", "alpha"}:
            return 0.5
        if s in {"-1/2", "-0.5", "down", "beta"}:
            return -0.5
        raise ValueError("spin string must represent +1/2 or -1/2")

    # numeric
    val = float(spin)
    if math.isclose(val, 0.5) or math.isclose(val, 1.0):
        return 0.5
    if math.isclose(val, -0.5) or math.isclose(val, -1.0):
        return -0.5
    raise ValueError("spin must be +1/2 or -1/2 (optionally +/-1 as shorthand)")
