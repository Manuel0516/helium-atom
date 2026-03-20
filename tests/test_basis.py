import numpy as np
from scipy import integrate

from helium_atom.basis import r_nl, y_lm


def test_y00_value() -> None:
    # Y_0^0 = 1/sqrt(4*pi)
    val = y_lm(0, 0, theta=0.7, phi=1.2)
    assert np.allclose(val, 1.0 / np.sqrt(4.0 * np.pi))


def test_hydrogenic_radial_normalized_approximately() -> None:
    # Check ∫ |R_{nl}(r)|^2 r^2 dr = 1.
    n, l = 2, 0
    r = np.linspace(0.0, 80.0, 20000)
    R = r_nl(n, l, r, z_eff=2.0)
    integrand = np.abs(R) ** 2 * r**2
    val = integrate.simpson(integrand, r)
    assert abs(val - 1.0) < 5e-3

