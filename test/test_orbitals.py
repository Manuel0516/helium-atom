import numpy as np
from scipy import integrate

from helium_atom.orbitals import orbital, radial_function, spherical_harmonic


def test_y00_value() -> None:
    value = spherical_harmonic(theta=0.8, phi=1.2, l=0, m=0)
    assert np.allclose(value, 1.0 / np.sqrt(4.0 * np.pi))


def test_radial_normalization_1s() -> None:
    r = np.linspace(0.0, 80.0, 20000)
    radial = radial_function(r=r, n=1, l=0, z_eff=2.0)
    integral = integrate.simpson(np.abs(radial) ** 2 * r**2, r)
    assert abs(integral - 1.0) < 5e-3


def test_orbital_shape() -> None:
    theta = np.linspace(0.0, np.pi, 20)
    phi = np.linspace(0.0, 2.0 * np.pi, 30)
    th, ph = np.meshgrid(theta, phi, indexing="ij")
    r = np.ones_like(th)
    psi = orbital(r=r, theta=th, phi=ph, n=2, l=1, m=0, z_eff=2.0)
    assert psi.shape == th.shape

