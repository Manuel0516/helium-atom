# Roadmap (3D, time-dependent)

This is a suggested path that stays “weekend-project sized” at each step.

## Milestone A — 3D single-electron TDSE (SAE)

- Pick an effective potential `V_eff(r)` (e.g., soft-core Coulomb).
- Implement a laser field `E(t)` in length gauge and a pulse envelope.
- Choose representation:
  - Spherical + partial waves (recommended for atoms), or
  - Cartesian grid (simplest conceptually).
- Implement time propagation:
  - split-operator (FFT if Cartesian), or
  - Crank–Nicolson in radial grid for partial waves.
- Observables: norm, ⟨r⟩ or dipole ⟨z⟩, radial density.

## Milestone B — Mean-field helium (TD Hartree / TDHF-ish)

- Two 3D orbitals (spin-up / spin-down) coupled via mean-field Coulomb.
- Start with a simplified exchange treatment (or omit exchange first).
- Compare with SAE: energies, dipole response.

## Milestone C — “Nice to have”

- Absorbing boundary (mask / CAP)
- Energy spectrum (window operator / Fourier transform of dipole)
- Check gauge dependence (length vs velocity)

