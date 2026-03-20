# Helium Atom (3D, time-dependent)

This project builds a helium-atom modeling workflow around orbital construction,
exchange symmetry, spin coupling, and time-dependent superposition states.

## Structure

```text
docs/
  Roadmap.md
  Report/
    README.md
notebooks/
  helium-system.ipynb
src/helium_atom/
  orbitals.py
  spin.py
  time_dependence.py
test/
  test_orbitals.py
  test_spin.py
results/
README.md
```

## Helper modules

- `orbitals.py`
  - Coulomb potentials `V_nuc(r) = -Z/r`, `V_ee(r12) = 1/r12`
  - Spherical harmonics
  - Hydrogen-like radial function
  - `orbital(r, theta, phi, n, l, m, z_eff)`
- `spin.py`
  - Singlet antisymmetric spin state
  - Three triplet states (`up-up`, `symmetric up-down`, `down-down`)
- `time_dependence.py`
  - Inner products and normalization
  - Energy expectation helper
  - Time phase factor and time-phase application
  - Normalized linear combination helper

## Notebook flow

`notebooks/helium-system.ipynb` implements:

1. Product wavefunction `Psi_ab(1,2)` from orbitals.
2. Symmetric and antisymmetric spatial states.
3. Four total spin-space wavefunctions.
4. Probability density definition.
5. One-state probability plots with three 2D views + one 3D cloud.
6. A second `1s2p` state and a normalized time-dependent superposition.
7. Two-time comparison plots in a two-column, four-panel-per-column layout.

## Setup

```bash
cd personal-projects/simulations/helium-atom
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pytest -q test
```
