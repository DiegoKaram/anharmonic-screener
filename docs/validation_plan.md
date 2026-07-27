# Validation Plan

The validation work should stay staged so errors are easy to localize.

## Stage 1: Analytic Numerical Tests

- Harmonic oscillator: all anharmonic metrics should vanish, and DVR spacings
  should match the harmonic wavenumber.
- Symmetric quartic oscillator: asymmetry and cubicity should vanish, while
  quartic hardening should be detected.
- Cubic-quartic oscillator: polynomial coefficients should be recovered from
  exact data.
- Coordinate rescaling: raw force constants should transform, while
  dimensionless cubic/quartic ratios should remain invariant.
- Energy offset: adding a constant energy should not affect metrics after
  relative energies are formed.

For simple zero checks, use a single `1e-9` tolerance for direct fit-derived
metrics unless a test has a specific reason to be stricter. DVR checks use
separate `cm^-1` tolerances because they are limited by finite grid and box
convergence rather than only floating-point roundoff.

## Stage 2: Diatomic Molecules

Use closed-shell diatomics first: CO, N2, HF, HCl, and H2.

For diatomics, the one-dimensional coordinate is the complete vibrational
problem within the Born-Oppenheimer and rotational approximations, so this is
the cleanest molecular validation target.

## Stage 3: Small Polyatomics

Use H2O, HCN, CO2, formaldehyde, and acetylene before larger systems.

Compare independent-mode DVR against same-PES VPT2 or another trusted
one-dimensional implementation before comparing to experiment.

## Stage 4: Coupling And Resonance Risk

Add warning descriptors for:

- near-degenerate modes;
- Fermi-like relationships;
- Darling-Dennison-like relationships;
- low-frequency large-amplitude modes;
- unstable mode identities across methods or geometries.

These flags should qualify the one-dimensional result rather than replace it.
