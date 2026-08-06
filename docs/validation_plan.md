# Validation Plan

The validation work should stay staged so errors are easy to localize.

## Stage 1: Analytic Numerical Tests

- Harmonic oscillator: all anharmonic metrics should vanish, and DVR spacings
  should match the harmonic wavenumber.
- Symmetric quartic oscillator: asymmetry and cubicity should vanish, while
  quartic hardening should be detected.
- Morse oscillator: cubic and quartic terms should be nonzero, and the DVR
  first spacing should agree with the exact Morse spectrum within the finite
  box/grid tolerance.
- Cubic-quartic oscillator: polynomial coefficients should be recovered from
  exact data.
- Coordinate rescaling: raw force constants should transform, while
  dimensionless cubic/quartic ratios should remain invariant.
- Mode-sign reversal: signed cubic coefficients should flip, while
  magnitude-based rankings and DVR quantities should remain unchanged.
- Energy offset: adding a constant energy should not affect metrics after
  relative energies are formed.

For simple zero checks, use a single `1e-9` tolerance for direct fit-derived
metrics unless a test has a specific reason to be stricter. DVR checks use
separate `cm^-1` tolerances because they are limited by finite grid and box
convergence rather than only floating-point roundoff.

## Stage 1b: Numerical Convergence Snapshot

Keep this intentionally small. The goal is not to create a full convergence
framework; it is to show that a representative signal does not disappear when
the numerical knobs are nudged.

Run the analytic CO-like Morse convergence script:

```bash
uv run --extra plotting python scripts/run_convergence_study.py
```

It writes:

```text
runs_data/convergence_study/co_like_morse_convergence.csv
runs_data/convergence_study/co_like_morse_convergence.png
```

Inspect `cubic_ratio_zp`, `quartic_ratio_zp`, `dvr_fundamental_cm`, and DVR
edge probabilities while varying scan point count, scan extent, polynomial
degree, and DVR grid size. Reasonable plateaus are the evidence; exact
constancy is not expected because a Morse PES is not a finite polynomial.

## Stage 2: Diatomic Molecules

Use closed-shell diatomics first. For diatomics, the one-dimensional coordinate
is the complete vibrational problem within the Born-Oppenheimer and rotational
approximations, so this is the cleanest molecular validation target.

Rank the reference molecules from least to most anharmonic using experimental
spectroscopic constants from the diatomic expansion:

```text
G(v) = omega_e * (v + 1/2)
     - omega_e x_e * (v + 1/2)^2
     + omega_e y_e * (v + 1/2)^3 + ...
```

Use `omega_e x_e / omega_e` as the primary reference rank. The related
`2 * omega_e x_e / omega_e` value is the leading fractional reduction of the
`v=0 -> 1` spacing relative to `omega_e`, which is useful for intuition but
should not be confused with one of our PES-shape metrics.

| rank | molecule | omega_e / cm^-1 | omega_e x_e / cm^-1 | 2 omega_e x_e / omega_e |
| ---: | --- | ---: | ---: | ---: |
| 1 | Cl2 | 559.751 | 2.69427 | 0.00963 |
| 2 | N2 | 2358.57 | 14.324 | 0.01215 |
| 3 | CO | 2169.756 | 13.28803 | 0.01225 |
| 4 | F2 | 916.929 | 11.3221 | 0.02470 |
| 5 | LiH | 1405.498 | 23.1679 | 0.03297 |
| 6 | HCl | 2990.925 | 52.79996 | 0.03531 |
| 7 | HF | 4138.385 | 89.94319 | 0.04347 |
| 8 | H2 | 4401.213 | 121.336 | 0.05514 |

Use O2 and NO as an optional open-shell extension, not in the first closed-shell
ranking. Their experimental constants are useful, but the current PySCF runner
needs explicit spin handling before those jobs should be mixed into the primary
validation set.

## Stage 3: Small Polyatomics

Use H2S, H2O, H2CO, OCS, and CS2 before larger systems.

Treat these as mode-level sanity checks, not a single molecule-level
anharmonicity ranking. The question is whether each normal-mode PES metric
behaves plausibly for stretches, bends, and mixed local motions when coupling is
not the dominant effect.

Avoid using CO2, HCN, acetylene, ammonia, and methane as primary ranking
systems for now. They are chemically useful benchmarks, but common Fermi,
Darling-Dennison, inversion, degeneracy, or near-resonance effects make them
less clean for validating strictly one-dimensional metrics against experimental
fundamental bands.

## Stage 4: Coupling And Resonance Risk

Add warning descriptors for:

- near-degenerate modes;
- Fermi-like relationships;
- Darling-Dennison-like relationships;
- low-frequency large-amplitude modes;
- unstable mode identities across methods or geometries.

These flags should qualify the one-dimensional result rather than replace it.
