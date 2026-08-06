# Validation v0.1

This page collects the first small, committed validation result for the
anharmonic screener. The goal is to show that the backend-independent metrics
behave sensibly on a molecular normal-mode scan, not to claim full vibrational
spectroscopy accuracy.

## CO Basis-Set Check

The CO stretch was run with B3LYP and the cc-pVDZ, cc-pVTZ, and cc-pVQZ basis
sets. The compact result table is committed as:

```text
examples/validation_v0_1/co_basis_set_convergence.csv
```

| basis | harmonic wavenumber / cm^-1 | error vs NIST omega_e / cm^-1 | cubic ratio at q_zp | quartic ratio at q_zp | RMS anharm / ZPE | max asymmetry |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| cc-pVDZ | 2201.07 | +31.26 | 0.080850 | 0.004034 | 0.528174 | 0.464664 |
| cc-pVTZ | 2211.37 | +41.56 | 0.080736 | 0.003969 | 0.527844 | 0.464642 |
| cc-pVQZ | 2213.14 | +43.33 | 0.080972 | 0.003980 | 0.529822 | 0.465588 |

The harmonic wavenumber shifts with basis size, but the dimensionless
anharmonicity diagnostics stay nearly unchanged. That is the useful signal for
this project: the one-dimensional screening metrics are more stable across
this basis sequence than the absolute harmonic wavenumber.

More detail, provenance paths, and caveats are in:

```text
docs/co_basis_set_convergence.md
```

## Current Scope

This validation covers one-dimensional cuts along harmonic normal modes. It
does not include mode coupling, resonances, degenerate-mode treatment, or
experimental fundamental-frequency prediction.

Polynomial fits are performed in the normalized coordinate `q / q_zp` and the
coefficients are converted back to derivatives with respect to `q`. Reports can
also include a polynomial-degree sweep, currently intended to show whether the
cubic and quartic diagnostics are stable when higher-degree terms are allowed.

## Diatomic DFT Grid Sensitivity Check

Cl2 showed a large PySCF/B3LYP Hessian sensitivity to the default DFT
integration grid, so the closed-shell diatomic validation cases were rerun with
`dft_grid_level = 7` and cc-pVQZ. This check is meant to isolate a backend
numerical setting from the one-dimensional anharmonicity metrics themselves.

The rerun summary is available at:

```text
runs_data/molecular_validation/molecular_validation_summary.csv
```

| molecule | default-grid harmonic / cm^-1 | grid-7 harmonic / cm^-1 | harmonic change | grid-7 max total fitted anharm ratio at q_zp |
| --- | ---: | ---: | ---: | ---: |
| H2 | n/a | 4415.45 | n/a | 0.301963 |
| CO | 2213.14 | 2215.44 | +0.104 % | 0.084902 |
| F2 | 1051.45 | 1047.44 | -0.382 % | 0.089964 |
| LiH | 1408.20 | 1407.90 | -0.021 % | 0.173692 |
| HCl | n/a | 2941.09 | n/a | 0.175495 |
| HF | 4086.10 | 4087.17 | +0.026 % | 0.213444 |
| N2 | 2447.89 | 2447.53 | -0.014 % | 0.080145 |
| Cl2 | 246.28 | 541.82 | +120.004 % | 0.070139 |

For CO, F2, LiH, HF, and N2, the harmonic reference changes only modestly when
the level-7 integration grid is used. Cl2 is the clear outlier: the default-grid
Hessian gives a qualitatively wrong harmonic reference for this setup, while the
level-7 value is consistent with the scanned potential and DVR sanity check.
This supports keeping `dft_grid_level = 7` in the PySCF B3LYP validation configs
so metric comparisons are not dominated by an avoidable integration-grid
artifact.


## Four-Case Metric Snapshot

A fresh comparison snapshot with the current metric schema is committed as:

```text
examples/validation_v0_1/harmonic_morse_co_hf_ccpvqz_metrics.csv
```

It contains one row each for:

- analytic harmonic potential;
- analytic Morse potential;
- CO with B3LYP/cc-pVQZ;
- HF with B3LYP/cc-pVQZ.

The molecular rows use the same 51-point probability-grid scan settings as the
standard TOML configs. The analytic rows use the wider 201-point uniform grid
from `scripts/run_potential_validation.py`.

Metric definitions, formulas, and input-vs-derived status are documented in:

```text
docs/metrics_reference.md
```
