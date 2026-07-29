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

| basis | harmonic freq / cm^-1 | error vs NIST omega_e / cm^-1 | cubic ratio at q_zp | quartic ratio at q_zp | RMS anharm / ZPE | max asymmetry |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| cc-pVDZ | 2201.07 | +31.26 | 0.080850 | 0.004034 | 0.528174 | 0.464664 |
| cc-pVTZ | 2211.37 | +41.56 | 0.080736 | 0.003969 | 0.527844 | 0.464642 |
| cc-pVQZ | 2213.14 | +43.33 | 0.080972 | 0.003980 | 0.529822 | 0.465588 |

The harmonic frequency shifts with basis size, but the dimensionless
anharmonicity diagnostics stay nearly unchanged. That is the useful signal for
this project: the one-dimensional screening metrics are more stable across
this basis sequence than the absolute harmonic frequency.

More detail, provenance paths, and caveats are in:

```text
docs/co_basis_set_convergence.md
```

## Current Scope

This validation covers one-dimensional cuts along harmonic normal modes. It
does not include mode coupling, resonances, degenerate-mode treatment, or
experimental fundamental-frequency prediction.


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
