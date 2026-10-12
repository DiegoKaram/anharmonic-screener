# Adversarial Validation Review

This document records arguments that a skeptical reviewer could make against
the current validation narrative. Its purpose is to identify claims that need
correction, evidence that needs strengthening, and limitations that should be
stated more precisely.

The current documentation already limits the project to one-dimensional
self-anharmonicity along harmonic normal-mode cuts. That scope is appropriate,
but several claims and validation choices remain vulnerable to criticism.

## 1. The CO basis-set conclusion contradicts the reported table

The CO basis-set table reports these relative spans:

| Quantity | Relative span |
|---|---:|
| Harmonic wavenumber | 0.55% |
| Cubic ratio | 0.29% |
| Quartic ratio | 1.63% |
| RMS anharmonic residual / ZPE | 0.37% |
| Maximum asymmetry | 0.20% |

The documentation states that the screening descriptors are considerably less
sensitive to the basis-set change than the harmonic wavenumber. The quartic
ratio does not support that conclusion: its relative span is approximately
three times the harmonic-wavenumber span.

Comparing an absolute change in `cm^-1` with relative changes in dimensionless
metrics also mixes incompatible sensitivity measures.

### Defensible conclusion

For this CO basis sequence, every displayed dimensionless descriptor varies by
less than 2%. This supports numerical consistency of the workflow, but it does
not establish that every descriptor is less basis-sensitive than the harmonic
wavenumber.

### Affected documentation

- `docs/validation.md`
- `docs/co_basis_set_convergence.md`

## 2. The default polynomial configuration is not quantitatively validated by the Morse test

The published analytic validation runner uses a degree-4 polynomial over a
uniform scan extending to `+-8 q_zp`. In the committed four-case snapshot, the
Morse derivatives obtained from that fit differ from the analytic values by
approximately:

- 25.5% for `k3`;
- 18.2% for `k4`.

The automated Morse coefficient-recovery test uses degree 6 and accepts a 2%
relative error. Therefore, the test validates a different configuration from
the degree-4 primary fit used by the molecular examples.

The numerical convergence script also defaults to degree 6, a uniform grid,
and `+-8 q_zp`, while the molecular configurations generally use degree 4, a
probability grid, and `+-4 q_zp`.

### Reviewer argument

The analytic tests demonstrate that the implementation can recover Morse
behavior under a suitable configuration, but they do not yet demonstrate
quantitative derivative recovery under the documented production settings.

### Relevant files

- `notebooks/potential_validation.ipynb`
- `scripts/run_convergence_study.py`
- `tests/test_morse_oscillator.py`
- `examples/validation_v0_1/harmonic_morse_co_hf_ccpvqz_metrics.csv`

## 3. The documented CO/HF comparison appears cherry-picked

A two-molecule comparison demonstrates an example, not a general ranking
capability. With only two cases, any correctly ordered pair has perfect rank
agreement.

The repository already contains substantially stronger evidence. In the
level-7 B3LYP/cc-pVQZ diatomic dataset, the experimental `x_e` ordering is:

```text
Cl2 < N2 < CO < F2 < LiH < HCl < HF < H2
```

The same strict ordering is produced by four diagnostics:

- cubic ratio;
- total fitted anharmonic ratio;
- RMS anharmonic residual / ZPE;
- maximum asymmetry.

Each has a Spearman rank correlation of 1.0 on the eight cases. The quartic
ratio reverses LiH and HCl and has a Spearman correlation of approximately
0.9762.

### Reviewer argument

Presenting only CO and HF can look like endpoint selection even though the
repository contains a broader result. The full predefined diatomic set should
be the primary ranking evidence, with CO/HF retained as an introductory
example.

### Relevant files

- `docs/validation_plan.md`
- `examples/validation_v0_1/diatomics_dft7.csv`

## 4. “Physically sensible” is not a falsifiable acceptance criterion

The validation goal currently asks whether the metrics behave in physically
sensible ways. That wording does not establish conditions under which the
validation would fail.

Missing acceptance criteria include:

- required rank correlation against an external reference;
- acceptable polynomial-degree sensitivity;
- acceptable polynomial fit residual;
- acceptable basis-set variation;
- stationarity and harmonic-metadata tolerances;
- conditions under which a mode should not be ranked.

### Reviewer argument

Without predefined criteria, an unexpected result can be described as another
interesting diagnostic profile rather than treated as a failed validation.

## 5. The basis comparison changes both the system and its normalization

Each basis-set calculation uses a separately optimized geometry and produces a
different Hessian, zero-point amplitude, and physical scan interval. The
dimensionless metrics are normalized using those changing harmonic quantities.

This is a valid test of the consistency of the complete normalized workflow,
but it is not a controlled test of a fixed PES descriptor under a basis-set
change.

### Reviewer argument

Part of the apparent stability may result from changing the normalization and
scan domain together with the electronic-structure model.

### Possible separation of questions

Two complementary comparisons would be clearer:

1. the current end-to-end comparison, with independently optimized geometries
   and basis-specific `q_zp` values;
2. a controlled comparison using a fixed geometry, coordinate, and physical
   scan interval.

## 6. The H2O example is a behavior demonstration, not external validation

The H2O example shows that the diagnostics capture different features of the
one-dimensional cuts. It does not compare those features with an independent
mode-level truth criterion.

The antisymmetric stretch illustrates the limitation particularly well: it has
an almost vanishing cubic contribution and a small local fitted ratio, while
its experimental fundamental shift is large. Coupling and resonances can
explain why a one-dimensional descriptor should not reproduce that shift, but
that also means the example cannot validate the ranking against spectroscopy.

### Defensible conclusion

H2O demonstrates complementarity, symmetry behavior, and the boundary between
one-dimensional PES descriptors and experimental wavenumber shifts. It should
be described as a behavior or limitation example rather than external
validation.

## 7. Polynomial-degree sensitivity is not negligible

The committed behavior summary reports degree-sweep ranges which, relative to
the degree-4 values, include approximately:

| Case | Cubic sweep range | Quartic sweep range |
|---|---:|---:|
| HF stretch | 17.9% | 15.0% |
| H2O bend | 25.4% | 10.8% |
| H2O symmetric stretch | 8.0% | 6.6% |

The qualitative rankings may remain stable, but these variations are large
enough to affect quantitative interpretation.

### Reviewer argument

The documentation says that higher polynomial degrees are used as stability
checks but does not report the observed stability. Reporting only the primary
degree can hide estimator dependence.

### Relevant file

- `examples/validation_v0_1/behavior_summary.csv`

## 8. Agreement among correlated metrics is not independent confirmation

For approximately Morse-like diatomic potentials, cubicity, asymmetry, total
fitted departure, and scan-wide RMS departure are driven by related features of
the same skewed potential.

Agreement among these metrics is useful, but it should not be presented as
equivalent to several independent validations. The H2O example provides some
evidence that the metrics can separate, but the diatomic ranking alone does not
establish their complementarity.

## 9. Full run provenance is unavailable in a clean clone

The compact summaries used by the validation narrative are committed, but the
underlying `runs_data/` directories are ignored by Git. A reader cannot inspect
the full run artifacts from a clean clone without rerunning the calculations.

### Reviewer argument

The validation report cites evidence that is not distributed with the
repository. Compact committed summaries are useful, but auditable scan data,
configuration snapshots, and provenance should also be available for the main
claims.

## 10. “Intrinsic anharmonicity” needs a precise definition

The dimensionless ratios are evaluated at `q_zp`, which depends on the reduced
mass. The harmonic normal modes and their coordinates also depend on the mass
model and harmonic reference.

The resulting quantities are therefore not properties of the electronic PES
alone. They are mode-, isotope-, coordinate-, and reference-scaled
descriptors.

### Reviewer argument

Calling the result intrinsic anharmonicity without qualification can obscure
its dependence on the chosen harmonic coordinate and isotopic masses.

## Evidence that already strengthens the project

Several parts of the current validation are defensible and should be retained:

- The documentation explicitly excludes coupled-mode, resonance, degeneracy,
  and experimental-fundamental claims.
- Harmonic, quartic, coordinate-rescaling, mode-sign-reversal, and symmetry
  controls test important invariants.
- The full eight-diatomic dataset provides strong rank-order evidence.
- The DVR scan-box limitation is disclosed rather than hidden.
- H2O clearly demonstrates that different diagnostics need not move together.

## Current status of fixes
1. Issue #1 is fully addressed

## Future improvement backlog

The original remediation checklist identified the right work, but did not make
the cost or expected benefit explicit. The estimates below assume one
contributor who already knows the codebase. They include analysis, tests, and
documentation, but not queue time for electronic-structure calculations.

Effort bands are approximate engineering/research time:

- **XS:** less than half a day;
- **S:** one to two days;
- **M:** three to five days;
- **L:** one to two weeks;
- **XL:** more than two weeks or an open-ended research task.

Validation gain is intentionally qualitative. Percentages would imply a
statistical confidence model that does not exist yet:

- **Critical:** removes a contradiction or closes a validity gap in a central
  claim;
- **High:** materially strengthens the evidence supporting a central claim;
- **Medium:** improves interpretation, auditability, or robustness, but does
  not independently validate the screening capability;
- **Low:** useful polish with little effect on the scientific conclusion.

| Priority | Future improvement | Threats addressed | Effort | Validation gain | Why this priority |
|---|---|---:|---:|---:|---|
| P0 | Correct the CO basis-set conclusion everywhere, compare like-for-like relative sensitivities, and state only that the displayed descriptors vary by less than 2% in this sequence. | 1 | XS | Critical | Removes a direct contradiction in the current narrative at negligible cost. |
| P0 | Define versioned pass, fail, and “do not rank” criteria before adding more examples. Cover fit residuals, stationarity, harmonic metadata, degree sensitivity, basis sensitivity, rank correlation, and applicability warnings. | 4 | M | Critical | Without falsifiable thresholds, additional calculations can always be rationalized after the fact. |
| P0 | Benchmark the actual production fit settings against analytic potentials, then either justify the degree-4 probability-grid configuration or change the default. Align the convergence study with that configuration. | 2, 7 | M | Critical | Closes the gap between the configuration that is tested and the configuration used for molecular claims. |
| P0 | Promote the predefined eight-diatomic dataset to the primary ranking result, report Spearman correlation and rank confidence or sensitivity, and retain CO/HF only as an introductory example. | 3 | S | High | Stronger evidence already exists, so this yields a large credibility gain without new calculations. |
| P0 | Reframe H2O as a behavior and limitation example, not external validation, and replace unqualified “intrinsic anharmonicity” with a definition tied to the mode, isotope, coordinate convention, and zero-point scale. | 6, 10 | S | High | Prevents the documentation from claiming more than the method measures. |
| P1 | Report polynomial-degree and scan-window sensitivity beside every primary metric. Add an instability flag when a predefined tolerance is exceeded rather than silently publishing a single value. | 4, 7 | M | High | Turns estimator dependence into visible uncertainty and prevents unstable rankings from looking definitive. |
| P1 | Create a committed, reproducible evidence bundle for each headline result: compact scan data, exact configuration, software versions, units, provenance, and a command that regenerates the tables and figures. | 9 | M | High | Makes the validation auditable from a clean clone and reduces documentation drift. |
| P1 | Add a controlled basis-set experiment at fixed geometry, mode direction, and physical scan interval, alongside the current end-to-end reoptimized comparison. | 5 | L | High | Separates electronic-PES changes from changes in normalization, geometry, and sampled domain. |
| P1 | Group metrics by the physical feature they measure and quantify redundancy only on a larger dataset. Avoid treating agreement among cubicity, asymmetry, and fitted departure as independent votes. | 8 | M | Medium | Improves interpretation now; stronger statistical conclusions still depend on expanding the dataset. |
| P1 | Generate validation tables from machine-readable results and fail CI when committed summaries are stale or required provenance is missing. | 1, 7, 9 | M | Medium | Prevents future mismatches between calculations and prose, but does not add scientific evidence by itself. |
| P2 | Add applicability flags for near-degeneracy, Fermi-like and Darling-Dennison-like relationships, low-frequency large-amplitude motion, and unstable mode identity. Use them to enforce the “do not rank” criteria. | 4, 6 | L | High | Converts known one-dimensional limitations into actionable guardrails rather than caveats readers must remember. |
| P2 | Simplify user-facing harmonic metadata so callers provide either wavenumber plus reduced mass or harmonic curvature plus reduced mass. Derive the third quantity under the documented coordinate convention, retain an optional strict consistency check when all three are supplied, and keep backend-specific `force_const_au` metadata internal. | — | M | Low | Removes redundant input and PySCF-shaped details from external-backend integrations without changing the scientific method. The coordinate-normalization contract must remain explicit. |
| P2 | Expand the molecular benchmark using a predefined, chemically diverse set and at least one held-out evaluation set; include alternative methods or bases where practical. | 3, 6, 8 | XL | Critical | This is the work needed to support a general screening claim rather than a demonstration on selected examples. |
| P2 | Add independent polyatomic references appropriate to one-dimensional cuts, such as high-level frozen-mode potentials or deperturbed mode-level constants, and explicitly exclude resonance-dominated cases from direct ranking. | 6, 8 | XL | High | Supplies external mode-level evidence that the H2O behavior plots cannot provide. |

### Recommended sequence

1. Complete all **P0** items before treating the current validation narrative as
   reliable. These mostly use existing evidence and remove the highest-risk
   claims.
2. Complete the **P1** uncertainty, provenance, and controlled-comparison work
   before publishing quantitative descriptor values as robust.
3. Treat **P2** as the research program required for a broader validated
   screening capability. It should not block an honestly scoped version 0.x.

The priorities are not simply ordered by scientific value. They favor cheap
integrity fixes first, then reproducibility and controlled evidence, and only
then broader studies whose interpretation depends on those foundations.

## Current adversarial conclusion

The existing evidence demonstrates correct numerical plumbing, useful analytic
controls, and promising molecular rank behavior. It does not yet establish a
general validated screening capability, and the basis-set stability claim must
be corrected before the validation narrative is treated as reliable.
