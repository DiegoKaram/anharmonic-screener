# Validation

The current goal is relatively simple:

> Check whether the screener detects and ranks one-dimensional self-anharmonicity along harmonic normal-mode cuts in physically sensible ways.

It does **not** yet validate coupled anharmonicity, resonances, degenerate-mode treatment, or full experimental fundamental frequencies.

Polynomial fits are performed in the normalized coordinate `q / q_zp`, and the
coefficients are converted back to derivatives with respect to `q`. Reports can
also include a polynomial-degree sweep to show whether the cubic and quartic
diagnostics remain stable when higher-degree terms are allowed.

## 1. Analytic potentials

The most basic validation is to ensure that the perfectly our metrics behave as we want when used over a harmonic potential:

To reproduce this, just run:

```bash
uv run --group dev jupyter lab notebooks/potential_validation.ipynb
```

This evaluates the same analysis code on known one-dimensional harmonic and Morse potentials.

The harmonic case provides a controlled nearly ideal quadratic reference, while the Morse potential provides a simple anharmonic potential with known qualitative behavior.

This test answers a basic question before introducing electronic-structure calculations:

> Do the metrics behave sensibly when the assigned potential is already known?

Outputs are written to:

```text
runs_data/potential_validation/
```

### Committed four-case snapshot

A comparison snapshot using the current metric schema is committed as:

```text
examples/validation_v0_1/harmonic_morse_co_hf_ccpvqz_metrics.csv
```

It contains one row each for the analytic harmonic and Morse potentials and for
CO and HF at B3LYP/cc-pVQZ. The molecular rows use the 51-point probability-grid
settings from the standard TOML configurations. The analytic rows use the wider
201-point uniform grid from `notebooks/potential_validation.ipynb`.

---

## 2. CO: sensitivity to the basis set

CO is used as the first molecular baseline because it has only one vibrational mode and therefore gives a particularly clean one-dimensional test case.

The same B3LYP calculation was repeated across the cc-pVXZ basis-set sequence:

| Basis | Harmonic wavenumber (cm⁻¹) | Cubic ratio | Quartic ratio | RMS anharm./ZPE | Max asymmetry |
|---|---:|---:|---:|---:|---:|
| cc-pVDZ | 2201.07 | 0.080850 | 0.004034 | 0.528174 | 0.464664 |
| cc-pVTZ | 2211.37 | 0.080736 | 0.003969 | 0.527844 | 0.464642 |
| cc-pVQZ | 2213.14 | 0.080972 | 0.003980 | 0.529822 | 0.465588 |
| **Relative span** | **0.55%** | **0.29%** | **1.63%** | **0.37%** | **0.20%** |

For this CO stretch, the dimensionless anharmonicity diagnostics vary by less than 2% across the three basis sets. Some vary less than the harmonic wavenumber, while the quartic ratio varies more (1.63% versus 0.55%). This supports numerical consistency for this CO sequence, not a general claim that the descriptors are less basis-sensitive.

Relative to the NIST spectroscopic harmonic constant
`omega_e = 2169.81358 cm^-1`, the calculated harmonic wavenumbers differ by
`+31.26`, `+41.56`, and `+43.33 cm^-1`, respectively. These values provide
context rather than an optimization target for the screener.

The committed data can be found in:

```text
examples/validation_v0_1/co_basis_set_convergence.csv
```

---

## 3. CO vs HF: how our metrics work for different diatomic molecules

A more interesting test is whether the screener distinguishes two real molecules with different known anharmonic behavior.

CO and HF are convenient because both are diatomic, so mode coupling does not enter the comparison.

Experimental spectroscopic constants compiled by Irikura give

```text
x_e = (ω_e x_e) / ω_e
```

of approximately:

```text
CO : 0.00612
HF : 0.02173
```

so HF has roughly 3.5 times larger relative first anharmonicity by this spectroscopic measure.

Source:

[Irikura, Experimental Vibrational Zero-Point Energies: Diatomic Molecules](https://www.nist.gov/system/files/documents/srd/jpcrd362007389p.pdf)

The screener also assigns larger anharmonicity descriptors to the HF stretch than to the CO stretch.

This is **not** a claim that the polynomial metrics are equivalent to the spectroscopic constant \(x_e\). They are different quantities. The comparison is used only as a qualitative check that the ranking agrees with an independently known physical trend.

### Why not just fit a Morse potential?

For diatomic molecules such as CO and HF, fitting a Morse potential would be both natural and simple.

The reason this package uses a local polynomial expansion is that the intended application is not restricted to diatomic bond-stretch coordinates. A generic normal coordinate in a polyatomic molecule does not, in general, have a Morse functional form.

The polynomial is therefore used as a local numerical description of the potential rather than as a global physical model.

Higher polynomial degrees are mainly used as fit-stability checks.

---

## 4. Eight-diatomic ranking

The CO/HF comparison can be extended to the predefined closed-shell diatomic
set using the same level-7 B3LYP/cc-pVQZ calculations. The experimental
reference is the dimensionless spectroscopic constant

```text
x_e = (ω_e x_e) / ω_e
```

The `ω_e` and `ω_e x_e` values come from Table 1 of
[Irikura, *Experimental Vibrational Zero-Point Energies: Diatomic Molecules*](https://www.nist.gov/system/files/documents/srd/jpcrd362007389p.pdf).
The displayed `x_e` values are their ratios. From least to most anharmonic, the
experimental ordering is:

```text
Cl2 < N2 < CO < F2 < LiH < HCl < HF < H2
```

| Molecule | Experimental `x_e` |
|---|---:|
| Cl2 | 0.00481334 |
| N2 | 0.00607317 |
| CO | 0.00612420 |
| F2 | 0.01234785 |
| LiH | 0.01648377 |
| HCl | 0.01765339 |
| HF | 0.02173389 |
| H2 | 0.02756876 |

The screening metrics show the following Spearman rank correlations with that
reference ordering:

| Diagnostic | Spearman `rho` | Ranking result |
|---|---:|---|
| Cubic ratio | 1.0000 | Exact reference order |
| Quartic ratio | 0.9762 | LiH and HCl are reversed |
| Maximum total fitted ratio | 1.0000 | Exact reference order |
| RMS anharmonic residual / ZPE | 1.0000 | Exact reference order |
| Maximum asymmetry | 1.0000 | Exact reference order |

The metric values used for this comparison are committed in
`examples/validation_v0_1/diatomics_dft7.csv`. This is strong rank agreement on
a small predefined dataset, not evidence that the five diagnostics provide five
independent confirmations: several respond to related features of the same
one-dimensional potential.

---

## 5. H₂O: looking at several modes in the same molecule

H₂O is the first small polyatomic example.

Unlike CO and HF, it provides several normal modes within the same electronic structure and molecular environment.

Run:

```bash
uv run --group dev jupyter lab notebooks/behavior_examples.ipynb
```

The example compares the three H₂O modes and shows that the different diagnostics do not necessarily change together.

A mode can, for example, show stronger asymmetry without producing the largest quartic contribution.

This is one reason the current package reports several descriptors instead of collapsing everything into one number.

The same notebook also reproduces the CO/HF comparison from committed scan data.

The generated summary is committed as:

```text
examples/validation_v0_1/behavior_summary.csv
```

![CO PES comparison](../examples/validation_v0_1/co_pes_comparison.png)

![HF PES comparison](../examples/validation_v0_1/hf_pes_comparison.png)

![H2O local metric profile](../examples/validation_v0_1/h2o_local_metric_profile.png)

![H2O overall PES departure](../examples/validation_v0_1/h2o_overall_pes_departure.png)

CO and HF provide a weak-versus-strong self-anharmonicity comparison: all four
displayed PES-shape diagnostics are larger for HF. H2O demonstrates why the
diagnostics are complementary. The symmetric stretch has the largest combined
local and scan-wide departure, while the antisymmetric stretch has a
symmetry-forbidden cubic contribution but nonzero quartic and scan-wide
departures.

The rounded experimental harmonic and fundamental values used for context come
from the NIST CCCBDB pages for
[CO](https://cccbdb.nist.gov/exp2x.asp?casno=630080&charge=0),
[HF](https://cccbdb.nist.gov/exp2x.asp?casno=7664393&charge=0), and
[H2O](https://cccbdb.nist.gov/exp2x.asp?casno=7732185&charge=0).
They are not fit targets.

DVR-derived wavenumber shifts are currently excluded from this particular comparison because they require an independently converged scan extent before they can be interpreted reliably.

---

## 6. Diatomic DFT grid sensitivity

Cl2 showed a large PySCF/B3LYP Hessian sensitivity to the default DFT
integration grid, so the closed-shell diatomic validation cases were rerun with
`dft_grid_level = 7` and cc-pVQZ. This check isolates a backend numerical
setting from the one-dimensional anharmonicity metrics themselves.

| Molecule | Default-grid harmonic wavenumber (cm^-1) | Grid-7 harmonic wavenumber (cm^-1) | Harmonic change | Grid-7 max total fitted anharm. ratio at `q_zp` |
|---|---:|---:|---:|---:|
| H2 | n/a | 4415.45 | n/a | 0.301963 |
| CO | 2213.14 | 2215.44 | +0.104% | 0.084902 |
| F2 | 1051.45 | 1047.44 | -0.382% | 0.089964 |
| LiH | 1408.20 | 1407.90 | -0.021% | 0.173692 |
| HCl | n/a | 2941.09 | n/a | 0.175495 |
| HF | 4086.10 | 4087.17 | +0.026% | 0.213444 |
| N2 | 2447.89 | 2447.53 | -0.014% | 0.080145 |
| Cl2 | 246.28 | 541.82 | +120.004% | 0.070139 |

For CO, F2, LiH, HF, and N2, the harmonic reference changes only modestly with
the level-7 grid. Cl2 is the clear outlier: the default-grid Hessian gives a
qualitatively wrong harmonic reference for this setup, while the level-7 value
is consistent with the scanned potential and DVR sanity check. The committed
summaries are `examples/validation_v0_1/diatomics.csv` and
`examples/validation_v0_1/diatomics_dft7.csv`.

---

## Why these molecules?

The current examples were chosen to add complexity gradually.

| Molecule | Why it is included |
|---|---|
| **CO** | Simplest molecular baseline: one vibrational coordinate, useful for basis-set and numerical-stability checks. |
| **HF** | Another one-mode system, but with substantially larger known relative spectroscopic anharmonicity than CO. This provides a simple physical ranking test. |
| **Cl₂, N₂, F₂, LiH, HCl, and H₂** | Extend the CO/HF comparison into a predefined closed-shell diatomic ranking set. |
| **H₂O** | Small polyatomic molecule with several distinct modes, useful for seeing how the different metrics behave within the same molecule. |
| **CO₂** | Small polyatomic development case with several types of normal modes. It is currently used to exercise the molecular workflow rather than to claim validated treatment of degenerate modes or mode coupling. |

Larger and more strongly coupled molecules are intended as later validation stages.
