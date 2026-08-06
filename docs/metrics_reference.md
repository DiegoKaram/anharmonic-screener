# Metric Reference

This document defines the quantities shown in generated `report.md` files and
summary CSVs. The project measures how far each one-dimensional normal-mode
potential-energy cut departs from the harmonic quadratic reference. It does not
compute coupled-mode anharmonic corrections or claim experimental fundamental
wavenumber prediction.

## Input Quantities

These quantities are inputs to the metric layer. They come from the run config
or from the upstream electronic-structure/scan workflow.

| Quantity | Source | Meaning |
| --- | --- | --- |
| `q_bohr` | scan input | Normal-coordinate displacement values in bohr. |
| `relative_energies_hartree` | scan input | Energy values along the scan, relative to the reference geometry, in Hartree. |
| `k_harm_hartree_per_bohr2` | harmonic metadata input | Harmonic reference curvature along the scanned coordinate. |
| `reduced_mass_amu` | harmonic metadata input | Reduced mass associated with the normal coordinate. |
| `harmonic_wavenumber_cm` | harmonic metadata input | Harmonic reference wavenumber supplied by the upstream harmonic analysis. |
| `poly_degree` | config input | Polynomial degree used to fit the sampled potential. |
| `poly_degree_sweep` | config input | Polynomial degrees used to check fit-degree stability. |
| `run_dvr` | config input | Whether to run the one-dimensional finite-difference DVR sanity check. |
| `dvr_grid_points` | config input | Number of grid points for the DVR sanity check. |
| settings tables | config inputs | Molecule, backend, basis, scan grid, output, and debug settings. |

The `Harmonic Mode References` table in a report shows upstream harmonic
metadata. It is context for the diagnostics, not a result of the anharmonicity
metric calculation.

## Shared Definitions

The sampled potential is fitted with a polynomial in the normalized coordinate:

```text
x = q / q_zp
E_fit(x) = a0 + a1 x + a2 x^2 + a3 x^3 + a4 x^4 + ...
```

The fitted coefficients are converted back to derivatives with respect to
`q` before metrics are calculated:

```text
c_n = a_n / q_zp^n
E_fit(q) = c0 + c1 q + c2 q^2 + c3 q^3 + c4 q^4 + ...
```

Normalizing the fit coordinate improves polynomial conditioning without
changing the physical units of the reported derivatives. For the default
fourth-degree primary fit, the fitted derivatives at `q = 0` are:

```text
k2_fit = 2 c2
k3_fit = 6 c3
k4_fit = 24 c4
```

The harmonic reference potential is:

```text
E_harm(q) = 0.5 * k_harm * q^2
```

The harmonic zero-point amplitude is:

```text
q_zp = 1 / sqrt(2 * sqrt(mu * k_harm))
```

where `mu` is converted from amu to electron masses and `k_harm` is in
`Eh / bohr^2`.

The harmonic zero-point energy used for dimensionless normalization is:

```text
ZPE = 0.5 * harmonic_wavenumber_cm / HARTREE_TO_CM
```

The local curvature of the fitted polynomial is:

```text
k_fit(q) = k2_fit + k3_fit * q + 0.5 * k4_fit * q^2
```

## Harmonic Reference Vs Fitted Curvature

### `harmonic_wavenumber_cm`

Input. The harmonic reference wavenumber supplied with the mode metadata. In a
PySCF run this comes from the harmonic analysis result. It is used as the
baseline for several relative diagnostics.

### `computed_harmonic_wavenumber_cm`

Derived health-check value. This recomputes the harmonic reference wavenumber
from `k_harm_hartree_per_bohr2` and `reduced_mass_amu`:

```text
computed_harmonic_wavenumber_cm = wavenumber(k_harm, reduced_mass)
```

It should agree with the supplied `harmonic_wavenumber_cm`.

### `harmonic_metadata_relative_difference`

Derived health check. Measures whether the supplied harmonic wavenumber is
consistent with the supplied force constant and reduced mass:

```text
abs(computed_harmonic_wavenumber_cm - harmonic_wavenumber_cm)
/ abs(harmonic_wavenumber_cm)
```

The code raises an error if this exceeds the configured internal tolerance.

### `k_harm_hartree_per_bohr2`

Input. The harmonic reference curvature along the one-dimensional normal-mode
cut. It defines the quadratic reference potential used by the residual metrics.

### `k2_fit_hartree_per_bohr2`

Derived from the polynomial fit. This is the fitted curvature at the reference
geometry:

```text
k2_fit = 2 c2
```

It is useful for detecting whether the scanned PES curvature matches the
harmonic metadata.

### `fit_wavenumber_cm`

Derived from `k2_fit_hartree_per_bohr2` and the input reduced mass:

```text
fit_wavenumber_cm = wavenumber(k2_fit, reduced_mass)
```

This is not a predicted fundamental. It is the harmonic wavenumber implied by
the fitted curvature of the sampled potential near `q = 0`.

### `fit_frequency_shift_fraction`

Derived. Despite the historical key name, this is a wavenumber-relative
curvature diagnostic:

```text
(fit_wavenumber_cm - harmonic_wavenumber_cm) / harmonic_wavenumber_cm
```

It is kept for CSV/API compatibility.

### `fit_frequency_shift_percent`

Derived. The previous fraction expressed as a percent:

```text
100 * fit_frequency_shift_fraction
```

Large values indicate disagreement between the fitted scan curvature and the
harmonic reference curvature.

### `fit_k_shift_fraction`

Derived. Relative change in fitted curvature:

```text
(k2_fit - k_harm) / k_harm
```

This directly compares curvatures, avoiding the square-root conversion to
wavenumber.

### `fit_k_shift_percent`

Derived. The previous fraction expressed as a percent:

```text
100 * fit_k_shift_fraction
```

## Polynomial Shape Diagnostics

### `gradient_fit_hartree_per_bohr`

Derived from the polynomial fit:

```text
gradient_fit = c1
```

For a scan centered at a stationary reference geometry this should be close to
zero.

### `gradient_ratio_zp`

Derived health check. Measures the fitted slope at `q = 0` on the zero-point
energy scale:

```text
abs(c1) * q_zp / ZPE
```

Large values indicate that the fitted scan has a meaningful linear component,
which can come from incomplete geometry optimization, noisy energies, an
inconsistent reference energy, or a bad normal-coordinate handoff.

### `q_zp_bohr`

Derived from the harmonic reference curvature and reduced mass. This is the
harmonic zero-point displacement scale used to normalize the cubic and quartic
diagnostics.

### `scan_half_width_over_qzp`

Derived scan coverage check:

```text
max(abs(min(q_bohr)), abs(max(q_bohr))) / q_zp
```

It reports how wide the scan is relative to the harmonic zero-point amplitude.

### `k3_fit_hartree_per_bohr3`

Derived from the polynomial fit:

```text
k3_fit = 6 c3
```

This is the fitted cubic derivative at `q = 0`. Its sign depends on normal-mode
orientation, so cross-run comparisons should usually use magnitude-derived
diagnostics.

### `k4_fit_hartree_per_bohr4`

Derived from the polynomial fit:

```text
k4_fit = 24 c4
```

This is the fitted quartic derivative at `q = 0`.

### `cubic_ratio_zp`

Derived dimensionless shape metric:

```text
abs(k3_fit * q_zp / (3 * k2_fit))
```

It estimates the relative cubic contribution at the harmonic zero-point
amplitude. Larger values indicate stronger asymmetric departure from a perfect
quadratic potential.

### `quartic_ratio_zp`

Derived dimensionless shape metric:

```text
abs(k4_fit * q_zp^2 / (12 * k2_fit))
```

It estimates the relative quartic contribution at the harmonic zero-point
amplitude.

### `rms_anharm_hartree`

Derived residual metric. First compute pointwise residuals against the harmonic
quadratic reference:

```text
delta_i = E_rel(q_i) - 0.5 * k_harm * q_i^2
```

Then compute:

```text
sqrt(mean(delta_i^2))
```

This is a sample-level PES residual, not a thermodynamic or spectroscopic
observable.

### `rms_anharm_cm`

Derived. The same RMS residual converted from Hartree to `cm^-1`:

```text
rms_anharm_hartree * HARTREE_TO_CM
```

### `rms_anharm_over_zpe`

Derived dimensionless residual:

```text
rms_anharm_hartree / ZPE
```

This makes the RMS PES-harmonic residual easier to compare across modes with
different energy scales.

### `rms_anharm_over_scan_span`

Derived dimensionless residual:

```text
rms_anharm_hartree / (max(E_rel) - min(E_rel))
```

The denominator is floored internally to avoid division by zero.

### `poly_fit_rms_residual_hartree`

Derived fit-health metric. First evaluate the fitted polynomial at every scan
point, then compute:

```text
sqrt(mean((E_rel(q_i) - E_fit(q_i))^2))
```

This is different from `rms_anharm_hartree`. A large harmonic residual can be a
real anharmonic signal; a large polynomial fit residual means the chosen
polynomial degree and scan window are not representing the sampled PES well.

### `poly_fit_rms_residual_cm`

Derived. The same polynomial fit residual converted from Hartree to `cm^-1`:

```text
poly_fit_rms_residual_hartree * HARTREE_TO_CM
```

### `poly_fit_rms_residual_over_scan_span`

Derived dimensionless fit-health metric:

```text
poly_fit_rms_residual_hartree / (max(E_rel) - min(E_rel))
```

The denominator is floored internally to avoid division by zero.

### `softening_plus_zp`

Derived local-curvature diagnostic:

```text
(k_fit(+q_zp) - k2_fit) / k2_fit
```

Negative values indicate lower fitted curvature at `+q_zp`; positive values
indicate higher fitted curvature.

### `softening_minus_zp`

Derived local-curvature diagnostic:

```text
(k_fit(-q_zp) - k2_fit) / k2_fit
```

Comparing this with `softening_plus_zp` highlights directional asymmetry in
the fitted potential.

### `softening_avg_zp`

Derived average local-curvature drift:

```text
((k_fit(+q_zp) + k_fit(-q_zp)) / 2 - k2_fit) / k2_fit
```

This emphasizes even-order curvature drift around the reference geometry.

### `asymmetry_mean`

Derived from paired scan points. For each positive sampled displacement `q`,
the code finds the nearest `+q` and `-q` energies and computes:

```text
abs(E(+q) - E(-q)) / max(abs(E(+q)), abs(E(-q)), eps)
```

`asymmetry_mean` is the mean over all positive scan points.

### `asymmetry_max`

Derived from the same paired-displacement values as `asymmetry_mean`.
`asymmetry_max` is the largest paired asymmetry observed on the sampled grid.

## Polynomial Degree Stability

The primary metrics are calculated from `poly_degree`. The degree-sweep metrics
repeat the polynomial fit for each degree in `poly_degree_sweep`, using the same
normalized coordinate `x = q / q_zp`, and summarize how stable selected
diagnostics are across that set.

The full per-degree table is stored in raw `analysis.json` as:

```text
poly_degree_sweep_results[degree][metric_key]
```

The Markdown report and summary CSV expose compact scalar summaries.

### `cubic_ratio_zp_sweep_min`

Derived from the per-degree sweep. Minimum `cubic_ratio_zp` over all requested
fit degrees.

### `cubic_ratio_zp_sweep_max`

Derived from the per-degree sweep. Maximum `cubic_ratio_zp` over all requested
fit degrees.

### `cubic_ratio_zp_sweep_range`

Derived fit-degree stability metric:

```text
cubic_ratio_zp_sweep_max - cubic_ratio_zp_sweep_min
```

Large values mean the apparent cubic contribution is sensitive to polynomial
degree.

### `quartic_ratio_zp_sweep_min`

Derived from the per-degree sweep. Minimum `quartic_ratio_zp` over all
requested fit degrees.

### `quartic_ratio_zp_sweep_max`

Derived from the per-degree sweep. Maximum `quartic_ratio_zp` over all
requested fit degrees.

### `quartic_ratio_zp_sweep_range`

Derived fit-degree stability metric:

```text
quartic_ratio_zp_sweep_max - quartic_ratio_zp_sweep_min
```

Large values mean the apparent quartic contribution is sensitive to polynomial
degree. This is especially important when higher-order PES terms leak into a
low-order quartic fit.

### `rms_anharm_over_zpe_sweep_min`

Derived from the per-degree sweep. Minimum `rms_anharm_over_zpe` over all
requested fit degrees.

### `rms_anharm_over_zpe_sweep_max`

Derived from the per-degree sweep. Maximum `rms_anharm_over_zpe` over all
requested fit degrees.

### `rms_anharm_over_zpe_sweep_range`

Derived fit-degree stability metric:

```text
rms_anharm_over_zpe_sweep_max - rms_anharm_over_zpe_sweep_min
```

For the current implementation this range is expected to be zero because the
RMS PES-harmonic residual is computed directly from sampled points and the
harmonic reference, not from the polynomial fit. It is reported to make that
invariance visible.

### `fit_k_shift_percent_sweep_min`

Derived from the per-degree sweep. Minimum fitted-curvature delta, in percent,
over all requested fit degrees.

### `fit_k_shift_percent_sweep_max`

Derived from the per-degree sweep. Maximum fitted-curvature delta, in percent,
over all requested fit degrees.

### `fit_k_shift_percent_sweep_range`

Derived fit-degree stability metric:

```text
fit_k_shift_percent_sweep_max - fit_k_shift_percent_sweep_min
```

Large values indicate that the curvature inferred at `q = 0` is degree
sensitive.

### `gradient_ratio_zp_sweep_min`

Derived from the per-degree sweep. Minimum stationarity ratio over all
requested fit degrees.

### `gradient_ratio_zp_sweep_max`

Derived from the per-degree sweep. Maximum stationarity ratio over all
requested fit degrees.

### `gradient_ratio_zp_sweep_range`

Derived fit-degree stability metric:

```text
gradient_ratio_zp_sweep_max - gradient_ratio_zp_sweep_min
```

Large values mean the fitted slope at the reference geometry is sensitive to
polynomial degree.

## 1D DVR Sanity Checks

The DVR calculation is a finite-difference one-dimensional sanity check on the
same sampled potential. The code interpolates the sampled energies onto a
uniform grid, subtracts the minimum of that interpolated potential, solves the
one-dimensional Schrodinger problem with the supplied reduced mass, and reports
the lowest spacings.

These quantities are useful for detecting obviously problematic scan boxes or
strong qualitative anharmonicity. They should not be read as final predicted
fundamentals.

### `dvr_fundamental_cm`

Derived DVR spacing:

```text
(DVR_level_1 - DVR_level_0) * HARTREE_TO_CM
```

The name is historical. In reports it is labeled `1D DVR first spacing`.

### `dvr_shift_cm`

Derived DVR sanity-check delta:

```text
dvr_fundamental_cm - harmonic_wavenumber_cm
```

This compares the first 1D DVR spacing on the finite scan box with the
harmonic reference wavenumber.

### `dvr_spacing_drop_cm`

Derived DVR spacing pattern:

```text
((DVR_level_1 - DVR_level_0) - (DVR_level_2 - DVR_level_1)) * HARTREE_TO_CM
```

Positive values mean the second spacing is smaller than the first on this
one-dimensional finite-box potential.

### `dvr_edge_probability_e0`

Derived DVR box-quality check. For the DVR ground-state eigenvector, the code
sums probability in the first and last 5 percent of the interior finite-
difference grid. Large values indicate that the scan box may be too narrow for
the DVR result.

### `dvr_edge_probability_e1`

Derived DVR box-quality check for the first excited DVR eigenvector, computed
with the same edge-probability rule as `dvr_edge_probability_e0`.

## Report Grouping

Report rows labeled `main` are the compact diagnostics intended for quick
screening. Rows labeled `info` are supporting quantities or provenance checks.
Both are derived from the same input data unless explicitly marked as input in
this document.
