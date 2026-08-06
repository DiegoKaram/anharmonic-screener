# CO Basis-Set Convergence Note

Date: 2026-07-24

This note records a small molecular validation check for the CO stretch using
the current PySCF development runner. **The goal is not to prove that the method
predicts experimental frequencies**, but to check whether the screening
metrics and harmonic reference behave consistently as the orbital basis is
expanded.

## Calculation Setup

- Molecule: CO
- Electronic method: B3LYP
- Geometry: optimized by the runner for each basis
- Basis sequence: cc-pVDZ, cc-pVTZ, cc-pVQZ
- Scan grid: probability grid, 51 points, `nsigma = 4.0`
- Metrics: fourth-degree polynomial fit plus finite-difference 1D DVR

Source run artifacts used to make this note. These generated files are local
provenance and are not expected to be committed because `runs_data/` is ignored:

- `runs_data/20260723-163745_co-b3lyp-ccpvdz_9b954b56b5/analysis.json`
- `runs_data/20260723-171451_co-b3lyp-ccpvtz_a7d73be527/analysis.json`
- `runs_data/20260723-181334_co-b3lyp-ccpvqz_8e8b7f088e/analysis.json`

The NIST Chemistry WebBook lists the ground-state CO spectroscopic harmonic
constant as `omega_e = 2169.81358 cm^-1` and `omega_e x_e = 13.28831 cm^-1`.
Those constants are a reference point for interpretation, not an optimization
target for this screening code.

Reference: NIST Chemistry WebBook, SRD 69, Carbon monoxide:
https://webbook.nist.gov/cgi/cbook.cgi?ID=C630080&Units=SI

## Results

| basis | harmonic wavenumber / cm^-1 | error vs NIST omega_e / cm^-1 | harmonic k / Eh bohr^-2 | cubic ratio at q_zp | quartic ratio at q_zp | RMS anharm / ZPE | max asymmetry |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cc-pVDZ | 2201.07 | +31.26 | 2.463882 | 0.080850 | 0.004034 | 0.528174 | 0.464664 |
| cc-pVTZ | 2211.37 | +41.56 | 2.486992 | 0.080736 | 0.003969 | 0.527844 | 0.464642 |
| cc-pVQZ | 2213.14 | +43.33 | 2.490975 | 0.080972 | 0.003980 | 0.529822 | 0.465588 |

The harmonic wavenumber and force constant increase from cc-pVDZ to cc-pVTZ and
then change only slightly from cc-pVTZ to cc-pVQZ. This is consistent with
basis-set convergence toward the B3LYP limit. In this sequence, the converged
B3LYP harmonic wavenumber is above the NIST `omega_e` value, so the smaller
cc-pVDZ result is closer to experiment by error cancellation rather than by
clear superiority of the smaller basis.

The dimensionless anharmonicity diagnostics are much more stable than the
absolute harmonic wavenumber across this basis sequence. That supports the
current validation claim: these metrics can be used to screen intrinsic
one-dimensional anharmonicity even when absolute harmonic wavenumbers retain
method-level bias.

## Interpretation Caveats

- The sign of fitted odd-order coefficients is not comparable across runs until
  normal-mode orientation is canonicalized. The absolute cubic ratio is the
  relevant quantity in this table.
- The current DVR result uses the same finite scan box as the metric scan
  (`+-4 q_zp`). For Morse-like potentials this box can bias the fundamental
  spacing, so DVR shifts should be treated as a qualitative sanity check until
  wider scan boxes are validated.
- Agreement with NIST is limited by the electronic method, basis, geometry,
  harmonic approximation, and one-dimensional scan model. This project is not
  currently claiming experimental fundamental-frequency prediction.
