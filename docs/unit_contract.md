# Unit Contract

This project uses a one-dimensional normal-coordinate scan convention.

| Quantity | Meaning | Unit |
| --- | --- | --- |
| Cartesian coordinates | Supplied molecular geometry | bohr internally |
| Mode vector | Euclidean-normalized Cartesian displacement direction | dimensionless |
| `q` | Displacement magnitude along the mode vector | bohr |
| Reduced mass `mu` | Kinetic mass associated with `q` | amu |
| `k2` | `d2V/dq2` | Eh / bohr^2 |
| `k3` | `d3V/dq3` | Eh / bohr^3 |
| `k4` | `d4V/dq4` | Eh / bohr^4 |
| DVR mass | Reduced mass converted to electron masses | me |
| DVR levels | Eigenvalues of the one-dimensional Hamiltonian | Eh |
| Reported wavenumbers | Spectroscopic wavenumbers | cm^-1 |

The harmonic zero-point width is:

```text
q_zp = 1 / sqrt(2 * sqrt(mu * k))
```

where `mu` is converted to electron masses and `k` is in `Eh / bohr^2`.

The dimensionless cubic and quartic diagnostics are:

```text
cubic_ratio_zp   = |k3 * q_zp / (3 * k2)|
quartic_ratio_zp = |k4 * q_zp^2 / (12 * k2)|
```

These ratios are preferred over raw `k3` and `k4` for cross-coordinate or
cross-molecule comparison.

Polynomial fits are performed in the normalized coordinate `x = q / q_zp` for
conditioning, then coefficients are converted back to derivatives with respect
to `q` before `k2`, `k3`, `k4`, and the dimensionless ratios are reported.

PySCF is currently used only by `scripts/run_screen.py` to generate development
scan data. The package-level numerical functions should be independent of how
the geometry, normal modes, energies, force constants, and reduced masses were
obtained.

Normal-mode eigenvectors can be multiplied by `-1` without changing the
physical mode. Under that sign reversal, odd fitted derivatives such as `k3`
change sign. Magnitude-derived metrics such as `cubic_ratio_zp`, quartic
metrics, RMS residuals, and DVR spacings are the intended quantities for
cross-run screening unless a canonical mode orientation has been defined.
