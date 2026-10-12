# Anharmonic Screener

A small Python package for screening **one-dimensional vibrational anharmonicity along harmonic normal modes**.

The main question it tries to answer is:

> Given a harmonic normal mode and an energy scan along that mode, how strongly does the potential depart from a harmonic one?

The goal is not to predict experimental fundamental frequencies or replace methods such as VPT2 or VCI. Instead, the package provides a simple first-pass description of the **intrinsic anharmonicity of individual normal-mode cuts**.

Geometry optimization, Hessian calculations, normal modes, and electronic energies can come from any external workflow. The package only needs the harmonic information for a mode and the corresponding one-dimensional energy scan.

PySCF-based scripts are included as a convenient reference workflow, but PySCF is not part of the core package.

Coupling between modes, resonances, and degenerate-mode treatment are outside the current scope.

---

## Why this project?

A harmonic calculation gives a useful local description of molecular vibrations, but real potential-energy surfaces are not perfectly quadratic.

For some applications, the immediate question is not yet

> "What is the fully anharmonic vibrational spectrum?"

but rather

> "Which modes already show significant non-harmonic behavior when displaced along their own normal coordinate?"

This project explores simple numerical descriptors for that narrower question.

The current metrics look at different features of the one-dimensional potential, including cubic and quartic contributions, asymmetry, and the overall departure from the harmonic reference.

They are intentionally kept as a **profile of different diagnostics**, rather than being combined into a single universal "anharmonicity score".

---

## Quick start

If you just want to see what it can do, without having to regenerate an energy scan from another program (a backend), the easiest example to start with is:

```bash
uv run --group dev jupyter lab notebooks/hardcoded_scan_example.ipynb
```

This notebook does not require PySCF. It contains a hardcoded normal-mode scan and shows the minimum information expected by the screener step by step.

In practice, your own electronic-structure workflow would replace those hardcoded values.

The central input object is `ModeScanData`:

```python
ModeScanData(
    mode_index=0,
    q_bohr=q_grid,
    energies_hartree=absolute_energies,
    relative_energies_hartree=relative_energies,
    k_harm_hartree_per_bohr2=k_harm,
    reduced_mass_amu=reduced_mass,
    harmonic_wavenumber_cm=harmonic_wavenumber,
)
```

A single mode can then be analyzed with:

```python
from anharmonic_screener.metrics import analyze_mode_scan
from anharmonic_screener.models import MetricOptions

metrics = analyze_mode_scan(
    mode_scan_data,
    MetricOptions(poly_degree=4, run_dvr=True),
)
```

The coordinate and unit conventions are documented in:

```text
docs/unit_contract.md
```

---

## Examples

The repository includes guided notebooks, backend-free examples, a PySCF reference workflow, analytic validation tools, and numerical-convergence scripts.

See [Examples](docs/example_scripts.md) for more info.

---

# Validation

Validation is being built in stages, from analytic potentials to molecular comparisons. The current claim is deliberately limited to detecting and ranking one-dimensional self-anharmonicity along harmonic normal-mode cuts.

See [Validation](docs/validation.md) for the validation strategy, current results, and scope limitations.

---

# Using another electronic-structure backend

The package does not require energies to come from PySCF.

A different workflow only needs to provide, for each mode:

1. the harmonic wavenumber,
2. the reduced mass,
3. the harmonic force constant,
4. the normal-coordinate displacement grid,
5. the electronic energy at each displacement.

Those values are converted into `ModeScanData` and passed to the metric layer.

The backend-free example shows this handoff directly:

```bash
uv run --group dev jupyter lab notebooks/hardcoded_scan_example.ipynb
```

This makes it possible to connect the screener to outputs from packages such as ASE, ORCA, Gaussian, Psi4, or custom electronic-structure workflows without changing the metric implementation.

---

# Tests

Run:

```bash
uv run --with pytest python -m pytest
```

The automated tests intentionally avoid PySCF.

Their purpose is to test the screener itself without mixing failures or numerical changes from an electronic-structure backend into the package-level tests.

They currently cover:

- behavior on analytic one-dimensional potentials,
- coordinate-rescaling behavior,
- numerical metric calculations,
- persistence of results,
- report generation.

Electronic-structure calculations are exercised separately through the molecular validation scripts.

---

# Package layout

Most users should not need to interact with the internal modules directly, but the package is currently organized as:

```text
src/anharmonic_screener/
    models.py       Input and result data structures
    metrics.py      One-mode anharmonicity metrics
    pipeline.py     Helpers for analyzing several modes
    grids.py        Scan-grid construction
    dvr.py          Optional 1D vibrational solver
    reporting.py    Human-readable reports
    persistence.py  Saving JSON/CSV results
```

The main separation is between:

```text
electronic-structure workflow
            ↓
       ModeScanData
            ↓
   anharmonic_screener
            ↓
     numerical metrics
```

This separation is intentional: the screener cares about the potential-energy scan, not about which program generated it.

---

# Current scope

At the moment, the package focuses on:

**one normal mode at a time.**

That makes the current metrics useful for studying the shape of individual normal-mode cuts, but it also sets a clear boundary on what can be concluded from them.

Not yet covered:

- anharmonic coupling between modes,
- vibrational resonances,
- robust treatment of degenerate subspaces,
- full multidimensional vibrational calculations,
- quantitative prediction of experimental fundamental frequencies.

Those are directions for future development and validation.
