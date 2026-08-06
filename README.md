# Anharmonic Screener

WIP research code for screening intrinsic one-dimensional anharmonicity along
harmonic normal modes.

The package does not try to be a full VPT2, VCI, or experimental
fundamental-frequency predictor. Its narrower goal is:

> Given a harmonic normal mode and a one-dimensional energy scan along that
> mode, estimate how far that cut departs from harmonic behavior.

In normal use, geometry optimization, Hessian construction, normal-mode
analysis, and electronic-structure scans can come from any upstream workflow.
The core package starts from there. We do include dev dependencies for generating those inputs through pyscf's harmonic analysis.

Later on, analysis for coupled modes and resonances could be added.

## First validation result

The first committed molecular validation result is a CO basis-set convergence
check:

```text
examples/validation_v0_1/co_basis_set_convergence.csv
examples/validation_v0_1/harmonic_morse_co_hf_ccpvqz_metrics.csv
docs/validation_v0_1.md
```

In that B3LYP/cc-pVXZ sequence, the absolute harmonic wavenumber shifts with
basis size while the dimensionless one-dimensional anharmonicity diagnostics
remain nearly unchanged. That is the intended first visible result: the metric
layer gives stable screening signals for the CO stretch, while the documentation
keeps the scope limited to independent normal-mode cuts.

## Installation

No release has been published yet; install the development version from source.

For development, this repository currently uses `uv` and `pyproject.toml`.
PySCF is a development dependency because the committed package code should not
depend on a specific electronic-structure backend.

## Usage and a simple example
The core of this project is in the metrics used to quantify how much the potential along each normal mode deviates from a perfectly harmonic potential.
This is encapsulated in the `metrics` module and can be used as a standalone function, given that the required data is provided.

For simplicity and to illustrate how a simple pipeline could work, the `scripts/` folder contains several scripts ready to run
for the main ways this code is currently used:

| Script | Requires dev dependencies? | Purpose |
| --- |----------------------------| --- |
| `scripts/run_hardcoded_scan_example.py` | No                         | Minimal backend-free example. It hardcodes one normal-mode scan and shows the exact data handoff into the metric layer. |
| `scripts/run_screen.py` | Yes                        | Development runner that uses PySCF to build harmonic data, scan displaced geometries, compute metrics, and save one run. |
| `scripts/run_potential_validation.py` | No                         | Analytic validation against exact one-dimensional harmonic and Morse potentials. |
| `scripts/run_convergence_study.py` | Plotting extra optional     | Analytic CO-like Morse convergence check for scan points, scan extent, polynomial degree, and DVR grid size. |
| `scripts/run_molecular_validation.py` | Yes                        | Sequential validation driver that calls `run_screen.py` for several molecular TOML configs and combines the summaries. |

Run commands from this directory:

```bash
cd anharmonic-screener
```

For the backend-free example, the base dependencies are enough:

```bash
uv run python scripts/run_hardcoded_scan_example.py
```

This is the best starting point if you already have scan data from another
program. Replace the hardcoded arrays and scalar metadata with your upstream
outputs, keep the `ModeScanData` construction, and call the package metrics in
the same way.

For a real electronic-structure run through PySCF, install the development
extra first:

```bash
uv sync --extra dev
```

Then run a single TOML config:

```bash
uv run python scripts/run_screen.py configs/co_b3lyp_ccpvdz.toml
```

`run_screen.py` is intentionally a script rather than the package API. It is a
reference workflow for how to turn a molecule, harmonic analysis, and
one-dimensional displaced-geometry scans into the backend-independent
`ModeScanData` objects consumed by the core metric code.

The committed configs in `configs/` are small development cases. For example,
`configs/co_b3lyp_ccpvdz.toml` controls the molecule, electronic method, basis,
geometry optimization flag, mode selection, scan grid, primary polynomial
degree, polynomial-degree sweep, DVR settings, and report options. You can pass any one config path to
`run_screen.py`.

Each saved run writes artifacts under the configured output root, usually:

```text
runs_data/
  <unique-run-name>/
    analysis.json
    config.snapshot.json
    summary.csv
    report.md
```

Generated run outputs are ignored by Git. The saved `analysis.json` is the
canonical result; Markdown and CSV files are derived artifacts.

For validation runs:

```bash
uv run pytest
uv run python scripts/run_potential_validation.py
uv run --extra plotting python scripts/run_convergence_study.py
uv run python scripts/run_molecular_validation.py
```

The analytic validation writes to `runs_data/potential_validation/`. The
convergence study writes a CSV and, when matplotlib is available, a PNG under
`runs_data/convergence_study/`. The
molecular validation calls `run_screen.py` once per config and writes a combined
table to `runs_data/molecular_validation/molecular_validation_summary.csv`.
You can also pass explicit configs to the molecular validation script:

```bash
uv run python scripts/run_molecular_validation.py configs/co_b3lyp_ccpvdz.toml configs/hf_b3lyp_ccpvdz.toml
```

## Core Architecture

The repository is split between backend-independent metric code and development
scripts that generate example data.

```text
src/anharmonic_screener/
  models.py          Core data objects
  metrics.py         One-mode metric computation
  pipeline.py        Multi-mode helpers and artifact saving
  grids.py           Scan-grid construction
  dvr.py             1D finite-difference vibrational solver
  reporting.py       Terminal/Markdown formatting
  persistence.py     JSON, CSV, run directories, and indexes

scripts/
  run_screen.py                    PySCF development runner
  run_hardcoded_scan_example.py    Backend-free hardcoded input example
  run_potential_validation.py      Analytic potential checks
  run_convergence_study.py         Analytic numerical-convergence snapshot
  run_molecular_validation.py      Sequential molecular validation runner
```

The central object is `ModeScanData`. It is the package boundary between an
upstream calculation workflow and this screener:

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

The required convention is documented in `docs/unit_contract.md`:

- `q_bohr`: normal-coordinate displacement in bohr;
- `energies_hartree`: absolute scan energies in Hartree;
- `relative_energies_hartree`: scan energies relative to the reference point;
- `k_harm_hartree_per_bohr2`: harmonic force constant along `q`;
- `reduced_mass_amu`: reduced mass associated with `q`;
- `harmonic_wavenumber_cm`: harmonic reference wavenumber for that mode.

The single-mode entry point is:

```python
from anharmonic_screener.metrics import analyze_mode_scan
from anharmonic_screener.models import MetricOptions

mode_metrics = analyze_mode_scan(scan, MetricOptions(poly_degree=4, run_dvr=True))
```

To compare the fitted potential-energy scan against the harmonic quadratic
reference, install the optional plotting dependency and call:

```bash
uv run --extra plotting python your_script.py
```

```python
from anharmonic_screener.plotting import plot_pes_comparison

plot_pes_comparison(
    scan,
    output_path="pes_comparison.png",
    poly_degree=4,
)
```

For several modes, use the helper in `pipeline.py`:

```python
from anharmonic_screener.pipeline import analyze_scans

mode_metrics = analyze_scans(scans, config)
```

Metric code returns numbers only. Reporting and persistence are separate on
purpose, so a successful metric run can be saved before best-effort report
rendering happens.

One convention is worth calling out: the sign of the fitted cubic coefficient
depends on the arbitrary orientation of the normal-mode eigenvector. Use
`cubic_ratio_zp` or other magnitude-derived metrics for rankings unless you
have defined a canonical mode direction.

## Building Your Own Pipeline

A pipeline that uses another backend should do three things:

1. Produce harmonic metadata for each mode: wavenumber, reduced mass, and force
   constant.
2. Scan electronic energy along each chosen normal coordinate.
3. Convert those outputs into `ModeScanData` and call the metric layer.

The backend-free example shows the minimum handoff:

```bash
uv run python scripts/run_hardcoded_scan_example.py
```

That script hardcodes arrays and scalars that would normally come from another
program, then runs the same metric/reporting path as the PySCF runner. Use it
as a template when connecting ASE, ORCA, Gaussian log parsers, Psi4, custom
scan data, or any other workflow.

The PySCF runner can also be useful as a reference implementation. Its backend
work is deliberately concentrated in `scripts/run_screen.py`; the package-level
metric functions do not know where the scan data came from.

## Validation

The current validation work is staged.

Analytic controls:

```bash
uv run python scripts/run_potential_validation.py
```

This runs exact one-dimensional harmonic and Morse oscillator checks through
the same metric path and writes outputs under:

```text
runs_data/potential_validation/
```

Molecular development set:

```bash
uv run python scripts/run_molecular_validation.py
```

This calls `scripts/run_screen.py` once per configured molecule and writes a
combined comparison table under:

```text
runs_data/molecular_validation/
```

The default molecular validation list currently uses:

```text
configs/co_b3lyp_ccpvdz.toml
configs/hf_b3lyp_ccpvdz.toml
configs/co2_b3lyp_ccpvdz.toml
```

The `configs/` directory also includes CO basis-set variants used for
development comparisons.

An initial CO basis-set convergence note is available in:

```text
docs/co_basis_set_convergence.md
```

The useful first validation claim is:

> The code detects and ranks intrinsic one-dimensional self-anharmonicity along
> harmonic normal-mode cuts.

Coupling, resonance, degenerate-mode handling, and full experimental
fundamental prediction are future validation targets, not assumptions.

## Tests

Run:

```bash
uv run --with pytest python -m pytest
```

The current tests avoid PySCF and validate numerical pieces against analytic
one-dimensional model potentials, coordinate rescaling, persistence behavior,
and report formatting.
