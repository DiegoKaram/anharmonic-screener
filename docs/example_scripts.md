# Examples

The repository contains guided notebooks and automation scripts because they answer different questions.

| Example | What it is for |
|---|---|
| `notebooks/hardcoded_scan_example.ipynb` | **Start here if you already have scan data.** Shows the minimum input needed by the package without using an electronic-structure backend. |
| `notebooks/potential_validation.ipynb` | Checks the metrics against simple analytic harmonic and Morse potentials where the underlying behavior is known. |
| `run_screen.py` | Runs one complete molecular calculation using PySCF. Useful as a reference implementation of an end-to-end workflow. |
| `run_convergence_study.py` | Checks how numerical choices such as scan range, number of points, polynomial degree, and DVR grid affect the result. |
| `run_molecular_validation.py` | Runs the same workflow for several molecular configurations and combines their results for comparison. |
| `notebooks/behavior_examples.ipynb` | Rebuilds the documented CO/HF and H₂O comparisons from committed scan data. |

For most users who want to connect another quantum-chemistry code, `notebooks/hardcoded_scan_example.ipynb` is the most relevant starting point:

```bash
uv run --group dev jupyter lab notebooks/hardcoded_scan_example.ipynb
```

For development of the screener itself, the analytic validation notebook and molecular automation scripts are more useful.

---

## Example workflow with PySCF

For convenience, the repository includes a PySCF-based development workflow.

Install the development dependencies:

```bash
uv sync --extra dev
```

Then run, for example:

```bash
uv run python scripts/run_screen.py configs/co_b3lyp_ccpvdz.toml
```

`run_screen.py`:

1. prepares the molecule,
2. obtains the harmonic normal modes,
3. displaces the geometry along selected modes,
4. calculates the electronic energy at each displacement,
5. builds the corresponding `ModeScanData`,
6. evaluates the anharmonicity metrics,
7. saves the results.

This script is a **reference pipeline**, not the package API. The metric code itself does not depend on PySCF.

A configuration file controls the molecule, electronic-structure method, basis set, scan range, number of scan points, polynomial fit, and other analysis options.

Results are normally written under:

```text
runs_data/
  <run-name>/
    analysis.json
    config.snapshot.json
    summary.csv
    report.md
```

`analysis.json` is the main machine-readable result. The CSV and Markdown files are convenient derived summaries.

---

## Numerical convergence checks

Run:

```bash
uv run --extra plotting python scripts/run_convergence_study.py
```

This uses an analytic CO-like Morse potential rather than repeatedly running an electronic-structure calculation.

Its purpose is to separate two questions:

> Is a metric changing because the underlying potential changed?

from

> Is it changing because the numerical scan or fit was not sufficiently converged?

The current study checks sensitivity to:

- number of scan points,
- scan extent,
- polynomial degree,
- DVR grid size.

Results are written under:

```text
runs_data/convergence_study/
```

---

## Running several molecular cases

Run:

```bash
uv run python scripts/run_molecular_validation.py
```

The default development set currently includes:

```text
configs/co_b3lyp_ccpvdz.toml
configs/hf_b3lyp_ccpvdz.toml
configs/co2_b3lyp_ccpvdz.toml
```

The script runs `run_screen.py` for each configuration and writes a combined table to:

```text
runs_data/molecular_validation/molecular_validation_summary.csv
```

Specific configurations can also be supplied explicitly:

```bash
uv run python scripts/run_molecular_validation.py \
    configs/co_b3lyp_ccpvdz.toml \
    configs/hf_b3lyp_ccpvdz.toml
```

---
