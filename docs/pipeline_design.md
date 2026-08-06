# Pipeline Design

Date: 2026-07-20

This document captures the intended structure for turning the current
development script into a small, reusable anharmonicity screening pipeline.

The current goal is not a full multi-backend package or a general experimental
frequency predictor. The goal is a reliable pipeline that measures intrinsic
one-dimensional anharmonicity along harmonic normal-mode cuts, saves raw
results durably, and renders reports as derived artifacts.

## Design Goals

- Accept analysis settings from a config file.
- Keep PySCF-specific calculation code separate from backend-independent
  pipeline code.
- Save raw metrics as soon as metric computation succeeds.
- Treat reports, plots, and Markdown as best-effort derived artifacts.
- Make future sequential multi-run orchestration a thin loop over config files.
- Keep package-level metrics independent of how geometry, normal modes, force
  constants, reduced masses, and scan energies were generated.

## Non-Goals For Now

- No full multi-run scheduler.
- No parallel execution.
- No public stable API promise yet.
- No full backend plugin system yet.
- No PySCF dependency in the core package.

## Implemented In This Iteration

- `configs/co_b3lyp_ccpvdz.toml` is the first concrete single-run TOML config.
- `config.py` owns TOML loading, default mapping, validation, and config
  snapshots via `AnalysisConfig`.
- `pipeline.py` owns backend-independent mode selection, grid construction,
  metric execution, `AnalysisResult` assembly, and artifact saving.
- `scripts/run_screen.py` remains the PySCF development orchestrator, but its
  PySCF calls are grouped behind `pyscf_*` helpers.
- `scripts/run_screen.py` accepts one config at a time, either through the
  `CONFIG_PATH` constant or through a single positional path.
- Saved run directories use timestamp, configured run name, and a short hash of
  calculation-relevant settings.
- `analysis.json` is written before Markdown rendering is attempted.
- If Markdown rendering fails, the runner writes `report_error.txt` while
  keeping the raw analysis checkpoint.

## Planned Later, Out Of Scope Now

These are expected future directions, but they should not complicate the
current version.

- **Sequential multi-run orchestration**: run several config files one by one,
  with one isolated output directory per config.
- **Parallel runs**: execute independent config files concurrently once the
  single-run pipeline and output isolation are stable.
- **Backend adapters**: move PySCF support behind a formal adapter interface
  and later add other sources such as ASE calculators, log-file parsers, or
  precomputed scan arrays.
- **Formatter-only reruns**: regenerate `report.md`, plots, and summaries from
  an existing `analysis.json` without rerunning electronic calculations.
- **Plot generation**: add scan plots and mode-level diagnostic figures as
  derived report artifacts.
- **Config discovery**: support directories or glob patterns such as
  `configs/*.toml`.
- **Run failure registry**: record failed configs in a machine-readable file
  even when the pipeline fails before producing `AnalysisResult`.
- **Public API**: expose a stable call such as
  `analyze_anharmonicity(config_path=...)` once the script flow settles.
- **Mode matching across methods**: compare modes across calculations by
  overlap, not only by mode index.
- **Coupling-risk flags**: detect near-degeneracies, Fermi-like conditions,
  low-frequency warnings, and other cases where one-dimensional diagnostics may
  be insufficient.

## Config Direction

The current model is one TOML file per run.

Example:

```toml
[run]
name = "co-b3lyp-cc-pvdz"
output_root = "runs_data"

[molecule]
name = "CO"
unit = "Angstrom"

[electronic_structure]
backend = "pyscf"
method = "b3lyp"
basis = "cc-pVDZ"
optimize_geometry = false

[modes]
selection = "all"

[scan]
grid_kind = "probability"
points = 101
probability_grid_nsigma = 4.0
uniform_grid_scan_zp = 6.0
max_displacement_bohr = nan

[metrics]
poly_degree = 4
poly_degree_sweep = [4, 5, 6, 8]
run_dvr = true
dvr_grid_points = 401

[report]
write_run_files = true
write_markdown = true
write_plots = false
```

Mode selection can also be explicit:

```toml
[modes]
selection = [0, 2, 4]
```

`config.py` owns:

- `AnalysisConfig`;
- TOML parsing;
- default handling;
- validation;
- normalization of config fields;
- preserving enough information to write an exact config snapshot.

`config.py` does not create PySCF objects, run calculations, or write reports.

## Backend Split

`scripts/run_screen.py` remains the development orchestrator for now, but it is
internally split into two zones.

### PySCF-Specific Functions

These functions may use PySCF objects and APIs freely:

```python
def pyscf_build_molecule(config): ...
def pyscf_make_mean_field(mol, config): ...
def pyscf_optimize_molecule(mol, config): ...
def pyscf_calculate_hessian(mf): ...
def pyscf_harmonic_analysis(mol, hess4d, config): ...
def pyscf_mode_cartesian_unit_vector(harmonic_result, mode_index): ...
def pyscf_displaced_molecule(template_mol, coords_bohr): ...
def pyscf_single_point_energy(mol, config): ...
def pyscf_scan_mode(mol, base_energy, mode_vector, q_grid, config): ...
```

If a function calls `mol.atom_coords()`, `mf.kernel()`, `mf.Hessian()`, or
PySCF's harmonic analysis, it belongs in this group.

### Backend-Independent Pipeline Functions

These functions should operate on config objects, dataclasses, arrays, and plain
Python values:

```python
def select_modes(mode_setting, mode_count): ...
def q_grid_for_mode(harmonic_data, mode_index, config): ...
def make_mode_scan_data(...): ...
def analyze_scans(scans, config): ...
def build_analysis_result(config, harmonic_summary, scans, mode_metrics): ...
def save_outputs(config, result): ...
```

These functions should not care whether scan data came from PySCF, ASE, a log
file parser, or precomputed arrays.

## Current Core Data Objects

The current package has config and result objects split by responsibility:

- `AnalysisConfig` in `config.py`

The main analysis dataclasses in `models.py` are:

- `MetricOptions`
- `ModeScanData`
- `ModeMetrics`
- `HarmonicSummary`
- `AnalysisResult`
- `RunArtifacts`

The intended data flow is:

```text
AnalysisConfig
  -> backend-generated scan data
  -> ModeScanData[]
  -> ModeMetrics[]
  -> AnalysisResult
  -> persisted artifacts
```

## Checkpointed Pipeline

The pipeline should follow this order:

```text
1. load and validate config
2. generate or load scan data
3. compute metrics
4. build AnalysisResult
5. create unique run directory
6. save config.snapshot.json
7. save analysis.json
8. save summary.csv
9. attempt report.md and plots
10. if report fails, save report_error.txt
11. update global runs_index.csv
```

The key invariant is:

> Once `AnalysisResult` exists, `analysis.json` must be saved before report
> rendering is attempted.

This makes report generation rerunnable without repeating electronic-structure
calculations.

## Run Naming And Output Layout

Run directories should use:

```text
timestamp + config run name + short normalized-config hash
```

Example:

```text
runs_data/
  20260720-153022_co-b3lyp-cc-pvdz_8fa31c2a/
    config.snapshot.json
    analysis.json
    summary.csv
    report.md
    report_error.txt
  runs_index.csv
```

If a directory already exists, append `_2`, `_3`, and so on.

The config hash should be computed after defaults are applied. That makes two
equivalent configs produce the same hash even if one omits default values.

## Reporting Boundary

Metric code should return numbers only.

Reporting code owns:

- metric labels;
- units for display;
- section grouping;
- main versus additional metric grouping;
- terminal summary formatting;
- Markdown report formatting;
- future plot generation.

Persistence code owns:

- unique run directories;
- artifact file names;
- `analysis.json`;
- config snapshots;
- summary CSVs;
- global indexes;
- report failure records.

## Future Multi-Run Orchestration

The future multi-run orchestrator should be a thin sequential loop:

```python
def run_many(config_paths):
    for path in config_paths:
        try:
            config = load_config(path)
            result = run_pipeline(config)
            save_outputs(config, result)
        except Exception as exc:
            save_run_failure(path, exc)
```

This should reuse the same single-run pipeline. It should not introduce a
different execution model at first.

Possible future scripts:

```bash
python scripts/run_screen.py configs/co_b3lyp_ccpvdz.toml
python scripts/run_many.py configs/*.toml
```

For now, `scripts/run_screen.py` can keep a hand-edited `CONFIG_PATH` or
hardcoded settings while the internal split is cleaned up.

## Near-Term Refactor Steps

1. Add TOML loading to `config.py`.
2. Add one example config in `configs/`.
3. Rename PySCF-specific functions in `run_screen.py` with a `pyscf_` prefix.
4. Extract backend-independent orchestration helpers into `pipeline.py`.
5. Make `run_screen.py` call `load_config(CONFIG_PATH)` instead of hardcoded
   globals.
6. Keep report rendering best-effort and `analysis.json` mandatory.
7. Add a formatter-only script that reads `analysis.json` and regenerates
   `report.md`.
