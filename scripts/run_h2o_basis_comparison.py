"""Run the H2O metric comparison at cc-pVDZ, cc-pVTZ, and cc-pVQZ.

The calculation uses the same B3LYP, DFT-grid, geometry-optimization, scan,
and polynomial settings at every basis. It writes one compact CSV with a row
for each of the three normal modes at each basis.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
import subprocess
import sys
import tomllib


REPO_ROOT = Path(__file__).resolve().parents[1]
RUN_SCREEN = REPO_ROOT / "scripts" / "run_screen.py"
CONFIGS = [
    REPO_ROOT / "configs" / "h2o_b3lyp_ccpvdz_dft7.toml",
    REPO_ROOT / "configs" / "h2o_b3lyp_ccpvtz_dft7.toml",
    REPO_ROOT / "configs" / "h2o_b3lyp_ccpvqz_dft7.toml",
]
OUTPUT_CSV = (
    REPO_ROOT / "examples" / "validation_v0_1" / "h2o_basis_set_convergence.csv"
)

MODE_LABELS = {
    0: "bend",
    1: "symmetric stretch",
    2: "antisymmetric stretch",
}
METRICS = [
    "cubic_ratio_zp",
    "quartic_ratio_zp",
    "total_fit_anharm_ratio_max_zp",
    "rms_anharm_over_zpe",
    "asymmetry_max",
]


def output_root(config_path: Path) -> Path:
    with config_path.open("rb") as handle:
        config = tomllib.load(handle)
    path = Path(config["run"]["output_root"])
    return path if path.is_absolute() else REPO_ROOT / path


def run_config(config_path: Path) -> Path:
    runs_dir = output_root(config_path)
    runs_dir.mkdir(parents=True, exist_ok=True)
    existing = {path for path in runs_dir.iterdir() if path.is_dir()}

    print(f"\nRunning {config_path.name}", flush=True)
    subprocess.run(
        [sys.executable, str(RUN_SCREEN), str(config_path)],
        cwd=REPO_ROOT,
        check=True,
    )

    created = [
        path
        for path in runs_dir.iterdir()
        if path.is_dir() and path not in existing and (path / "analysis.json").exists()
    ]
    if len(created) != 1:
        raise RuntimeError(
            f"Expected one new run for {config_path.name}, found {len(created)}"
        )
    return created[0] / "analysis.json"


def comparison_rows(analysis_paths: list[Path]) -> list[dict[str, str | int | float]]:
    rows = []
    for analysis_path in analysis_paths:
        with analysis_path.open(encoding="utf-8") as handle:
            analysis = json.load(handle)

        basis = analysis["settings"]["basis"]
        for scan in analysis["scans"]:
            mode_index = int(scan["mode_index"])
            metrics = scan["metrics"]
            row: dict[str, str | int | float] = {
                "basis": basis,
                "mode_index": mode_index,
                "mode_label": MODE_LABELS[mode_index],
                "harmonic_wavenumber_cm": scan["harmonic_wavenumber_cm"],
            }
            row.update({metric: metrics[metric] for metric in METRICS})
            rows.append(row)
    return rows


def write_csv(rows: list[dict[str, str | int | float]]) -> None:
    OUTPUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def print_results(rows: list[dict[str, str | int | float]]) -> None:
    print("\nH2O basis-set comparison")
    print("basis     mode                    harmonic    cubic   quartic  combined  RMS/ZPE")
    for row in rows:
        print(
            f"{row['basis']:<9} "
            f"{row['mode_label']:<23} "
            f"{row['harmonic_wavenumber_cm']:>8.2f}  "
            f"{row['cubic_ratio_zp']:>7.4f}  "
            f"{row['quartic_ratio_zp']:>8.4f}  "
            f"{row['total_fit_anharm_ratio_max_zp']:>8.4f}  "
            f"{row['rms_anharm_over_zpe']:>7.4f}"
        )


def main() -> None:
    analysis_paths = [run_config(config_path) for config_path in CONFIGS]
    rows = comparison_rows(analysis_paths)
    write_csv(rows)
    print_results(rows)
    print(f"\nWrote {OUTPUT_CSV.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
