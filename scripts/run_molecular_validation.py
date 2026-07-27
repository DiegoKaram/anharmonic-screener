"""Run the PySCF screener on the small molecular validation set."""

from __future__ import annotations

import csv
import subprocess
import sys
import tomllib
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
RUN_SCREEN = REPO_ROOT / "scripts" / "run_screen.py"
DEFAULT_CONFIGS = [
    REPO_ROOT / "configs" / "co_b3lyp_ccpvdz.toml",
    REPO_ROOT / "configs" / "hf_b3lyp_ccpvdz.toml",
    REPO_ROOT / "configs" / "co2_b3lyp_ccpvdz.toml",
]
OUTPUT_ROOT = REPO_ROOT / "runs_data" / "molecular_validation"
SUMMARY_CSV = OUTPUT_ROOT / "molecular_validation_summary.csv"


def config_output_root(config_path: Path) -> Path:
    with open(config_path, "rb") as handle:
        data = tomllib.load(handle)
    output_root = data.get("run", {}).get(
        "output_root",
        data.get("report", {}).get("runs_dir", "runs_data"),
    )
    path = Path(output_root)
    return path if path.is_absolute() else REPO_ROOT / path


def display_path(path: Path) -> str:
    try:
        return str(path.relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def print_input_files(config_paths: list[Path]) -> None:
    print("Input files")
    for config_path in config_paths:
        print(f"  config TOML: {display_path(config_path)}")
    print()


def existing_run_dirs(runs_dir: Path) -> set[Path]:
    if not runs_dir.exists():
        return set()
    return {path for path in runs_dir.iterdir() if path.is_dir()}


def run_single_config(config_path: Path) -> Path:
    runs_dir = config_output_root(config_path)
    before = existing_run_dirs(runs_dir)

    print(f"\n=== Running {display_path(config_path)} ===")
    subprocess.run(
        [sys.executable, str(RUN_SCREEN), str(config_path)],
        cwd=REPO_ROOT,
        check=True,
    )

    created = sorted(existing_run_dirs(runs_dir) - before, key=lambda path: path.stat().st_mtime)
    if not created:
        raise RuntimeError(f"Could not find a new run directory for {config_path}")
    run_dir = created[-1]
    summary_path = run_dir / "summary.csv"
    if not summary_path.exists():
        raise RuntimeError(f"Run completed without summary.csv: {run_dir}")
    return summary_path


def read_summary_rows(summary_path: Path) -> list[dict[str, str]]:
    with open(summary_path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_combined_summary(rows: list[dict[str, str]]) -> Path:
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    fieldnames = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)

    with open(SUMMARY_CSV, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return SUMMARY_CSV


def main(config_paths: list[Path] | None = None) -> None:
    config_paths = DEFAULT_CONFIGS if config_paths is None else config_paths
    print_input_files(config_paths)

    rows = []
    for config_path in config_paths:
        summary_path = run_single_config(config_path)
        for row in read_summary_rows(summary_path):
            row["validation_set"] = "molecular"
            row["source_summary_csv"] = str(summary_path)
            rows.append(row)

    summary_path = write_combined_summary(rows)
    print(f"\nWrote molecular validation summary to {summary_path}")


if __name__ == "__main__":
    main([Path(arg).resolve() for arg in sys.argv[1:]] or None)
