"""Persistence helpers for checkpointed analysis runs."""

from __future__ import annotations

import traceback
from pathlib import Path

from .models import AnalysisResult, RunArtifacts
from .report_schema import main_metric_keys
from .reporting import append_run_index, build_run_name, json_ready, write_run_json


def create_run_dir(settings: dict, runs_dir: str) -> tuple[str, Path]:
    root = Path(runs_dir)
    root.mkdir(parents=True, exist_ok=True)
    run_name = build_run_name(settings)
    run_dir = root / run_name

    suffix = 2
    while run_dir.exists():
        run_dir = root / f"{run_name}_{suffix}"
        suffix += 1
    run_dir.mkdir(parents=True)
    return run_dir.name, run_dir


def analysis_payload(result: AnalysisResult) -> dict:
    scans_by_mode = {scan.mode_index: scan for scan in result.scans}
    return json_ready(
        {
            "run_name": result.run_name,
            "created_at": result.created_at,
            "settings": result.settings,
            "harmonic": result.harmonic,
            "scans": [
                {
                    "mode_index": metrics.mode_index,
                    "q_bohr": scans_by_mode[metrics.mode_index].q_bohr,
                    "energies_hartree": scans_by_mode[metrics.mode_index].energies_hartree,
                    "relative_energies_hartree": scans_by_mode[
                        metrics.mode_index
                    ].relative_energies_hartree,
                    "k_harm_hartree_per_bohr2": scans_by_mode[
                        metrics.mode_index
                    ].k_harm_hartree_per_bohr2,
                    "reduced_mass_amu": scans_by_mode[metrics.mode_index].reduced_mass_amu,
                    "harmonic_wavenumber_cm": scans_by_mode[
                        metrics.mode_index
                    ].harmonic_wavenumber_cm,
                    "dvr_levels_hartree": metrics.dvr_levels_hartree,
                    "metrics": metrics.metrics,
                }
                for metrics in result.mode_metrics
            ],
        }
    )


def save_raw_analysis(run_dir: Path, result: AnalysisResult) -> Path:
    path = run_dir / "analysis.json"
    write_run_json(path, analysis_payload(result))
    return path


def save_config_snapshot(run_dir: Path, settings: dict) -> Path:
    path = run_dir / "config.snapshot.json"
    write_run_json(path, settings)
    return path


def summary_rows(result: AnalysisResult, run_dir: Path) -> list[dict]:
    keys = main_metric_keys()
    rows = []
    for metrics in result.mode_metrics:
        row = {
            "run_name": result.run_name,
            "run_dir": str(run_dir),
            "mode_index": metrics.mode_index,
        }
        row.update(result.settings)
        row.update({key: metrics.metrics.get(key) for key in keys})
        rows.append(row)
    return rows


def summary_fieldnames(settings: dict) -> list[str]:
    return ["run_name", "run_dir", "mode_index"] + list(settings.keys()) + main_metric_keys()


def save_summary_csv(run_dir: Path, result: AnalysisResult) -> Path:
    path = run_dir / "summary.csv"
    append_run_index(path, summary_rows(result, run_dir), summary_fieldnames(result.settings))
    return path


def append_global_index(index_path: Path, result: AnalysisResult, run_dir: Path) -> None:
    append_run_index(
        index_path,
        summary_rows(result, run_dir),
        summary_fieldnames(result.settings),
    )


def save_report_error(run_dir: Path, exc: BaseException) -> Path:
    path = run_dir / "report_error.txt"
    path.write_text("".join(traceback.format_exception(exc)), encoding="utf-8")
    return path


def initial_artifacts(run_name: str, run_dir: Path) -> RunArtifacts:
    return RunArtifacts(
        run_name=run_name,
        run_dir=str(run_dir),
        analysis_json=str(run_dir / "analysis.json"),
        config_snapshot=str(run_dir / "config.snapshot.json"),
        summary_csv=str(run_dir / "summary.csv"),
    )
