"""Backend-independent pipeline helpers."""

from __future__ import annotations

from datetime import datetime
from pathlib import Path

import numpy as np

from .config import AnalysisConfig
from .grids import probability_weighted_grid, symmetric_grid
from .metrics import analyze_mode_scan
from .models import AnalysisResult, HarmonicSummary, MetricOptions, ModeMetrics, ModeScanData
from .persistence import (
    append_global_index,
    create_run_dir,
    save_config_snapshot,
    save_raw_analysis,
    save_report_error,
    save_summary_csv,
)
from .reporting import render_markdown_report, write_run_json
from .units import zero_point_amplitude_bohr


def select_modes(mode_setting: str | list[int], mode_count: int) -> list[int]:
    if mode_setting == "all":
        return list(range(mode_count))

    modes = list(mode_setting)
    for mode in modes:
        if mode < 0 or mode >= mode_count:
            raise ValueError(f"Mode {mode} is outside the available range 0..{mode_count - 1}")
    return modes


def q_grid_for_mode(
    harmonic: HarmonicSummary,
    mode_index: int,
    config: AnalysisConfig,
) -> np.ndarray:
    reduced_mass = float(np.real(harmonic.reduced_mass[mode_index]))
    force_const_au = float(np.real(harmonic.force_const_au[mode_index]))
    k_harm = reduced_mass * force_const_au
    q_zp = zero_point_amplitude_bohr(k_harm, reduced_mass)

    if config.grid_kind == "probability":
        return probability_weighted_grid(
            q_zp,
            config.points,
            nsigma=config.probability_grid_nsigma,
        )
    if config.grid_kind == "uniform":
        max_displacement = (
            config.max_displacement_bohr
            if config.max_displacement_bohr is not None
            else config.uniform_grid_scan_zp * q_zp
        )
        return symmetric_grid(max_displacement, config.points)
    raise ValueError(f"Unknown grid_kind: {config.grid_kind!r}")


def analyze_scans(
    scans: list[ModeScanData],
    config: AnalysisConfig,
) -> list[ModeMetrics]:
    options = MetricOptions(
        poly_degree=config.poly_degree,
        poly_degree_sweep=config.poly_degree_sweep,
        run_dvr=config.run_dvr,
        dvr_grid_points=config.dvr_grid_points,
    )
    return [analyze_mode_scan(scan, options) for scan in scans]


def build_analysis_result(
    config: AnalysisConfig,
    harmonic: HarmonicSummary,
    scans: list[ModeScanData],
    mode_metrics: list[ModeMetrics],
    run_name: str = "unsaved-run",
) -> AnalysisResult:
    return AnalysisResult(
        run_name=run_name,
        created_at=datetime.now().isoformat(timespec="seconds"),
        settings=config.to_dict(),
        harmonic=harmonic,
        scans=scans,
        mode_metrics=mode_metrics,
    )


def save_outputs(config: AnalysisConfig, result: AnalysisResult) -> dict[str, str | None]:
    if not config.write_run_files:
        return {}

    run_name, run_dir = create_run_dir(config.to_dict(), config.runs_dir)
    result.run_name = run_name

    config_path = save_config_snapshot(run_dir, result.settings)
    analysis_path = save_raw_analysis(run_dir, result)
    summary_path = save_summary_csv(run_dir, result)

    report_path = None
    report_error_path = None
    if config.write_markdown:
        report_path = run_dir / "report.md"
        try:
            report_path.write_text(render_markdown_report(result), encoding="utf-8")
        except Exception as exc:
            report_error_path = save_report_error(run_dir, exc)
            report_path = None

    append_global_index(Path(config.runs_dir) / config.run_index_csv, result, run_dir)

    if config.json_output:
        write_run_json(Path(config.json_output), result)

    return {
        "run_name": run_name,
        "run_dir": str(run_dir),
        "config_snapshot": str(config_path),
        "analysis_json": str(analysis_path),
        "summary_csv": str(summary_path),
        "report_md": str(report_path) if report_path is not None else None,
        "report_error": str(report_error_path) if report_error_path is not None else None,
        "global_index": str(Path(config.runs_dir) / config.run_index_csv),
    }
