"""Small reporting helpers used by run output and tests."""

from __future__ import annotations

import csv
import hashlib
import json
import re
from dataclasses import asdict, is_dataclass
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np

from .models import AnalysisResult, ModeMetrics
from .report_schema import METRIC_LABELS, METRIC_UNITS, REPORT_SECTIONS


REPORT_SCOPE = [
    "This report evaluates one-dimensional potential-energy cuts along supplied "
    "harmonic normal modes.",
    "The metrics quantify departure from the harmonic quadratic reference. They "
    "are not a coupled-mode anharmonic treatment or an experimental fundamental-"
    "frequency prediction.",
    "Signed cubic coefficients depend on the arbitrary normal-mode orientation; "
    "use magnitude-derived metrics such as cubic_ratio_zp for rankings unless a "
    "canonical mode direction has been defined.",
]

SETTING_GROUPS = [
    (
        "System and backend",
        [
            "molecule_name",
            "molecule_unit",
            "backend",
            "scf_method",
            "basis",
            "optimize_geometry",
            "dft_grid_level",
        ],
    ),
    (
        "Scan",
        [
            "modes",
            "grid_kind",
            "points",
            "probability_grid_nsigma",
            "uniform_grid_scan_zp",
            "max_displacement_bohr",
        ],
    ),
    (
        "Metrics",
        [
            "poly_degree",
            "poly_degree_sweep",
            "run_dvr",
            "dvr_grid_points",
        ],
    ),
    (
        "Outputs",
        [
            "run_name",
            "runs_dir",
            "run_index_csv",
            "json_output",
            "write_run_files",
            "write_markdown",
            "write_plots",
            "config_path",
            "debug",
            "verbose",
        ],
    ),
]


def json_ready(value: Any) -> Any:
    if is_dataclass(value):
        return json_ready(asdict(value))
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {key: json_ready(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_ready(item) for item in value]
    return value


def settings_hash(settings: dict[str, Any]) -> str:
    payload = json.dumps(json_ready(settings), sort_keys=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:10]


def slug(text: Any) -> str:
    clean = re.sub(r"[^A-Za-z0-9_.-]+", "-", str(text))
    return clean.strip("-").lower() or "unset"


def build_run_name(settings: dict[str, Any], timestamp: str | None = None) -> str:
    timestamp = datetime.now().strftime("%Y%m%d-%H%M%S") if timestamp is None else timestamp
    configured_name = settings.get("run_name")
    descriptive_name = configured_name or "_".join(
        [
            slug(settings.get("molecule_name", "molecule")),
            slug(settings.get("scf_method", "method")),
            slug(settings.get("basis", "basis")),
            slug(settings.get("grid_kind", "grid")),
            f"p{settings.get('points', 'points')}",
        ]
    )
    parts = [
        timestamp,
        slug(descriptive_name),
        settings_hash(stable_run_settings(settings)),
    ]
    return "_".join(parts)


def stable_run_settings(settings: dict[str, Any]) -> dict[str, Any]:
    """Return settings that affect the calculation, excluding local path metadata."""
    ignored = {
        "config_path",
        "debug",
        "json_output",
        "run_index_csv",
        "runs_dir",
        "verbose",
        "write_markdown",
        "write_plots",
        "write_run_files",
    }
    return {key: value for key, value in settings.items() if key not in ignored}


def write_run_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(json_ready(payload), handle, indent=2)


def append_run_index(
    csv_path: Path,
    rows: list[dict[str, Any]],
    fieldnames: list[str],
) -> None:
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    write_header = not csv_path.exists()
    with open(csv_path, "a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        if write_header:
            writer.writeheader()
        for row in rows:
            writer.writerow({key: csv_cell(row.get(key)) for key in fieldnames})


def csv_cell(value: Any) -> Any:
    value = json_ready(value)
    if isinstance(value, (dict, list)):
        return json.dumps(value, sort_keys=True)
    return value


def format_metric(key: str, value: Any) -> str:
    unit = METRIC_UNITS.get(key, "")
    if value is None or is_nan(value):
        formatted = "n/a"
    elif unit == "%":
        formatted = f"{value:.3f}"
    elif "probability" in key:
        formatted = f"{value:.3e}"
    elif key.endswith("_fraction"):
        formatted = f"{value:.6f}"
    else:
        formatted = f"{value:.6g}"

    if unit:
        return f"{formatted} {unit}"
    return formatted


def is_nan(value: Any) -> bool:
    try:
        return bool(np.isnan(value))
    except TypeError:
        return False


def terminal_summary(result: AnalysisResult) -> str:
    lines = ["", "Independent-mode anharmonic diagnostics"]
    metrics_by_mode = result.mode_metrics
    for mode_metrics in metrics_by_mode:
        lines.append("")
        lines.append(f"Mode {mode_metrics.mode_index}")
        lines.extend(format_mode_sections(mode_metrics, indent="  "))
    return "\n".join(lines)


def format_mode_sections(mode_metrics: ModeMetrics, indent: str = "") -> list[str]:
    lines = []
    for section in REPORT_SECTIONS:
        lines.append(f"{indent}{section['title']}")
        lines.extend(format_metric_group(mode_metrics.metrics, section["main"], f"{indent}  main"))
        lines.extend(
            format_metric_group(mode_metrics.metrics, section["additional"], f"{indent}  info")
        )
    return lines


def format_metric_group(metrics: dict[str, Any], keys: list[str], label: str) -> list[str]:
    lines = [f"{label}:"]
    for key in keys:
        value = metrics.get(key, np.nan)
        lines.append(f"      {METRIC_LABELS.get(key, key):32s} {format_metric(key, value)}")
    return lines


def render_markdown_report(result: AnalysisResult) -> str:
    lines = [
        f"# Normal-Mode Harmonic Departure Report: {result.run_name}",
        "",
        f"Created: `{result.created_at}`",
        "",
        "## Scope",
        "",
        *REPORT_SCOPE,
        "",
        "## Settings",
        "",
    ]
    lines.extend(format_settings_sections(result.settings))

    lines.extend(
        [
            "",
            "## Harmonic Mode References",
            "",
            "| mode | harmonic reference wavenumber / cm^-1 | reduced mass / amu |",
            "| ---: | ---: | ---: |",
        ]
    )
    for i, freq in enumerate(result.harmonic.freq_wavenumber):
        red_mass = result.harmonic.reduced_mass[i]
        lines.append(f"| {i} | {float(np.real(freq)):.2f} | {float(np.real(red_mass)):.4f} |")

    lines.extend(["", "## Mode Metrics", ""])
    for mode_metrics in result.mode_metrics:
        lines.append(f"### Mode {mode_metrics.mode_index}")
        lines.append("")
        for section in REPORT_SECTIONS:
            lines.append(f"#### {section['title']}")
            lines.append("")
            lines.append("| kind | metric | value |")
            lines.append("| --- | --- | ---: |")
            for key in section["main"]:
                lines.append(
                    f"| main | {METRIC_LABELS.get(key, key)} | "
                    f"{format_metric(key, mode_metrics.metrics.get(key))} |"
                )
            for key in section["additional"]:
                lines.append(
                    f"| info | {METRIC_LABELS.get(key, key)} | "
                    f"{format_metric(key, mode_metrics.metrics.get(key))} |"
                )
            lines.append("")
    return "\n".join(lines)


def format_settings_sections(settings: dict[str, Any]) -> list[str]:
    lines = []
    emitted = set()
    for title, keys in SETTING_GROUPS:
        rows = [(key, settings[key]) for key in keys if key in settings]
        if not rows:
            continue
        emitted.update(key for key, _ in rows)
        lines.extend(format_settings_table(title, rows))

    remaining = [(key, value) for key, value in settings.items() if key not in emitted]
    if remaining:
        lines.extend(format_settings_table("Other", remaining))
    return lines


def format_settings_table(title: str, rows: list[tuple[str, Any]]) -> list[str]:
    lines = [
        f"### {title}",
        "",
        "| setting | value |",
        "| --- | --- |",
    ]
    for key, value in rows:
        lines.append(f"| `{key}` | `{value}` |")
    lines.append("")
    return lines
