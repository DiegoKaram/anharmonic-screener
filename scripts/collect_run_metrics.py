"""Collect per-mode metrics from saved analysis.json files into CSVs."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from anharmonic_screener.report_schema import METRIC_LABELS, METRIC_UNITS, REPORT_SECTIONS


RUN_INPUT_COLUMNS = [
    "case_name",
    "case_type",
    "run_name",
    "created_at",
    "input_file_name",
    "molecule_name",
    "backend",
    "scf_method",
    "basis",
    "dft_grid_level",
    "molecule_unit",
    "optimize_geometry",
    "modes",
    "grid_kind",
    "points",
    "probability_grid_nsigma",
    "uniform_grid_scan_zp",
    "max_displacement_bohr",
    "poly_degree",
    "poly_degree_sweep",
    "run_dvr",
    "dvr_grid_points",
    "mode_index",
    "analysis_json",
]

TIDY_COLUMNS = RUN_INPUT_COLUMNS + [
    "metric_section",
    "metric_role",
    "metric_key",
    "metric_label",
    "metric_unit",
    "metric_value",
]

MATRIX_ID_COLUMNS = [
    "metric_section",
    "metric_role",
    "metric_key",
    "metric_label",
    "metric_unit",
]

REQUIRED_NEW_SETTINGS_KEYS = {
    "poly_degree_sweep",
}

REQUIRED_NEW_METRIC_KEYS = {
    "poly_degree_sweep_results",
    "total_fit_anharm_ratio_max_zp",
    "total_fit_anharm_ratio_max_zp_sweep_range",
}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Build comparison CSVs from explicitly listed run output "
            "directories or analysis.json files."
        )
    )
    parser.add_argument(
        "inputs",
        nargs="+",
        type=Path,
        help=(
            "Run output directories containing a direct analysis.json, or direct "
            "analysis.json files. Parent directories are not searched."
        ),
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("combined_run_metrics.csv"),
        help="Tidy sectioned output CSV path. Defaults to combined_run_metrics.csv.",
    )
    parser.add_argument(
        "--matrix-output",
        type=Path,
        default=None,
        help=(
            "Wide matrix output CSV path. Defaults to the tidy output name with "
            "'_matrix' before the suffix."
        ),
    )
    return parser.parse_args(argv)


def display_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def discover_analysis_json(input_paths: list[Path]) -> list[Path]:
    analysis_paths: list[Path] = []
    seen: set[Path] = set()

    for input_path in input_paths:
        path = input_path.resolve()
        if path.is_file():
            candidates = [path]
        elif (path / "analysis.json").is_file():
            candidates = [path / "analysis.json"]
        elif path.is_dir():
            raise ValueError(f"Directory does not contain analysis.json: {input_path}")
        else:
            raise FileNotFoundError(f"No such input path: {input_path}")

        for candidate in candidates:
            if candidate.name != "analysis.json":
                raise ValueError(f"Expected analysis.json, got: {candidate}")
            resolved = candidate.resolve()
            if resolved not in seen:
                seen.add(resolved)
                analysis_paths.append(resolved)

    return analysis_paths


def csv_value(value: Any) -> Any:
    if value is None or isinstance(value, str | int | float | bool):
        return value
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def case_type(settings: dict[str, Any]) -> str:
    backend = settings.get("backend")
    if backend == "analytic":
        return "analytic"
    return "molecular"


def require_keys(
    data: dict[str, Any],
    required_keys: set[str],
    *,
    label: str,
    analysis_path: Path,
) -> None:
    missing = sorted(required_keys - data.keys())
    if missing:
        missing_keys = ", ".join(missing)
        raise ValueError(
            f"{analysis_path} is not a new-format analysis.json: "
            f"missing {missing_keys} in {label}"
        )


def validate_new_format(
    analysis_path: Path,
    settings: dict[str, Any],
    metrics: dict[str, Any],
) -> None:
    require_keys(
        settings,
        REQUIRED_NEW_SETTINGS_KEYS,
        label="settings",
        analysis_path=analysis_path,
    )
    require_keys(
        metrics,
        REQUIRED_NEW_METRIC_KEYS,
        label="scan.metrics",
        analysis_path=analysis_path,
    )

    sweep = settings["poly_degree_sweep"]
    if not isinstance(sweep, list) or not sweep:
        raise ValueError(
            f"{analysis_path} is not a new-format analysis.json: "
            "settings.poly_degree_sweep must be a non-empty list"
        )

    sweep_results = metrics["poly_degree_sweep_results"]
    if not isinstance(sweep_results, dict) or not sweep_results:
        raise ValueError(
            f"{analysis_path} is not a new-format analysis.json: "
            "scan.metrics.poly_degree_sweep_results must be a non-empty object"
        )


def input_file_name(settings: dict[str, Any]) -> str:
    config_path = settings.get("config_path")
    if not config_path:
        return ""
    return Path(str(config_path)).name


def top_level_metric_values(metrics: dict[str, Any]) -> dict[str, Any]:
    return {
        key: csv_value(value)
        for key, value in metrics.items()
        if not isinstance(value, (dict, list))
    }


def metric_descriptors(metric_keys: set[str]) -> list[dict[str, str]]:
    descriptors: list[dict[str, str]] = []
    seen: set[str] = set()

    for section in REPORT_SECTIONS:
        for role in ("main", "additional"):
            for key in section[role]:
                if key in metric_keys and key not in seen:
                    descriptors.append(metric_descriptor(key, section["title"], role))
                    seen.add(key)

    for key in sorted(metric_keys - seen):
        section = "Reference values" if key.startswith("reference_") else "Other metrics"
        descriptors.append(metric_descriptor(key, section, "additional"))

    return descriptors


def metric_descriptor(key: str, section: str, role: str) -> dict[str, str]:
    return {
        "metric_section": section,
        "metric_role": role,
        "metric_key": key,
        "metric_label": METRIC_LABELS.get(key, key),
        "metric_unit": METRIC_UNITS.get(key, ""),
    }


def scan_record_from_scan(
    analysis_path: Path,
    payload: dict[str, Any],
    scan: dict[str, Any],
) -> dict[str, Any]:
    settings = payload.get("settings", {})
    metrics = scan.get("metrics", {})
    if not isinstance(settings, dict):
        raise ValueError(f"Expected object at settings in {analysis_path}")
    if not isinstance(metrics, dict):
        raise ValueError(f"Expected object at scan.metrics in {analysis_path}")

    validate_new_format(analysis_path, settings, metrics)

    molecule_name = settings.get("molecule_name", "")
    record = {
        "case_name": molecule_name or payload.get("run_name", ""),
        "case_type": case_type(settings),
        "run_name": payload.get("run_name", ""),
        "created_at": payload.get("created_at", ""),
        "input_file_name": input_file_name(settings),
        "molecule_name": molecule_name,
        "backend": settings.get("backend", ""),
        "scf_method": settings.get("scf_method", ""),
        "basis": settings.get("basis", ""),
        "dft_grid_level": settings.get("dft_grid_level", ""),
        "molecule_unit": settings.get("molecule_unit", ""),
        "optimize_geometry": settings.get("optimize_geometry", ""),
        "modes": csv_value(settings.get("modes", "")),
        "grid_kind": settings.get("grid_kind", ""),
        "points": settings.get("points", ""),
        "probability_grid_nsigma": settings.get("probability_grid_nsigma", ""),
        "uniform_grid_scan_zp": settings.get("uniform_grid_scan_zp", ""),
        "max_displacement_bohr": settings.get("max_displacement_bohr", ""),
        "poly_degree": settings.get("poly_degree", ""),
        "poly_degree_sweep": csv_value(settings.get("poly_degree_sweep", "")),
        "run_dvr": settings.get("run_dvr", ""),
        "dvr_grid_points": settings.get("dvr_grid_points", ""),
        "mode_index": scan.get("mode_index", ""),
        "analysis_json": display_path(analysis_path),
    }

    record["_metrics"] = top_level_metric_values(metrics)
    return record


def scan_records_from_analysis(analysis_path: Path) -> list[dict[str, Any]]:
    with open(analysis_path, encoding="utf-8") as handle:
        payload = json.load(handle)

    scans = payload.get("scans")
    if not isinstance(scans, list):
        raise ValueError(f"Expected list at scans in {analysis_path}")

    return [scan_record_from_scan(analysis_path, payload, scan) for scan in scans]


def all_metric_keys(records: list[dict[str, Any]]) -> set[str]:
    keys: set[str] = set()
    for record in records:
        keys.update(record["_metrics"].keys())
    return keys


def tidy_rows(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    descriptors = metric_descriptors(all_metric_keys(records))
    rows: list[dict[str, Any]] = []
    for descriptor in descriptors:
        key = descriptor["metric_key"]
        for record in records:
            metrics = record["_metrics"]
            if key not in metrics:
                continue
            row = {column: record.get(column, "") for column in RUN_INPUT_COLUMNS}
            row.update(descriptor)
            row["metric_value"] = metrics[key]
            rows.append(row)
    return rows


def comparison_column(record: dict[str, Any]) -> str:
    molecule = record.get("molecule_name") or record.get("case_name") or "case"
    run_name = record.get("run_name") or "run"
    mode_index = record.get("mode_index")
    return f"{molecule}__{run_name}__mode{mode_index}"


def assign_comparison_columns(records: list[dict[str, Any]]) -> list[str]:
    columns: list[str] = []
    counts: dict[str, int] = {}
    for record in records:
        base_column = comparison_column(record)
        count = counts.get(base_column, 0) + 1
        counts[base_column] = count
        column = base_column if count == 1 else f"{base_column}_{count}"
        record["_comparison_column"] = column
        columns.append(column)
    return columns


def matrix_rows(records: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], list[str]]:
    comparison_columns = assign_comparison_columns(records)
    descriptors = metric_descriptors(all_metric_keys(records))
    rows: list[dict[str, Any]] = []

    for descriptor in descriptors:
        key = descriptor["metric_key"]
        row = {column: descriptor[column] for column in MATRIX_ID_COLUMNS}
        for record in records:
            row[record["_comparison_column"]] = record["_metrics"].get(key, "")
        rows.append(row)

    return rows, comparison_columns


def default_matrix_output_path(output_path: Path) -> Path:
    suffix = output_path.suffix or ".csv"
    stem = output_path.stem if output_path.suffix else output_path.name
    return output_path.with_name(f"{stem}_matrix{suffix}")


def write_csv(output_path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def collect_metrics(
    input_paths: list[Path],
    output_path: Path,
    matrix_output_path: Path | None = None,
) -> tuple[Path, Path, int, int, int]:
    analysis_paths = discover_analysis_json(input_paths)
    records: list[dict[str, Any]] = []
    for analysis_path in analysis_paths:
        records.extend(scan_records_from_analysis(analysis_path))

    if matrix_output_path is None:
        matrix_output_path = default_matrix_output_path(output_path)

    tidy = tidy_rows(records)
    matrix, comparison_columns = matrix_rows(records)

    write_csv(output_path, tidy, TIDY_COLUMNS)
    write_csv(matrix_output_path, matrix, MATRIX_ID_COLUMNS + comparison_columns)
    return output_path, matrix_output_path, len(analysis_paths), len(records), len(tidy)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    (
        output_path,
        matrix_output_path,
        analysis_count,
        scan_count,
        metric_row_count,
    ) = collect_metrics(
        args.inputs,
        args.output,
        args.matrix_output,
    )
    print(
        f"Wrote {metric_row_count} metric rows from {scan_count} scan rows "
        f"in {analysis_count} analysis.json files to {display_path(output_path)}"
    )
    print(f"Wrote sectioned metrics matrix CSV to {display_path(matrix_output_path)}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"collect_run_metrics.py: error: {exc}", file=sys.stderr)
        raise SystemExit(1) from exc
