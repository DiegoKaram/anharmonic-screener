import csv
import json
import sys
from pathlib import Path


SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import collect_run_metrics


def new_format_metrics(metrics):
    return {
        "total_fit_anharm_ratio_max_zp": 0.03,
        "total_fit_anharm_ratio_max_zp_sweep_range": 0.001,
        "poly_degree_sweep_results": {
            "4": {"total_fit_anharm_ratio_max_zp": 0.03},
            "6": {"total_fit_anharm_ratio_max_zp": 0.031},
        },
        **metrics,
    }


def write_analysis(path, *, run_name, molecule_name, mode_metrics):
    path.mkdir(parents=True)
    payload = {
        "run_name": run_name,
        "created_at": "2026-07-30T10:00:00",
        "settings": {
            "config_path": f"/repo/configs/{molecule_name.lower()}_b3lyp_ccpvqz.toml",
            "molecule_name": molecule_name,
            "backend": "pyscf",
            "scf_method": "b3lyp",
            "basis": "cc-pVQZ",
            "dft_grid_level": 7,
            "grid_kind": "probability",
            "points": 51,
            "poly_degree": 4,
            "poly_degree_sweep": [4, 5, 6, 8],
            "dvr_grid_points": 401,
        },
        "harmonic": {
            "freq_wavenumber": [1000.0],
            "reduced_mass": [1.0],
            "force_const_au": [1.0],
        },
        "scans": [
            {
                "mode_index": mode_index,
                "q_bohr": [-0.1, 0.0, 0.1],
                "energies_hartree": [0.01, 0.0, 0.01],
                "relative_energies_hartree": [0.01, 0.0, 0.01],
                "k_harm_hartree_per_bohr2": 1.0,
                "reduced_mass_amu": 1.0,
                "harmonic_wavenumber_cm": 1000.0,
                "dvr_levels_hartree": [0.0, 0.01],
                "metrics": metrics,
            }
            for mode_index, metrics in mode_metrics
        ],
    }
    analysis_path = path / "analysis.json"
    analysis_path.write_text(json.dumps(payload), encoding="utf-8")
    return analysis_path


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_collects_run_directories_into_tidy_and_matrix_csvs(tmp_path):
    run_dir = tmp_path / "runs" / "co-run"
    write_analysis(
        run_dir,
        run_name="co-run",
        molecule_name="CO",
        mode_metrics=[
            (
                0,
                {
                    "cubic_ratio_zp": 0.1,
                    "poly_degree_sweep_results": {
                        "4": {
                            "cubic_ratio_zp": 0.1,
                            "total_fit_anharm_ratio_max_zp": 0.03,
                        },
                        "6": {
                            "cubic_ratio_zp": 0.2,
                            "total_fit_anharm_ratio_max_zp": 0.031,
                        },
                    },
                    "total_fit_anharm_ratio_max_zp": 0.03,
                    "total_fit_anharm_ratio_max_zp_sweep_range": 0.001,
                },
            )
        ],
    )
    output = tmp_path / "combined.csv"

    (
        output_path,
        matrix_output_path,
        analysis_count,
        scan_count,
        metric_row_count,
    ) = collect_run_metrics.collect_metrics(
        [run_dir],
        output,
    )

    rows = read_csv(output_path)
    matrix = read_csv(matrix_output_path)
    assert analysis_count == 1
    assert scan_count == 1
    assert metric_row_count == len(rows)

    cubic_rows = [row for row in rows if row["metric_key"] == "cubic_ratio_zp"]
    assert len(cubic_rows) == 1
    cubic = cubic_rows[0]
    assert cubic["run_name"] == "co-run"
    assert cubic["input_file_name"] == "co_b3lyp_ccpvqz.toml"
    assert cubic["molecule_name"] == "CO"
    assert cubic["backend"] == "pyscf"
    assert cubic["basis"] == "cc-pVQZ"
    assert cubic["dft_grid_level"] == "7"
    assert cubic["poly_degree"] == "4"
    assert cubic["metric_section"] == "Polynomial shape diagnostics"
    assert cubic["metric_role"] == "main"
    assert cubic["metric_label"] == "cubic ratio at q_zp"
    assert cubic["metric_value"] == "0.1"
    assert "poly_degree_sweep_results" not in cubic
    assert "q_bohr" not in cubic

    assert matrix_output_path == tmp_path / "combined_matrix.csv"
    matrix_cubic = [row for row in matrix if row["metric_key"] == "cubic_ratio_zp"][0]
    assert matrix_cubic["metric_section"] == "Polynomial shape diagnostics"
    assert matrix_cubic["metric_label"] == "cubic ratio at q_zp"
    assert matrix_cubic["CO__co-run__mode0"] == "0.1"
    assert "run_name" not in matrix_cubic
    assert "backend" not in matrix_cubic


def test_collects_explicit_run_directories_and_deduplicates(tmp_path):
    runs_root = tmp_path / "runs"
    first = write_analysis(
        runs_root / "h2-run",
        run_name="h2-run",
        molecule_name="H2",
        mode_metrics=[(0, new_format_metrics({"quartic_ratio_zp": 0.01}))],
    )
    write_analysis(
        runs_root / "hf-run",
        run_name="hf-run",
        molecule_name="HF",
        mode_metrics=[(0, new_format_metrics({"quartic_ratio_zp": 0.02}))],
    )
    output = tmp_path / "combined.csv"

    _, _, analysis_count, scan_count, metric_row_count = collect_run_metrics.collect_metrics(
        [runs_root / "h2-run", runs_root / "hf-run", first],
        output,
    )

    rows = read_csv(output)
    assert analysis_count == 2
    assert scan_count == 2
    assert metric_row_count == len(rows)
    quartic_rows = [row for row in rows if row["metric_key"] == "quartic_ratio_zp"]
    assert [row["run_name"] for row in quartic_rows] == ["h2-run", "hf-run"]


def test_rejects_parent_directories_without_direct_analysis_json(tmp_path):
    runs_root = tmp_path / "runs"
    write_analysis(
        runs_root / "h2-run",
        run_name="h2-run",
        molecule_name="H2",
        mode_metrics=[(0, new_format_metrics({"quartic_ratio_zp": 0.01}))],
    )

    try:
        collect_run_metrics.collect_metrics([runs_root], tmp_path / "combined.csv")
    except ValueError as exc:
        assert "Directory does not contain analysis.json" in str(exc)
    else:
        raise AssertionError("parent output directories should be rejected")


def test_rejects_old_json_format_without_degree_sweep_results(tmp_path):
    run_dir = tmp_path / "runs" / "old-run"
    write_analysis(
        run_dir,
        run_name="old-run",
        molecule_name="CO",
        mode_metrics=[(0, {"cubic_ratio_zp": 0.1})],
    )

    try:
        collect_run_metrics.collect_metrics([run_dir], tmp_path / "combined.csv")
    except ValueError as exc:
        assert "not a new-format analysis.json" in str(exc)
        assert "poly_degree_sweep_results" in str(exc)
    else:
        raise AssertionError("old-format analysis.json should be rejected")
