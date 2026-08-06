import csv
import json

import numpy as np

from anharmonic_screener.models import AnalysisResult, HarmonicSummary, ModeMetrics
from anharmonic_screener.reporting import (
    append_run_index,
    build_run_name,
    render_markdown_report,
    write_run_json,
)


def test_run_json_and_index_include_parameters_and_results(tmp_path):
    settings = {
        "molecule_name": "CO",
        "scf_method": "b3lyp",
        "basis": "cc-pVDZ",
        "grid_kind": "probability",
        "points": 9,
        "modes": [0],
    }
    run_name = build_run_name(settings, timestamp="20260716-120000")
    payload = {
        "run_name": run_name,
        "settings": settings,
        "scans": [
            {
                "mode_index": 0,
                "q_bohr": np.array([-0.1, 0.0, 0.1]),
                "metrics": {"cubic_ratio_zp": 0.12},
            }
        ],
    }

    json_path = tmp_path / f"{run_name}.json"
    write_run_json(json_path, payload)
    data = json.loads(json_path.read_text())

    assert data["run_name"] == run_name
    assert data["settings"]["scf_method"] == "b3lyp"
    assert data["scans"][0]["q_bohr"] == [-0.1, 0.0, 0.1]

    csv_path = tmp_path / "runs_index.csv"
    append_run_index(
        csv_path,
        rows=[
            {
                "run_name": run_name,
                "mode_index": 0,
                "molecule_name": "CO",
                "cubic_ratio_zp": 0.12,
            }
        ],
        fieldnames=["run_name", "mode_index", "molecule_name", "cubic_ratio_zp"],
    )

    with open(csv_path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert rows == [
        {
            "run_name": run_name,
            "mode_index": "0",
            "molecule_name": "CO",
            "cubic_ratio_zp": "0.12",
        }
    ]


def test_run_name_hash_ignores_local_output_metadata():
    settings = {
        "run_name": "same-calculation",
        "molecule_name": "CO",
        "scf_method": "b3lyp",
        "basis": "cc-pVDZ",
        "grid_kind": "probability",
        "points": 9,
        "config_path": "/tmp/a.toml",
        "runs_dir": "/tmp/runs-a",
        "write_markdown": True,
    }
    moved_settings = {
        **settings,
        "config_path": "/different/b.toml",
        "runs_dir": "/different/runs-b",
        "write_markdown": False,
    }

    first = build_run_name(settings, timestamp="20260720-120000")
    second = build_run_name(moved_settings, timestamp="20260720-120000")

    assert first == second


def test_markdown_report_groups_health_checks_and_names_rms_residuals():
    result = AnalysisResult(
        run_name="report-test",
        created_at="2026-07-28T10:00:00",
        settings={},
        harmonic=HarmonicSummary(
            freq_wavenumber=np.array([1000.0]),
            reduced_mass=np.array([1.0]),
            force_const_au=np.array([1.0]),
        ),
        scans=[],
        mode_metrics=[
            ModeMetrics(
                mode_index=0,
                metrics={
                    "fit_frequency_shift_percent": 0.0,
                    "fit_k_shift_percent": 0.0,
                    "harmonic_wavenumber_cm": 1000.0,
                    "fit_wavenumber_cm": 1000.0,
                    "k_harm_hartree_per_bohr2": 1.0,
                    "k2_fit_hartree_per_bohr2": 1.0,
                    "cubic_ratio_zp": 0.0,
                    "quartic_ratio_zp": 0.0,
                    "total_fit_anharm_ratio_max_zp": 0.0,
                    "total_fit_anharm_ratio_plus_zp": 0.0,
                    "total_fit_anharm_ratio_minus_zp": 0.0,
                    "rms_anharm_cm": 0.0,
                    "rms_anharm_hartree": 0.0,
                    "rms_anharm_over_zpe": 0.0,
                    "rms_anharm_over_scan_span": 0.0,
                    "poly_fit_rms_residual_cm": 0.0,
                    "poly_fit_rms_residual_hartree": 0.0,
                    "poly_fit_rms_residual_over_scan_span": 0.0,
                    "cubic_ratio_zp_sweep_min": 0.0,
                    "cubic_ratio_zp_sweep_max": 0.0,
                    "cubic_ratio_zp_sweep_range": 0.0,
                    "quartic_ratio_zp_sweep_min": 0.0,
                    "quartic_ratio_zp_sweep_max": 0.0,
                    "quartic_ratio_zp_sweep_range": 0.0,
                    "total_fit_anharm_ratio_max_zp_sweep_min": 0.0,
                    "total_fit_anharm_ratio_max_zp_sweep_max": 0.0,
                    "total_fit_anharm_ratio_max_zp_sweep_range": 0.0,
                    "rms_anharm_over_zpe_sweep_min": 0.0,
                    "rms_anharm_over_zpe_sweep_max": 0.0,
                    "rms_anharm_over_zpe_sweep_range": 0.0,
                    "fit_k_shift_percent_sweep_min": 0.0,
                    "fit_k_shift_percent_sweep_max": 0.0,
                    "fit_k_shift_percent_sweep_range": 0.0,
                    "gradient_ratio_zp_sweep_min": 0.0,
                    "gradient_ratio_zp_sweep_max": 0.0,
                    "softening_plus_zp": 0.0,
                    "softening_minus_zp": 0.0,
                    "softening_avg_zp": 0.0,
                    "asymmetry_max": 0.0,
                    "asymmetry_mean": 0.0,
                    "gradient_ratio_zp": 0.0,
                    "harmonic_metadata_relative_difference": 0.0,
                    "scan_half_width_over_qzp": 4.0,
                    "computed_harmonic_wavenumber_cm": 1000.0,
                    "gradient_fit_hartree_per_bohr": 0.0,
                    "q_zp_bohr": 0.1,
                    "dvr_shift_cm": 0.0,
                    "dvr_edge_probability_e0": 0.0,
                    "dvr_edge_probability_e1": 0.0,
                    "dvr_fundamental_cm": 1000.0,
                    "dvr_spacing_drop_cm": 0.0,
                },
            )
        ],
    )

    report = render_markdown_report(result)

    assert report.startswith("# Normal-Mode Harmonic Departure Report: report-test")
    assert "not a coupled-mode anharmonic treatment" in report
    assert "experimental fundamental-frequency prediction" in report
    assert "Signed cubic coefficients depend on the arbitrary normal-mode orientation" in report
    assert "## Harmonic Mode References" in report
    assert "harmonic reference wavenumber" in report
    assert "#### Harmonic reference vs fitted curvature" in report
    assert "#### Polynomial shape diagnostics" in report
    assert "max total fitted anharm ratio at q_zp" in report
    assert "#### Polynomial degree stability" in report
    assert "quartic ratio sweep range" in report
    assert "max total fitted anharm ratio sweep range" in report
    assert "#### Fit and scan health checks" in report
    assert "#### 1D DVR sanity checks" in report
    assert "1D DVR first-spacing delta vs harmonic" in report
    assert "sample RMS PES-harmonic residual" in report
    assert "polynomial fit RMS residual" in report
    assert "RMS anharmonicity" not in report
    assert "Anharmonicity Report" not in report
