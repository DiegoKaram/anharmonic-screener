import json

import numpy as np

from anharmonic_screener.models import (
    AnalysisResult,
    HarmonicSummary,
    ModeMetrics,
    ModeScanData,
)
from anharmonic_screener.config import AnalysisConfig
from anharmonic_screener.persistence import (
    create_run_dir,
    save_raw_analysis,
    save_report_error,
    save_summary_csv,
)
from anharmonic_screener.pipeline import save_outputs


def example_result(run_name="example-run"):
    settings = {
        "molecule_name": "CO",
        "scf_method": "b3lyp",
        "basis": "cc-pVDZ",
        "grid_kind": "probability",
        "points": 5,
    }
    scan = ModeScanData(
        mode_index=0,
        q_bohr=np.array([-0.1, 0.0, 0.1]),
        energies_hartree=np.array([-1.0, -1.01, -1.0]),
        relative_energies_hartree=np.array([0.01, 0.0, 0.01]),
        k_harm_hartree_per_bohr2=1.0,
        reduced_mass_amu=1.0,
        harmonic_wavenumber_cm=1000.0,
    )
    metrics = ModeMetrics(
        mode_index=0,
        metrics={
            "fit_frequency_shift_percent": 0.0,
            "fit_k_shift_percent": 0.0,
            "cubic_ratio_zp": 0.0,
            "quartic_ratio_zp": 0.1,
            "rms_anharm_cm": 1.0,
            "softening_plus_zp": 0.0,
            "softening_minus_zp": 0.0,
            "softening_avg_zp": 0.0,
            "asymmetry_max": 0.0,
            "dvr_shift_cm": 0.0,
            "dvr_edge_probability_e0": 0.0,
            "dvr_edge_probability_e1": 0.0,
        },
        dvr_levels_hartree=np.array([0.0, 0.01]),
    )
    return AnalysisResult(
        run_name=run_name,
        created_at="2026-07-17T12:00:00",
        settings=settings,
        harmonic=HarmonicSummary(
            freq_wavenumber=np.array([1000.0]),
            reduced_mass=np.array([1.0]),
            force_const_au=np.array([1.0]),
        ),
        scans=[scan],
        mode_metrics=[metrics],
    )


def test_raw_analysis_json_is_canonical_checkpoint(tmp_path):
    result = example_result()

    path = save_raw_analysis(tmp_path, result)
    data = json.loads(path.read_text())

    assert data["run_name"] == "example-run"
    assert data["settings"]["molecule_name"] == "CO"
    assert data["scans"][0]["q_bohr"] == [-0.1, 0.0, 0.1]
    assert data["scans"][0]["metrics"]["quartic_ratio_zp"] == 0.1


def test_summary_csv_and_report_error_are_independent_artifacts(tmp_path):
    result = example_result()

    summary = save_summary_csv(tmp_path, result)
    error = save_report_error(tmp_path, RuntimeError("formatter failed"))

    assert summary.exists()
    assert "example-run" in summary.read_text()
    assert error.exists()
    assert "formatter failed" in error.read_text()


def test_create_run_dir_avoids_collisions(tmp_path):
    settings = example_result().settings
    first_name, first_dir = create_run_dir(settings, str(tmp_path))
    second_name, second_dir = create_run_dir(settings, str(tmp_path))

    assert first_dir.exists()
    assert second_dir.exists()
    assert first_name != second_name


def test_save_outputs_creates_checkpointed_run_directory(tmp_path):
    config = AnalysisConfig(
        run_name="checkpoint-test",
        runs_dir=str(tmp_path),
        write_run_files=True,
        write_markdown=False,
        run_index_csv="runs_index.csv",
    )
    result = example_result()
    result.settings = config.to_dict()

    artifacts = save_outputs(config, result)

    assert artifacts["run_name"] == result.run_name
    assert artifacts["analysis_json"] is not None
    assert artifacts["summary_csv"] is not None
    assert artifacts["report_md"] is None
    assert (tmp_path / "runs_index.csv").exists()
