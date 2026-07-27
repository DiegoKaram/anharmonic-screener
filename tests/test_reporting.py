import csv
import json

import numpy as np

from anharmonic_screener.reporting import append_run_index, build_run_name, write_run_json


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
