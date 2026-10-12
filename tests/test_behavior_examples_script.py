import csv
import math
import sys
from pathlib import Path


SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import run_behavior_examples


def analyzed_examples():
    examples = run_behavior_examples.read_examples()
    run_behavior_examples.calculate_metrics(examples)
    return {example.key: example for example in examples}


def test_co_and_hf_show_weak_and_strong_self_anharmonicity():
    examples = analyzed_examples()
    co = examples[("CO", 0)].metrics
    hf = examples[("HF", 0)].metrics

    for metric in [
        "cubic_ratio_zp",
        "quartic_ratio_zp",
        "total_fit_anharm_ratio_max_zp",
        "rms_anharm_over_zpe",
    ]:
        assert hf[metric] > co[metric]

    assert math.isnan(co["dvr_shift_cm"])
    assert math.isnan(hf["dvr_shift_cm"])


def test_water_modes_show_why_the_metrics_are_complementary():
    examples = analyzed_examples()
    bend = examples[("H2O", 0)].metrics
    symmetric = examples[("H2O", 1)].metrics
    antisymmetric = examples[("H2O", 2)].metrics

    assert symmetric["total_fit_anharm_ratio_max_zp"] > bend[
        "total_fit_anharm_ratio_max_zp"
    ]
    assert antisymmetric["cubic_ratio_zp"] < 1.0e-6
    assert antisymmetric["quartic_ratio_zp"] > 1.0e-3
    assert antisymmetric["rms_anharm_over_zpe"] > 0.1


def test_writes_one_readable_summary_row_per_mode(tmp_path):
    examples = list(analyzed_examples().values())
    output = tmp_path / "behavior_summary.csv"

    run_behavior_examples.write_summary(examples, output)

    with output.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 5
    assert rows[0]["mode_label"] == "CO stretch"
    assert rows[-1]["mode_label"] == "antisymmetric stretch"
    assert "dvr_shift_cm" not in rows[0]
