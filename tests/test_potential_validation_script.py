import sys
from pathlib import Path


SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import run_potential_validation


def test_validation_cases_include_harmonic_and_morse_controls():
    cases = run_potential_validation.validation_cases()
    names = [case.name for case in cases]

    assert names == ["analytic-harmonic", "analytic-morse"]


def test_analytic_references_have_expected_signs():
    harmonic, morse = run_potential_validation.validation_cases()

    assert harmonic.references["reference_shift_cm"] == 0.0
    assert harmonic.references["reference_spacing_drop_cm"] == 0.0

    assert morse.references["reference_shift_cm"] < 0.0
    assert morse.references["reference_spacing_drop_cm"] > 0.0
    assert morse.references["reference_k3_hartree_per_bohr3"] < 0.0
    assert morse.references["reference_k4_hartree_per_bohr4"] > 0.0
