"""Run the screener metrics on analytic one-dimensional validation potentials."""

from __future__ import annotations

import csv
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from anharmonic_screener.config import AnalysisConfig
from anharmonic_screener.models import HarmonicSummary, ModeScanData
from anharmonic_screener.pipeline import (
    analyze_scans,
    build_analysis_result,
    q_grid_for_mode,
    save_outputs,
)
from anharmonic_screener.reporting import format_metric, terminal_summary
from anharmonic_screener.units import (
    HARTREE_TO_CM,
    harmonic_wavenumber_cm,
    reduced_mass_amu_to_electron_mass,
)


OUTPUT_ROOT = REPO_ROOT / "runs_data" / "potential_validation"
VALIDATION_COMPARISONS = [
    (
        "fundamental frequency",
        "reference_fundamental_cm",
        "dvr_fundamental_cm",
    ),
    (
        "fundamental shift",
        "reference_shift_cm",
        "dvr_shift_cm",
    ),
    (
        "spacing drop",
        "reference_spacing_drop_cm",
        "dvr_spacing_drop_cm",
    ),
    (
        "cubic coefficient",
        "reference_k3_hartree_per_bohr3",
        "k3_fit_hartree_per_bohr3",
    ),
    (
        "quartic coefficient",
        "reference_k4_hartree_per_bohr4",
        "k4_fit_hartree_per_bohr4",
    ),
]


def print_input_files() -> None:
    print("Input files: none")
    print(
        "Input data: analytic potential definitions in "
        "scripts/run_potential_validation.py"
    )
    print()


@dataclass(frozen=True)
class PotentialCase:
    name: str
    description: str
    reduced_mass_amu: float
    k_harm_hartree_per_bohr2: float
    potential_hartree: Callable[[np.ndarray], np.ndarray]
    references: dict[str, float | str]


def harmonic_potential(k_harm_hartree_per_bohr2: float) -> Callable[[np.ndarray], np.ndarray]:
    def potential(q_bohr: np.ndarray) -> np.ndarray:
        return 0.5 * k_harm_hartree_per_bohr2 * q_bohr**2

    return potential


def morse_potential(
    de_hartree: float,
    a_bohr_inv: float,
) -> Callable[[np.ndarray], np.ndarray]:
    def potential(q_bohr: np.ndarray) -> np.ndarray:
        return de_hartree * (1.0 - np.exp(-a_bohr_inv * q_bohr)) ** 2

    return potential


def harmonic_reference(reduced_mass_amu: float, k_harm_hartree_per_bohr2: float) -> dict:
    harmonic_cm = harmonic_wavenumber_cm(k_harm_hartree_per_bohr2, reduced_mass_amu)
    return {
        "reference_model": "exact harmonic oscillator",
        "reference_fundamental_cm": harmonic_cm,
        "reference_shift_cm": 0.0,
        "reference_spacing_drop_cm": 0.0,
        "reference_k3_hartree_per_bohr3": 0.0,
        "reference_k4_hartree_per_bohr4": 0.0,
    }


def morse_reference(
    reduced_mass_amu: float,
    k_harm_hartree_per_bohr2: float,
    de_hartree: float,
    a_bohr_inv: float,
) -> dict:
    mu_electron_mass = reduced_mass_amu_to_electron_mass(reduced_mass_amu)
    omega_hartree = np.sqrt(k_harm_hartree_per_bohr2 / mu_electron_mass)
    harmonic_cm = omega_hartree * HARTREE_TO_CM
    fundamental_hartree = omega_hartree - omega_hartree**2 / (2.0 * de_hartree)
    fundamental_cm = fundamental_hartree * HARTREE_TO_CM
    spacing_drop_cm = omega_hartree**2 / (2.0 * de_hartree) * HARTREE_TO_CM

    return {
        "reference_model": "exact Morse oscillator",
        "reference_de_hartree": de_hartree,
        "reference_a_bohr_inv": a_bohr_inv,
        "reference_harmonic_cm": harmonic_cm,
        "reference_fundamental_cm": fundamental_cm,
        "reference_shift_cm": fundamental_cm - harmonic_cm,
        "reference_spacing_drop_cm": spacing_drop_cm,
        "reference_k3_hartree_per_bohr3": -6.0 * de_hartree * a_bohr_inv**3,
        "reference_k4_hartree_per_bohr4": 14.0 * de_hartree * a_bohr_inv**4,
    }


def validation_cases() -> list[PotentialCase]:
    harmonic_mu = 1.0
    harmonic_k = 0.20

    morse_mu = 1.0
    morse_k = 0.20
    morse_de = 0.20
    morse_a = np.sqrt(morse_k / (2.0 * morse_de))

    return [
        PotentialCase(
            name="analytic-harmonic",
            description="Exact zero-control harmonic oscillator.",
            reduced_mass_amu=harmonic_mu,
            k_harm_hartree_per_bohr2=harmonic_k,
            potential_hartree=harmonic_potential(harmonic_k),
            references=harmonic_reference(harmonic_mu, harmonic_k),
        ),
        PotentialCase(
            name="analytic-morse",
            description="Exact asymmetric anharmonic oscillator control.",
            reduced_mass_amu=morse_mu,
            k_harm_hartree_per_bohr2=morse_k,
            potential_hartree=morse_potential(morse_de, morse_a),
            references=morse_reference(morse_mu, morse_k, morse_de, morse_a),
        ),
    ]


def case_config(case: PotentialCase) -> AnalysisConfig:
    return AnalysisConfig(
        run_name=case.name,
        molecule_name=case.name,
        backend="analytic",
        basis="analytic-potential",
        scf_method="analytic",
        optimize_geometry=False,
        debug=False,
        modes=[0],
        grid_kind="uniform",
        points=201,
        probability_grid_nsigma=4.0,
        uniform_grid_scan_zp=8.0,
        poly_degree=4,
        run_dvr=True,
        dvr_grid_points=1200,
        write_run_files=True,
        write_markdown=True,
        runs_dir=str(OUTPUT_ROOT),
        run_index_csv="runs_index.csv",
    )


def harmonic_summary(case: PotentialCase) -> HarmonicSummary:
    force_const_au = case.k_harm_hartree_per_bohr2 / case.reduced_mass_amu
    return HarmonicSummary(
        freq_wavenumber=np.array(
            [
                harmonic_wavenumber_cm(
                    case.k_harm_hartree_per_bohr2,
                    case.reduced_mass_amu,
                )
            ]
        ),
        reduced_mass=np.array([case.reduced_mass_amu]),
        force_const_au=np.array([force_const_au]),
    )


def scan_case(case: PotentialCase, config: AnalysisConfig) -> tuple[HarmonicSummary, ModeScanData]:
    harmonic = harmonic_summary(case)
    q_grid = q_grid_for_mode(harmonic, 0, config)
    e_rel_hartree = case.potential_hartree(q_grid)
    scan = ModeScanData(
        mode_index=0,
        q_bohr=q_grid,
        energies_hartree=e_rel_hartree,
        relative_energies_hartree=e_rel_hartree,
        k_harm_hartree_per_bohr2=case.k_harm_hartree_per_bohr2,
        reduced_mass_amu=case.reduced_mass_amu,
        harmonic_wavenumber_cm=float(harmonic.freq_wavenumber[0]),
    )
    return harmonic, scan


def validation_difference(expected: float | str | None, obtained: float | str | None) -> float:
    try:
        return float(obtained) - float(expected)
    except (TypeError, ValueError):
        return np.nan


def print_expected_vs_obtained(metrics: dict[str, float | str]) -> None:
    print("\nExpected vs obtained validation values")
    print(f"  reference model: {metrics.get('reference_model', 'n/a')}")
    print(f"  {'quantity':24s} {'expected':>22s} {'obtained':>22s} {'difference':>22s}")
    for label, expected_key, obtained_key in VALIDATION_COMPARISONS:
        expected = metrics.get(expected_key)
        obtained = metrics.get(obtained_key)
        difference = validation_difference(expected, obtained)
        print(
            f"  {label:24s} "
            f"{format_metric(obtained_key, expected):>22s} "
            f"{format_metric(obtained_key, obtained):>22s} "
            f"{format_metric(obtained_key, difference):>22s}"
        )


def run_case(case: PotentialCase) -> dict:
    config = case_config(case)
    harmonic, scan = scan_case(case, config)
    mode_metrics = analyze_scans([scan], config)
    mode_metrics[0].metrics.update(case.references)

    result = build_analysis_result(config, harmonic, [scan], mode_metrics)
    print(f"\n=== {case.name} ===")
    print(case.description)
    print(terminal_summary(result))
    print_expected_vs_obtained(mode_metrics[0].metrics)

    artifacts = save_outputs(config, result)
    metrics = mode_metrics[0].metrics
    return {
        "case_name": case.name,
        "description": case.description,
        "run_name": artifacts.get("run_name"),
        "run_dir": artifacts.get("run_dir"),
        "analysis_json": artifacts.get("analysis_json"),
        "harmonic_wavenumber_cm": metrics["harmonic_wavenumber_cm"],
        "dvr_fundamental_cm": metrics["dvr_fundamental_cm"],
        "reference_fundamental_cm": metrics.get("reference_fundamental_cm"),
        "dvr_reference_error_cm": (
            metrics["dvr_fundamental_cm"] - metrics["reference_fundamental_cm"]
        ),
        "dvr_shift_cm": metrics["dvr_shift_cm"],
        "reference_shift_cm": metrics.get("reference_shift_cm"),
        "cubic_ratio_zp": metrics["cubic_ratio_zp"],
        "quartic_ratio_zp": metrics["quartic_ratio_zp"],
        "rms_anharm_cm": metrics["rms_anharm_cm"],
        "asymmetry_max": metrics["asymmetry_max"],
    }


def write_validation_summary(rows: list[dict]) -> Path:
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    path = OUTPUT_ROOT / "potential_validation_summary.csv"
    fieldnames = list(rows[0].keys()) if rows else []
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return path


def main() -> None:
    print_input_files()
    rows = [run_case(case) for case in validation_cases()]
    summary_path = write_validation_summary(rows)
    print(f"\nWrote validation summary to {summary_path}")


if __name__ == "__main__":
    main()
