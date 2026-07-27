"""Run metrics from hardcoded upstream scan outputs.

This example is for users who want to use another electronic-structure backend.
Replace the arrays and scalar metadata below with values produced by that
backend, then keep the package-level metric/reporting calls unchanged.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from anharmonic_screener.config import AnalysisConfig
from anharmonic_screener.models import HarmonicSummary, ModeScanData
from anharmonic_screener.pipeline import analyze_scans, build_analysis_result, save_outputs
from anharmonic_screener.reporting import terminal_summary


def print_input_files() -> None:
    print("Input files: none")
    print(
        "Input data: hardcoded scan arrays and metadata in "
        "scripts/run_hardcoded_scan_example.py"
    )
    print()


def example_config() -> AnalysisConfig:
    return AnalysisConfig(
        run_name="hardcoded-co-scan-example",
        molecule_name="CO",
        backend="external-example",
        basis="hardcoded-scan",
        scf_method="external",
        optimize_geometry=False,
        debug=False,
        modes=[0],
        grid_kind="external",
        points=15,
        poly_degree=4,
        run_dvr=True,
        dvr_grid_points=401,
        write_run_files=True,
        write_markdown=True,
        runs_dir=str(REPO_ROOT / "runs_data" / "hardcoded_scan_example"),
        run_index_csv="runs_index.csv",
    )


def hardcoded_backend_outputs() -> tuple[HarmonicSummary, list[ModeScanData]]:
    mode_index = 0

    # These are the quantities the screener needs from any upstream workflow.
    # q is the normal-coordinate displacement in bohr, and energies are Hartree.
    q_bohr = np.array(
        [
            -1.8045139802581783e-01,
            -7.8963187977491023e-02,
            -6.3378709909676784e-02,
            -4.8731662222546809e-02,
            -3.7964870051271950e-02,
            -2.6291773669464818e-02,
            -1.3780208226616358e-02,
            0.0000000000000000e00,
            1.3780208226616358e-02,
            2.6291773669464818e-02,
            3.7964870051271950e-02,
            4.8731662222546809e-02,
            6.3378709909676784e-02,
            7.8963187977491023e-02,
            1.8045139802581783e-01,
        ]
    )
    relative_energies_hartree = np.array(
        [
            2.9769879351192685e-02,
            6.7206740954759425e-03,
            4.4437099202241370e-03,
            2.6926696569518072e-03,
            1.6643683282921984e-03,
            8.1430289127126798e-04,
            2.2860244784794759e-04,
            2.8421709430404007e-14,
            2.3943863271824739e-04,
            8.9111510619943601e-04,
            1.8967040134185709e-03,
            3.1851709678818452e-03,
            5.5298598489770256e-03,
            8.8268330114544824e-03,
            5.5609717579855555e-02,
        ]
    )

    electronic_reference_energy_hartree = -113.307
    energies_hartree = electronic_reference_energy_hartree + relative_energies_hartree

    reduced_mass_amu = 13.438754499143673
    k_harm_hartree_per_bohr2 = 2.4638816764088167
    harmonic_wavenumber_cm = 2201.0742375593954
    force_const_au = k_harm_hartree_per_bohr2 / reduced_mass_amu

    harmonic = HarmonicSummary(
        freq_wavenumber=np.array([harmonic_wavenumber_cm]),
        reduced_mass=np.array([reduced_mass_amu]),
        force_const_au=np.array([force_const_au]),
    )
    scan = ModeScanData(
        mode_index=mode_index,
        q_bohr=q_bohr,
        energies_hartree=energies_hartree,
        relative_energies_hartree=relative_energies_hartree,
        k_harm_hartree_per_bohr2=k_harm_hartree_per_bohr2,
        reduced_mass_amu=reduced_mass_amu,
        harmonic_wavenumber_cm=harmonic_wavenumber_cm,
    )
    return harmonic, [scan]


def main() -> None:
    print_input_files()
    config = example_config()
    harmonic, scans = hardcoded_backend_outputs()
    mode_metrics = analyze_scans(scans, config)
    result = build_analysis_result(config, harmonic, scans, mode_metrics)

    print(terminal_summary(result))
    artifacts = save_outputs(config, result)
    if artifacts:
        print(f"\nWrote raw analysis to {artifacts['analysis_json']}")
        print(f"Wrote mode summary to {artifacts['summary_csv']}")
        if artifacts.get("report_md"):
            print(f"Wrote Markdown report to {artifacts['report_md']}")


if __name__ == "__main__":
    main()
