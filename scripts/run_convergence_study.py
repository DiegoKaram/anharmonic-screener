"""Run a small numerical convergence study on a CO-like Morse potential.

This is meant as a quick confidence check for users: the PES is analytic, so
changes in the reported metrics come from scan range, polynomial degree, and
DVR resolution rather than electronic-structure noise.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from anharmonic_screener.grids import symmetric_grid
from anharmonic_screener.metrics import compute_1d_metrics
from anharmonic_screener.units import zero_point_amplitude_bohr


OUTPUT_ROOT = REPO_ROOT / "runs_data" / "convergence_study"
CSV_PATH = OUTPUT_ROOT / "co_like_morse_convergence.csv"
PLOT_PATH = OUTPUT_ROOT / "co_like_morse_convergence.png"

CO_REDUCED_MASS_AMU = 13.438754499143673
CO_K_HARM_HARTREE_PER_BOHR2 = 2.4638816764088167
CO_DE_HARTREE = 0.41


def morse_potential(q_bohr: np.ndarray) -> np.ndarray:
    a_bohr_inv = np.sqrt(CO_K_HARM_HARTREE_PER_BOHR2 / (2.0 * CO_DE_HARTREE))
    return CO_DE_HARTREE * (1.0 - np.exp(-a_bohr_inv * q_bohr)) ** 2


def run_case(
    family: str,
    value: float | int,
    *,
    scan_extent_qzp: float = 8.0,
    points: int = 101,
    poly_degree: int = 6,
    dvr_grid_points: int = 900,
) -> dict[str, float | int | str]:
    q_zp = zero_point_amplitude_bohr(CO_K_HARM_HARTREE_PER_BOHR2, CO_REDUCED_MASS_AMU)
    q = symmetric_grid(scan_extent_qzp * q_zp, points)
    e = morse_potential(q)
    metrics, _ = compute_1d_metrics(
        q,
        e,
        CO_K_HARM_HARTREE_PER_BOHR2,
        CO_REDUCED_MASS_AMU,
        poly_degree=poly_degree,
        poly_degree_sweep=[4, 5, 6, 8],
        dvr_grid_points=dvr_grid_points,
    )
    return {
        "family": family,
        "value": value,
        "scan_extent_qzp": scan_extent_qzp,
        "points": points,
        "poly_degree": poly_degree,
        "dvr_grid_points": dvr_grid_points,
        "cubic_ratio_zp": metrics["cubic_ratio_zp"],
        "quartic_ratio_zp": metrics["quartic_ratio_zp"],
        "total_fit_anharm_ratio_max_zp": metrics["total_fit_anharm_ratio_max_zp"],
        "poly_fit_rms_residual_cm": metrics["poly_fit_rms_residual_cm"],
        "dvr_fundamental_cm": metrics["dvr_fundamental_cm"],
        "dvr_shift_cm": metrics["dvr_shift_cm"],
        "dvr_edge_probability_e0": metrics["dvr_edge_probability_e0"],
        "dvr_edge_probability_e1": metrics["dvr_edge_probability_e1"],
    }


def convergence_rows() -> list[dict[str, float | int | str]]:
    rows = []
    for points in [31, 51, 81, 101, 151]:
        rows.append(run_case("scan points", points, points=points))
    for extent in [4.0, 6.0, 8.0, 10.0, 12.0]:
        rows.append(run_case("scan extent / q_zp", extent, scan_extent_qzp=extent))
    for degree in [4, 5, 6, 8]:
        rows.append(run_case("polynomial degree", degree, poly_degree=degree))
    for grid_points in [300, 600, 900, 1200]:
        rows.append(run_case("DVR grid points", grid_points, dvr_grid_points=grid_points))
    return rows


def write_csv(rows: list[dict[str, float | int | str]]) -> None:
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    with open(CSV_PATH, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_plot(rows: list[dict[str, float | int | str]]) -> bool:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ModuleNotFoundError:
        return False

    families = []
    for row in rows:
        if row["family"] not in families:
            families.append(row["family"])

    fig, axes = plt.subplots(len(families), 3, figsize=(11, 9), constrained_layout=True)
    metric_keys = ["cubic_ratio_zp", "quartic_ratio_zp", "dvr_fundamental_cm"]
    metric_labels = ["cubic ratio", "quartic ratio", "DVR first spacing / cm^-1"]
    for row_index, family in enumerate(families):
        family_rows = [row for row in rows if row["family"] == family]
        x = [row["value"] for row in family_rows]
        for col_index, (metric_key, metric_label) in enumerate(zip(metric_keys, metric_labels)):
            ax = axes[row_index, col_index]
            y = [row[metric_key] for row in family_rows]
            ax.plot(x, y, marker="o")
            ax.set_title(metric_label)
            ax.set_xlabel(family)
            ax.grid(True, alpha=0.3)
    fig.suptitle("CO-like analytic Morse convergence checks")
    fig.savefig(PLOT_PATH, dpi=160)
    plt.close(fig)
    return True


def main() -> None:
    rows = convergence_rows()
    write_csv(rows)
    wrote_plot = write_plot(rows)
    print(f"Wrote convergence CSV to {CSV_PATH}")
    if wrote_plot:
        print(f"Wrote convergence plot to {PLOT_PATH}")
    else:
        print("matplotlib is not installed; skipped convergence plot")


if __name__ == "__main__":
    main()
