"""Build the small CO/HF and H2O behavior examples used in the documentation.

This script is intentionally concrete rather than configurable.  It reads the
committed scan snapshot, runs the normal metric API, and writes one table and
four independent plots next to the input data.

The figure presents several metrics as a profile.  It deliberately does not
pick a single "best" anharmonicity score, and it omits DVR frequency shifts
because the committed +/-4 q_zp scans are too narrow for that comparison.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from anharmonic_screener.metrics import analyze_mode_scan, polynomial_coefficients
from anharmonic_screener.models import MetricOptions, ModeScanData
from anharmonic_screener.units import HARTREE_TO_CM


INPUT_CSV = REPO_ROOT / "examples" / "validation_v0_1" / "behavior_scans.csv"
SUMMARY_CSV = REPO_ROOT / "examples" / "validation_v0_1" / "behavior_summary.csv"
CO_PES_PNG = REPO_ROOT / "examples" / "validation_v0_1" / "co_pes_comparison.png"
HF_PES_PNG = REPO_ROOT / "examples" / "validation_v0_1" / "hf_pes_comparison.png"
H2O_LOCAL_METRICS_PNG = (
    REPO_ROOT / "examples" / "validation_v0_1" / "h2o_local_metric_profile.png"
)
H2O_OVERALL_DEPARTURE_PNG = (
    REPO_ROOT / "examples" / "validation_v0_1" / "h2o_overall_pes_departure.png"
)

# Rounded gas-phase reference values from the NIST CCCBDB pages cited in the
# validation documentation.  They provide physical context, not fit targets.
EXPERIMENTAL_FREQUENCIES_CM = {
    ("CO", 0): (2170.0, 2143.0),
    ("HF", 0): (4138.0, 3961.0),
    ("H2O", 0): (1649.0, 1595.0),
    ("H2O", 1): (3832.0, 3657.0),
    ("H2O", 2): (3943.0, 3756.0),
}

DISPLAY_ORDER = [
    ("CO", 0),
    ("HF", 0),
    ("H2O", 0),
    ("H2O", 1),
    ("H2O", 2),
]


@dataclass
class BehaviorExample:
    molecule_name: str
    mode_label: str
    method: str
    basis: str
    dft_grid_level: int
    scan: ModeScanData
    metrics: dict | None = None

    @property
    def key(self) -> tuple[str, int]:
        return self.molecule_name, self.scan.mode_index

    @property
    def display_name(self) -> str:
        if self.molecule_name == "H2O":
            return f"H2O {self.mode_label}"
        return self.mode_label


def read_examples(path: Path = INPUT_CSV) -> list[BehaviorExample]:
    """Read the five fixed mode scans from the committed CSV snapshot."""
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    grouped: dict[tuple[str, int], list[dict[str, str]]] = {}
    for row in rows:
        key = row["molecule_name"], int(row["mode_index"])
        grouped.setdefault(key, []).append(row)

    examples = []
    for key in DISPLAY_ORDER:
        scan_rows = grouped[key]
        first = scan_rows[0]
        q_bohr = np.array([float(row["q_bohr"]) for row in scan_rows])
        relative_energy = np.array(
            [float(row["relative_energy_hartree"]) for row in scan_rows]
        )
        examples.append(
            BehaviorExample(
                molecule_name=first["molecule_name"],
                mode_label=first["mode_label"],
                method=first["method"],
                basis=first["basis"],
                dft_grid_level=int(first["dft_grid_level"]),
                scan=ModeScanData(
                    mode_index=int(first["mode_index"]),
                    q_bohr=q_bohr,
                    energies_hartree=relative_energy.copy(),
                    relative_energies_hartree=relative_energy,
                    k_harm_hartree_per_bohr2=float(
                        first["k_harm_hartree_per_bohr2"]
                    ),
                    reduced_mass_amu=float(first["reduced_mass_amu"]),
                    harmonic_wavenumber_cm=float(first["harmonic_wavenumber_cm"]),
                ),
            )
        )
    return examples


def calculate_metrics(examples: list[BehaviorExample]) -> None:
    """Run the package metric API, excluding the box-sensitive DVR result."""
    options = MetricOptions(
        poly_degree=4,
        poly_degree_sweep=[4, 5, 6, 8],
        run_dvr=False,
    )
    for example in examples:
        example.metrics = analyze_mode_scan(example.scan, options).metrics


def summary_row(example: BehaviorExample) -> dict[str, str | int | float]:
    experimental_harmonic, experimental_fundamental = EXPERIMENTAL_FREQUENCIES_CM[
        example.key
    ]
    metrics = example.metrics
    assert metrics is not None
    return {
        "molecule_name": example.molecule_name,
        "mode_index": example.scan.mode_index,
        "mode_label": example.mode_label,
        "method": example.method,
        "basis": example.basis,
        "dft_grid_level": example.dft_grid_level,
        "computed_harmonic_cm": metrics["harmonic_wavenumber_cm"],
        "experimental_harmonic_cm": experimental_harmonic,
        "experimental_fundamental_cm": experimental_fundamental,
        "experimental_shift_cm": experimental_fundamental - experimental_harmonic,
        "cubic_ratio_zp": metrics["cubic_ratio_zp"],
        "quartic_ratio_zp": metrics["quartic_ratio_zp"],
        "total_fit_anharm_ratio_max_zp": metrics[
            "total_fit_anharm_ratio_max_zp"
        ],
        "rms_anharm_over_zpe": metrics["rms_anharm_over_zpe"],
        "poly_fit_rms_residual_over_scan_span": metrics[
            "poly_fit_rms_residual_over_scan_span"
        ],
        "cubic_ratio_zp_sweep_range": metrics["cubic_ratio_zp_sweep_range"],
        "quartic_ratio_zp_sweep_range": metrics["quartic_ratio_zp_sweep_range"],
    }


def write_summary(examples: list[BehaviorExample], path: Path = SUMMARY_CSV) -> None:
    rows = [summary_row(example) for example in examples]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot_pes(ax, example: BehaviorExample) -> None:
    """Plot one diatomic PES in zero-point-scaled coordinates and energies."""
    scan = example.scan
    metrics = example.metrics
    assert metrics is not None

    q_zp = metrics["q_zp_bohr"]
    zpe_hartree = 0.5 * scan.harmonic_wavenumber_cm / HARTREE_TO_CM
    q_dense = np.linspace(scan.q_bohr.min(), scan.q_bohr.max(), 501)
    coefficients = polynomial_coefficients(
        scan.q_bohr,
        scan.relative_energies_hartree,
        degree=4,
        coordinate_scale_bohr=q_zp,
    )
    fit = np.polynomial.polynomial.polyval(q_dense, coefficients)
    harmonic = 0.5 * scan.k_harm_hartree_per_bohr2 * q_dense**2

    ax.scatter(
        scan.q_bohr / q_zp,
        scan.relative_energies_hartree / zpe_hartree,
        color="#333333",
        s=16,
        label="scan",
        zorder=3,
    )
    ax.plot(q_dense / q_zp, fit / zpe_hartree, color="#0072B2", label="quartic fit")
    ax.plot(
        q_dense / q_zp,
        harmonic / zpe_hartree,
        color="#D55E00",
        linestyle="--",
        label="harmonic",
    )
    ax.set_title(example.display_name)
    ax.set_xlabel(r"displacement $q/q_{zp}$")
    ax.set_ylabel("relative energy / harmonic ZPE")
    ax.grid(alpha=0.2)
    ax.legend(frameon=False)

    ax.text(
        0.03,
        0.72,
        "\n".join(
            [
                f"cubic = {metrics['cubic_ratio_zp']:.3f}",
                f"quartic = {metrics['quartic_ratio_zp']:.3f}",
                f"RMS/ZPE = {metrics['rms_anharm_over_zpe']:.3f}",
            ]
        ),
        transform=ax.transAxes,
        fontsize=9,
        va="top",
    )


def plotting_module():
    try:
        import matplotlib

        matplotlib.use("Agg", force=True)
        import matplotlib.pyplot as plt
    except ModuleNotFoundError as exc:
        raise RuntimeError(
            "This documentation figure requires matplotlib; install the plotting extra."
        ) from exc
    return plt


def write_pes_figure(example: BehaviorExample, path: Path) -> None:
    plt = plotting_module()
    fig, ax = plt.subplots(figsize=(6.0, 4.5))
    plot_pes(ax, example)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def write_h2o_local_metrics_figure(
    examples: list[BehaviorExample],
    path: Path = H2O_LOCAL_METRICS_PNG,
) -> None:
    plt = plotting_module()
    by_key = {example.key: example for example in examples}
    water = [by_key[("H2O", mode)] for mode in range(3)]
    labels = ["bend", "symmetric\nstretch", "antisymmetric\nstretch"]
    x = np.arange(len(water))
    width = 0.24
    local_metrics = [
        ("cubic_ratio_zp", "cubic"),
        ("quartic_ratio_zp", "quartic"),
        ("total_fit_anharm_ratio_max_zp", "combined"),
    ]
    fig, ax = plt.subplots(figsize=(6.0, 4.5))
    for offset, (metric_key, label) in zip([-width, 0.0, width], local_metrics):
        ax.bar(
            x + offset,
            [example.metrics[metric_key] for example in water],
            width,
            label=label,
        )
    ax.set_title("H2O local metric profile")
    ax.set_xticks(x, labels)
    ax.set_ylabel("dimensionless ratio at $q_{zp}$")
    ax.grid(axis="y", alpha=0.2)
    ax.legend(frameon=False)

    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def write_h2o_overall_departure_figure(
    examples: list[BehaviorExample],
    path: Path = H2O_OVERALL_DEPARTURE_PNG,
) -> None:
    plt = plotting_module()
    by_key = {example.key: example for example in examples}
    water = [by_key[("H2O", mode)] for mode in range(3)]
    labels = ["bend", "symmetric\nstretch", "antisymmetric\nstretch"]
    x = np.arange(len(water))

    rms_values = [example.metrics["rms_anharm_over_zpe"] for example in water]
    colors = ["#009E73", "#0072B2", "#CC79A7"]
    fig, ax = plt.subplots(figsize=(6.0, 4.5))
    ax.bar(x, rms_values, color=colors)
    ax.set_title("H2O overall PES departure")
    ax.set_xticks(x, labels)
    ax.set_ylabel("RMS(PES - harmonic) / harmonic ZPE")
    ax.grid(axis="y", alpha=0.2)

    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def print_summary(examples: list[BehaviorExample]) -> None:
    print("Behavior examples (DVR deliberately omitted)")
    print(
        f"{'mode':24} {'cubic':>10} {'quartic':>10} "
        f"{'combined':>10} {'RMS/ZPE':>10}"
    )
    for example in examples:
        metrics = example.metrics
        assert metrics is not None
        print(
            f"{example.display_name:24} "
            f"{metrics['cubic_ratio_zp']:10.5f} "
            f"{metrics['quartic_ratio_zp']:10.5f} "
            f"{metrics['total_fit_anharm_ratio_max_zp']:10.5f} "
            f"{metrics['rms_anharm_over_zpe']:10.5f}"
        )


def main() -> None:
    examples = read_examples()
    calculate_metrics(examples)
    write_summary(examples)
    by_key = {example.key: example for example in examples}
    write_pes_figure(by_key[("CO", 0)], CO_PES_PNG)
    write_pes_figure(by_key[("HF", 0)], HF_PES_PNG)
    write_h2o_local_metrics_figure(examples)
    write_h2o_overall_departure_figure(examples)
    print_summary(examples)
    print(f"\nWrote {SUMMARY_CSV.relative_to(REPO_ROOT)}")
    print(f"Wrote {CO_PES_PNG.relative_to(REPO_ROOT)}")
    print(f"Wrote {HF_PES_PNG.relative_to(REPO_ROOT)}")
    print(f"Wrote {H2O_LOCAL_METRICS_PNG.relative_to(REPO_ROOT)}")
    print(f"Wrote {H2O_OVERALL_DEPARTURE_PNG.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
