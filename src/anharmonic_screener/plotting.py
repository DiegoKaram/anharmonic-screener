"""Plot helpers for one-dimensional potential-energy scans."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from .metrics import polynomial_coefficients
from .models import ModeScanData
from .units import HARTREE_TO_CM


def pes_comparison_curves(
    scan: ModeScanData,
    poly_degree: int = 4,
    curve_points: int = 401,
) -> dict[str, Any]:
    """Return sampled scan, fitted PES, and harmonic PES curves for one mode."""
    if curve_points < 2:
        raise ValueError("curve_points must be at least 2")

    q_dense = np.linspace(
        float(np.min(scan.q_bohr)),
        float(np.max(scan.q_bohr)),
        curve_points,
    )
    fit_coefficients = polynomial_coefficients(
        scan.q_bohr,
        scan.relative_energies_hartree,
        poly_degree,
    )
    fit_hartree = np.polynomial.polynomial.polyval(q_dense, fit_coefficients)
    harmonic_hartree = 0.5 * scan.k_harm_hartree_per_bohr2 * q_dense**2

    return {
        "mode_index": scan.mode_index,
        "q_bohr": q_dense,
        "fit_hartree": fit_hartree,
        "harmonic_hartree": harmonic_hartree,
        "scan_q_bohr": scan.q_bohr,
        "scan_relative_energies_hartree": scan.relative_energies_hartree,
        "fit_coefficients": fit_coefficients,
    }


def plot_pes_comparison(
    scan: ModeScanData,
    output_path: str | Path | None = None,
    *,
    poly_degree: int = 4,
    curve_points: int = 401,
    energy_unit: str = "cm^-1",
    title: str | None = None,
    ax: Any | None = None,
):
    """Plot fitted PES against the harmonic quadratic reference for one mode.

    Returns ``(fig, ax)``. Matplotlib is imported lazily so plotting remains an
    optional dependency for the backend-independent metric package.
    """
    try:
        import matplotlib

        if ax is None:
            matplotlib.use("Agg", force=True)
        import matplotlib.pyplot as plt
    except ModuleNotFoundError as exc:
        raise RuntimeError(
            "Plotting requires matplotlib. Install it with "
            "`uv run --with matplotlib ...` or add matplotlib to your plotting "
            "environment."
        ) from exc

    curves = pes_comparison_curves(
        scan,
        poly_degree=poly_degree,
        curve_points=curve_points,
    )
    scale, ylabel = energy_scale(energy_unit)

    if ax is None:
        fig, ax = plt.subplots(figsize=(7.0, 4.5))
    else:
        fig = ax.figure

    ax.scatter(
        curves["scan_q_bohr"],
        curves["scan_relative_energies_hartree"] * scale,
        s=20,
        color="#333333",
        label="scan points",
        zorder=3,
    )
    ax.plot(
        curves["q_bohr"],
        curves["fit_hartree"] * scale,
        color="#0072B2",
        linewidth=2.0,
        label=f"degree-{min(poly_degree, len(scan.q_bohr) - 1)} fit",
    )
    ax.plot(
        curves["q_bohr"],
        curves["harmonic_hartree"] * scale,
        color="#D55E00",
        linewidth=2.0,
        linestyle="--",
        label="harmonic PES",
    )

    ax.set_xlabel("normal-coordinate displacement q / bohr")
    ax.set_ylabel(ylabel)
    ax.set_title(title or f"Mode {scan.mode_index} PES comparison")
    ax.legend(frameon=False)
    ax.grid(True, alpha=0.25)
    fig.tight_layout()

    if output_path is not None:
        fig.savefig(output_path, dpi=200, bbox_inches="tight")

    return fig, ax


def energy_scale(energy_unit: str) -> tuple[float, str]:
    if energy_unit == "hartree":
        return 1.0, "relative energy / Eh"
    if energy_unit == "cm^-1":
        return HARTREE_TO_CM, "relative energy / cm^-1"
    raise ValueError("energy_unit must be 'hartree' or 'cm^-1'")
