"""Finite-difference one-dimensional vibrational solver."""

from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal

from .units import reduced_mass_amu_to_electron_mass


def solve_1d_schrodinger(
    q_scan_bohr: np.ndarray,
    e_rel_hartree: np.ndarray,
    reduced_mass_amu: float,
    grid_points: int,
) -> tuple[np.ndarray, list[float]]:
    if grid_points < 10:
        raise ValueError("Use at least 10 DVR grid points")

    q_grid = np.linspace(float(q_scan_bohr.min()), float(q_scan_bohr.max()), grid_points)
    dq = q_grid[1] - q_grid[0]
    spline = CubicSpline(q_scan_bohr, e_rel_hartree, bc_type="natural")
    potential = spline(q_grid[1:-1])
    potential = potential - potential.min()

    mu_electron_mass = reduced_mass_amu_to_electron_mass(reduced_mass_amu)
    kinetic_diag = 1.0 / (mu_electron_mass * dq**2)
    kinetic_offdiag = -0.5 / (mu_electron_mass * dq**2)

    diag = kinetic_diag + potential
    offdiag = np.full(len(diag) - 1, kinetic_offdiag)
    levels, vectors = eigh_tridiagonal(
        diag,
        offdiag,
        select="i",
        select_range=(0, min(5, len(diag) - 1)),
    )

    edge_count = max(1, len(diag) // 20)
    edge_probabilities = []
    for state in range(min(2, vectors.shape[1])):
        psi2 = vectors[:, state] ** 2
        edge_probabilities.append(float(psi2[:edge_count].sum() + psi2[-edge_count:].sum()))
    return levels, edge_probabilities
