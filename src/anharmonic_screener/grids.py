"""Scan-grid construction helpers."""

from __future__ import annotations

import numpy as np
from scipy.stats import norm as normal_dist


def validate_odd_grid(points: int, min_points: int = 5) -> None:
    if points < min_points:
        raise ValueError(f"Use at least {min_points} scan points")
    if points % 2 == 0:
        raise ValueError("Use an odd number of scan points so q=0 is included")


def symmetric_grid(max_displacement_bohr: float, points: int) -> np.ndarray:
    validate_odd_grid(points)
    return np.linspace(-max_displacement_bohr, max_displacement_bohr, points)


def probability_weighted_grid(
    q_zp_bohr: float,
    points: int,
    nsigma: float = 4.0,
) -> np.ndarray:
    validate_odd_grid(points)
    if q_zp_bohr <= 0:
        raise ValueError("q_zp_bohr must be positive")
    if nsigma <= 0:
        raise ValueError("nsigma must be positive")

    half = points // 2
    pmax = normal_dist.cdf(nsigma)
    positive_probs = np.linspace(0.5, pmax, half + 1)[1:]
    positive_q = q_zp_bohr * normal_dist.ppf(positive_probs)
    return np.concatenate((-positive_q[::-1], np.array([0.0]), positive_q))
