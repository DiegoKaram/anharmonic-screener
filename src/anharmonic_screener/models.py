"""Core data objects for anharmonicity analysis."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np


@dataclass
class MetricOptions:
    poly_degree: int = 4
    poly_degree_sweep: list[int] = field(default_factory=lambda: [4, 5, 6, 8])
    run_dvr: bool = True
    dvr_grid_points: int = 401


@dataclass
class ModeScanData:
    mode_index: int
    q_bohr: np.ndarray
    energies_hartree: np.ndarray
    relative_energies_hartree: np.ndarray
    k_harm_hartree_per_bohr2: float
    reduced_mass_amu: float
    harmonic_wavenumber_cm: float


@dataclass
class ModeMetrics:
    mode_index: int
    metrics: dict[str, Any]
    dvr_levels_hartree: np.ndarray = field(default_factory=lambda: np.array([]))


@dataclass
class HarmonicSummary:
    freq_wavenumber: np.ndarray
    reduced_mass: np.ndarray
    force_const_au: np.ndarray


@dataclass
class AnalysisResult:
    run_name: str
    created_at: str
    settings: dict
    harmonic: HarmonicSummary
    scans: list[ModeScanData]
    mode_metrics: list[ModeMetrics]


@dataclass
class RunArtifacts:
    run_name: str
    run_dir: str
    analysis_json: str
    config_snapshot: str
    summary_csv: str
    report_md: str | None = None
    report_error: str | None = None
