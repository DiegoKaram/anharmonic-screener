"""Metrics for one-dimensional intrinsic anharmonicity scans."""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from .dvr import solve_1d_schrodinger
from .models import MetricOptions, ModeMetrics, ModeScanData
from .units import (
    HARTREE_TO_CM,
    harmonic_wavenumber_cm as compute_harmonic_wavenumber_cm,
    zero_point_amplitude_bohr,
)


HARMONIC_METADATA_RTOL = 1.0e-6


def polynomial_coefficients(
    q_bohr: np.ndarray,
    e_rel_hartree: np.ndarray,
    degree: int,
    coordinate_scale_bohr: float = 1.0,
) -> np.ndarray:
    degree = min(degree, len(q_bohr) - 1)
    if coordinate_scale_bohr <= 0.0:
        raise ValueError("coordinate_scale_bohr must be positive")

    x = q_bohr / coordinate_scale_bohr
    scaled_coeff = np.polynomial.polynomial.polyfit(x, e_rel_hartree, degree)
    powers = coordinate_scale_bohr ** np.arange(len(scaled_coeff))
    coeff = scaled_coeff / powers
    padded = np.zeros(max(5, len(coeff)))
    padded[: len(coeff)] = coeff
    return padded


def polynomial_curvature(coeff: np.ndarray, q_bohr: float | np.ndarray) -> float | np.ndarray:
    k2 = 2.0 * coeff[2]
    k3 = 6.0 * coeff[3]
    k4 = 24.0 * coeff[4]
    return k2 + k3 * q_bohr + 0.5 * k4 * q_bohr**2


def fitted_higher_order_energy(coeff: np.ndarray, q_bohr: float) -> float:
    powers = q_bohr ** np.arange(len(coeff))
    return float(np.sum(coeff[3:] * powers[3:]))


def fitted_total_anharmonic_ratio(
    coeff: np.ndarray,
    q_bohr: float,
    k2_fit_hartree_per_bohr2: float,
) -> float:
    denominator = abs(0.5 * k2_fit_hartree_per_bohr2 * q_bohr**2)
    if denominator == 0.0:
        return np.nan
    return abs(fitted_higher_order_energy(coeff, q_bohr)) / denominator


def polynomial_diagnostics(
    coeff: np.ndarray,
    q_bohr: np.ndarray,
    e_rel_hartree: np.ndarray,
    k_harm_hartree_per_bohr2: float,
    reduced_mass_amu: float,
    harmonic_wavenumber_cm: float,
    q_zp_bohr: float,
) -> dict[str, float]:
    gradient_fit = coeff[1]
    k2_fit = 2.0 * coeff[2]
    k3_fit = 6.0 * coeff[3]
    k4_fit = 24.0 * coeff[4]

    if k2_fit > 0.0:
        fit_wavenumber = compute_harmonic_wavenumber_cm(k2_fit, reduced_mass_amu)
        freq_shift_fraction = (fit_wavenumber - harmonic_wavenumber_cm) / harmonic_wavenumber_cm
    else:
        fit_wavenumber = np.nan
        freq_shift_fraction = np.nan

    if k_harm_hartree_per_bohr2 != 0.0:
        fit_k_shift_fraction = (k2_fit - k_harm_hartree_per_bohr2) / k_harm_hartree_per_bohr2
    else:
        fit_k_shift_fraction = np.nan

    e_harm = 0.5 * k_harm_hartree_per_bohr2 * q_bohr**2
    anharm_delta = e_rel_hartree - e_harm
    rms_anharm = float(np.sqrt(np.mean(anharm_delta**2)))
    fit_delta = e_rel_hartree - np.polynomial.polynomial.polyval(q_bohr, coeff)
    poly_fit_rms_residual = float(np.sqrt(np.mean(fit_delta**2)))
    zpe_hartree = 0.5 * harmonic_wavenumber_cm / HARTREE_TO_CM
    scan_span = max(float(np.ptp(e_rel_hartree)), 1e-14)
    gradient_ratio_zp = abs(gradient_fit) * q_zp_bohr / zpe_hartree

    if k2_fit != 0.0:
        cubic_ratio_zp = abs(k3_fit * q_zp_bohr / (3.0 * k2_fit))
        quartic_ratio_zp = abs(k4_fit * q_zp_bohr**2 / (12.0 * k2_fit))
        total_fit_anharm_ratio_plus_zp = fitted_total_anharmonic_ratio(
            coeff,
            q_zp_bohr,
            k2_fit,
        )
        total_fit_anharm_ratio_minus_zp = fitted_total_anharmonic_ratio(
            coeff,
            -q_zp_bohr,
            k2_fit,
        )
        total_fit_anharm_ratio_max_zp = max(
            total_fit_anharm_ratio_plus_zp,
            total_fit_anharm_ratio_minus_zp,
        )
        softening_plus_zp = (polynomial_curvature(coeff, q_zp_bohr) - k2_fit) / k2_fit
        softening_minus_zp = (polynomial_curvature(coeff, -q_zp_bohr) - k2_fit) / k2_fit
        softening_avg_zp = (
            (polynomial_curvature(coeff, q_zp_bohr) + polynomial_curvature(coeff, -q_zp_bohr))
            * 0.5
            - k2_fit
        ) / k2_fit
    else:
        cubic_ratio_zp = np.nan
        quartic_ratio_zp = np.nan
        total_fit_anharm_ratio_plus_zp = np.nan
        total_fit_anharm_ratio_minus_zp = np.nan
        total_fit_anharm_ratio_max_zp = np.nan
        softening_plus_zp = np.nan
        softening_minus_zp = np.nan
        softening_avg_zp = np.nan

    return {
        "fit_wavenumber_cm": fit_wavenumber,
        "fit_frequency_shift_fraction": float(freq_shift_fraction),
        "fit_frequency_shift_percent": float(100.0 * freq_shift_fraction),
        "fit_k_shift_fraction": float(fit_k_shift_fraction),
        "fit_k_shift_percent": float(100.0 * fit_k_shift_fraction),
        "gradient_fit_hartree_per_bohr": float(gradient_fit),
        "gradient_ratio_zp": float(gradient_ratio_zp),
        "k2_fit_hartree_per_bohr2": float(k2_fit),
        "cubic_ratio_zp": float(cubic_ratio_zp),
        "quartic_ratio_zp": float(quartic_ratio_zp),
        "total_fit_anharm_ratio_plus_zp": float(total_fit_anharm_ratio_plus_zp),
        "total_fit_anharm_ratio_minus_zp": float(total_fit_anharm_ratio_minus_zp),
        "total_fit_anharm_ratio_max_zp": float(total_fit_anharm_ratio_max_zp),
        "k3_fit_hartree_per_bohr3": float(k3_fit),
        "k4_fit_hartree_per_bohr4": float(k4_fit),
        "rms_anharm_hartree": rms_anharm,
        "rms_anharm_cm": rms_anharm * HARTREE_TO_CM,
        "rms_anharm_over_zpe": float(rms_anharm / zpe_hartree),
        "rms_anharm_over_scan_span": float(rms_anharm / scan_span),
        "poly_fit_rms_residual_hartree": poly_fit_rms_residual,
        "poly_fit_rms_residual_cm": poly_fit_rms_residual * HARTREE_TO_CM,
        "poly_fit_rms_residual_over_scan_span": float(poly_fit_rms_residual / scan_span),
        "softening_plus_zp": float(softening_plus_zp),
        "softening_minus_zp": float(softening_minus_zp),
        "softening_avg_zp": float(softening_avg_zp),
    }


def degree_sweep_metrics(
    q_bohr: np.ndarray,
    e_rel_hartree: np.ndarray,
    degrees: Sequence[int],
    k_harm_hartree_per_bohr2: float,
    reduced_mass_amu: float,
    harmonic_wavenumber_cm: float,
    q_zp_bohr: float,
) -> dict[str, float | dict[str, dict[str, float]]]:
    max_degree = len(q_bohr) - 1
    requested_degrees = set()
    for degree in degrees:
        degree = int(degree)
        if degree >= 2:
            requested_degrees.add(min(degree, max_degree))
    unique_degrees = sorted(requested_degrees)
    if not unique_degrees:
        return {}

    by_degree = {}
    for degree in unique_degrees:
        coeff = polynomial_coefficients(
            q_bohr,
            e_rel_hartree,
            degree,
            coordinate_scale_bohr=q_zp_bohr,
        )
        diagnostics = polynomial_diagnostics(
            coeff,
            q_bohr,
            e_rel_hartree,
            k_harm_hartree_per_bohr2,
            reduced_mass_amu,
            harmonic_wavenumber_cm,
            q_zp_bohr,
        )
        by_degree[str(degree)] = {
            key: diagnostics[key]
            for key in [
                "fit_k_shift_percent",
                "gradient_ratio_zp",
                "cubic_ratio_zp",
                "quartic_ratio_zp",
                "total_fit_anharm_ratio_max_zp",
                "rms_anharm_over_zpe",
            ]
        }

    metrics: dict[str, float | dict[str, dict[str, float]]] = {
        "poly_degree_sweep_results": by_degree,
    }
    for key in [
        "cubic_ratio_zp",
        "quartic_ratio_zp",
        "total_fit_anharm_ratio_max_zp",
        "rms_anharm_over_zpe",
        "fit_k_shift_percent",
        "gradient_ratio_zp",
    ]:
        values = np.array([item[key] for item in by_degree.values()], dtype=float)
        finite = values[np.isfinite(values)]
        prefix = f"{key}_sweep"
        if finite.size:
            metrics[f"{prefix}_min"] = float(np.min(finite))
            metrics[f"{prefix}_max"] = float(np.max(finite))
            metrics[f"{prefix}_range"] = float(np.max(finite) - np.min(finite))
        else:
            metrics[f"{prefix}_min"] = np.nan
            metrics[f"{prefix}_max"] = np.nan
            metrics[f"{prefix}_range"] = np.nan
    return metrics


def asymmetry_metrics(q_bohr: np.ndarray, e_rel_hartree: np.ndarray) -> dict[str, float]:
    values = []
    eps = 1e-14
    for q in q_bohr[q_bohr > 0.0]:
        plus = e_rel_hartree[np.argmin(np.abs(q_bohr - q))]
        minus = e_rel_hartree[np.argmin(np.abs(q_bohr + q))]
        denom = max(abs(plus), abs(minus), eps)
        values.append(abs(plus - minus) / denom)
    if not values:
        return {"asymmetry_mean": np.nan, "asymmetry_max": np.nan}
    return {
        "asymmetry_mean": float(np.mean(values)),
        "asymmetry_max": float(np.max(values)),
    }


def compute_1d_metrics(
    q_bohr: np.ndarray,
    e_rel_hartree: np.ndarray,
    k_harm_hartree_per_bohr2: float,
    reduced_mass_amu: float,
    poly_degree: int = 4,
    poly_degree_sweep: Sequence[int] | None = (4, 5, 6, 8),
    dvr_grid_points: int = 401,
    run_dvr: bool = True,
    supplied_harmonic_wavenumber_cm: float | None = None,
    harmonic_metadata_rtol: float = HARMONIC_METADATA_RTOL,
) -> tuple[dict[str, Any], np.ndarray]:
    computed_harmonic_wavenumber = compute_harmonic_wavenumber_cm(
        k_harm_hartree_per_bohr2,
        reduced_mass_amu,
    )
    harmonic_wavenumber = computed_harmonic_wavenumber
    harmonic_metadata_relative_difference = 0.0

    if supplied_harmonic_wavenumber_cm is not None:
        supplied_harmonic_wavenumber_cm = float(supplied_harmonic_wavenumber_cm)
        harmonic_wavenumber = supplied_harmonic_wavenumber_cm
        denominator = max(abs(supplied_harmonic_wavenumber_cm), 1.0e-14)
        harmonic_metadata_relative_difference = abs(
            computed_harmonic_wavenumber - supplied_harmonic_wavenumber_cm
        ) / denominator
        if harmonic_metadata_relative_difference > harmonic_metadata_rtol:
            raise ValueError(
                "Inconsistent harmonic metadata: supplied wavenumber "
                f"{supplied_harmonic_wavenumber_cm:.12g} cm^-1 does not match "
                f"the force-constant/reduced-mass wavenumber "
                f"{computed_harmonic_wavenumber:.12g} cm^-1 "
                f"(relative difference {harmonic_metadata_relative_difference:.3e})."
            )

    q_zp = zero_point_amplitude_bohr(k_harm_hartree_per_bohr2, reduced_mass_amu)
    coeff = polynomial_coefficients(
        q_bohr,
        e_rel_hartree,
        poly_degree,
        coordinate_scale_bohr=q_zp,
    )
    polynomial_metrics = polynomial_diagnostics(
        coeff,
        q_bohr,
        e_rel_hartree,
        k_harm_hartree_per_bohr2,
        reduced_mass_amu,
        harmonic_wavenumber,
        q_zp,
    )

    if run_dvr:
        dvr_levels, edge_probs = solve_1d_schrodinger(
            q_bohr,
            e_rel_hartree,
            reduced_mass_amu,
            dvr_grid_points,
        )
        dvr_spacings_cm = np.diff(dvr_levels) * HARTREE_TO_CM
        dvr_fundamental_cm = float(dvr_spacings_cm[0]) if len(dvr_spacings_cm) else np.nan
        dvr_shift_cm = dvr_fundamental_cm - harmonic_wavenumber
        dvr_spacing_drop_cm = (
            float(dvr_spacings_cm[0] - dvr_spacings_cm[1])
            if len(dvr_spacings_cm) > 1
            else np.nan
        )
        dvr_edge_e0 = edge_probs[0] if edge_probs else np.nan
        dvr_edge_e1 = edge_probs[1] if len(edge_probs) > 1 else np.nan
    else:
        dvr_levels = np.array([])
        dvr_fundamental_cm = np.nan
        dvr_shift_cm = np.nan
        dvr_spacing_drop_cm = np.nan
        dvr_edge_e0 = np.nan
        dvr_edge_e1 = np.nan

    metrics = {
        "harmonic_wavenumber_cm": harmonic_wavenumber,
        "computed_harmonic_wavenumber_cm": computed_harmonic_wavenumber,
        "harmonic_metadata_relative_difference": harmonic_metadata_relative_difference,
        "k_harm_hartree_per_bohr2": k_harm_hartree_per_bohr2,
        "q_zp_bohr": float(q_zp),
        "scan_half_width_over_qzp": float(max(abs(q_bohr.min()), abs(q_bohr.max())) / q_zp),
        "dvr_fundamental_cm": dvr_fundamental_cm,
        "dvr_shift_cm": float(dvr_shift_cm),
        "dvr_spacing_drop_cm": dvr_spacing_drop_cm,
        "dvr_edge_probability_e0": dvr_edge_e0,
        "dvr_edge_probability_e1": dvr_edge_e1,
    }
    metrics.update(polynomial_metrics)
    if poly_degree_sweep is not None:
        metrics.update(
            degree_sweep_metrics(
                q_bohr,
                e_rel_hartree,
                poly_degree_sweep,
                k_harm_hartree_per_bohr2,
                reduced_mass_amu,
                harmonic_wavenumber,
                q_zp,
            )
        )
    metrics.update(asymmetry_metrics(q_bohr, e_rel_hartree))
    return metrics, dvr_levels


def analyze_mode_scan(
    scan: ModeScanData,
    options: MetricOptions | None = None,
) -> ModeMetrics:
    options = MetricOptions() if options is None else options
    metrics, dvr_levels = compute_1d_metrics(
        scan.q_bohr,
        scan.relative_energies_hartree,
        scan.k_harm_hartree_per_bohr2,
        scan.reduced_mass_amu,
        poly_degree=options.poly_degree,
        poly_degree_sweep=options.poly_degree_sweep,
        dvr_grid_points=options.dvr_grid_points,
        run_dvr=options.run_dvr,
        supplied_harmonic_wavenumber_cm=scan.harmonic_wavenumber_cm,
    )
    return ModeMetrics(
        mode_index=scan.mode_index,
        metrics=metrics,
        dvr_levels_hartree=dvr_levels,
    )
