import pytest

from anharmonic_screener.grids import symmetric_grid
from anharmonic_screener.metrics import compute_1d_metrics
from anharmonic_screener.units import zero_point_amplitude_bohr


ZERO_TOL = 1.0e-9
DVR_ZERO_TOL_CM = 2.0


def harmonic_scan_metrics(reduced_mass_amu, k_harm):
    q_zp = zero_point_amplitude_bohr(k_harm, reduced_mass_amu)
    q = symmetric_grid(8.0 * q_zp, 101)
    e = 0.5 * k_harm * q**2

    return compute_1d_metrics(
        q,
        e,
        k_harm,
        reduced_mass_amu,
        poly_degree=4,
        dvr_grid_points=900,
    )


def assert_harmonic_metrics_are_zero(metrics, k_harm):
    assert metrics["k2_fit_hartree_per_bohr2"] == pytest.approx(k_harm)
    assert abs(metrics["gradient_fit_hartree_per_bohr"]) < ZERO_TOL
    assert metrics["gradient_ratio_zp"] < ZERO_TOL
    assert abs(metrics["fit_k_shift_percent"]) < ZERO_TOL
    assert metrics["cubic_ratio_zp"] < ZERO_TOL
    assert metrics["quartic_ratio_zp"] < ZERO_TOL
    assert metrics["rms_anharm_hartree"] < ZERO_TOL
    assert metrics["poly_fit_rms_residual_hartree"] < ZERO_TOL
    assert abs(metrics["softening_avg_zp"]) < ZERO_TOL
    assert metrics["asymmetry_max"] < ZERO_TOL
    assert abs(metrics["dvr_shift_cm"]) < DVR_ZERO_TOL_CM
    assert abs(metrics["dvr_spacing_drop_cm"]) < DVR_ZERO_TOL_CM


def test_harmonic_oscillator_normalized_coefficients_case():
    reduced_mass_amu = 1.0
    k_harm = 1.0

    metrics, _ = harmonic_scan_metrics(reduced_mass_amu, k_harm)

    assert_harmonic_metrics_are_zero(metrics, k_harm)


def test_harmonic_oscillator_nontrivial_units_case():
    reduced_mass_amu = 1.5
    k_harm = 0.20

    metrics, _ = harmonic_scan_metrics(reduced_mass_amu, k_harm)

    assert_harmonic_metrics_are_zero(metrics, k_harm)
