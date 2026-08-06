import pytest

from anharmonic_screener.grids import symmetric_grid
from anharmonic_screener.metrics import compute_1d_metrics
from anharmonic_screener.units import zero_point_amplitude_bohr


ZERO_TOL = 1.0e-9


def quartic_scan_metrics(reduced_mass_amu, k_harm, quartic_lambda):
    q_zp = zero_point_amplitude_bohr(k_harm, reduced_mass_amu)
    q = symmetric_grid(6.0 * q_zp, 101)
    e = 0.5 * k_harm * q**2 + quartic_lambda * q**4

    return compute_1d_metrics(
        q,
        e,
        k_harm,
        reduced_mass_amu,
        poly_degree=4,
        dvr_grid_points=700,
    )


def assert_quartic_metrics_detect_symmetric_hardening(metrics, quartic_lambda):
    assert metrics["cubic_ratio_zp"] < ZERO_TOL
    assert metrics["asymmetry_max"] < ZERO_TOL
    assert metrics["quartic_ratio_zp"] > 0.0
    assert metrics["total_fit_anharm_ratio_max_zp"] == pytest.approx(
        metrics["quartic_ratio_zp"]
    )
    assert metrics["k4_fit_hartree_per_bohr4"] == pytest.approx(24.0 * quartic_lambda)
    assert metrics["poly_fit_rms_residual_hartree"] < ZERO_TOL
    assert metrics["dvr_shift_cm"] > 0.0


def test_symmetric_quartic_normalized_coefficients_case():
    reduced_mass_amu = 1.0
    k_harm = 1.0
    quartic_lambda = 1.0

    metrics, _ = quartic_scan_metrics(reduced_mass_amu, k_harm, quartic_lambda)

    assert_quartic_metrics_detect_symmetric_hardening(metrics, quartic_lambda)


def test_symmetric_quartic_nontrivial_units_case():
    reduced_mass_amu = 1.2
    k_harm = 0.16
    quartic_lambda = 0.05

    metrics, _ = quartic_scan_metrics(reduced_mass_amu, k_harm, quartic_lambda)

    assert_quartic_metrics_detect_symmetric_hardening(metrics, quartic_lambda)


def test_pure_quartic_diagnostic_is_stable_across_higher_fit_degrees():
    reduced_mass_amu = 1.2
    k_harm = 0.16
    quartic_lambda = 0.05
    q_zp = zero_point_amplitude_bohr(k_harm, reduced_mass_amu)
    q = symmetric_grid(6.0 * q_zp, 101)
    e = 0.5 * k_harm * q**2 + quartic_lambda * q**4

    metrics, _ = compute_1d_metrics(
        q,
        e,
        k_harm,
        reduced_mass_amu,
        poly_degree=4,
        poly_degree_sweep=[4, 5, 6, 8],
        run_dvr=False,
    )

    assert metrics["quartic_ratio_zp_sweep_range"] < ZERO_TOL
    assert metrics["cubic_ratio_zp_sweep_range"] < ZERO_TOL
    assert metrics["total_fit_anharm_ratio_max_zp_sweep_range"] < ZERO_TOL
    assert metrics["poly_degree_sweep_results"]["4"]["quartic_ratio_zp"] == pytest.approx(
        metrics["quartic_ratio_zp"]
    )


def test_degree_sweep_exposes_higher_order_leakage_into_quartic_fit():
    reduced_mass_amu = 1.0
    k_harm = 0.20
    quartic_lambda = 0.02
    sextic_lambda = 0.03
    q_zp = zero_point_amplitude_bohr(k_harm, reduced_mass_amu)
    q = symmetric_grid(8.0 * q_zp, 151)
    e = 0.5 * k_harm * q**2 + quartic_lambda * q**4 + sextic_lambda * q**6

    metrics, _ = compute_1d_metrics(
        q,
        e,
        k_harm,
        reduced_mass_amu,
        poly_degree=4,
        poly_degree_sweep=[4, 6],
        run_dvr=False,
    )

    degree4 = metrics["poly_degree_sweep_results"]["4"]["quartic_ratio_zp"]
    degree6 = metrics["poly_degree_sweep_results"]["6"]["quartic_ratio_zp"]
    total4 = metrics["poly_degree_sweep_results"]["4"]["total_fit_anharm_ratio_max_zp"]
    total6 = metrics["poly_degree_sweep_results"]["6"]["total_fit_anharm_ratio_max_zp"]

    assert degree4 == pytest.approx(metrics["quartic_ratio_zp"])
    assert abs(degree4 - degree6) > 1.0e-4
    assert metrics["quartic_ratio_zp_sweep_range"] == pytest.approx(abs(degree4 - degree6))
    assert total4 == pytest.approx(metrics["total_fit_anharm_ratio_max_zp"])
    assert abs(total4 - total6) > 1.0e-4
    assert metrics["total_fit_anharm_ratio_max_zp_sweep_range"] == pytest.approx(
        abs(total4 - total6)
    )
