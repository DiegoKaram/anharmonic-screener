from anharmonic_screener.grids import symmetric_grid
from anharmonic_screener.metrics import compute_1d_metrics
from anharmonic_screener.units import zero_point_amplitude_bohr


ZERO_TOL = 1.0e-9


def cubic_quartic_potential(q, k2, k3, k4):
    return 0.5 * k2 * q**2 + (k3 / 6.0) * q**3 + (k4 / 24.0) * q**4


def cubic_quartic_metrics(reduced_mass_amu, k2, k3, k4):
    q_zp = zero_point_amplitude_bohr(k2, reduced_mass_amu)
    q = symmetric_grid(5.0 * q_zp, 101)
    e = cubic_quartic_potential(q, k2, k3, k4)

    metrics, _ = compute_1d_metrics(
        q,
        e,
        k2,
        reduced_mass_amu,
        poly_degree=4,
        run_dvr=False,
    )
    return q, metrics


def rescaled_cubic_quartic_metrics(q, reduced_mass_amu, k2, k3, k4, scale):
    q_scaled = scale * q
    e_scaled = cubic_quartic_potential(q_scaled / scale, k2, k3, k4)
    metrics, _ = compute_1d_metrics(
        q_scaled,
        e_scaled,
        k2 / scale**2,
        reduced_mass_amu / scale**2,
        poly_degree=4,
        run_dvr=False,
    )
    return metrics


def assert_dimensionless_ratios_survive_rescaling(metrics, metrics_scaled, scale):
    assert abs(
        metrics_scaled["k3_fit_hartree_per_bohr3"]
        - metrics["k3_fit_hartree_per_bohr3"] / scale**3
    ) < ZERO_TOL
    assert abs(
        metrics_scaled["k4_fit_hartree_per_bohr4"]
        - metrics["k4_fit_hartree_per_bohr4"] / scale**4
    ) < ZERO_TOL
    assert abs(metrics_scaled["cubic_ratio_zp"] - metrics["cubic_ratio_zp"]) < ZERO_TOL
    assert abs(metrics_scaled["quartic_ratio_zp"] - metrics["quartic_ratio_zp"]) < ZERO_TOL


def test_dimensionless_ratios_survive_coordinate_rescaling_normalized_case():
    reduced_mass_amu = 1.0
    k2 = 1.0
    k3 = 1.0
    k4 = 1.0
    scale = 2.75

    q, metrics = cubic_quartic_metrics(reduced_mass_amu, k2, k3, k4)
    metrics_scaled = rescaled_cubic_quartic_metrics(
        q,
        reduced_mass_amu,
        k2,
        k3,
        k4,
        scale,
    )

    assert_dimensionless_ratios_survive_rescaling(metrics, metrics_scaled, scale)


def test_dimensionless_ratios_survive_coordinate_rescaling_nontrivial_units_case():
    reduced_mass_amu = 1.4
    k2 = 0.18
    k3 = 0.04
    k4 = 0.08
    scale = 2.75

    q, metrics = cubic_quartic_metrics(reduced_mass_amu, k2, k3, k4)
    metrics_scaled = rescaled_cubic_quartic_metrics(
        q,
        reduced_mass_amu,
        k2,
        k3,
        k4,
        scale,
    )

    assert_dimensionless_ratios_survive_rescaling(metrics, metrics_scaled, scale)


def test_mode_sign_reversal_flips_signed_cubic_but_preserves_screening_metrics():
    reduced_mass_amu = 1.0
    k2 = 0.20
    k3 = 0.05
    k4 = 0.08
    q_zp = zero_point_amplitude_bohr(k2, reduced_mass_amu)
    q = symmetric_grid(5.0 * q_zp, 101)

    e_forward = cubic_quartic_potential(q, k2, k3, k4)
    e_reversed = cubic_quartic_potential(-q, k2, k3, k4)

    metrics_forward, _ = compute_1d_metrics(
        q,
        e_forward,
        k2,
        reduced_mass_amu,
        poly_degree=4,
        run_dvr=False,
    )
    metrics_reversed, _ = compute_1d_metrics(
        q,
        e_reversed,
        k2,
        reduced_mass_amu,
        poly_degree=4,
        run_dvr=False,
    )

    assert abs(
        metrics_reversed["k3_fit_hartree_per_bohr3"]
        + metrics_forward["k3_fit_hartree_per_bohr3"]
    ) < ZERO_TOL
    assert abs(
        metrics_reversed["k4_fit_hartree_per_bohr4"]
        - metrics_forward["k4_fit_hartree_per_bohr4"]
    ) < ZERO_TOL

    invariant_keys = [
        "cubic_ratio_zp",
        "quartic_ratio_zp",
        "total_fit_anharm_ratio_max_zp",
        "rms_anharm_hartree",
        "poly_fit_rms_residual_hartree",
        "asymmetry_max",
        "softening_avg_zp",
    ]
    for key in invariant_keys:
        assert abs(metrics_reversed[key] - metrics_forward[key]) < ZERO_TOL
