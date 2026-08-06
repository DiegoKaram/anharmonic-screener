import numpy as np
import pytest

from anharmonic_screener.grids import symmetric_grid
from anharmonic_screener.metrics import compute_1d_metrics
from anharmonic_screener.units import (
    HARTREE_TO_CM,
    reduced_mass_amu_to_electron_mass,
    zero_point_amplitude_bohr,
)


def morse_potential(q_bohr, de_hartree, a_bohr_inv):
    return de_hartree * (1.0 - np.exp(-a_bohr_inv * q_bohr)) ** 2


def morse_fundamental_cm(reduced_mass_amu, k_harm, de_hartree):
    mu_electron_mass = reduced_mass_amu_to_electron_mass(reduced_mass_amu)
    omega_hartree = np.sqrt(k_harm / mu_electron_mass)
    return (omega_hartree - omega_hartree**2 / (2.0 * de_hartree)) * HARTREE_TO_CM


def test_morse_potential_has_expected_coefficients_and_dvr_spacing():
    reduced_mass_amu = 1.0
    k_harm = 0.20
    de_hartree = 0.20
    a_bohr_inv = np.sqrt(k_harm / (2.0 * de_hartree))
    q_zp = zero_point_amplitude_bohr(k_harm, reduced_mass_amu)
    q = symmetric_grid(8.0 * q_zp, 201)
    e = morse_potential(q, de_hartree, a_bohr_inv)

    metrics, _ = compute_1d_metrics(
        q,
        e,
        k_harm,
        reduced_mass_amu,
        poly_degree=6,
        poly_degree_sweep=[4, 6],
        dvr_grid_points=1200,
    )

    expected_k3 = -6.0 * de_hartree * a_bohr_inv**3
    expected_k4 = 14.0 * de_hartree * a_bohr_inv**4

    assert metrics["cubic_ratio_zp"] > 0.0
    assert metrics["quartic_ratio_zp"] > 0.0
    assert metrics["asymmetry_max"] > 0.0
    assert metrics["k3_fit_hartree_per_bohr3"] == pytest.approx(expected_k3, rel=0.02)
    assert metrics["k4_fit_hartree_per_bohr4"] == pytest.approx(expected_k4, rel=0.02)
    assert metrics["dvr_fundamental_cm"] == pytest.approx(
        morse_fundamental_cm(reduced_mass_amu, k_harm, de_hartree),
        abs=1.0,
    )
    assert metrics["dvr_shift_cm"] < 0.0
    assert metrics["dvr_spacing_drop_cm"] > 0.0
    assert metrics["poly_fit_rms_residual_hartree"] > 0.0
