import pytest

from anharmonic_screener.grids import symmetric_grid
from anharmonic_screener.metrics import compute_1d_metrics
from anharmonic_screener.units import (
    HARTREE_TO_CM,
    harmonic_wavenumber_cm,
    zero_point_amplitude_bohr,
)


def test_linear_fit_coefficient_reports_stationarity_error():
    reduced_mass_amu = 1.4
    k_harm = 0.22
    gradient = 0.003
    q_zp = zero_point_amplitude_bohr(k_harm, reduced_mass_amu)
    q_bohr = symmetric_grid(4.0 * q_zp, 51)
    relative_energies_hartree = gradient * q_bohr + 0.5 * k_harm * q_bohr**2
    zpe_hartree = 0.5 * harmonic_wavenumber_cm(k_harm, reduced_mass_amu) / HARTREE_TO_CM

    metrics, _ = compute_1d_metrics(
        q_bohr,
        relative_energies_hartree,
        k_harm,
        reduced_mass_amu,
        poly_degree=4,
        run_dvr=False,
    )

    assert metrics["gradient_fit_hartree_per_bohr"] == pytest.approx(gradient)
    assert metrics["gradient_ratio_zp"] == pytest.approx(abs(gradient) * q_zp / zpe_hartree)
