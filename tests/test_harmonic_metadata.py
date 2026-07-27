import pytest

from anharmonic_screener.grids import symmetric_grid
from anharmonic_screener.metrics import analyze_mode_scan
from anharmonic_screener.models import MetricOptions, ModeScanData
from anharmonic_screener.units import harmonic_wavenumber_cm, zero_point_amplitude_bohr


def harmonic_scan_with_frequency(harmonic_frequency_cm):
    reduced_mass_amu = 1.25
    k_harm = 0.18
    q_zp = zero_point_amplitude_bohr(k_harm, reduced_mass_amu)
    q_bohr = symmetric_grid(5.0 * q_zp, 51)
    relative_energies_hartree = 0.5 * k_harm * q_bohr**2

    return ModeScanData(
        mode_index=0,
        q_bohr=q_bohr,
        energies_hartree=relative_energies_hartree,
        relative_energies_hartree=relative_energies_hartree,
        k_harm_hartree_per_bohr2=k_harm,
        reduced_mass_amu=reduced_mass_amu,
        harmonic_wavenumber_cm=harmonic_frequency_cm,
    )


def test_analyze_mode_scan_checks_supplied_harmonic_frequency():
    scan = harmonic_scan_with_frequency(
        harmonic_wavenumber_cm(
            0.18,
            1.25,
        )
    )

    result = analyze_mode_scan(scan, MetricOptions(run_dvr=False))

    assert result.metrics["harmonic_wavenumber_cm"] == pytest.approx(
        scan.harmonic_wavenumber_cm
    )
    assert result.metrics["computed_harmonic_wavenumber_cm"] == pytest.approx(
        scan.harmonic_wavenumber_cm
    )
    assert result.metrics["harmonic_metadata_relative_difference"] < 1.0e-12


def test_analyze_mode_scan_rejects_inconsistent_harmonic_frequency():
    scan = harmonic_scan_with_frequency(
        1.001
        * harmonic_wavenumber_cm(
            0.18,
            1.25,
        )
    )

    with pytest.raises(ValueError, match="Inconsistent harmonic metadata"):
        analyze_mode_scan(scan, MetricOptions(run_dvr=False))
