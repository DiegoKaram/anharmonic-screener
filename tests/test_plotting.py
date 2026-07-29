import builtins

import numpy as np
import pytest

from anharmonic_screener.models import ModeScanData
from anharmonic_screener.plotting import (
    energy_scale,
    pes_comparison_curves,
    plot_pes_comparison,
)
from anharmonic_screener.units import HARTREE_TO_CM


def example_scan():
    q_bohr = np.linspace(-0.4, 0.4, 9)
    k_harm = 0.2
    relative_energies = 0.5 * k_harm * q_bohr**2 + 0.03 * q_bohr**3
    return ModeScanData(
        mode_index=2,
        q_bohr=q_bohr,
        energies_hartree=relative_energies,
        relative_energies_hartree=relative_energies,
        k_harm_hartree_per_bohr2=k_harm,
        reduced_mass_amu=1.0,
        harmonic_wavenumber_cm=1000.0,
    )


def test_pes_comparison_curves_return_fit_and_harmonic_reference():
    scan = example_scan()

    curves = pes_comparison_curves(scan, poly_degree=3, curve_points=11)

    expected_fit = 0.5 * scan.k_harm_hartree_per_bohr2 * curves["q_bohr"] ** 2
    expected_fit += 0.03 * curves["q_bohr"] ** 3
    expected_harmonic = 0.5 * scan.k_harm_hartree_per_bohr2 * curves["q_bohr"] ** 2
    assert curves["mode_index"] == 2
    assert len(curves["q_bohr"]) == 11
    assert np.allclose(curves["fit_hartree"], expected_fit)
    assert np.allclose(curves["harmonic_hartree"], expected_harmonic)
    assert np.array_equal(curves["scan_q_bohr"], scan.q_bohr)


def test_energy_scale_supports_hartree_and_wavenumber_units():
    assert energy_scale("hartree") == (1.0, "relative energy / Eh")
    assert energy_scale("cm^-1") == (HARTREE_TO_CM, "relative energy / cm^-1")


def test_energy_scale_rejects_unknown_unit():
    with pytest.raises(ValueError, match="energy_unit"):
        energy_scale("eV")


def test_plot_pes_comparison_explains_missing_matplotlib(monkeypatch):
    real_import = builtins.__import__

    def import_without_matplotlib(name, *args, **kwargs):
        if name == "matplotlib":
            raise ModuleNotFoundError("No module named 'matplotlib'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", import_without_matplotlib)

    with pytest.raises(RuntimeError, match="Plotting requires matplotlib"):
        plot_pes_comparison(example_scan())
