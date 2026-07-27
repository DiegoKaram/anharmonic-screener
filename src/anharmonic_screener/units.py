"""Unit helpers for one-dimensional normal-coordinate scans.

The coordinate convention used here is:
- q is a Cartesian displacement magnitude in bohr.
- k is d2V/dq2 in Eh / bohr^2.
- reduced mass is the kinetic mass associated with q, in amu.
- DVR masses are converted to electron masses.
"""

from __future__ import annotations

import numpy as np

# CODATA-style constants matching the unit convention used in the PySCF runner.
E_MASS = 9.10938356e-31
AVOGADRO = 6.022140857e23
ATOMIC_MASS = 1e-3/AVOGADRO
AMU_TO_ELECTRON_MASS = ATOMIC_MASS/E_MASS
HARTREE_TO_CM = 2.194746313702e5


def reduced_mass_amu_to_electron_mass(reduced_mass_amu: float) -> float:
    return float(reduced_mass_amu * AMU_TO_ELECTRON_MASS)


def harmonic_wavenumber_cm(k_hartree_per_bohr2: float, reduced_mass_amu: float) -> float:
    mu_electron_mass = reduced_mass_amu_to_electron_mass(reduced_mass_amu)
    omega_hartree = np.sqrt(k_hartree_per_bohr2 / mu_electron_mass)
    return float(omega_hartree * HARTREE_TO_CM)


def zero_point_amplitude_bohr(
    k_hartree_per_bohr2: float,
    reduced_mass_amu: float,
) -> float:
    mu_electron_mass = reduced_mass_amu_to_electron_mass(reduced_mass_amu)
    mu_omega_au = np.sqrt(mu_electron_mass * k_hartree_per_bohr2)
    return float(1.0 / np.sqrt(2.0 * mu_omega_au))


def hartree_to_wavenumber(energy_hartree: float) -> float:
    return float(energy_hartree * HARTREE_TO_CM)


def wavenumber_to_hartree(wavenumber_cm: float) -> float:
    return float(wavenumber_cm / HARTREE_TO_CM)
