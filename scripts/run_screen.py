import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import numpy as np
from numpy.linalg import norm as vector_norm

from anharmonic_screener.config import load_config
from anharmonic_screener.models import HarmonicSummary, ModeScanData
from anharmonic_screener.pipeline import (
    analyze_scans,
    build_analysis_result,
    q_grid_for_mode,
    save_outputs,
    select_modes,
)
from anharmonic_screener.molecules_config import GEOMETRIES_ANGSTROM, ISOTOPE_MASSES_AMU
from anharmonic_screener.reporting import terminal_summary

try:
    from pyscf import dft, gto, scf
    from pyscf.hessian.thermo import harmonic_analysis
except ModuleNotFoundError as exc:
    raise SystemExit(
        "scripts/run_screen.py is a PySCF development runner, not the core "
        "package API. Install optional runner dependencies with "
        "`python -m pip install -e '.[pyscf]'`, or use `.[geomopt]` if "
        "optimize_geometry=true in the TOML config."
    ) from exc

# Default single-run config. pass one toml path on the command line to override.
DEFAULT_CONFIG_PATH = Path("configs") / "co_b3lyp_ccpvdz.toml"


class DebugLogger:
    def __init__(self, enabled):
        self.enabled = enabled

    def log(self, message):
        if self.enabled:
            print(f"[debug] {message}")

    def array(self, label, values, unit=""):
        if not self.enabled:
            return
        arr = np.asarray(values)
        suffix = f" {unit}" if unit else ""
        print(f"[debug] {label}{suffix}: {np.array2string(arr, precision=8)}")


def pyscf_build_molecule(config, logger):
    mol = gto.Mole()
    mol.atom = GEOMETRIES_ANGSTROM[config.molecule_name]
    mol.basis = config.basis
    mol.unit = config.molecule_unit
    mol.build()
    logger.log(f"built molecule with input unit={config.molecule_unit!r}")
    logger.array("atom coordinates after PySCF build", mol.atom_coords(), "bohr")
    return mol


def pyscf_make_mean_field(mol, config):
    method = config.scf_method.lower()
    if method in ("rhf", "hf"):
        mf = scf.RHF(mol)
    else:
        mf = dft.RKS(mol)
        mf.xc = method
        if config.dft_grid_level is not None:
            mf.grids.level = config.dft_grid_level
    return mf


def pyscf_single_point_energy(mol, config, logger):
    mf = pyscf_make_mean_field(mol, config)
    mf.verbose = config.verbose
    mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"{config.scf_method} did not converge")
    logger.log(
        f"{mf.__class__.__name__} converged energy "
        f"({config.scf_method}): {mf.e_tot:.12f} Eh"
    )
    return mf


def pyscf_optimize_molecule(mol, config, logger):
    try:
        from pyscf.geomopt.geometric_solver import optimize
    except ModuleNotFoundError as exc:
        raise RuntimeError(
            "Geometry optimization requires PySCF's geomeTRIC backend. "
            "Install the optional 'geometric' package or set "
            "optimize_geometry = false in the TOML config."
        ) from exc

    mf = pyscf_make_mean_field(mol, config)
    mf.verbose = config.verbose
    optimized = optimize(mf)
    logger.log(f"geometry optimization finished with {config.scf_method}")
    logger.array("optimized atom coordinates", optimized.atom_coords(), "bohr")
    return optimized


def pyscf_calculate_hessian(mf, logger):
    logger.log(f"building Hessian with {mf.__class__.__name__}")
    return mf.Hessian().kernel()


def pyscf_harmonic_analysis(mol, hess4d, config):
    return harmonic_analysis(
        mol,
        hess4d,
        mass=ISOTOPE_MASSES_AMU[config.molecule_name],
        imaginary_freq=False,
    )


def pyscf_displaced_molecule(template_mol, coords_bohr, logger):
    mol = template_mol.copy()
    mol.unit = "Bohr"
    mol.set_geom_(coords_bohr, unit="Bohr", inplace=True)
    mol.build(False, False)
    logger.log("built displaced molecule from coordinates supplied in bohr")
    return mol


def pyscf_mode_cartesian_unit_vector(harmonic_result, mode_index):
    reduced_mass = float(np.real(harmonic_result["reduced_mass"][mode_index]))
    mode = np.real(harmonic_result["norm_mode"][mode_index]) * np.sqrt(reduced_mass)
    mode_norm = vector_norm(mode)
    if mode_norm == 0.0:
        raise ValueError(f"Mode {mode_index} has zero norm")
    return mode / mode_norm


def pyscf_scan_mode(mol, base_energy, mode_vector, q_grid_bohr, config, logger):
    base_coords = mol.atom_coords()
    energies = []
    logger.log(f"scan base energy: {base_energy:.12f} Eh")
    for q in q_grid_bohr:
        displaced = pyscf_displaced_molecule(mol, base_coords + q * mode_vector, logger)
        mf = pyscf_single_point_energy(displaced, config, logger)
        energies.append(mf.e_tot)
        logger.log(
            f"scan point q={q:.12g} bohr: "
            f"energy={mf.e_tot:.12f} Eh, relative={mf.e_tot - base_energy:.12g} Eh"
        )
    energies = np.array(energies)
    logger.array("scan absolute energies", energies, "Eh")
    logger.array("scan relative energies", energies - base_energy, "Eh")
    return energies, energies - base_energy


def make_mode_scan_data(mode_index, q_grid, energies, rel_energies, harmonic):
    reduced_mass = float(np.real(harmonic.reduced_mass[mode_index]))
    force_const_au = float(np.real(harmonic.force_const_au[mode_index]))
    k_harm = reduced_mass * force_const_au
    harmonic_wavenumber = float(np.real(harmonic.freq_wavenumber[mode_index]))
    return ModeScanData(
        mode_index=mode_index,
        q_bohr=q_grid,
        energies_hartree=energies,
        relative_energies_hartree=rel_energies,
        k_harm_hartree_per_bohr2=k_harm,
        reduced_mass_amu=reduced_mass,
        harmonic_wavenumber_cm=harmonic_wavenumber,
    )


def print_run_settings(config):
    print("Anharmonic analysis settings")
    print(f"  run name: {config.run_name}")
    print(f"  basis: {config.basis}")
    print(f"  electronic method: {config.scf_method}")
    print(f"  DFT grid level: {config.dft_grid_level}")
    print(f"  optimize geometry: {config.optimize_geometry}")
    print(f"  debug: {config.debug}")
    print(f"  modes: {config.modes}")
    print(f"  grid: {config.grid_kind}, points={config.points}")
    if config.grid_kind == "probability":
        print(f"  probability grid nsigma: {config.probability_grid_nsigma}")
    else:
        print(f"  uniform grid scan_zp: {config.uniform_grid_scan_zp}")
        print(f"  max displacement bohr: {config.max_displacement_bohr}")
    print(f"  polynomial degree: {config.poly_degree}")
    print(f"  polynomial degree sweep: {config.poly_degree_sweep}")
    print(f"  DVR: {config.run_dvr}, grid points={config.dvr_grid_points}")
    print(f"  write run files: {config.write_run_files}, dir={config.runs_dir}")


def print_input_files(config):
    print("Input files")
    print(f"  config TOML: {config.config_path}")
    print("  molecule tables: src/anharmonic_screener/molecules_config.py")
    print()


def print_harmonic_summary(harmonic_result):
    print("\nHarmonic vibrational modes")
    print("mode  wavenumber/cm^-1    red.mass/amu")
    for i, freq in enumerate(harmonic_result["freq_wavenumber"]):
        red_mass = harmonic_result["reduced_mass"][i]
        print(f"{i:>4d}  {np.real(freq):>10.2f}    {np.real(red_mass):>10.4f}")


def config_path_from_argv(argv):
    if len(argv) > 2:
        raise SystemExit("Usage: python scripts/run_screen.py [config.toml]")
    return Path(argv[1]) if len(argv) == 2 else DEFAULT_CONFIG_PATH


def script_config(argv=None):
    argv = sys.argv if argv is None else argv
    config_path = config_path_from_argv(argv)
    return load_config(
        config_path,
        molecule_names=set(GEOMETRIES_ANGSTROM),
        path_base_dir=REPO_ROOT,
        output_base_dir=REPO_ROOT,
    )


def run_analysis(argv=None):
    config = script_config(argv)
    logger = DebugLogger(config.debug)
    print_input_files(config)
    print_run_settings(config)

    mol = pyscf_build_molecule(config, logger)
    if config.optimize_geometry:
        mol = pyscf_optimize_molecule(mol, config, logger)

    mf = pyscf_single_point_energy(mol, config, logger)
    hess4d = pyscf_calculate_hessian(mf, logger)
    harmonic_result = pyscf_harmonic_analysis(mol, hess4d, config)
    print_harmonic_summary(harmonic_result)
    harmonic = HarmonicSummary(
        freq_wavenumber=np.real(harmonic_result["freq_wavenumber"]),
        reduced_mass=np.real(harmonic_result["reduced_mass"]),
        force_const_au=np.real(harmonic_result["force_const_au"]),
    )

    mode_indices = select_modes(config.modes, len(harmonic.freq_wavenumber))
    scans = []
    for mode_index in mode_indices:
        q_grid = q_grid_for_mode(harmonic, mode_index, config)
        logger.array("q grid", q_grid, "bohr")
        mode_vector = pyscf_mode_cartesian_unit_vector(harmonic_result, mode_index)
        energies, rel_energies = pyscf_scan_mode(
            mol,
            mf.e_tot,
            mode_vector,
            q_grid,
            config,
            logger,
        )
        scans.append(make_mode_scan_data(mode_index, q_grid, energies, rel_energies, harmonic))

    mode_metrics = analyze_scans(scans, config)
    result = build_analysis_result(config, harmonic, scans, mode_metrics)

    print(terminal_summary(result))
    artifacts = save_outputs(config, result)
    if artifacts:
        print(f"\nWrote raw analysis to {artifacts['analysis_json']}")
        print(f"Wrote config snapshot to {artifacts['config_snapshot']}")
        print(f"Wrote mode summary to {artifacts['summary_csv']}")
        if artifacts.get("report_md"):
            print(f"Wrote Markdown report to {artifacts['report_md']}")
        if artifacts.get("report_error"):
            print(f"Report rendering failed; wrote error to {artifacts['report_error']}")


if __name__ == "__main__":
    run_analysis()
