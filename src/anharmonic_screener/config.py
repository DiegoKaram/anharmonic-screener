"""Configuration objects for the development screener workflow."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
import math
import tomllib


@dataclass
class AnalysisConfig:
    run_name: str | None = None
    config_path: str | None = None
    molecule_name: str = "CO"
    molecule_unit: str = "Angstrom"
    backend: str = "pyscf"
    basis: str = "cc-pVDZ"
    scf_method: str = "b3lyp"
    optimize_geometry: bool = False
    dft_grid_level: int | None = None
    verbose: int = 0
    debug: bool = False
    modes: str | list[int] = "all"
    grid_kind: str = "probability"
    points: int = 101
    probability_grid_nsigma: float = 4.0
    uniform_grid_scan_zp: float = 6.0
    max_displacement_bohr: float | None = None
    poly_degree: int = 4
    poly_degree_sweep: list[int] | None = field(default_factory=lambda: [4, 5, 6, 8])
    run_dvr: bool = True
    dvr_grid_points: int = 401
    write_run_files: bool = True
    write_markdown: bool = True
    write_plots: bool = False
    runs_dir: str = "runs_data"
    run_index_csv: str = "runs_index.csv"
    json_output: str | None = None

    def validate(self, molecule_names: set[str] | None = None) -> None:
        if self.backend != "pyscf":
            raise ValueError("Only backend='pyscf' is supported by the current runner")
        if self.dft_grid_level is not None and self.dft_grid_level < 0:
            raise ValueError("dft_grid_level must be non-negative when provided")
        if molecule_names is not None and self.molecule_name not in molecule_names:
            names = ", ".join(sorted(molecule_names))
            raise ValueError(f"Unknown molecule {self.molecule_name!r}. Available: {names}")
        if self.grid_kind not in {"probability", "uniform"}:
            raise ValueError("grid_kind must be 'probability' or 'uniform'")
        if self.points < 5:
            raise ValueError("points must be at least 5")
        if self.points % 2 == 0:
            raise ValueError("points must be odd so q=0 is included")
        if self.poly_degree < 2:
            raise ValueError("poly_degree must be at least 2")
        if self.poly_degree_sweep is not None:
            if not self.poly_degree_sweep:
                raise ValueError("poly_degree_sweep must not be empty when provided")
            if any(degree < 2 for degree in self.poly_degree_sweep):
                raise ValueError("poly_degree_sweep values must be at least 2")
        if self.run_dvr and self.dvr_grid_points < 10:
            raise ValueError("dvr_grid_points must be at least 10 when run_dvr=True")
        if self.probability_grid_nsigma <= 0:
            raise ValueError("probability_grid_nsigma must be positive")
        if self.uniform_grid_scan_zp <= 0:
            raise ValueError("uniform_grid_scan_zp must be positive")

    def to_dict(self) -> dict:
        return asdict(self)


def load_config(
    path: str | Path,
    molecule_names: set[str] | None = None,
    *,
    path_base_dir: str | Path | None = None,
    output_base_dir: str | Path | None = None,
) -> AnalysisConfig:
    path = resolve_config_path(path, path_base_dir)
    with open(path, "rb") as handle:
        data = tomllib.load(handle)

    config = config_from_dict(data)
    config.config_path = str(path)
    if output_base_dir is not None:
        normalize_config_paths(config, output_base_dir)
    config.validate(molecule_names)
    return config


def resolve_config_path(path: str | Path, base_dir: str | Path | None = None) -> Path:
    path = Path(path)
    if not path.is_absolute() and base_dir is not None:
        path = Path(base_dir) / path
    return path


def normalize_config_paths(config: AnalysisConfig, base_dir: str | Path) -> AnalysisConfig:
    base_dir = Path(base_dir)

    runs_dir = Path(config.runs_dir)
    if not runs_dir.is_absolute():
        config.runs_dir = str(base_dir / runs_dir)

    if config.json_output is not None:
        json_output = Path(config.json_output)
        if not json_output.is_absolute():
            config.json_output = str(base_dir / json_output)

    return config


def config_from_dict(data: dict) -> AnalysisConfig:
    run = data.get("run", {})
    molecule = data.get("molecule", {})
    electronic = data.get("electronic_structure", {})
    modes = data.get("modes", {})
    scan = data.get("scan", {})
    metrics = data.get("metrics", {})
    report = data.get("report", {})

    max_displacement = scan.get("max_displacement_bohr", None)
    if isinstance(max_displacement, float) and math.isnan(max_displacement):
        max_displacement = None

    return AnalysisConfig(
        run_name=run.get("name"),
        runs_dir=run.get("output_root", report.get("runs_dir", "runs_data")),
        molecule_name=molecule.get("name", "CO"),
        molecule_unit=molecule.get("unit", "Angstrom"),
        backend=electronic.get("backend", "pyscf"),
        scf_method=electronic.get("method", "b3lyp"),
        basis=electronic.get("basis", "cc-pVDZ"),
        optimize_geometry=electronic.get("optimize_geometry", False),
        dft_grid_level=electronic.get("dft_grid_level"),
        verbose=electronic.get("verbose", 0),
        debug=run.get("debug", False),
        modes=modes.get("selection", "all"),
        grid_kind=scan.get("grid_kind", "probability"),
        points=scan.get("points", 101),
        probability_grid_nsigma=scan.get("probability_grid_nsigma", 4.0),
        uniform_grid_scan_zp=scan.get("uniform_grid_scan_zp", 6.0),
        max_displacement_bohr=max_displacement,
        poly_degree=metrics.get("poly_degree", 4),
        poly_degree_sweep=metrics.get("poly_degree_sweep", [4, 5, 6, 8]),
        run_dvr=metrics.get("run_dvr", True),
        dvr_grid_points=metrics.get("dvr_grid_points", 401),
        write_run_files=report.get("write_run_files", True),
        write_markdown=report.get("write_markdown", True),
        write_plots=report.get("write_plots", False),
        run_index_csv=report.get("run_index_csv", "runs_index.csv"),
        json_output=report.get("json_output"),
    )
