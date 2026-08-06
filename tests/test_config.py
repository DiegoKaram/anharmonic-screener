from anharmonic_screener.config import load_config


def test_load_toml_config_maps_sections(tmp_path):
    config_path = tmp_path / "co.toml"
    config_path.write_text(
        """
[run]
name = "co-test"
output_root = "runs_data"
debug = true

[molecule]
name = "CO"
unit = "Angstrom"

[electronic_structure]
backend = "pyscf"
method = "pbe0"
basis = "cc-pVDZ"
optimize_geometry = false
dft_grid_level = 7
verbose = 0

[modes]
selection = [0]

[scan]
grid_kind = "probability"
points = 9
probability_grid_nsigma = 3.5

[metrics]
poly_degree = 4
poly_degree_sweep = [4, 5, 6, 8]
run_dvr = false
dvr_grid_points = 101

[report]
write_run_files = true
write_markdown = false
write_plots = false
run_index_csv = "runs_index.csv"
""",
        encoding="utf-8",
    )

    config = load_config(config_path, molecule_names={"CO"})

    assert config.config_path == str(config_path)
    assert config.run_name == "co-test"
    assert config.molecule_name == "CO"
    assert config.scf_method == "pbe0"
    assert config.dft_grid_level == 7
    assert config.modes == [0]
    assert config.points == 9
    assert config.poly_degree_sweep == [4, 5, 6, 8]
    assert config.write_markdown is False


def test_load_toml_config_can_resolve_relative_config_and_output_paths(tmp_path):
    project_dir = tmp_path / "project"
    config_dir = project_dir / "configs"
    config_dir.mkdir(parents=True)
    config_path = config_dir / "co.toml"
    config_path.write_text(
        """
[run]
name = "co-test"
output_root = "runs_data"

[molecule]
name = "CO"

[electronic_structure]
backend = "pyscf"

[scan]
points = 9
""",
        encoding="utf-8",
    )

    config = load_config(
        "configs/co.toml",
        molecule_names={"CO"},
        path_base_dir=project_dir,
        output_base_dir=project_dir,
    )

    assert config.config_path == str(config_path)
    assert config.runs_dir == str(project_dir / "runs_data")


def test_dft_grid_level_must_be_non_negative(tmp_path):
    config_path = tmp_path / "co.toml"
    config_path.write_text(
        """
[molecule]
name = "CO"

[electronic_structure]
backend = "pyscf"
dft_grid_level = -1

[scan]
points = 9
""",
        encoding="utf-8",
    )

    try:
        load_config(config_path, molecule_names={"CO"})
    except ValueError as exc:
        assert "dft_grid_level must be non-negative" in str(exc)
    else:
        raise AssertionError("negative dft_grid_level should be rejected")
