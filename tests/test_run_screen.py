import sys
from pathlib import Path

import pytest

from anharmonic_screener.config import AnalysisConfig


SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

try:
    import run_screen
except SystemExit:
    pytest.skip("run_screen requires optional PySCF dependencies", allow_module_level=True)


class DummyGrids:
    def __init__(self):
        self.level = None


class DummyDftMeanField:
    def __init__(self, mol):
        self.mol = mol
        self.grids = DummyGrids()
        self.xc = None


def test_pyscf_dft_grid_level_is_applied(monkeypatch):
    created = []

    def fake_rks(mol):
        mf = DummyDftMeanField(mol)
        created.append(mf)
        return mf

    monkeypatch.setattr(run_screen.dft, "RKS", fake_rks)

    config = AnalysisConfig(scf_method="b3lyp", dft_grid_level=7)
    mf = run_screen.pyscf_make_mean_field(object(), config)

    assert mf is created[0]
    assert mf.xc == "b3lyp"
    assert mf.grids.level == 7
