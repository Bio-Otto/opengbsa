"""PandaMap's ligand sketch: a 2D structure diagram with hydrogens on carbon hidden."""
import numpy as np
import pytest

pytest.importorskip("Bio")
pytest.importorskip("rdkit")
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from mmgbsa._vendor.pandamap.core import SimpleLigandStructure  # noqa: E402


class Atom:
    def __init__(self, name, element, xyz):
        self.name, self.element, self.xyz = name, element, np.array(xyz, float)

    def get_id(self):
        return self.name

    def get_coord(self):
        return self.xyz


# ethanol: hydrogens of a CH3 and a CH2 group 1.78 A apart, one hydroxyl hydrogen
ETHANOL = [
    ("C1", "C", (0.00, 0.00, 0.00)), ("C2", "C", (1.52, 0.00, 0.00)),
    ("O", "O", (2.00, 1.35, 0.00)), ("HO", "H", (2.95, 1.30, 0.10)),
    ("H11", "H", (-0.37, 1.03, 0.00)), ("H12", "H", (-0.37, -0.51, 0.89)),
    ("H13", "H", (-0.37, -0.51, -0.89)), ("H21", "H", (1.89, -0.51, 0.89)),
    ("H22", "H", (1.89, -0.51, -0.89)),
]


def ligand():
    return SimpleLigandStructure([Atom(*a) for a in ETHANOL])


def test_no_bond_between_hydrogens():
    bonds = ligand().find_bonds()
    assert not [b for b in bonds if b[0].startswith("H") and b[1].startswith("H")]
    assert len(bonds) == 8


def test_structure_diagram_separates_atoms_and_hides_carbon_hydrogens():
    fig, ax = plt.subplots()
    pos = ligand().draw_on_axes(ax, center=(0, 0), radius=72)
    plt.close(fig)
    drawn = ["C1", "C2", "O", "HO"]
    pts = np.array([pos[a] for a in drawn])
    closest = min(np.linalg.norm(pts[i] - pts[j]) for i in range(4) for j in range(i + 1, 4))
    assert closest > 10
    # an interaction of a hidden hydrogen points to its carbon
    assert np.allclose(pos["H11"], pos["C1"]) and np.allclose(pos["H21"], pos["C2"])


def test_without_rdkit_the_ligand_is_projected_and_the_user_is_told(monkeypatch, capsys):
    monkeypatch.setitem(__import__("sys").modules, "rdkit", None)
    lig = ligand()
    assert lig.depict_2d(["C1", "C2", "O"], [("C1", "C2"), ("C2", "O")]) is None
    assert "RDKit is not installed" in capsys.readouterr().out


def test_bundled_copy_carries_its_licence():
    from pathlib import Path
    import mmgbsa._vendor.pandamap as pandamap
    text = (Path(pandamap.__file__).parent / "LICENSE").read_text()
    assert "Copyright (c) 2025 Pritam Kumar Panda" in text
