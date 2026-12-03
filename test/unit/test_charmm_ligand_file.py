"""Coordinate Mode refuses a CHARMM protein force field with a ligand file.

OpenMM cannot build one System from CHARMM36 and an OpenFF ligand (their 1-4
scaling differs); before 0.0.25 the run failed later with "No parameters defined
for atom type". The check comes before the ligand file is read.
"""
from pathlib import Path

import pytest

parmed = pytest.importorskip("parmed")

from mmgbsa.mmgbsa_core import GBSACalculator  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "gbn2_one_frame"


@pytest.mark.parametrize("ff", ["charmm", "charmm_gromacs"])
def test_charmm_with_ligand_file_is_refused(tmp_path, ff):
    pdb = tmp_path / "protein.pdb"
    parmed.load_file(str(EXAMPLE / "protein.prmtop"), str(EXAMPLE / "protein.rst7")).save(str(pdb))
    calc = GBSACalculator(verbose=False, protein_forcefield=ff)
    with pytest.raises(ValueError, match="cannot be combined with a ligand file"):
        calc.build_complex_system(str(pdb), ligand_mol=str(tmp_path / "ligand.sdf"))
