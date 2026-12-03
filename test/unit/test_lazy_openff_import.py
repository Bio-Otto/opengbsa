"""Runs without a small-molecule ligand import neither OpenFF nor PyTorch.

openff-toolkit imports PyTorch: about 3 s at start-up and 0.7 s at exit. Coordinate
Mode builds a protein-only or protein-protein System with OpenMM's own ForceField
(before 0.0.25 through openmmforcefields' SystemGenerator, with the same System:
1GCQ, 100 frames, identical energies). The check runs in a fresh interpreter, since
other tests may have imported these packages already. OpenMM's ForceField itself
imports the top of openmmforcefields (its force-field folder entry point), which is
light; its generators import OpenFF.
"""
import subprocess
import sys
from pathlib import Path

import pytest

parmed = pytest.importorskip("parmed")

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "gbn2_one_frame"
HEAVY = ("openff", "torch", "openmmforcefields.generators")
CHECK = """
import sys
import mmgbsa.cli
from mmgbsa.mmgbsa_core import GBSACalculator
system, _, _ = GBSACalculator(verbose=False, protein_forcefield="amber14").build_complex_system(sys.argv[1])
assert system.getNumParticles() == 901   # 1GCQ chain 0, every atom kept
print([m for m in sys.argv[2:] if m in sys.modules])
"""


def test_protein_only_build_imports_no_small_molecule_stack(tmp_path):
    pdb = tmp_path / "protein.pdb"
    parmed.load_file(str(EXAMPLE / "protein.prmtop"), str(EXAMPLE / "protein.rst7")).save(str(pdb))
    out = subprocess.run([sys.executable, "-c", CHECK, str(pdb), *HEAVY],
                         capture_output=True, text=True, cwd=Path(__file__).resolve().parents[2])
    assert out.returncode == 0, out.stderr[-2000:]
    assert out.stdout.strip().splitlines()[-1] == "[]"
