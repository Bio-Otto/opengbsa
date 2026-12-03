"""The CHARMM 1-4 Lennard-Jones term of a chamber topology reaches every 1-4 pair.

ParmEd 4.3.1 leaves 1-4 pairs with no charge product (proline CD, aromatic CG in
CHARMM36) without their 1-4 Lennard-Jones term when it builds the OpenMM System of
a chamber topology; StructureManager._restore_chamber_14_lj gives it back. The
reference here is the sum over the topology's own LENNARD_JONES_14 table. On frame 0
of examples/quickstart/trajectory.xtc, sander gives 718.1392 kcal/mol of 1-4 VDW for
this complex and OpenGBSA 718.1391 (4.75 kcal/mol less before the fix).
"""
import os

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
PRMTOP = os.path.join(HERE, "..", "data", "6t1h_1151_comp", "complex.prmtop")
INPCRD = os.path.join(HERE, "..", "data", "6t1h_1151_comp", "complex.inpcrd")

pytestmark = pytest.mark.skipif(not os.path.exists(PRMTOP), reason="6T1H chamber fixture not present")


def test_every_14_pair_has_its_table_lj():
    import openmm
    import parmed as pmd
    from openmm import unit

    from mmgbsa.mmgbsa_core import StructureManager

    s = pmd.load_file(PRMTOP, INPCRD)
    assert isinstance(s, pmd.amber.ChamberParm)
    system = StructureManager.create_openmm_system(s)
    nbi = next(i for i, f in enumerate(system.getForces()) if isinstance(f, openmm.NonbondedForce))
    nb = system.getForce(nbi)
    for p in range(nb.getNumParticles()):                     # keep the 1-4 LJ only
        nb.setParticleParameters(p, 0.0, 0.1, 0.0)
    for k in range(nb.getNumExceptions()):
        i, j, _, sig, eps = nb.getExceptionParameters(k)
        nb.setExceptionParameters(k, i, j, 0.0, sig, eps)
    for i, f in enumerate(system.getForces()):
        f.setForceGroup(1 if i == nbi else 0)
    ctx = openmm.Context(system, openmm.VerletIntegrator(1e-3), openmm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(s.positions)
    openmm_14 = ctx.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)

    pd = s.parm_data
    acoef, bcoef = pd["LENNARD_JONES_14_ACOEF"], pd["LENNARD_JONES_14_BCOEF"]
    ntypes = s.pointers["NTYPES"]
    xyz = np.array(s.coordinates)
    pairs = {tuple(sorted((d.atom1.idx, d.atom4.idx))) for d in s.dihedrals if not d.ignore_end and not d.improper}
    expected = 0.0
    for i, j in pairs:
        idx = pd["NONBONDED_PARM_INDEX"][ntypes * (s.atoms[i].nb_idx - 1) + s.atoms[j].nb_idx - 1] - 1
        r = np.linalg.norm(xyz[i] - xyz[j])
        expected += acoef[idx] / r ** 12 - bcoef[idx] / r ** 6
    uncharged = sum(1 for i, j in pairs if s.atoms[i].charge * s.atoms[j].charge == 0)
    assert uncharged > 0                                       # the pairs ParmEd misses exist here
    assert openmm_14 == pytest.approx(expected, abs=1e-3)
