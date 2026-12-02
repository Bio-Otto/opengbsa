"""The force-field terms read from a GROMACS .tpr against GROMACS itself.

Reference energies (kJ/mol) come from GROMACS 2025.2 on the coordinates stored
in test/data/7khz_tpr_test/md_complex_prod.tpr (CHARMM36, jul2022):

    gmx mdrun -s md_complex_prod.tpr -rerun tpr_coords.trr -nb cpu
    gmx energy -f rerun.edr     # Angle, U-B, Proper Dih., Per. Imp. Dih.,
                                # Improper Dih., LJ-14, Coulomb-14

where tpr_coords.trr holds the .tpr's own coordinates at full precision. These
terms do not depend on cutoffs, so OpenMM without a cutoff must give the same
values. CMAP (-480.17 kJ/mol here) is not read from .tpr files, and GROMACS gives
constrained bonds no energy, so neither is compared.
"""
import os

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TPR = os.path.join(HERE, "..", "data", "7khz_tpr_test", "md_complex_prod.tpr")

pytest.importorskip("TprParser")
pytestmark = pytest.mark.skipif(not os.path.exists(TPR), reason="GROMACS tpr test fixture not present")

GROMACS = {
    "angles": 235.285110 + 8718.362305,          # Angle + U-B
    "dihedrals": 10411.676758 + 7.213289,        # Proper Dih. + Per. Imp. Dih.
    "impropers": 578.482483,                     # Improper Dih. (harmonic)
    "pairs14": 3177.333496 + 41056.312500,       # LJ-14 + Coulomb-14
}
NBFIX_NC2_OC = (0.324019863788, 0.648181096000)  # sigma (nm), epsilon (kJ/mol), CHARMM36 nbfix.itp


@pytest.fixture(scope="module")
def structure():
    from mmgbsa.tpr_loader import load_tpr_as_parmed
    return load_tpr_as_parmed(TPR)


def test_pair_matrix_has_the_charmm36_nbfix(structure):
    from TprParser.TprReader import TprReader
    from mmgbsa.tpr_loader import pair_overrides, read_lj_pair_matrix

    r = TprReader(TPR)
    res = read_lj_pair_matrix(TPR, r.get_nonbonded("type"), r.get_mq("m"), r.get_mq("q"), r.get_prec())
    assert res is not None and res["fudge_qq"] == 1.0
    # every atom's type reproduces its own per-atom LJ parameters
    lj = np.asarray(r.get_nonbonded("lj"), dtype=float)
    c6 = np.diag(res["c6"])[res["atom_type"]]
    assert np.allclose(c6, 4 * lj[:, 2] * lj[:, 1] ** 6, rtol=1e-4, atol=1e-12)
    assert len(pair_overrides(res["c6"], res["c12"])) == 3     # NC2-OC, OC-SOD, SOD-CLA

    nbfix = {t.name: t.nbfix for t in {id(a.atom_type): a.atom_type for a in structure.atoms}.values()}
    rmin, eps = nbfix["NC2"]["OC"][:2]
    sigma, epsilon = NBFIX_NC2_OC
    assert rmin == pytest.approx(sigma * 2 ** (1 / 6) * 10, rel=1e-5)
    assert eps == pytest.approx(epsilon / 4.184, rel=1e-5)


def test_bonded_and_14_energies_match_gromacs(structure):
    import openmm
    from openmm import app, unit

    s = structure.copy(type(structure))
    s.coordinates = structure.coordinates
    s.strip(":SOL,NA,CL,SOD,CLA")
    system = s.createSystem(nonbondedMethod=app.NoCutoff, constraints=None)
    kind = {}
    for i, f in enumerate(system.getForces()):
        f.setForceGroup(i)
        kind.setdefault(type(f).__name__, []).append(i)
        if isinstance(f, openmm.NonbondedForce):           # keep only the 1-4 exceptions
            for p in range(f.getNumParticles()):
                f.setParticleParameters(p, 0.0, 0.1, 0.0)
    ctx = openmm.Context(system, openmm.VerletIntegrator(1e-3), openmm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(s.positions)

    def energy(name, which=None):
        groups = kind[name] if which is None else [kind[name][which]]
        return sum(ctx.getState(getEnergy=True, groups={g}).getPotentialEnergy()
                   .value_in_unit(unit.kilojoule_per_mole) for g in groups)

    # ParmEd puts the Urey-Bradley 1-3 term in a second HarmonicBondForce
    assert energy("HarmonicAngleForce") + energy("HarmonicBondForce", 1) == pytest.approx(GROMACS["angles"], abs=0.05)
    assert energy("PeriodicTorsionForce") == pytest.approx(GROMACS["dihedrals"], abs=0.05)
    assert energy("CustomTorsionForce") == pytest.approx(GROMACS["impropers"], abs=0.05)
    assert energy("NonbondedForce") == pytest.approx(GROMACS["pairs14"], abs=0.05)


def test_term_summary_reports_cmap_as_not_read(structure):
    from mmgbsa.mmgbsa_core import StructureManager

    rows = dict(StructureManager.term_summary(structure))
    assert structure.opengbsa_terms["cmap_not_read"] == 235
    assert "235 CMAP" in rows["not read from the .tpr"]
    assert "3 pair-specific terms" in rows["Lennard-Jones"]
    assert rows["1-4 pairs"].endswith("from the topology")
