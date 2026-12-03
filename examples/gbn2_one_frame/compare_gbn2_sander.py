"""GBn2 energies of OpenGBSA and Amber's sander on one frame of 1GCQ.

The inputs are the tleap topologies used for the Amber reference of the 1GCQ
validation (Amber ff14SB, mbondi3 radii; complex, protein, ligand) and frame 278 of
the 300 analysed frames, written in the topologies' atom order. Both programs read
the same files. OpenGBSA builds its GBn2 force as a run with amber_compatible does
(25 A Born-radius cutoff, salt screening and solvent dielectric of MMPBSA.py) and
evaluates it on OpenMM's double-precision Reference platform.

    python compare_gbn2_sander.py               # OpenGBSA against the stored sander values
    python compare_gbn2_sander.py --run-sander  # run sander as well (needs AmberTools)
    python compare_gbn2_sander.py --run-sander --sander /path/to/sander

The sander values come from sander_gbn2.in (rgbmax = 25 A) and sander_gbn2_nocut.in
(rgbmax = 999 A), AmberTools 24.8.
"""
import argparse
import re
import shutil
import subprocess
from pathlib import Path

import openmm
import parmed
from openmm import unit

from mmgbsa.mmgbsa_core import GBSAForceManager, StructureManager

HERE = Path(__file__).resolve().parent
PARTS = ("complex", "protein", "ligand")
SANDER = {   # EGB in kcal/mol, sander from AmberTools 24.8
    25.0: {"complex": -1812.5184, "protein": -906.5488, "ligand": -1020.2852},
    None: {"complex": -1811.4774, "protein": -906.5009, "ligand": -1020.1586},
}


def opengbsa_egb(part, rgbmax):
    """GBn2 energy (kcal/mol) of one part, built as in a run with amber_compatible."""
    s = parmed.load_file(str(HERE / f"{part}.prmtop"), xyz=str(HERE / f"{part}.rst7"))
    m = GBSAForceManager(gb_model="GBn2", salt_concentration=0.15, solvent_dielectric=78.3)
    m.amber_salt = True          # sander's screening parameter
    m.rgbmax = rgbmax            # Born-radius cutoff in A; None = every pair
    m.gb_radii_set = None        # keep the topology's mbondi3 radii, as sander does
    system = StructureManager.create_openmm_system(
        s, implicitSolvent=m.current_app_model, implicitSolventKappa=m.debye_kappa(),
        solventDielectric=78.3)
    system = m.refine_gbsa_forces(system, s)
    for f in system.getForces():
        f.setForceGroup(2 if isinstance(f, openmm.CustomGBForce) else 5)
    ctx = openmm.Context(system, openmm.VerletIntegrator(1e-3),
                         openmm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(s.positions)
    return ctx.getState(getEnergy=True, groups={2}).getPotentialEnergy().value_in_unit(
        unit.kilocalorie_per_mole)


def sander_egb(part, mdin, sander):
    """EGB (kcal/mol) of one part from a single-point sander run."""
    out = HERE / f"{part}_{mdin.stem}.mdout"
    subprocess.run([sander, "-O", "-i", str(mdin), "-p", f"{part}.prmtop",
                    "-c", f"{part}.rst7", "-o", str(out), "-r", "restrt"],
                   check=True, cwd=HERE)
    text = out.read_text()
    return float(re.search(r"EGB\s*=\s*(-?\d+\.\d+)", text[text.index("NSTEP"):]).group(1))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run-sander", action="store_true", help="run sander instead of using the stored values")
    ap.add_argument("--sander", default=shutil.which("sander"), help="sander executable (default: on PATH)")
    a = ap.parse_args()
    if a.run_sander and not a.sander:
        ap.error("sander not found; give its path with --sander")
    for rgbmax, mdin in ((25.0, "sander_gbn2.in"), (None, "sander_gbn2_nocut.in")):
        ref = ({p: sander_egb(p, HERE / mdin, a.sander) for p in PARTS} if a.run_sander else SANDER[rgbmax])
        ours = {p: opengbsa_egb(p, rgbmax) for p in PARTS}
        print(f"\nBorn-radius cutoff: {'25 A' if rgbmax else 'none'}   (EGB, kcal/mol)")
        print(f"{'':10s}{'sander':>12s}{'OpenGBSA':>12s}{'difference':>12s}")
        for p in PARTS:
            print(f"{p:10s}{ref[p]:12.4f}{ours[p]:12.4f}{ours[p] - ref[p]:12.4f}")
        b = lambda d: d["complex"] - d["protein"] - d["ligand"]
        print(f"{'binding':10s}{b(ref):12.4f}{b(ours):12.4f}{b(ours) - b(ref):12.4f}")


if __name__ == "__main__":
    main()
