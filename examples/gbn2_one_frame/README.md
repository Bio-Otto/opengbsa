# GBn2 on one frame: OpenGBSA and Amber's sander

On the 1GCQ protein-protein complex (Vav/GRB2 SH3 domains, 1984 atoms) the GBn2
binding enthalpy of OpenGBSA with `amber_compatible: true` differs from that of
Amber MMPBSA.py by -0.048 kcal/mol on average over 300 frames (SD 0.06; from -0.38
to +0.15 per frame). The difference lies in the GB term: van der Waals,
electrostatics and the non-polar term agree within 0.003 kcal/mol on average.

This example reproduces it on frame 278, the frame with the largest difference,
with the inputs both programs read: the tleap topologies of the Amber reference
(Amber ff14SB, `mbondi3` radii; complex, protein, ligand) and the frame's
coordinates in their atom order.

## Run it

```bash
python compare_gbn2_sander.py                 # against the stored sander values
python compare_gbn2_sander.py --run-sander    # run sander as well (AmberTools)
```

The second form needs `sander` on `PATH`, or `--sander /path/to/sander`. The
sander inputs are `sander_gbn2.in` (rgbmax = 25 A, the setting of MMPBSA.py) and
`sander_gbn2_nocut.in` (rgbmax = 999 A); both use `igb=8`, `saltcon=0.15`,
`extdiel=78.3` and no surface term. OpenGBSA builds its GBn2 force as a run with
`amber_compatible: true` does and evaluates it on OpenMM's double-precision
Reference platform.

## Expected output

```
Born-radius cutoff: 25 A   (EGB, kcal/mol)
                sander    OpenGBSA  difference
complex     -1812.5184  -1813.2942     -0.7758
protein      -906.5488   -906.7338     -0.1850
ligand      -1020.2852  -1020.4819     -0.1967
binding       114.3156    113.9215     -0.3941

Born-radius cutoff: none   (EGB, kcal/mol)
                sander    OpenGBSA  difference
complex     -1811.4774  -1812.2540     -0.7766
protein      -906.5009   -906.6860     -0.1851
ligand      -1020.1586  -1020.3554     -0.1968
binding       115.1821    114.7874     -0.3947
```

With the same topology and coordinates the GB binding term differs by -0.394
kcal/mol on this frame, with and without the Born-radius cutoff. In the validation
run, where OpenGBSA built the topology itself (Coordinate Mode), the difference on
this frame was -0.421 kcal/mol. The sander values come from AmberTools 24.8. The
other GB models are compared with sander in `test/unit/test_gb_models_vs_sander.py`.

## Data

The coordinates are frame 278 of the 300 frames analysed for 1GCQ
(`test/configs/ppi_1gcq_test`), taken from the molecular dynamics data of Martin and
Frezza (2022), doi:10.5281/zenodo.6638504, CC BY 4.0; study: Front. Mol. Biosci. 9,
970109 (doi:10.3389/fmolb.2022.970109). The topologies were built with tleap by
`test/configs/ppi_1gcq_test/prepare_system.py`.
