# Third-Party Licenses

OpenGBSA itself is MIT licensed (see [`LICENSE`](LICENSE)). This file
documents the third-party components that OpenGBSA bundles and their
licenses.

## PandaMap (MIT)

The interaction figure (`pandamap_interactions.png`) and the 3D view of the
binding site are drawn by a modified copy of
[PandaMap](https://github.com/pritampanda15/PandaMap) by Pritam Kumar Panda,
described in Panda PK, *PandaMap: A Python Package for Comprehensive
Visualization of Protein–Ligand Interaction Networks*, bioRxiv 2026,
[doi:10.64898/2026.08.06.743421](https://doi.org/10.64898/2026.08.06.743421).
The copy is in `mmgbsa/_vendor/pandamap/`, with its MIT license in
`mmgbsa/_vendor/pandamap/LICENSE` (Copyright (c) 2025 Pritam Kumar Panda).
OpenGBSA's changes: the ligand is laid out as a 2D structure diagram with
RDKit when RDKit is installed, hydrogens on carbon are not drawn, the title
names the ligand and the input file, and the update check against PyPI is
removed. The copy lives inside the `mmgbsa` package, so it does not clash with
the standalone `pandamap` distribution. It needs Biopython, and the 2D
structure diagram also needs RDKit.

## TprParser (GPLv3)

Native `.tpr` (GROMACS binary topology) parsing is provided by the
optional [`TprParser`](https://pypi.org/project/TprParser/) package. The
`opengbsa-base` conda package (and so `opengbsa`) includes it: on Linux the
TprParser wheel from PyPI is installed into the package at build time, and
on macOS the wheel in `conda-recipe/wheels/`, built from TprParser's source
release by `.github/workflows/build-tprparser-macos.yml`. With pip it is
installed by the `tpr` extra (`pip install "opengbsa[tpr]"`).

One change is made to the bundled copy: its metadata declares
`typing_extensions<=4.12.2`, although TprParser imports only `TypeAlias`,
which every `typing_extensions` release provides. The conda build removes
this upper bound from the installed metadata, so that `pip check` does not
report a conflict with the newer `typing_extensions` that other packages
need. TprParser's code is not changed.

`TprParser` is licensed under the
[GNU General Public License v3.0](https://www.gnu.org/licenses/gpl-3.0.html)
by its author, Yujie Liu. It is distributed as a separate, optional
component -- not statically or dynamically linked into `opengbsa`'s
own code -- and its absence does not disable any other feature.
Without it, native `.tpr` input is unavailable, but all other input
formats (Amber `.prmtop`, GROMACS `.top`, CHARMM/NAMD `.psf`, OpenMM
`.xml`, PDB) and every analysis feature work unaffected.

If you redistribute a build of OpenGBSA that bundles TprParser, you
are also redistributing GPLv3-licensed code and should comply with its
terms for that component.
