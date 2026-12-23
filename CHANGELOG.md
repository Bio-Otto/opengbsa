# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed
- The release workflow also publishes each version to PyPI, by trusted publishing and after the maintainer approves the upload. The files are the wheel and sdist of the GitHub release.

## [0.0.27] - 2026-12-11

### Fixed
- **The bundled PandaMap carries its MIT license and credits its author.** The copy of PandaMap by Pritam Kumar Panda (bioRxiv 2026, doi:10.64898/2026.08.06.743421) now includes its license file, and `THIRD_PARTY_LICENSES.md` describes it and OpenGBSA's changes to it.
- **The bundled PandaMap moved to `mmgbsa._vendor.pandamap`.** As a top-level `pandamap` package it shared its name with the standalone PandaMap distribution on PyPI, so installing one overwrote the other.
- The HTML report named the wrong package when the 3D view was missing: it suggested `pip install pandamap`, but the missing package is Biopython.
- Without RDKit, PandaMap draws the ligand as a projection of its 3D coordinates instead of a 2D structure diagram. It now says so when this happens, and `opengbsa --check-deps` lists RDKit for the 2D ligand diagram and Biopython for the PandaMap figure.

## [0.0.26] - 2026-12-04

### Fixed
- **PandaMap's ligand sketch is a 2D structure diagram.** It was a projection of the 3D coordinates, in which the atoms of a non-planar ligand lay on top of one another. With RDKit installed, the bonded heavy atoms and polar hydrogens are now laid out by RDKit's 2D depiction (bonds drawn single, carbons as unlabelled vertices, other elements as labels); without RDKit the projection is kept. Interaction markers are placed off the ligand, an interaction of a hidden hydrogen on carbon points to that carbon, and hydrogens are no longer bonded to one another in the sketch.

## [0.0.25] - 2026-12-03

### Fixed
- **Chamber topologies (CHARMM `.prmtop`, and GROMACS `.top` input, which OpenGBSA converts to one) lost the 1-4 Lennard-Jones term of 1-4 pairs without charge product** (proline CD, aromatic CG in CHARMM36). ParmEd 4.3.1 replaces the 1-4 exceptions of a chamber topology by its LENNARD_JONES_14 table but skips exceptions whose charge product and epsilon are both zero, taking them for exclusions. OpenGBSA now gives these pairs their table value. The pairs act within one molecule and cancel in binding enthalpies; absolute 1-4 van der Waals energies now equal `sander`'s on the same file (6T1H complex: 718.1391 against 718.1392 kcal/mol; 4.75 kcal/mol less before) and GROMACS' for `.top` input.
- `test_nmode_system_drops_non_polar_term_and_needs_all_bonds` keeps the copied System alive while it reads its forces; it failed now and then on macOS.
- **Coordinate Mode with `protein_forcefield: charmm` (or `charmm_gromacs`) and a ligand file now stops at once with an explanation.** OpenMM cannot build one System from CHARMM36 and an OpenFF ligand, whose 1-4 scaling differs; the run failed later with "No parameters defined for atom type". The two bundled 6XJ3 configurations with this combination use `amber`. Test: `test/unit/test_charmm_ligand_file.py`.
- A Coordinate Mode ligand took its building positions from the SDF file and warned that the ligand PDB could not be read (`'Topology' object has no attribute 'getNumAtoms'`): OpenFF topologies count atoms with `n_atoms`. The positions only place the atoms while the System is built; energies are unchanged (6XJ3, 3 frames, identical).

### Added
- `examples/gbn2_one_frame`: GBn2 energies of OpenGBSA and `sander` (`igb=8`) on one frame of the 1GCQ complex, from the same tleap topologies and coordinates, with and without the 25 A Born-radius cutoff. It reproduces the GB difference behind the 1GCQ GBn2 residual of the validation (-0.39 kcal/mol in the GB binding term on this frame).

### Changed
- User guide: the per-route table states the comparison of every route with its MD engine (GROMACS 2025.2 for `.top` and `.tpr`, `sander` for Amber and chamber `.prmtop`).
- **Start-up is about 4 s shorter for runs without a small-molecule ligand.** OpenFF and openmmforcefields' `SystemGenerator` are imported only when a ligand file (`ligand_mol`) needs them; openff-toolkit 0.19 imports PyTorch (2.5 s at start-up, 0.7 s at exit). Coordinate Mode builds protein-only and protein-protein systems with OpenMM's `ForceField`, which `SystemGenerator` called for them, with the same System. 1GCQ on CUDA, 100 frames: whole run 6.6 s against 10.9 s, identical energies. Test: `test/unit/test_lazy_openff_import.py`.
- OpenMM 8.6 is accepted (`openmm >=8.5.1,<8.7`).
- **Python 3.15** for the Native Mode core: tested on Linux and macOS, and an `opengbsa-base` conda package. conda-forge has no Python 3.15 builds of OpenFF, MDAnalysis and ProLIF yet, so the full `opengbsa` package stays at Python 3.10 to 3.14; TprParser (`.tpr` input) has no Python 3.15 wheel.

## [0.0.24] - 2026-12-02

The force-field terms of every input route, checked against the MD engine; a Native Mode core without AmberTools; Python 3.10 to 3.14 and NumPy 2.

### Fixed
- **GROMACS `.tpr` input now applies pair-specific Lennard-Jones terms** (CHARMM NBFIX, `[ nonbond_params ]`). TprParser returns one LJ parameter set per atom type; OpenGBSA now reads the matrix of all atom-type pairs and the type of every atom from the file itself and accepts them only when they reproduce TprParser's values (identical to `gmx dump` on six CHARMM36 systems). Before, the NBFIX terms were dropped and a warning appeared only when CMAP terms were present. On pembrolizumab-PD-1 the `.tpr` route now gives the binding enthalpy of the Amber topology converted from the `.top` (20 frames, largest difference 0.001 kcal/mol); before it was 2.24 kcal/mol more negative, all in van der Waals. No result of the OpenGBSA paper used `.tpr` input.
- **`.tpr` input: the 1-4 pairs** use the file's own parameters and fudgeQQ (CHARMM's 1-4 Lennard-Jones, Amber's fudgeLJ) instead of being derived from the dihedrals, and **harmonic force constants** of bonds, angles, Urey-Bradley terms and impropers are halved for GROMACS' ½k convention (they were twice too large). Both act within a molecule and cancel in binding enthalpies; absolute energies of complex, receptor and ligand change. Angles, Urey-Bradley, dihedrals, impropers and 1-4 pairs now equal those of GROMACS 2025.2 within 0.01 kJ/mol (`test/unit/test_tpr_terms.py`).
- Urey-Bradley terms of `.tpr` structures were filed in the wrong ParmEd list, so `Structure.copy()` failed; `split_components` worked around it by deleting every Urey-Bradley term. The terms are now kept, in the complex and in its components alike.
- `--check-deps` reported optional packages as missing dependencies and pointed to the documentation's `requirements.txt`. It now lists the required packages and, separately, each optional one with the feature it enables.
- PandaMap's interaction map was titled after a temporary file (`temp_fixed_for_panda`); the title now names the ligand and the input file. Hydrogens on carbon are no longer drawn and labelled in the ligand sketch.

### Added
- **Force-field term summary:** every Native Mode run writes to the log which terms the topology carries (bonds, angles, Urey-Bradley, dihedrals, impropers, CMAP, 1-4 pairs, pair-specific Lennard-Jones terms) and, for a `.tpr`, which were not read (CMAP). The user guide has a table of the terms each input route reads and how they compare with the MD engine.
- **`opengbsa-base`** conda package: Native Mode without AmberTools, OpenFF, RDKit, ProLIF or MDAnalysis (1.4 GB, 134 packages on Linux with Python 3.12). The `opengbsa` package installs it together with Coordinate Mode and the interaction analysis (4.3 GB, 284 packages with CPU-only PyTorch; the 0.0.23 dependency set was 4.2 GB, 374 packages with Python 3.10).
- **pip:** the Native Mode core is the default install; extras `tpr`, `coordinate`, `analysis` and `all`.
- Conda packages and CI tests for Python 3.10, 3.11, 3.12, 3.13 and 3.14 on Linux and macOS, a CI job with the core alone and one that installs the built wheel with pip.

### Changed
- `requires-python` is `>=3.10` and the classifiers list 3.10 to 3.14 (they listed 3.8 to 3.11 while only 3.10 was tested).
- NumPy below 2 is no longer required: the tests pass with NumPy 2.2 to 2.5.
- TprParser: the Linux wheel comes from PyPI for every Python version; the bundled copy no longer declares `typing_extensions<=4.12.2`, which TprParser does not need and which `pip check` reported as a conflict.
- The bundled PandaMap no longer checks PyPI for a newer standalone PandaMap.
- matplotlib-base and seaborn-base replace matplotlib and seaborn in the conda packages (no Qt).

## [0.0.23] - 2026-10-30

Every option checked against what it does, the defects found fixed, and a user guide that explains each option.

### Fixed
- **The GB force of HCT, GBn and GBn2 in Native Mode ignored `solute_dielectric` and `temperature`.** ParmEd built it with a solute dielectric of 1 and salt screening at 298.15 K; OBC1 and OBC2 computed the screening at 300 K whatever the temperature. Every model is now built by one builder with the configured dielectrics and screening. Without salt and at the default dielectric the energies of all five models are unchanged (bit-identical on 3CLpro and 6T1H); with salt the binding enthalpy moves by less than 0.001 kcal/mol at 300 K.
- **`solute_dielectric` now acts as Amber's `intdiel`:** the Coulomb energy, 1-4 pairs included, is divided by it as well as the GB term (checked against `sander`: `intdiel=2` halves EEL and 1-4 EEL and scales EGB by (1/2 - 1/78.5)/(1 - 1/78.5)). Before, OBC1/OBC2 applied it to the GB term only.
- **Salt screening follows the configured temperature** in every model. With `amber_compatible` it is `sander`'s constant κ = 0.73·√(0.10806 I) Å⁻¹, which depends on neither the temperature nor `extdiel` (checked against `sander`; the salt effect on a DNA-peptide test system agrees within 0.01 kcal/mol for all five models).
- **GBn2 gave the terminal residues of nucleic acids protein parameters.** Amber's terminal names (`DG5`, `DC3`, ... with the suffixes 5, 3 and N) and the CHARMM names now get the nucleic-acid parameters, as in `sander`; on a DNA-peptide test system this moved the GB energy by 131 kcal/mol, to within 0.19 kcal/mol of `sander`. GBn and GBn2 also used default screening factors for ParmEd atoms, whose element is an atomic number.
- **The per-residue decomposition now divides the run's own energies among the atoms.** It recomputed the polar term with OBC2 and a 25 Å Born-radius cutoff whatever `gb_model` and `rgbmax` were, the non-polar term from Shrake-Rupley areas whatever `sa_model` was, and the van der Waals term from ParmEd's Lennard-Jones parameters, which were 4.184 times too small for Amber topologies with Lorentz-Berthelot combination (CHARMM chamber topologies were not affected). Every per-atom energy is now read from the forces of the complex, receptor and ligand Systems that the run evaluates (new module `mmgbsa/solvation_peratom.py`): all five GB models, `rgbmax`, salt, the dielectrics, LCPO with either typing and ACE. The receptor residues plus the ligand's share add up to the binding energy of each frame. With `amber_compatible` the per-residue non-polar term follows MMPBSA.py's decomposition, which uses a numerical surface (Shrake-Rupley areas times 0.0072 kcal/mol/Å²) instead of LCPO, as before. Against MMPBSA.py's `idecomp=2` on 18 OXA-48 runs (4,320 residues) the per-residue totals differ by at most 0.0034 kcal/mol. The quickstart decomposition takes 57 s instead of 238 s on a GPU.
- **Every decomposed frame is checked against OpenMM** and the result is written to `decomposition_energy_check.csv`. A frame that cannot be decomposed stops the decomposition with an error; frames were skipped silently, and when the GB decomposition failed a distance-based estimate replaced the per-residue solvation terms.
- **Parallel CPU decomposition** no longer hangs: forked workers crashed inside OpenMM and were replaced endlessly. The workers now only run NumPy and a dead worker is reported. The serial and parallel paths give identical tables, with the residues in the same order in every run, and exception corrections are halved like the pair terms on both paths (with `report_raw_energies` they changed the serial values only).
- The GROMACS and OpenMM converters gave GBn `mbondi` radii; they now give `bondi`, as every other input. No validation or application run used GBn with these inputs.
- **`ligand_selection` without `receptor_selection` failed** on every frame: the receptor now is every other atom (and the ligand every other atom with a lone `receptor_selection`). Overlapping selections and selections that match nothing are errors; atoms in neither selection are left out and reported.
- **`binding_mode: ppi`** on a topology with one chain or with more than two chains stops with an error that asks for selections, instead of failing every frame or dropping chains.
- **`frame_stride` was ignored by `frame_selection: equidistant`.** The frames are chosen in one place, in a fixed order: range, stride, selection. With a stride of 1 every method gives the frames of 0.0.22. A `frame_start` or `frame_end` outside the trajectory is clamped with a warning. `random_seed` defaults to 42 for random selection, as documented.
- **The decomposition frames are a subset of the analysed frames** for every selection method; with `equidistant` they could differ.
- **Triclinic boxes** (GROMACS' rhombic dodecahedron and truncated octahedron) are re-imaged with the full box vectors; only the box lengths were used. All 31 trajectories with re-imaging in the validation and application runs have rectangular boxes and give identical coordinates.
- **`print_interval: 0`** stopped CPU runs; it must be at least 1. Platform names are accepted in any letter case (`cuda` fell back to another platform).
- **A failed per-residue decomposition was reported as completed**; it is now marked as failed in the log, `results_summary.yaml` and `final_report.txt`, and with `strict_platform: true` the run stops with an error.
- **`charge_method`** now assigns the charges of a Coordinate-Mode ligand whose file has none (AM1-BCC by default; `mmff94` and `gasteiger` also allowed) and of residues parameterised with OpenFF; such a ligand received MMFF94 charges. Charges in the file are kept. A failing method stops the run with advice instead of falling back.
- `quasiharmonic` entropy is stored in the results, the summary and the report. QHA uses the real atomic masses in the order of the analysed atoms; Coordinate Mode used hydrogen masses of 4 amu. Coordinate-Mode systems are built without bond constraints, so normal-mode entropy works there.
- `receptor_topology` and `ligand_topology` accept `.parm7` (silently ignored before) and `.new`; other file types are an error.
- Nothing is written next to the input files any more: `.mol2` conversions, the `.trj` alias, GROMACS conversions and the plots of `energy_decomposition: full` go into the run folder. Two runs started in the same second get separate folders.
- `--create-config PATH` and `--create-complete-config PATH` write to `PATH`.
- `analysis_config.yaml` is the configuration actually used, with every default filled in.
- The HTML report's time series and heat map use the analysed trajectory frames, and `plot_top_residues` sets every list of top residues.
- A `.pdb` complex no longer switches to GROMACS Native Mode when a `.top` of the same name lies next to it.

### Added
- **Unknown options are reported.** Every option and section is listed in one table (`mmgbsa/config.py`); an unknown one gives a warning with the closest known name, every value is checked, and the message says what is allowed. Older spellings keep working with a warning.
- **User guide** in the style of OpenMM's: a first example read line by line, and for every option its default, values, Amber MMPBSA.py equivalent, how it is applied, its measured effect on two bundled systems and when to change it. A test checks that the documentation lists every option and that its examples use only existing options.
- `ligand_mol` with `ligand_selection` in Coordinate Mode is a configuration error: a selected ligand is built with the protein force field.

### Removed
- `nonbonded_cutoff`: it cut some interactions and not others and stopped GPU runs. MM/GBSA evaluates every atom pair, as MMPBSA.py does; `rgbmax` limits the Born-radius calculation.
- Options that had no effect: `use_cache` (the cache never reused anything), `parallel_processing`, `entropy_approximation`, `receptor_resname` and `ligand_charge`, the unreachable `visualization_settings`, and the options read only by the separate `complete_runner` module, which `opengbsa` never ran and which is removed (`analysis_name`, `compound_name`, the `save_frame_by_frame_csv` group, `generate_final_report`, `include_plots`, `include_statistics`, `include_convergence`, `reproducibility_settings`). Each gives a warning that says why.
- `dimer_mode` and `receptor_subunits`: the second calculation used the wrong frames and overwrote the decomposition's receptor and ligand. A second run with `receptor_selection` and `ligand_selection` computes such an interface.

## [0.0.22] - 2026-10-29

Normal-mode binding entropy of the complex, the receptor and the ligand, validated against MMPBSA.py.

### Added
- **Normal-mode binding entropy** (`entropy_method: nmode`, alias `normal_mode`). For `nmode_frames` frames spread evenly over the analysed frames (default 10), the complex, the receptor and the ligand are each minimized until the root-mean-square gradient is below `nmode_drms` (default 0.001 kcal/mol/Å), their normal modes come from a finite-difference Hessian of the OpenMM forces, and the rigid-rotor harmonic-oscillator model gives the translational, rotational and vibrational entropy. `-TΔS = -T(S_complex - S_receptor - S_ligand)` is added to ΔG, with its standard deviation over frames; a frame in which a species does not reach `nmode_drms` is left out and reported. Per-frame terms are written to `nmode_entropy.csv`. The energy function is the run's own GB model without the non-polar term; with `amber_compatible: true` it is MMPBSA.py's nmode function (HCT, a 15 Å Born-radius cutoff as in NAB, no salt, 298.15 K). On CUDA and OpenCL, `nmode_precision: mixed` (default) minimizes first in mixed precision, finishes in double precision and takes the Hessian in mixed precision; `double` uses double precision throughout. CPU runs use the double-precision Reference platform. The thermochemistry reproduces the entropies of Amber's nmode program (`mmpbsa_py_nabnmode`) from its own frequencies to 0.001 cal/(mol K). Against MMPBSA.py on 3CLpro with baicalein, the entropies of the complex, the receptor and the ligand at the same minima agree within 0.02 cal/(mol K) with a double-precision Hessian (`-TΔS` 17.82 against 17.81 kcal/mol; 17.98 kcal/mol with the mixed-precision Hessian), and over three frames `-TΔS` is 20.04 ± 2.49 kcal/mol against MMPBSA.py's 19.36 ± 0.61 kcal/mol. Per-frame values differ because minimizers reach different minima; the documentation's entropy page gives the details and timings. Tests: `test/unit/test_nmode_entropy.py`.

### Removed
- The ligand-only normal-mode estimate, which re-parameterised the ligand from `ligand_mol` with OpenFF and was not added to ΔG, and its option `nmode_cutoff_frequency`.

## [0.0.21] - 2026-10-27

Fixes from an independent walk-through of the documentation, from installation to the validation cases.

### Fixed
- **OpenFF force fields could not be loaded from the conda package.** `openmmforcefields` and the OpenFF force-field packages import `pkg_resources`, which setuptools 81 and later no longer provide, and a new environment received setuptools 84. Coordinate Mode with a small-molecule ligand (`ligand_mol`) was affected. The package now requires `setuptools <81`; so do the test workflow and the documented development environment.
- **`run_entropy_analysis: false` did not switch the entropy estimate off.** The calculator received `entropy_method` regardless, so a configuration written by `--create-config` (`entropy_method: interaction`, `run_entropy_analysis: false`) reported `-TΔS` and ΔG. `entropy_method` now chooses the estimate only when `run_entropy_analysis` is true. Binding enthalpies are unchanged.
- **`protein_forcefield: amber14-all` or `amber14-all.xml`**, as the 1GCQ, 2OOB and IRF11 configurations name it, is accepted as the `amber14` choice (OpenMM's `amber14-all.xml`); before, an unrecognised value fell through to the default. Any other unknown value is reported by the configuration check.
- `decomp_frames` is checked against `max_frames` only when a per-residue decomposition runs.
- `--create-complete-config` writes the remaining options the analysis reads (`energy_decomposition`, `decomposition_method`, `nmode_cutoff_frequency`, `use_cache`) and explains how `run_entropy_analysis` and `entropy_method` work together.
- The PyMOL hot-spot view colours each residue by the `total` column of `per_residue_detailed.csv`, the value of the plots and tables; it added the non-polar term.
- The per-residue decomposition no longer warns that the sum over receptor residues differs from the binding enthalpy. They differ by design, because each receptor-ligand pair term is split equally between the receptor residue and the ligand, as in Amber's idecomp; the sum is now printed as information. A warning from an unused interaction-analysis placeholder, which looked for files under `test/`, is gone.
- PandaMap's 2D interaction map is written to the results folder (`pandamap_interactions.png`), not the current directory.
- `--list-test-data` shows the size of each dataset and whether it is downloaded; "ready" meant only that checksums were published.
- The platform-fallback message no longer says energies are "unaffected": they agree to within the numerical precision of the platforms.

### Changed
- **`test/configs/check_validation.py`** runs the cases on CUDA by default, the platform on which the expected values were computed, and falls back to the next platform without a GPU; `--platform` chooses another one. A failed case keeps its output folder and log (they were deleted), and cases with a wider tolerance print the reason. The VRC01 cases allow 0.03 kcal/mol, because on the CPU platform these 8,800-atom complexes come out about 0.02 kcal/mol above the GPU values. `--list` prints the expected and MMPBSA.py values.
- The `fetch_data.sh` scripts of the validation cases stop on an HTTP error instead of saving the error page as data, and retry a dropped connection.
- The README files of the validation cases give the published values and the commands that reproduce them.
- Documentation: test commands that print the counts, the setuptools pin, platform choice and timings of the validation checks, the accepted force-field names, the output files, and the PyMOL installation.

## [0.0.20] - 2026-10-27

### Added
- **OpenMM System input.** A serialised `System` (`.xml`) with a `.pdb` of the same atoms and name next to it can be given as `complex_pdb`. It is converted with ParmEd to an Amber topology and runs in Native Mode; GB radii are assigned for the GB model (or `gb_radii_set`). Forces that cannot be expressed in an Amber topology, such as a `CustomNonbondedForce` (CHARMM NBFIX built in OpenMM), stop the run with a message. On the 3dd2 protein-RNA case the converted System reproduces the original `.prmtop` to 7e-12 kcal/mol in every energy term over 10 frames when both use the same radii set. Tests: `test/unit/test_openmm_xml_input.py`.
- **PyMOL hot-spot view on every per-residue decomposition.** `hotspots.pdb` carries each receptor residue's contribution to the binding enthalpy as B-factor, with segment identifiers `REC`/`LIG`, in the atom order of the evaluated complex and with the residue numbers of the decomposition tables; `view_binding.pml` colours and labels the hot spots. Test: `test/unit/test_hotspot_pymol.py`.
- **`test/configs/check_validation.py`** runs a third-party validation case and compares its mean binding enthalpy with `test/configs/expected_results.yaml`, at default settings or with `--amber-compatible` against Amber MMPBSA.py.
- **Self-contained quickstart** (`examples/quickstart/`): 50 frames of 6T1H with ligand 1151 that run without downloading data.
- **Documentation for reviewers and users:** installation and testing guides with expected output, a reference of every configuration option, input formats and modes, outputs, plots, diagrams, and six tutorials with expected results.

### Changed
- `--complete` is deprecated and ignored; every run uses the standard pipeline. The former runner ignored several settings and returned placeholder numbers when OpenMM could not be imported.
- `--create-config` and `--create-complete-config` write only options the analysis reads, with their real defaults and a comment on each.
- The CLI help shows the `opengbsa` command (it showed `mmgbsa`).
- `--check-deps` checks ParmEd and pooch instead of h5py; the conda package depends on ParmEd and pooch explicitly.

### Fixed
- **A GPU platform test could pass on kernels compiled by another environment.** OpenMM caches compiled GPU kernels by source in a shared temporary directory, so with two environments of different CUDA runtimes the platform test passed while the run itself failed with `CUDA_ERROR_UNSUPPORTED_PTX_VERSION`. The test now compiles and evaluates a kernel whose source is unique to it, so an unusable CUDA runtime falls back to the next platform. Test in `test/unit/test_platform_fallback.py`.
- **Configuration validation:** an integer `temperature` or `salt_concentration` (for example `300`) is accepted; an omitted `gb_model` defaults to OBC2 as in the rest of the code; a section left empty in YAML no longer crashes the run; unknown values of `frame_selection`, `entropy_method` and `decomposition_method` are reported before the run. Tests: `test/unit/test_config_validation.py`.
- `random_seed` now reaches the main calculation (it was used only by the decomposition).
- `--fetch-test-data` retries a dropped connection (multi-GB archives) and links the data into `test/data/` of the repository in use, also when OpenGBSA is installed as a conda package, and adds the downloaded files to folders that already hold the repository's topologies.
- The 3D view of the HTML report works when the ligand is defined by receptor and ligand topologies; without the optional PandaMap package the report says how to install it.
- The VRC01 validation case provides its CHARMM36m parameter files; the 1GCQ/2OOB README used a non-existent `opengbsa run` command.

## [0.0.19] - 2026-10-27

### Added
- **C2 entropy (`entropy_method: c2`)**, the second-order cumulant of the interaction entropy (Ekberg & Ryde, J Chem Theory Comput 2021, 17, 5379). Every interaction-energy entropy result now gives both estimates, the standard deviation σ of the interaction energy and a reliability flag for each estimate: interaction entropy is flagged above σ = 15 kJ/mol (3.6 kcal/mol), C2 above 25 kJ/mol (6.0 kcal/mol), the limits found by Ekberg & Ryde. They appear in the log, `final_report.txt` and `results_summary.yaml`. New module `mmgbsa/interaction_entropy.py`.

### Fixed
- **The interaction entropy was computed from the binding enthalpy instead of the interaction energy.** `-TΔS` came from the fluctuation of the per-frame binding enthalpy, whose GB and SA terms damp the fluctuation. It now uses the gas-phase receptor–ligand interaction energy ΔE_vdW + ΔE_elec, as defined by Duan et al. (J Am Chem Soc 2016, 138, 5722) and implemented in gmx_MMPBSA; on the same energies the two programs agree to a relative 1e-7. This applies to `entropy_method: interaction`, to `run_entropy_analysis`, to the HTML report's own estimate (`reporting_settings.entropy_approximation`) and to the entropy convergence plot, which also used 298.15 K instead of the run temperature. Binding enthalpies are unchanged. Regression test: `test/unit/test_interaction_entropy.py`.
- **The HTML report showed an entropy row of 0.00 ("Interaction Entropy") and ΔG = ΔH when no entropy method was selected.** It now shows −TΔS and ΔG only when an entropy estimate was computed, including one from `run_entropy_analysis` alone.

## [0.0.18] - 2026-10-22

### Added
- **`frame_by_frame_decomposition.csv` now also has each residue's non-polar term per frame** (`<residue>_nonpolar_solvation`) on the serial decomposition path, so per-frame contributions can be summed exactly as the per-residue totals that include the non-polar term. The per-frame `_total` column is unchanged (van der Waals + electrostatic + polar, as in `per_residue_detailed.csv`).

### Fixed
- **The parallel CPU decomposition path left out the per-residue non-polar term.** With `decomposition_platform: CPU` and more than one worker (`advanced_settings.n_jobs`), `per_residue_detailed.csv` had no `nonpolar_solvation` column, so per-residue solvation was the polar term alone; the serial path (one worker, or a GPU decomposition platform) was correct. Both paths now report the same non-polar term. Whole-complex binding energies were never affected. Regression test: `test/unit/test_decomposition_paths.py`.
- **Per-residue decomposition of CHARMM systems with CHARMM-named ions.** The decomposition stripped solvent and ions from the trajectory with Amber/GROMACS residue names only, so CHARMM `SOD`/`CLA` ions stayed and every frame had more atoms than the system: the serial path failed on every frame (no per-residue output) and the parallel path fell back to its distance-heuristic polar term. It now strips the same residue names as the system builder (one shared list, `SOLVENT_ION_RESNAMES`). With a selection-defined ligand (`ligand_selection`, e.g. a protein chain), the receptor used for the per-residue GB self-energy correction is now every atom outside the selection; it was every residue not named like a guessed ligand residue (a CHARMM `HSD` on the CTLA4 test system), and the correction was skipped. Regression test on the CTLA4/NAMD fixture in `test/unit/test_decomposition_paths.py`.
- **A CHARMM (chamber) complex prmtop given without receptor and ligand topologies gave wrong van der Waals binding energies.** Receptor and ligand were stripped from a generic ParmEd copy of the complex, which loses the CHARMM 1-4 Lennard-Jones parameters and the pair-specific Lennard-Jones table of a `ChamberParm`; on a CHARMM36 protein-ligand complex the van der Waals term was +217 kcal/mol too high. Amber-format topologies are now split as their own class, and the parts reproduce the separately written receptor and ligand prmtops exactly. Runs that supply `receptor_topology` and `ligand_topology`, and plain Amber prmtops, were not affected. Regression test: `test/unit/test_split_chamber_prmtop.py`.

## [0.0.17] - 2026-10-20

### Added
- **`lcpo_typing` chooses how LCPO parameters are assigned:** `element` (default; by element and bonding, as in OpenMM) or `amber` (by atom-type name, as Amber MMPBSA.py's `sander` `gbsa=1` does, with sp2-carbon parameters for any other element). The two agree for Amber force-field types and differ for others: CHARMM `OC` and `NH3`, GAFF `cl`, and the generic type names ParmEd writes when it converts an OpenMM system. With a topology file, `amber` reads its atom-type names; in Coordinate Mode it reads the Amber atom-type classes of the force field, which `tleap` would write. New module `mmgbsa/lcpo_amber.py`; regression test `test/unit/test_lcpo_amber_typing.py` reproduces `sander`'s ESURF for a GAFF2 ligand with a chlorine (5.3744 kcal/mol).

### Changed
- **`amber_compatible` now also sets `lcpo_typing: amber`.** This removes the remaining non-polar difference from MMPBSA.py: on the same frames, VRC01 (CHARMM) −0.185 → +0.002 kcal/mol in the binding enthalpy, with the non-polar term at +0.0001; 1GCQ (Coordinate Mode) unchanged at +0.001. Default settings are unchanged.

### Fixed
- **The `.tpr` NBFIX warning and documentation described the limitation wrongly.** A GROMACS `.tpr` does store CHARMM36's pair-specific Lennard-Jones terms (in its full atom-type-pair matrix); it is OpenGBSA's `.tpr` reader (TprParser, one parameter set per atom type) that does not apply them. The 0.0.14 entry below said a `.tpr` "cannot carry" them. The warning, README and installation guide now say this correctly; the recommendation for CHARMM systems (read the `.top`) is unchanged.

## [0.0.16] - 2026-10-19

### Changed
- **OpenGBSA now depends on stable OpenMM from conda-forge** (`openmm >=8.5.1,<8.6`) instead of the 8.5.0 beta from the `openmm_rc` label, so `conda create -n opengbsa -c bio-otto -c conda-forge python=3.10 opengbsa` installs it with no pre-release channel. The GPU calculations in the accompanying paper used OpenMM 8.5.1.
- The unit tests now also run on macOS (Apple Silicon) in CI, alongside Linux.

### Documentation
- Installation guide and README: the one-command install, and how to match the CUDA runtime to the driver (`cuda-version`), with `strict_platform` to turn a silent CPU fallback into an error.

## [0.0.15] - 2026-10-19

### Added
- **`amber_compatible: true` reproduces Amber MMPBSA.py's GB conventions.** It sets the LCPO non-polar model, a 25 Å Born-radius cutoff and MMPBSA.py's solvent dielectric, which depends on the program MMPBSA.py uses internally: 80.0 (`sander`) for CHARMM/chamber topologies, 78.3 (NAB) otherwise. Explicit settings still win. Against MMPBSA.py on the same frames: 1GCQ +0.001, 3CLpro (baicalein) 0.000, 3dd2 −0.004, 2OOB +0.017, CTLA4 −0.09, VRC01 −0.19, IRF11 −0.56 kcal/mol (the remainders are in the LCPO non-polar term and, for IRF11, electrostatics).
- **`rgbmax` sets a Born-radius cutoff (Å), as Amber's `rgbmax`.** Only atoms within it descreen an atom; an atom straddling it is integrated up to it, exactly as in `sander`. The GB energy pairs stay uncut. Default `null` (every pair), the more exact calculation; the cutoff's effect grows with system size (0.02 kcal/mol for a 29-atom ligand, 15.8 for an antibody–antigen complex). Regression test: `test/unit/test_rgbmax_amber_compatible.py`.

### Changed
- **The default non-polar model is LCPO** (MMPBSA.py's GB default; surface tension 0.0072 kcal/mol/Å², offset 0), previously ACE. Set `sa_model: ACE` for the old behaviour. Non-polar terms, and therefore binding enthalpies, change for configs that did not set `sa_model`.

### Fixed
- **`solvent_dielectric` is applied to HCT, GBn and GBn2 with a topology file.** ParmEd builds those GB forces and was not given the configured dielectric, so it used 78.5 whatever was set (OBC1/OBC2 and Coordinate Mode were unaffected).

## [0.0.14] - 2026-10-19

### Fixed
- **CHARMM NBFIX pair corrections are applied.** For structures with NBFIX terms on their atom types (CHARMM `.psf`, GROMACS CHARMM36 `.top` loaded as such), ParmEd 4.3.1's `createSystem` builds a Lennard-Jones lookup table and merges an atom type into an earlier type with the same rmin/epsilon whenever the earlier type has no NBFIX, even if the later one has. CHARMM36m's arginine NC2 then fell into backbone NH1's class and carboxylate OC into carbonyl O's, and the NC2–OC NBFIX was lost. OpenGBSA now rebuilds the table after `createSystem`, merging types only when neither has an NBFIX. Effect on the van der Waals term against Amber MMPBSA.py (whose chamber topologies keep NBFIX): CTLA4–peptide −0.86 → 0.000 kcal/mol, the VRC01 antibody complexes about −2.7 → 0. Amber prmtops (incl. chamber) keep their own pair table and are unchanged, as are inputs without NBFIX; protein–small-molecule complexes are unchanged unless the ligand carries an NBFIX type. Regression test: `test/unit/test_charmm_nbfix.py`.
- **Native `.tpr` input with a CHARMM force field now warns that NBFIX is not applied.** A `.tpr` gives one Lennard-Jones parameter set per atom type, so CHARMM36's pair-specific terms (`[ nonbond_params ]`) cannot be recovered from it; the warning points to the GROMACS `.top`, which is converted with ParmEd and keeps them. On pembrolizumab–PD-1 the `.tpr` route put the van der Waals term 1.8 kcal/mol off Amber's; the topology converted from the `.top` reproduces it to 0.001.

## [0.0.13] - 2026-10-19

### Fixed
- **Coordinate Mode now uses the GB radii set of the selected model.** With a PDB or GROMACS coordinates and no topology file, the system is built through an OpenMM ForceField, and the topology reaching the GB force is an `openmm.app.Topology` whose atoms carry no radii. Up to 0.0.12 every such atom got one radius per element (every hydrogen 1.2 Å) whatever `gb_model` was selected, instead of, e.g., mbondi2's 1.3 Å for N-bonded hydrogens; mbondi (HCT) and mbondi3 (GBn2) differ on more atoms. Now these atoms get the `gb_model` set, or an explicit `gb_radii_set`, assigned by ParmEd's `changeRadii` from each atom's element and bonded partner, as tleap does. Inputs with a topology file (Amber, GROMACS `.top`/`.tpr`, CHARMM `.psf`) were not affected. Effect on the validation cases: 1GCQ up to 1.5 kcal/mol depending on the GB model, 2OOB 0.6, the IRF11 protein–DNA complex 22.5 kcal/mol; all three now match Amber MMPBSA.py on the same frames once its fixed 25 Å Born-radius cutoff is removed (to 0.003, 0.018 and 0.58 kcal/mol). Regression test: `test/unit/test_coordinate_mode_gb_radii.py`.

### Changed
- `test/configs/ppi_1gcq_test/prepare_system.py --build-amber-reference` for 1GCQ also writes `complex_prmtop_order.dcd`, the trajectory in the tleap topology's atom order (tleap writes the ACE cap as H1, CH3 where the trajectory has CH3, H1). Given the original trajectory, MMPBSA.py silently evaluated those two atoms at each other's coordinates. Expected results in the 1GCQ/2OOB and IRF11 READMEs are updated.

## [0.0.12] - 2026-10-18

### Fixed
- **A requested OpenMM platform that cannot be used no longer falls back silently.** Previously a requested platform that failed (for example a CUDA runtime newer than the installed driver supports) fell back to the next usable one with only a log line, while the startup banner still named the requested platform, so a benchmark could report a CPU timing as a GPU one. The fallback now prints a `PLATFORM FALLBACK` warning naming both platforms and the reason, every run prints `Running on OpenMM platform: <name>`, and `results_summary.yaml` records `platform_requested`, `platform_used` and `platform_fallback`. The new `platform_settings.strict_platform: true` turns the fallback into an error. Energies were never affected, only timings. Regression test: `test/unit/test_platform_fallback.py`.

### Added
- Antibody–antigen validation case `test/configs/antibody_vrc01_test` (HIV-1 gp120 / VRC01 Fv and four alanine mutants, Zenodo 6879091): fetch, configuration and Amber-reference scripts and the expected results.

### Documentation
- Configuration reference: platform settings, and a note that Amber MMPBSA.py computes effective Born radii only within 25 Å (`rgbmax = 25`, fixed), which makes OpenGBSA's polar term systematically larger than MMPBSA.py's (about 1% of ΔE_GB for protein–ligand complexes, more at large interfaces).

## [0.0.11] - 2026-10-18

### Fixed
- **Amber `.prmtop` topologies keep their own GB radii again (regression in 0.0.8–0.0.10).** Since 0.0.8 the radii set matching `gb_model` (mbondi2 for OBC2) was assigned to every structure, including Amber topologies built with another set. Amber MMPBSA.py always uses a topology's own radii, so systems such as the 3CLpro and 3dd2 validation sets (built with mbondi, run with OBC2) moved by up to 5 kcal/mol away from Amber, silently. With the new `gb_radii_set: auto` (default), an Amber topology keeps its radii, with a warning when they differ from the set usually paired with `gb_model`; GROMACS, CHARMM/NAMD and coordinate-mode inputs still get the `gb_model` set; GBn/GBn2 still get their own set when a topology's radii fall outside OpenMM's 1–2 Å neck range. The decision is taken once, from the complex, and applied to receptor and ligand alike. Setting `gb_radii_set` to a set name applies that set everywhere (the 0.0.8–0.0.10 behaviour for OBC2 is `gb_radii_set: mbondi2`). Regression test: `test/unit/test_prmtop_gb_radii.py`.

## [0.0.10] - 2026-10-18

### Changed
- **GPU runs are 10–12× faster.** On CUDA and OpenCL the energy evaluation itself takes about 2 ms per frame, but more than 95% of each frame went to Python work around it: positions were set from per-atom `Quantity` lists, every frame was copied into a new mdtraj `Trajectory` (`traj[i]`), and Shrake–Rupley SASA was computed for the progress printout every tenth frame. Positions are now set from numpy arrays, frames are read as coordinate views (`traj.xyz[i]`), and the SASA diagnostic is printed for the first frame only. Calculation time for 100 frames on an RTX 2080 SUPER: 2OOB 7.0 → 0.7 s, 1GCQ 7.3 → 0.7 s, IRF11 12.4 → 1.1 s, 3dd2 19.5 → 1.6 s. Per-frame results are unchanged (largest difference 4e-12 kcal/mol).
- The CPU worker path no longer copies a `Trajectory` per frame when preparing its tasks (1GCQ, 8 workers: 18.0 → 16.4 s; results bit-identical).
- **Protein-only systems no longer load the OpenFF small-molecule force field.** `SystemGenerator` loads its default OpenFF force field unless `small_molecule_forcefield=None`, and with `None` openmmforcefields 0.14 raises in `__init__`; `_ProteinOnlySystemGenerator` works around that and builds a byte-identical `System` (regression test: `test/unit/test_protein_only_system_generator.py`). 1GCQ setup: 4.5 → 3.3 s. It also no longer imports the OpenFF small-molecule stack, whose `openff.amber_ff_ports` plugin fails with `ModuleNotFoundError: pkg_resources` under recent setuptools (seen in CI).
- `energy_analysis.png` is drawn once per run instead of twice (the report was generated by both `run()` and `run_comprehensive()` from the same CSV) and written with fast lossless PNG compression: pixel-identical, about 50% larger file.

## [0.0.9] - 2026-10-17

### Added
- **Built-in trajectory re-imaging, equivalent to `gmx trjconv -pbc mol -center` with no external tools.** The new `reimage_molecules()` in `mmgbsa/trajectory.py` makes every molecule whole bond by bond, places each molecule in the periodic image nearest the anchor molecules (cpptraj `autoimage` semantics) and centres the anchors in the box. Multi-chain anchors (for example an antibody's heavy and light chains bound to an antigen) are placed one after another so that they stay together, so a complex that straddles a box boundary is never split between chains. All re-imaging paths use it: `TrajectoryProcessor.load_and_process`, per-residue decomposition and Native Mode. When a topology has no bonds (the temporary PDB written by the TPR loader has no CONECT records), a standard bond graph is rebuilt first. Regression test: `test/unit/test_reimage_multichain.py`.

### Fixed
- **`reimage_trajectory: true` could silently leave coordinates un-imaged.** mdtraj's anchor heuristic finds no anchor molecule in systems with nine or fewer molecules, and its imaging assumes frame-to-frame continuity, so a molecule that moved more than half a box between saved frames stayed split. In both cases energies were computed on broken molecules without a warning. Re-imaging now goes through the new implementation above.
- **GROMACS `.tpr` topologies with CHARMM36 crashed in PPI mode** with `IndexError` in ParmEd's `Structure.copy` inside `StructureManager.split_components`: Urey–Bradley type indices from TPR-origin structures can exceed the deduplicated type list. Urey–Bradley terms are now cleared in place on the complex before splitting. They are intramolecular, so they cancel exactly in the complex − receptor − ligand difference.

### Changed
- **Performance: each force group is evaluated once per frame.** The per-frame energies used 32 `getState()` calls that asked for the total and for individual force groups, so the expensive GB, non-polar and nonbonded forces ran two (complex) or three (receptor, ligand) times per frame. `_frame_energy_terms()` now evaluates every force group once and sums them for the total; the parallel CPU workers and the serial (GPU) loop share it. Also:
  - each CPU worker gets `cpu_count // n_workers` OpenMM threads instead of all hardware threads each (an explicit `OPENMM_CPU_THREADS` is respected);
  - frames are sent to the workers in chunks;
  - the serial loop no longer computes three Shrake–Rupley SASAs per frame that were only printed every `print_interval` frames.

  Measured on 100 frames (i9-9900K, RTX 2080 SUPER): CUDA 6.2–6.5× faster, CPU with 8 workers 2.1–2.2× faster. CPU energies are unchanged within OpenMM's run-to-run noise. CUDA binding energies are now closer to the CPU values, because bonded terms cancel exactly instead of being subtracted from large mixed-precision totals. Regression test: `test/unit/test_frame_energy_terms.py`.

## [0.0.8] - 2026-09-03

### Fixed
- **All 5 GB models (`HCT`/`OBC1`/`OBC2`/`GBn`/`GBn2`) are now independently validated against Amber MMPBSA.py**, not just `OBC2` (the only model prior validation work exercised). This surfaced four real, previously-unknown bugs in `mmgbsa_core.py`'s GB-model handling:
  - `GBSACalculator._create_fallback_obc_force` always built an `OBC2`-physics force regardless of the configured `gb_model` -- `HCT`/`OBC1`/`GBn`/`GBn2` silently fell back to `OBC2` energetics whenever this fallback path was taken (which, for Coordinate Mode, was every run, since `openmmforcefields`'s `SystemGenerator` always rejects the `implicitSolvent` kwarg there). Fixed by dispatching to the matching `openmm.app.internal.customgbforces` class per model.
  - Explicit `receptor_topology`/`ligand_topology` inputs (loaded from separate prmtop files in Native Mode) never had their GB radii synchronized with the complex structure's radii, producing a complex/receptor+ligand radii mismatch large enough to change a real system's `OBC2` result by ~200 kcal/mol.
  - `GBn`'s radii set was incorrectly mapped to `mbondi` instead of `bondi` -- confirmed this wasn't OpenGBSA-specific: ParmEd's own official `createSystem(implicitSolvent=app.GBn)` path raises the same "Radii must be between 1 and 2 Angstroms for neck lookup" error when given mbondi's valid Amber-standard hydroxyl-hydrogen radii, since `GBn`'s neck-lookup table is calibrated for `bondi`'s radius range specifically.
  - `GBn`/`GBn2` need a model-specific per-element `screen` (Born-radius scaling) value from OpenMM's own lookup table, not the generic prmtop-derived value every other model uses -- this was the largest remaining error source, responsible for a ~13 kcal/mol `GBn2` discrepancy against Amber before being fixed.
  See `test/configs/ppi_1gcq_test/README.md`'s "All 5 GB models, validated" section for the full comparison table and per-bug detail.
- **CI workflow (`.github/workflows/tests.yml`) was broken**: its import-sanity check still referenced `mmgbsa.core`, a module deleted in 0.0.7 (the real class is `mmgbsa.mmgbsa_core.GBSACalculator`). Fixed the import path and dropped `test/manual` from the pytest invocation (that directory holds ad hoc developer scripts, not a maintained suite -- see 0.0.7's changelog entry for why it was split out from `test/unit`).
- **`docs/source/api_reference.rst`** documented `GBSACalculator` under the deleted `mmgbsa.core` module path with a stale `__init__` signature; corrected to `mmgbsa.mmgbsa_core` with the current signature.
- **Packaging**: `MANIFEST.in` had no exclusion rules, so `python -m build --sdist` could bundle local scratch/output directories (e.g. `mmgbsa_results/`, `*.egg-info/`) into the release tarball if present in the working tree at build time. Added explicit `prune`/`global-exclude` rules.
- **CI environment solve was taking 30+ minutes and timing out**, on both the classic `conda` solver and `mamba install`. Bisected locally by timing `micromamba create` with the dependency set added incrementally: `h5py`, combined with `mdanalysis`'s own dependency tree, pushed the solver into a multi-minute-to-unbounded search even though `h5py` isn't a real dependency of this project (it's commented out in `pyproject.toml` and only used as an optional soft-import in `mmgbsa/utils.py`'s capability check). Removed it from the CI dependency list and from `conda-recipe/meta.yaml`'s `run:` requirements; switched the workflow to `mamba-org/setup-micromamba` (the real micromamba resolver, materially faster than conda's bundled "mamba" command) and dropped the `defaults` channel (routes through Anaconda's rate-limited commercial repo, not needed since every dependency comes from conda-forge). Full environment now solves and installs in under 2 minutes.

### Removed
- Eleven dead scripts across `test/diagnostics/`, `test/manual/`, `test/utils/`, and `scripts/debug/`/`scripts/verify/` that imported the deleted `mmgbsa.core` module (unreachable since 0.0.7, none imported by any other file).
- `docs/notes/REFACTORING_PLAN.md`, a stale internal planning document for the `mmgbsa/core/` refactor that was abandoned and removed in 0.0.7 (never part of the built Sphinx docs).
- `Dockerfile`/`docker-compose.yml`: both referenced source files removed years ago (`mmgbsa_v3.py`, `mmgbsa_runner.py`, etc.) and pinned a stale OpenMM/CUDA/Python combination; neither was reachable from the current package layout, so they were deleted rather than rewritten. Re-add if/when a maintained container image is needed.

### Added
- `test/configs/ppi_1gcq_test/prepare_system.py`: new `--gb-model {HCT,OBC1,OBC2,GBn,GBn2}` flag for `--build-amber-reference`, so the independent Amber reference topology's radii set can be built matching any of the 5 supported GB models (previously hardcoded to whatever `tleap`/ParmEd defaulted to, implicitly OBC2-only).

## [0.0.7] - 2026-09-03

### Added
- **Nucleic-acid support**: `binding_mode: ppi` and Native Mode topology-splitting now correctly handle RNA and DNA "ligands" (previously, ligand-detection logic assumed a small-molecule `ligand_resname` and silently mis-split protein-RNA/DNA complexes). Validated end-to-end against independent Amber references on real protein-RNA and protein-DNA datasets.
- Five new self-contained, independently-verified validation test cases under `test/configs/` (NAMD/CHARMM peptide, GROMACS PPI x2, RNA-protein, DNA-protein), each with its own data-fetch script and expected-result README, plus a new ReadTheDocs Tutorial section walking through all five.
- `opengbsa --fetch-test-data`/`--list-test-data` CLI flags (Pooch + Zenodo-backed) so `test/unit`'s core fixtures no longer need to be committed to the repository. Published as Zenodo record [10.5281/zenodo.22139199](https://doi.org/10.5281/zenodo.22139199).
- `CITATION.cff` for software citation metadata.

### Changed
- **Performance**: the main per-frame MM/GBSA energy loop is now parallelized across CPU cores (`ProcessPoolExecutor`), and redundant duplicate energy queries were removed from the per-frame calculation (~42 -> ~24 `getState()` calls/frame). Measured ~2.37x speedup on a 300-frame run, with numerically-verified identical results (bit-identical VdW/electrostatic/surface-area/internal energies; GB shows ~1e-4 kcal/mol differences that are OpenMM's own floating-point non-determinism, present even between two runs of the unmodified original code). Only activates on the CPU platform when entropy_method is not `quasiharmonic`; GPU platforms and QHA runs are unaffected.
- Documented the previously-undocumented `nonbonded_cutoff` config option in the configuration reference (no default behavior change).
- `test/unit/`: added 39 new tests covering `ConfigManager`, `TopologyLoader`'s Amber/GROMACS loading paths, and an end-to-end `MMGBSARunner` regression test (18 -> 57 tests). Moved three files that contained no actual test functions (`test_protein_param.py`, `test_numpy_patch.py`, `test_runner_simple.py` -- developer debug scripts pytest was silently collecting without running anything) to `test/manual/`.

### Fixed
- **Removed dead `mmgbsa/core.py`:** the old monolithic module was fully shadowed by the `mmgbsa/core/` package and unreachable; deleted (~4,570 lines).
- **Removed dead `mmgbsa/core/` package** (not the same file as the entry above -- this is the *package* that had shadowed it): despite its docstrings describing a "modular refactor" of `mmgbsa_core.py` into `platform`/`caching`/`topology`/`parameterization`/`analysis`/`results`/`calculator` submodules, the package's own code admitted this refactor was never actually wired in (`AnalysisEngine`'s `frame_selector`/`energy_calc`/`decomposition`/`aggregator` were built but never called; its `GBSACalculator` was a thin facade whose every method delegated straight back to the real `mmgbsa.mmgbsa_core.GBSACalculator`). No production code outside `mmgbsa/core/` itself used any of its manager classes -- only a handful of `scripts/scratch/` developer scripts (also removed) did. `mmgbsa/runner.py`, `mmgbsa/complete_runner.py`, and `mmgbsa/decomposition.py` now import `GBSACalculator` directly from `mmgbsa.mmgbsa_core`, with no API or behavior change (the facade's `__init__` signature was already an exact passthrough copy of the real one).
- **Native TPR mode (`tpr_loader.py`):** bonded parameters (bonds/angles/dihedrals/impropers) are now parsed from the `.tpr` file instead of being fabricated; triclinic box vectors are now computed correctly. CMAP terms are detected and warned about (not yet supported for native TPR).
- **GB-derived per-residue decomposition:** implemented a full analytical OBC2 decomposition (`_gb_solvation_decomposition`) and fixed a ~50% systematic undercounting bug in the Gohlke-Kollman pair-energy split when the decomposition target (e.g. the ligand) has no entry of its own in the residue map.
- **vdW decomposition:** the extracted CHARMM NBFIX `acoef`/`bcoef` pair table is now actually used in the standalone per-residue pairwise vdW calculation (previously silently fell back to Lorentz-Berthelot combining rules even when a real NBFIX table was available).
- **Electrostatic decomposition:** removed an incorrectly-applied Debye-Huckel salt-screening factor from the pairwise electrostatic decomposition term.
- **Salt screening (kappa):** `OBC1`/`OBC2` GB models now correctly apply Debye-Huckel salt screening when `salt_concentration > 0`, via a `CustomGBForce`-based `GBSAOBC2Force`; previously this was silently ignored for every run.
- **GB radii for GROMACS-origin systems:** the configured GB radii set (e.g. `mbondi2` for OBC2) is now actually applied when converting a GROMACS `.top` to Amber format (`GromacsPreprocessor.convert_to_amber`), which is the code path real GROMACS-input runs go through.
- **1-4 nonbonded exception detection:** fixed a heuristic that only sampled the first 5 `NonbondedForce` exceptions to decide whether Amber-style 1-4 scaling needed to be substituted in; it now scans all exceptions, and prefers the structure's own CHARMM-native `adjusts` list over hardcoded Amber SCEE/SCNB values when available.
- **Force-group assignment:** fixed a collision where all `CustomBondForce` instances (including the 1-4 VDW correction) were unconditionally reassigned to one force group, and where CHARMM improper torsions collided with the surface-area force's group; both are now identified by their energy-function signature and given dedicated groups.
- **Interaction entropy:** rewrote using `scipy.special.logsumexp` for numerical stability; now raises instead of silently returning 0.0 on failure, and warns when `sigma(dE)` exceeds the reliability threshold from Duan et al. 2016.
- **Normal-mode vibrational entropy (`getVibrationalEntropyCM`):** corrected a formula that omitted `hbar` entirely.
- **Output directory resolution:** fixed a `KeyError` crash in `runner.py`/`complete_runner.py` when a config used the documented `params.output_directory` key instead of an undocumented alternate location.
- Removed two non-importable orphaned code fragments (`mmgbsa/combined_system.py`, `mmgbsa/config_patch.py`) left over from the `mmgbsa/core/` package extraction; their logic already exists properly in `mmgbsa_core.py`/`config.py`.
- Removed stale root-level scratch scripts (`run_mmpbsa.py`, `mmgbsa_cli.py`) that imported the deleted `mmgbsa.core` module and duplicated the packaged `opengbsa` CLI entry point; installation docs now reference `opengbsa --help` directly.
- Removed two broken `test/unit/` scripts (`test_combined_system.py`, `test_gasteiger.py`) that referenced a hardcoded developer machine path and the deleted `mmgbsa.core` module, breaking `pytest test/` collection for anyone running it from a fresh checkout.

### Known issues
- `TopologyLoader._load_gromacs`'s `.tpr` branch (`mmgbsa/topology.py`) calls `parmed.load_file()` directly on a `.tpr` file, but ParmEd has no `.tpr` parser and raises `FormatNotFound`. This code path is separate from (and apparently unreachable compared to) the real native-TPR support `mmgbsa_core.py` actually uses (`tpr_loader.py`'s `TprParser`-based loader). Documented in `test/unit/test_topology_loading.py`; not yet fixed or removed.

## [0.0.6] - 2026-03-04

### Added
- **Comprehensive Test Suite:** 48 automated YAML-based test configurations covering all major features
  - All GB models (OBC1, OBC2, HCT, GBn, GBn2), SA models (ACE, LCPO), entropy methods, decomposition variants
  - Platform-specific tests: CPU, CPU parallel decomposition, CUDA+CPU, OpenCL+CPU
  - Ligand/receptor selection tests, dimer mode, DCD/GRO/PRMTOP/TPR input format tests
  - Automated test runner (`test/run_comprehensive_tests.py`) with early-exit on ≥3 failures
- **Per-Residue Decomposition Platform Settings:** All test configs now use `decomposition_platform: CPU` with `parallel_processing: true` for multiprocess decomposition
- **GPU Platform Randomization:** Comprehensive configs randomize `preferred_platform` between CUDA and OpenCL
- **Dimer Mode Test:** `dimer_dual_test.yaml` validates protein-protein-ligand dimer analysis end-to-end
- **`scripts/update_configs.py`:** Utility script to batch-update test config settings (decomp_frames, platforms)

### Fixed
- **All 48 test configs:** Corrected placeholder paths (`test/complex.pdb`, `test/complex.dcd`) to real test data
- **Integer temperature validation:** Changed all integer `temperature: 300` to `temperature: 300.0` (float required)
- **`decomp_frames > max_frames` errors:** Reduced decomp_frames to be ≤ max_frames across advanced configs
- **`dimer_dual_test`:** Fixed "Ligand residues not found" by adding `ligand_resname: LIG` and switching from solvated PDB (118K lines) to `.tpr` input for automatic solvent stripping
- **`frame_test_configs`:** Rewrote non-standard multi-section YAML as a flat standard config
- **`6xj3_config` family:** Corrected paths from `analysis_6xj3/` to `test/data/6xj3_pdb_test/`
- **`advanced_test_config`:** Fixed file paths and integer temperature

### Changed
- **Test configs consolidated:** All test YAML files moved from `test/configs/` to `test/configs/comprehensive/`
- **README.md:** Updated to reflect current CLI (`mmgbsa` / `python -m mmgbsa.cli`), platform settings, test suite, and expanded error table
- **`test/run_comprehensive_tests.py`:** Now requires the `opengbsa` conda environment for openff-toolkit support

## [0.0.5] - 2026-01-26


### Added
- **LCPO Surface Area Model**: Implemented Linear Combinations of Pairwise Overlaps method
  - More accurate physics-based surface area calculations
  - Compatible with AMBER MMPBSA.py default behavior
  - Configurable via `sa_model: LCPO` in analysis settings
- **OpenMM Source Build Integration**: Added support for OpenMM 8.1+ with LCPO
- **Automatic Parameter Assignment**: Uses `getLCPOParamsTopology()` for robust atom typing
- **Force Group Energy Extraction**: Proper SA energy isolation for LCPO calculations

### Fixed
- **LCPO Zero Energy Bug**: Critical fixes for LCPO implementation
  - Added probe radius (1.4 Å) to particle radii (matching reference implementation)
  - Added force group assignment (`setForceGroup(4)`) for proper energy extraction
  - Verified against standalone tests (45.62 kcal/mol) and integrated GBSA (65.69 kcal/mol)
- **Frame-by-frame decomposition CSV**: Fixed missing CSV file generation for HTML reports
- **VdW energy extraction**: Fixed parameter injection for decomposition module

### Changed
- **Surface Area Model Selection**: Users can now choose between ACE (fast) and LCPO (accurate)
- **Documentation**: Updated README, CONFIGURATION, and added LCPO usage guides

### Performance
- **LCPO vs ACE Comparison** (6T1H system, Frame 0):
  - ACE: SA Complex=124.40 kcal/mol, Delta=-13.92 kcal/mol
  - LCPO: SA Complex=65.69 kcal/mol, Delta=-8.17 kcal/mol
  - Computation time similar for single-frame analysis


### Added
- **Complete MM/GBSA Analysis Package** with advanced features
- **Multiple GB Models**: OBC2, OBC1, HCT, GBn, GBn2 support
- **Normal Mode Analysis**: Entropy calculations with ultra-robust minimization
- **Per-Residue Decomposition**: Detailed residue-ligand interaction analysis
- **YAML Configuration**: Single configuration file for all parameters
- **Advanced Validation**: Input validation and result quality checks
- **Parallel Processing**: Multi-core support for faster analysis
- **Caching System**: Reuse prepared systems for efficiency
- **Comprehensive Reporting**: Detailed analysis reports with plots
- **Docker Support**: Containerized deployment
- **Frame Selection Strategies**: Sequential, equidistant, and random sampling
- **Energy Decomposition**: Component-wise energy analysis
- **Hot Spot Identification**: Key binding site analysis
- **Advanced Visualization**: Publication-quality plots and charts
- **ProLIF Integration**: Protein-ligand interaction fingerprinting
- **GitHub Issue #185 Solution**: HTML-based interaction network export

### Changed
- **Complete rewrite** of MM/GBSA analysis pipeline
- **Enhanced error handling** and validation
- **Improved performance** with parallel processing
- **Better documentation** with comprehensive guides

### Fixed
- **Memory optimization** for large trajectories
- **Numerical stability** in entropy calculations
- **File handling** issues with various formats
- **Configuration validation** and error reporting

### Technical Details
- **Python 3.8+** compatibility
- **OpenMM 8.0+** integration
- **CUDA support** for GPU acceleration
- **Cross-platform** compatibility
- **MIT License** for open source use

## [0.0.3] - 2024-01-15

### Added
- Initial MM/GBSA implementation
- Basic trajectory analysis
- Simple energy calculations

### Changed
- Improved code structure
- Better error handling

## [0.0.2] - 2024-01-10

### Added
- Basic molecular dynamics analysis
- Trajectory processing capabilities

## [0.0.1] - 2024-01-05

### Added
- Initial project setup
- Basic file structure
- README documentation

---

## Version History

- **v0.0.4**: Complete MM/GBSA analysis package with advanced features
- **v0.0.3**: Initial MM/GBSA implementation
- **v0.0.2**: Basic molecular dynamics analysis
- **v0.0.1**: Project initialization

## Future Plans

### v0.1.0 (Planned)
- **Enhanced GUI**: Web-based interface
- **More Force Fields**: Additional force field support
- **Cloud Integration**: AWS/Azure deployment options
- **API Development**: RESTful API for programmatic access

### v0.2.0 (Planned)
- **Machine Learning**: ML-based binding affinity prediction
- **Advanced Analytics**: Statistical analysis tools
- **Plugin System**: Extensible architecture
- **Performance Optimization**: Further speed improvements 