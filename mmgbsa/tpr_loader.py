"""
Native TPR Parser logic bypassing ParmEd's outdated parser.
Works for GROMACS 2023+ (Version 137+).
Uses the TprParser C++ Python bindings wrapper.
"""
import struct as _struct

import parmed as pmd
import numpy as np

import mdtraj as md


def read_lj_pair_matrix(tpr_path, type_params, masses, charges, precision=4):
    """Full atom-type-pair Lennard-Jones matrix of a .tpr and the type index of each atom.

    TprParser returns one Lennard-Jones parameter set per atom type, but GROMACS
    stores the whole type-pair matrix, which also holds the pair-specific terms
    ([ nonbond_params ], CHARMM's NBFIX). The force-field block of the file starts
    with atnr and ntypes, then ntypes function-type integers of which the first
    atnr*atnr are the LJ matrix, then reppow (double), fudgeQQ (real) and the
    parameters, c6 and c12 for each LJ entry. Each molecule type stores its atoms
    as mass, charge, B-state mass and charge, type, B-state type, particle type,
    residue index and atomic number, preceded by the atom and residue counts.
    The data is big-endian.

    The result is accepted only when the matrix diagonal reproduces TprParser's
    per-type parameters and the molecule-type atom records reproduce TprParser's
    per-atom masses and charges in system order. Returns a dict with c6 and c12
    (atnr x atnr, kJ/mol nm^6 and nm^12), atom_type (index per atom) and fudge_qq,
    or None when the layout is not recognised.
    """
    data = open(tpr_path, 'rb').read()
    real = '>f4' if precision == 4 else '>f8'
    rsize = 4 if precision == 4 else 8
    type_params = np.asarray(type_params, dtype=float)
    atnr = len(type_params)
    n_lj = atnr * atnr
    key = _struct.pack('>i', atnr)

    # --- force-field block: the LJ matrix ---
    pos = data.find(key)
    lj = fudge_qq = None
    while pos >= 0 and lj is None:
        end = pos + 8 + 4 * n_lj
        if end <= len(data):
            ntypes = _struct.unpack_from('>i', data, pos + 4)[0]
            if n_lj <= ntypes < 10_000_000:
                ft = np.frombuffer(data, '>i4', count=n_lj, offset=pos + 8)
                p = pos + 8 + 4 * ntypes
                if (ft == ft[0]).all() and p + 8 + rsize + 2 * rsize * n_lj <= len(data):
                    reppow = _struct.unpack_from('>d', data, p)[0]
                    if reppow == 12.0:
                        fudge_qq = float(np.frombuffer(data, real, count=1, offset=p + 8)[0])
                        lj = np.frombuffer(data, real, count=2 * n_lj,
                                           offset=p + 8 + rsize).astype(float).reshape(atnr, atnr, 2)
        pos = data.find(key, pos + 1)
    if lj is None:
        return None
    c6, c12 = lj[..., 0], lj[..., 1]
    sig, eps = type_params[:, 1], type_params[:, 2]
    if not (np.allclose(np.diag(c6), 4 * eps * sig ** 6, rtol=1e-4, atol=1e-12)
            and np.allclose(np.diag(c12), 4 * eps * sig ** 12, rtol=1e-4, atol=1e-20)):
        return None

    # --- molecule-type atom records: the type index of each atom ---
    masses = np.asarray(masses, dtype=float).astype(real[1:])
    charges = np.asarray(charges, dtype=float).astype(real[1:])
    n_atoms = len(masses)
    layouts = [(4 * rsize + 12 + 4, 'H'), (4 * rsize + 12 + 8, 'I')]   # serializer, XDR (padded ushort)
    blocks = []                                    # (masses, charges, types) per molecule type
    atom_type = np.empty(n_atoms, dtype=int)
    p = 0
    while p < n_atoms:
        block = next((b for b in blocks if p + len(b[0]) <= n_atoms
                      and np.array_equal(b[0], masses[p:p + len(b[0])])
                      and np.array_equal(b[1], charges[p:p + len(b[0])])), None)
        if block is None:
            pattern = np.array([masses[p], charges[p], masses[p], charges[p]], dtype=real).tobytes()
            hit = data.find(pattern)
            while hit >= 0 and block is None:
                nr, nres = _struct.unpack_from('>ii', data, hit - 8) if hit >= 8 else (0, 0)
                if 0 < nres <= nr <= n_atoms - p:
                    for stride, tfmt in layouts:
                        if hit + stride * nr > len(data):
                            continue
                        fmt = '>' + ('f' if rsize == 4 else 'd') * 4 + tfmt * 2 + 'iii'
                        rec = [_struct.unpack_from(fmt, data, hit + k * stride) for k in range(nr)]
                        m = np.array([r[0] for r in rec], dtype=real[1:])
                        q = np.array([r[1] for r in rec], dtype=real[1:])
                        t = np.array([r[4] for r in rec], dtype=int)
                        if (np.array_equal(m, masses[p:p + nr]) and np.array_equal(q, charges[p:p + nr])
                                and (t < atnr).all()):
                            block = (m, q, t)
                            blocks.append(block)
                            break
                hit = data.find(pattern, hit + 1)
            if block is None:
                return None
        n = len(block[0])
        reps = 1                                   # consecutive copies of this molecule
        kmax = (n_atoms - p) // n
        if kmax > 1:
            mm = masses[p:p + kmax * n].reshape(kmax, n)
            qq = charges[p:p + kmax * n].reshape(kmax, n)
            same = (mm == block[0]).all(axis=1) & (qq == block[1]).all(axis=1)
            reps = int(np.argmin(same)) if not same.all() else kmax
        atom_type[p:p + reps * n] = np.tile(block[2], reps)
        p += reps * n
    return {'c6': c6, 'c12': c12, 'atom_type': atom_type, 'fudge_qq': fudge_qq}


def _rmin_eps(c6, c12):
    """Pair rmin (Angstrom) and epsilon (kcal/mol) of c6, c12 (kJ/mol nm^6, nm^12);
    (None, None) when only one of them is zero."""
    if c6 > 0 and c12 > 0:
        return (2.0 * c12 / c6) ** (1.0 / 6.0) * 10.0, c6 * c6 / (4.0 * c12) / 4.184
    if c6 == 0 and c12 == 0:
        return 1.0, 0.0
    return None, None


def pair_overrides(c6, c12, rtol=1e-4):
    """Type pairs (i < j) whose LJ parameters differ from the Lorentz-Berthelot rule of
    the diagonal: NBFIX terms, or every pair of a force field with another combining rule."""
    d6, d12 = np.diag(c6), np.diag(c12)
    with np.errstate(divide='ignore', invalid='ignore'):
        sig = np.where(d6 > 0, (d12 / d6) ** (1 / 6), 0.0)
        eps = np.where(d12 > 0, d6 ** 2 / (4 * d12), 0.0)
    s = (sig[:, None] + sig[None, :]) / 2
    e = np.sqrt(eps[:, None] * eps[None, :])
    lb6, lb12 = 4 * e * s ** 6, 4 * e * s ** 12
    differ = ~(np.isclose(c6, lb6, rtol=rtol, atol=1e-12) & np.isclose(c12, lb12, rtol=rtol, atol=1e-20))
    i, j = np.nonzero(np.triu(differ, 1))
    return list(zip(i.tolist(), j.tolist()))

def load_tpr_as_parmed(tpr_path: str, xtc_path: str = None) -> pmd.Structure:
    """
    Build a ParmEd Structure directly from a GROMACS .tpr file's binary run-input
    data (atoms, charges, masses, LJ parameters, bonded force field terms, box),
    bypassing ParmEd's own (older) TPR reader.

    Parameters
    ----------
    tpr_path : str
        Path to the GROMACS .tpr file.
    xtc_path : str, optional
        Path to a matching trajectory. If given, used only to disambiguate
        whether virtual-site/dummy atoms present in the TPR should be included
        in the returned Structure, by comparing atom counts against the first
        trajectory frame.

    Returns
    -------
    parmed.Structure
        Atoms, LJ nonbonded parameters, harmonic bonds, harmonic/Urey-Bradley
        angles, proper dihedrals (GROMACS funct 1/9), and impropers (funct 2
        harmonic / funct 4 periodic) are parsed and added with real force
        field parameters extracted from the TPR.

    Known limitations
    -----------------
    - **CMAP (CHARMM backbone grid correction) is not parsed.** If the input
      topology uses a CHARMM-family force field with CMAP terms (as all KCX/
      OXA-type systems in this package do), those 2D phi/psi grid correction
      energies are silently absent from the returned Structure and from any
      OpenMM System built from it. A warning is printed when CMAP terms are
      detected in the TPR but this is not a substitute for actually applying
      them. Prefer `.prmtop` Native mode (which goes through ParmEd's AMBER
      parser, unaffected by this limitation) when CMAP-accurate absolute
      internal energies matter; for ligand binding free energy differences
      (complex - receptor - ligand), CMAP contributions to the unchanged
      protein backbone largely cancel, but this has not been verified for the
      per-residue decomposition of frames with non-negligible backbone motion.
    - Ryckaert-Bellemans dihedrals (GROMACS funct 3) are not parsed (CHARMM
      force fields, the primary target of this package, do not produce them).
    - Raw atomic coordinates are read as stored in the TPR without periodic-
      boundary molecular re-wrapping: any solvent/ion molecule split across a
      box edge appears with a stretched bond in this Structure's own
      coordinates. In the standard pipeline this is inconsequential because
      solvent is stripped from the Structure before any OpenMM System/energy
      is built from it, and per-frame trajectory coordinates for the actual
      GBSA calculation come from the (properly-wrapped) .xtc file, not from
      this function's embedded coordinates -- but any other use of this
      function's `.coordinates`/`.positions` directly (e.g. treating the
      returned Structure as a general-purpose PDB-equivalent single frame)
      should not assume solvent geometry is whole/unwrapped-safe.
    - The GROMACS box is read as a general triclinic cell (lengths + angles
      derived from the full 3x3 vector matrix), but any box vector convention
      other than GROMACS' row-major lower-triangular storage is not handled.
    """
    from TprParser.TprReader import TprReader
    reader = TprReader(tpr_path)

    struct = pmd.Structure()
    
    atomnames = reader.get_name('atom')
    resnames = reader.get_name('res')
    resids = reader.get_ivector('resid')
    masses = reader.get_mq('m')
    charges = reader.get_mq('q')
    coords = reader.get_xvf('x') # nm
    n_atoms = len(atomnames)
    try:
        pairmat = read_lj_pair_matrix(tpr_path, reader.get_nonbonded('type'), masses, charges,
                                      reader.get_prec())
    except Exception:
        pairmat = None

    # --- Virtual site and Dummy Atom Detection ---
    vsites_raw = None
    try:
        vsites_raw = reader.get_vsites()
    except Exception:
        pass

    vsite_atom_indices_1based = set()
    if vsites_raw is not None and len(vsites_raw) > 0:
        for vs in vsites_raw:
            vsite_atom_indices_1based.add(int(vs[1]))

    mass_zero_indices = set(np.where(np.array(masses, dtype=float) == 0.0)[0] + 1)
    all_dummy_1based = vsite_atom_indices_1based | mass_zero_indices
    dummy_indices = np.array(sorted(all_dummy_1based), dtype=int) - 1
    real_indices = np.array([i for i in range(n_atoms) if i not in set(dummy_indices)], dtype=int)
    
    use_indices = np.arange(n_atoms)
    
    # --- XTC vs TPR Atom Count Validation (Dynamically Exclude Dummies) ---
    if xtc_path is not None:
        try:
            import mdtraj as md
            import openmm.app as app
            
            top = app.Topology()
            chain = top.addChain()
            prev_resid = None
            residue = None
            for i in real_indices:
                rid = int(resids[i])
                if rid != prev_resid:
                    residue = top.addResidue(resnames[i], chain)
                    prev_resid = rid
                m = float(masses[i])
                element = app.Element.getByMass(m) if m > 0 else None
                top.addAtom(atomnames[i], element, residue)
                
            mdtraj_top = md.Topology.from_openmm(top)
            first_chunk = next(md.iterload(xtc_path, top=mdtraj_top, chunk=1))
            n_atoms_xtc = first_chunk.n_atoms
            
            if n_atoms_xtc == len(real_indices):
                use_indices = real_indices
                print(f"[TprLoader] XTC has {n_atoms_xtc} atoms. Excluding {len(dummy_indices)} dummy atoms from topology.")
            elif n_atoms_xtc == n_atoms:
                use_indices = np.arange(n_atoms)
                print(f"[TprLoader] XTC has {n_atoms_xtc} atoms. Including all dummy atoms.")
            else:
                print(f"[TprLoader] WARNING: XTC atom count ({n_atoms_xtc}) matches neither full ({n_atoms}) nor real ({len(real_indices)}) counts. Defaulting to all.")
        except Exception as e:
            print(f"[TprLoader] WARNING: Failed to verify XTC atom count: {e}. Defaulting to all atoms.")
            use_indices = np.arange(n_atoms)
    
    use_set = set(use_indices)
    
    # Map from TPR index to ParmEd index
    tpr_to_pmd = {}
    
    for pmd_idx, i in enumerate(use_indices):
        aname = atomnames[i]
        rname = resnames[i]
        rid = resids[i]
        charge = charges[i]
        mass = masses[i]
        
        # Approximate atomic number from mass since GROMACS abstracts it
        atomic_number = 0
        
        if 1.0 <= mass < 3.0: atomic_number = 1   # H
        elif 11.0 <= mass < 14.0: atomic_number = 6 # C
        elif 14.0 <= mass < 15.0: atomic_number = 7 # N
        elif 15.0 <= mass < 18.0: atomic_number = 8 # O
        elif 30.0 <= mass < 32.0: atomic_number = 15 # P
        elif 32.0 <= mass < 35.0: atomic_number = 16 # S
        elif 35.0 <= mass < 37.0: atomic_number = 17 # Cl
        elif 18.0 <= mass < 20.0: atomic_number = 9 # F
        elif 22.0 <= mass < 24.0: atomic_number = 11 # Na
        elif 24.0 <= mass < 26.0: atomic_number = 12 # Mg
        elif 39.0 <= mass < 41.0: atomic_number = 19 # K
        elif 40.0 <= mass < 42.0: atomic_number = 20 # Ca
        else:
            # Fallback to name heuristic
            elem = aname[0:1] if aname[0:1] in "C N O S P F I H K" else aname[0:2].upper()
            try:
                import parmed.periodic_table as pt
                atomic_number = pt.AtomicNum.get(elem, 0)
            except:
                pass
        
        atom = pmd.Atom(name=aname, type=aname, charge=charge, mass=mass, atomic_number=atomic_number)
        struct.add_atom(atom, resname=rname, resnum=rid)
        tpr_to_pmd[i] = pmd_idx
        
    # --- Bonded force field parameters (bonds/angles/dihedrals/impropers) ---
    # GROMACS reports A-state (and, for FEP topologies, B-state) parameters per
    # entry, tagged with a GROMACS "function type" integer. GROMACS writes the
    # harmonic terms (bonds, angles, Urey-Bradley, harmonic impropers) as
    # 1/2 k (x - x0)^2 and ParmEd as k (x - x0)^2, so their k is halved. Unit conversions:
    #   length: nm -> Angstrom (x10)
    #   bond/UB force constant: kJ/mol/nm^2 -> kcal/mol/Angstrom^2 (/4.184/100)
    #   angle force constant: kJ/mol/rad^2 -> kcal/mol/rad^2 (/4.184)
    #   dihedral/improper force constant: kJ/mol -> kcal/mol (/4.184)
    KJ_NM2_TO_KCAL_A2 = 1.0 / (4.184 * 100.0)
    KJ_TO_KCAL = 1.0 / 4.184
    bond_type_cache = {}

    def _get_bond_type(b0_nm, kb_kjmolnm2):
        """Harmonic bond/Urey-Bradley type, cached by (b0, kb) to avoid duplicate BondType objects."""
        req = b0_nm * 10.0
        k = 0.5 * kb_kjmolnm2 * KJ_NM2_TO_KCAL_A2
        key = (round(req, 6), round(k, 6))
        bt = bond_type_cache.get(key)
        if bt is None:
            bt = pmd.BondType(k, req)
            struct.bond_types.append(bt)
            bt.list = struct.bond_types
            bond_type_cache[key] = bt
        return bt

    bonds = reader.get_bonded('bonds')
    n_bonds_no_k = 0
    for b in bonds:
        idx1 = int(b[0]) - 1
        idx2 = int(b[1]) - 1
        if idx1 not in tpr_to_pmd or idx2 not in tpr_to_pmd:
            continue
        functype = int(b[2])
        params = b[3:]
        if functype != 1:
            # Only the standard harmonic bond potential (funct 1) is handled;
            # anything else falls back to the funct-1 field layout best-effort.
            pass
        if len(params) >= 4:
            b0_nm, kb = float(params[0]), float(params[1])
        elif len(params) >= 2:
            # GROMACS omits the force constant for bonds whose length is fully
            # constrained (e.g. X-H bonds under LINCS/SETTLE at MD time). Since
            # this package evaluates single-point energies with OpenMM (no
            # constraint solver in play for energy evaluation), such bonds are
            # given a very stiff, physically representative constant (the
            # typical AMBER/CHARMM X-H stretch force constant, ~340 kcal/mol/A^2)
            # rather than an arbitrary placeholder, since they still contribute
            # a (small, near-equilibrium) bonded energy term.
            b0_nm, kb = float(params[0]), 2 * 340.0 / KJ_NM2_TO_KCAL_A2
            n_bonds_no_k += 1
        else:
            continue
        a1 = struct.atoms[tpr_to_pmd[idx1]]
        a2 = struct.atoms[tpr_to_pmd[idx2]]
        bond = pmd.Bond(a1, a2)
        bond.type = _get_bond_type(b0_nm, kb)
        struct.bonds.append(bond)
    if n_bonds_no_k:
        print(f"[TprLoader] {n_bonds_no_k} constrained bond(s) had no GROMACS force constant "
              f"(LINCS/SETTLE-constrained); assigned a representative stiff harmonic constant "
              f"for single-point energy evaluation.")

    # --- Angles (harmonic, funct 1; Urey-Bradley, funct 5) ---
    angle_type_cache = {}
    ub_type_cache = {}

    def _get_angle_type(theta0_deg, ktheta_kjmolrad2):
        k = 0.5 * ktheta_kjmolrad2 * KJ_TO_KCAL
        key = (round(theta0_deg, 6), round(k, 6))
        at = angle_type_cache.get(key)
        if at is None:
            at = pmd.AngleType(k, theta0_deg)
            struct.angle_types.append(at)
            at.list = struct.angle_types
            angle_type_cache[key] = at
        return at

    angles = reader.get_bonded('angles')
    for ang in angles:
        i1, i2, i3 = int(ang[0]) - 1, int(ang[1]) - 1, int(ang[2]) - 1
        if i1 not in tpr_to_pmd or i2 not in tpr_to_pmd or i3 not in tpr_to_pmd:
            continue
        functype = int(ang[3])
        params = ang[4:]
        if len(params) < 2:
            continue
        theta0, ktheta = float(params[0]), float(params[1])
        a1 = struct.atoms[tpr_to_pmd[i1]]
        a2 = struct.atoms[tpr_to_pmd[i2]]
        a3 = struct.atoms[tpr_to_pmd[i3]]
        angle = pmd.Angle(a1, a2, a3)
        angle.type = _get_angle_type(theta0, ktheta)
        struct.angles.append(angle)

        if functype == 5 and len(params) >= 4:
            # Urey-Bradley 1-3 term (CHARMM): r13 (nm), kUB (kJ/mol/nm^2)
            r13_nm, kub = float(params[2]), float(params[3])
            if kub != 0.0:
                key = (round(r13_nm * 10.0, 6), round(kub * KJ_NM2_TO_KCAL_A2, 6))
                ubt = ub_type_cache.get(key)
                if ubt is None:
                    # Urey-Bradley types belong in their own list: Structure.copy()
                    # looks them up there by index.
                    ubt = pmd.BondType(0.5 * kub * KJ_NM2_TO_KCAL_A2, r13_nm * 10.0)
                    struct.urey_bradley_types.append(ubt)
                    ubt.list = struct.urey_bradley_types
                    ub_type_cache[key] = ubt
                ub = pmd.UreyBradley(a1, a3)
                ub.type = ubt
                struct.urey_bradleys.append(ub)

    # --- Proper dihedrals (funct 1 = single term, funct 9 = multi-term periodic) ---
    dihedral_type_cache = {}

    def _get_dihedral_type(phi0_deg, kphi_kjmol, mult):
        k = kphi_kjmol * KJ_TO_KCAL
        key = (round(phi0_deg, 6), round(k, 6), int(mult))
        dt = dihedral_type_cache.get(key)
        if dt is None:
            dt = pmd.DihedralType(k, int(mult) if mult else 1, phi0_deg)
            struct.dihedral_types.append(dt)
            dt.list = struct.dihedral_types
            dihedral_type_cache[key] = dt
        return dt

    dihedrals = reader.get_bonded('dihedrals')
    n_dihedrals_skipped = 0
    for dih in dihedrals:
        i1, i2, i3, i4 = (int(dih[0]) - 1, int(dih[1]) - 1, int(dih[2]) - 1, int(dih[3]) - 1)
        if any(ix not in tpr_to_pmd for ix in (i1, i2, i3, i4)):
            continue
        functype = int(dih[4])
        params = dih[5:]
        if functype not in (1, 9) or len(params) < 3:
            n_dihedrals_skipped += 1
        if functype in (1, 9) and len(params) >= 3:
            phi0, kphi, mult = float(params[0]), float(params[1]), params[2]
            a1 = struct.atoms[tpr_to_pmd[i1]]
            a2 = struct.atoms[tpr_to_pmd[i2]]
            a3 = struct.atoms[tpr_to_pmd[i3]]
            a4 = struct.atoms[tpr_to_pmd[i4]]
            d = pmd.Dihedral(a1, a2, a3, a4, improper=False)
            d.type = _get_dihedral_type(phi0, kphi, mult)
            struct.dihedrals.append(d)
        # funct 3 (Ryckaert-Bellemans) is not expected from CHARMM-derived
        # inputs but is not handled here; such dihedrals are silently skipped
        # rather than mis-parameterized.

    # --- Impropers (funct 2 = harmonic improper; funct 4 = periodic improper) ---
    improper_type_cache = {}

    def _get_improper_type(psi0_deg, kpsi_kjmolrad2):
        k = 0.5 * kpsi_kjmolrad2 * KJ_TO_KCAL
        key = (round(psi0_deg, 6), round(k, 6))
        it = improper_type_cache.get(key)
        if it is None:
            it = pmd.ImproperType(k, psi0_deg)
            struct.improper_types.append(it)
            it.list = struct.improper_types
            improper_type_cache[key] = it
        return it

    try:
        impropers = reader.get_bonded('impropers')
    except Exception:
        impropers = []
    for imp in impropers:
        i1, i2, i3, i4 = (int(imp[0]) - 1, int(imp[1]) - 1, int(imp[2]) - 1, int(imp[3]) - 1)
        if any(ix not in tpr_to_pmd for ix in (i1, i2, i3, i4)):
            continue
        functype = int(imp[4])
        params = imp[5:]
        a1 = struct.atoms[tpr_to_pmd[i1]]
        a2 = struct.atoms[tpr_to_pmd[i2]]
        a3 = struct.atoms[tpr_to_pmd[i3]]
        a4 = struct.atoms[tpr_to_pmd[i4]]
        if functype == 2 and len(params) >= 2:
            # Harmonic improper (CHARMM-style): psi0 (deg), kpsi (kJ/mol/rad^2)
            psi0, kpsi = float(params[0]), float(params[1])
            d = pmd.Improper(a1, a2, a3, a4)
            d.type = _get_improper_type(psi0, kpsi)
            struct.impropers.append(d)
        elif functype == 4 and len(params) >= 3:
            # Periodic improper: same functional form as a proper dihedral
            phi0, kphi, mult = float(params[0]), float(params[1]), params[2]
            d = pmd.Dihedral(a1, a2, a3, a4, improper=True)
            d.type = _get_dihedral_type(phi0, kphi, mult)
            struct.dihedrals.append(d)

    # --- CMAP (CHARMM backbone grid correction): NOT parsed ---
    # CHARMM-family force fields (used throughout this package's KCX/protein
    # templates) apply a 2D grid correction (CMAP) to the phi/psi backbone
    # dihedral energy. Mapping GROMACS' CMAP grid storage to ParmEd's
    # CmapType/Cmap objects is not implemented here; any CMAP terms present in
    # the TPR are silently absent from the resulting OpenMM System. This is a
    # known, deliberate limitation of Native TPR mode (unlike .prmtop native
    # mode, which is unaffected) and should be treated as an approximation for
    # any energetics that are sensitive to backbone conformational strain.
    n_cmap = 0
    try:
        cmaps = reader.get_bonded('cmaps')
        n_cmap = 0 if cmaps is None else len(cmaps)
    except Exception:
        pass
    if n_cmap:
        print(f"[TprLoader] WARNING: {n_cmap} CMAP backbone correction term(s) found in the .tpr "
              f"are NOT applied (CMAP is not read from .tpr files). CMAP acts within one "
              f"molecule, so it cancels in binding enthalpies and per-residue binding "
              f"contributions, but the absolute energies of complex, receptor and ligand lack "
              f"it. Use the GROMACS .top or an Amber/chamber .prmtop to include CMAP.")

    # Nonbonded LJ parameters. With the type-pair matrix of the .tpr (see
    # read_lj_pair_matrix) every .tpr atom type gets its own AtomType, so that the
    # pair-specific terms (NBFIX, [ nonbond_params ], or any pair that does not follow
    # the Lorentz-Berthelot rule) can be attached to it; ParmEd then tabulates them.
    # atom.type keeps the atom name: the LCPO typing reads it.
    lj = np.asarray(reader.get_nonbonded('lj'), dtype=float)
    type_names = reader.get_name('type')
    atom_types = {}
    for pmd_idx, i in enumerate(use_indices):
        atom = struct.atoms[pmd_idx]
        sigma_ang = lj[i][1] * 10.0
        epsilon_kcal = lj[i][2] / 4.184
        type_idx = int(pairmat['atom_type'][i]) if pairmat is not None else int(lj[i][0])
        if type_idx not in atom_types:
            name = str(type_names[i]) if pairmat is not None else f"t{type_idx}"
            atype = pmd.AtomType(name=name, number=type_idx + 1, mass=atom.mass)
            atype.sigma = sigma_ang
            atype.epsilon = epsilon_kcal
            atom_types[type_idx] = atype
        atom.atom_type = atom_types[type_idx]
        atom.sigma = sigma_ang
        atom.epsilon = epsilon_kcal

    n_lj_pairs = None
    n_pairs14 = 0
    if pairmat is not None:
        n_lj_pairs = 0
        c6, c12 = pairmat['c6'], pairmat['c12']
        for ti, tj in pair_overrides(c6, c12):
            if ti not in atom_types or tj not in atom_types:
                continue
            rmin, eps = _rmin_eps(c6[ti, tj], c12[ti, tj])
            if rmin is None:
                n_lj_pairs = None        # pure repulsion or attraction: no rmin/epsilon form
                break
            atom_types[ti].add_nbfix(atom_types[tj].name, rmin, eps, rmin, eps)
            atom_types[tj].add_nbfix(atom_types[ti].name, rmin, eps, rmin, eps)
            n_lj_pairs += 1
        if n_lj_pairs is None:
            for at in atom_types.values():
                at.nbfix.clear()

        # 1-4 pairs with the .tpr's own parameters (CHARMM's 1-4 Lennard-Jones,
        # Amber's fudgeLJ) and fudgeQQ for their charges. Without them ParmEd derives
        # the 1-4 terms from the dihedrals, at full strength and with the regular LJ.
        adjusts = []
        exc_types = {}
        for row in reader.get_nonbonded('pairs'):
            i1, i2, functype = int(row[0]) - 1, int(row[1]) - 1, int(row[2])
            if i1 not in tpr_to_pmd or i2 not in tpr_to_pmd:
                continue
            rmin, eps = _rmin_eps(float(row[3]), float(row[4])) if functype == 1 else (None, None)
            if rmin is None:
                adjusts = None
                break
            key = (round(rmin, 8), round(eps, 10))
            et = exc_types.get(key)
            if et is None:
                et = pmd.NonbondedExceptionType(rmin, eps, pairmat['fudge_qq'])
                exc_types[key] = et
            adjusts.append(pmd.NonbondedException(struct.atoms[tpr_to_pmd[i1]],
                                                  struct.atoms[tpr_to_pmd[i2]], et))
        if adjusts:
            for et in exc_types.values():
                struct.adjust_types.append(et)
            struct.adjust_types.claim()
            struct.adjusts.extend(adjusts)
            n_pairs14 = len(adjusts)
    if n_lj_pairs is None:
        print("[TprLoader] WARNING: the pair-specific Lennard-Jones terms of this .tpr (NBFIX, "
              "[ nonbond_params ]) could not be read, so every atom pair follows the "
              "Lorentz-Berthelot rule. If the force field defines such terms (CHARMM36 does), "
              "binding energies differ from the force field; use the GROMACS .top instead.")
    # What was read, for the force-field term summary (StructureManager.log_terms).
    struct.opengbsa_terms = {
        'lj_pair_terms': n_lj_pairs,
        'pairs14': n_pairs14,
        'cmap_not_read': n_cmap,
        'dihedrals_not_read': n_dihedrals_skipped,
    }

    subset_coords = [coords[i] for i in use_indices]
    coords_ang = np.array(subset_coords) * 10.0
    struct.coordinates = coords_ang
    
    # Needs a box so trajectory files don't fail length checks if they have unitcells.
    # GROMACS stores the box as a row-major lower-triangular matrix of vectors
    # v1=(ax,0,0), v2=(bx,by,0), v3=(cx,cy,cz) (nm) -- NOT necessarily
    # orthorhombic. Truncated-octahedron/rhombic-dodecahedron boxes (common
    # choices for protein-ligand production MD to minimize solvent padding)
    # have nonzero off-diagonal components, so the (a,b,c,alpha,beta,gamma)
    # unit cell must be derived from the full vectors, not just the diagonal.
    try:
        box = reader.get_xvf('box')
        if len(box) == 3:
            v1 = np.array(box[0], dtype=float)
            v2 = np.array(box[1], dtype=float)
            v3 = np.array(box[2], dtype=float)
            a = np.linalg.norm(v1)
            b = np.linalg.norm(v2)
            c = np.linalg.norm(v3)
            if a > 0 and b > 0 and c > 0:
                alpha = np.degrees(np.arccos(np.clip(np.dot(v2, v3) / (b * c), -1.0, 1.0)))
                beta = np.degrees(np.arccos(np.clip(np.dot(v1, v3) / (a * c), -1.0, 1.0)))
                gamma = np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (a * b), -1.0, 1.0)))
                struct.box = [a * 10.0, b * 10.0, c * 10.0, alpha, beta, gamma]
    except Exception:
        pass

    return struct
