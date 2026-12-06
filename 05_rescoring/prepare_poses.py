#!/usr/bin/env python3
"""Split each RFAA complex into a receptor PDB and a ligand SDF ready for scoring.

RFAA writes the ligand as HETATM records named LG1 with no bond orders and no
element-aware chemistry, which no scoring function can use directly. This script
rebuilds the ligand as a proper molecule by taking the bond orders from the input
SDF that was used for the co-folding run and assigning them onto the modelled
coordinates with RDKit's AssignBondOrdersFromTemplate. The coordinates are the
model's; only the chemistry comes from the template.

If the template and the modelled ligand do not match atom for atom the pose is
skipped and reported rather than silently scored, because a mis-assigned ligand
gives a plausible-looking number that means nothing.

Usage
-----
    python 05_rescoring/prepare_poses.py
    python 05_rescoring/prepare_poses.py --models-dir models/rfaa_seeded

Writes results/rescoring/poses/<complex>_receptor.pdb
       results/rescoring/poses/<complex>_ligand.sdf
       results/rescoring/poses/manifest.csv
"""
import argparse
import csv
import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}

MODELLED_LEN = int(os.environ.get("MODELLED_LEN", 401))
NTERM_EXT = int(os.environ.get("NTERM_EXT", 87))


def element_of(line):
    """Element for a PDB atom line, with or without the element column.

    RFAA writes no element column and names hydrogens in the PDB style with the
    remoteness digit first (1HH1, 2HB), so taking the first character of the
    atom name misreads them as a heavy atom of element "1" or "2". Take the
    first alphabetic character instead.
    """
    el = line[76:78].strip()
    if el:
        return el.capitalize()
    for ch in line[12:16].strip():
        if ch.isalpha():
            return ch.upper()
    return "X"

LIGAND_SDF = {
    "IAA": "ligands/IAA.sdf",
    "4-Cl-IAA": "ligands/4-Cl-IAA.sdf",
    "IBA": "ligands/IBA.sdf",
    "PAA_2d": "ligands/PAA_2d.sdf",
}
NAME_RE = re.compile(r"^HH103_(mono|dimer)_(.+?)(?:_s(\d+))?$")


def split_complex(path, out_dir, stem, drop_nterm=True):
    """Write a scoring-ready receptor PDB and the raw ligand PDB block.

    Three things are done to the receptor, and all three matter for scoring:

    * **The N-terminal extension is dropped** (residues 1..NTERM_EXT) unless
      drop_nterm is False. In the RFAA models those 87 residues are predicted at
      pLDDT ~0.24 and carry 85-192 internal heavy-atom clashes, with backbone
      CA-CA spacing scattered over +-1.7 A. They are also absent from the revised
      genome annotation. Left in, they dominate the score with clash terms that
      have nothing to do with the binding site, which is what made the first
      round of scores large and positive.
    * **Hydrogens are stripped.** RFAA's hydrogen placement is what the clash
      analysis flags first, and smina adds its own polar hydrogens anyway.
    * **An element column is written.** RFAA omits columns 77-78, so OpenBabel
      inside smina has to guess atom types from names, and guesses wrongly for
      the digit-first hydrogen names.

    Returns (receptor_path, ligand_pdb_path, n_ligand_atoms, n_receptor_atoms).
    """
    rec_lines, lig_lines = [], []
    for ln in open(path):
        if ln[:6] not in ("ATOM  ", "HETATM"):
            continue
        resn = ln[17:20].strip()
        if ln[:6] == "HETATM" or resn not in AA3:
            lig_lines.append(ln)
            continue
        el = element_of(ln)
        if el == "H":
            continue
        resi = int(ln[22:26])
        frame = resi - MODELLED_LEN if resi > MODELLED_LEN else resi
        if drop_nterm and frame <= NTERM_EXT:
            continue
        # pad to 80 columns and write the element we resolved
        padded = ln.rstrip("\n").ljust(80)
        rec_lines.append(padded[:76] + f"{el:>2s}" + padded[78:] + "\n")

    receptor = os.path.join(out_dir, f"{stem}_receptor.pdb")
    with open(receptor, "w") as fh:
        fh.writelines(rec_lines)
        fh.write("END\n")

    lig_pdb = os.path.join(out_dir, f"{stem}_ligand_raw.pdb")
    with open(lig_pdb, "w") as fh:
        fh.writelines(lig_lines)
        fh.write("END\n")
    return receptor, lig_pdb, len(lig_lines), len(rec_lines)


def pose_quality(receptor_pdb, ligand_sdf):
    """Clash diagnostics for the pose that is about to be scored.

    A score is only interpretable if the pose is physically possible, so this
    reports the numbers that decide that: the closest receptor-ligand heavy-atom
    approach, how many pairs fall below the van der Waals floor, and how many
    clashes the receptor has with itself inside the region being scored. A real
    complex bottoms out near 3.2-3.5 A; pairs under 2.5 A are clashes.
    """
    import numpy as np
    from rdkit import Chem

    rec = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                    for l in open(receptor_pdb) if l[:6] == "ATOM  "])
    mol = next((m for m in Chem.SDMolSupplier(ligand_sdf, removeHs=False) if m is not None), None)
    if mol is None or len(rec) == 0:
        return {}
    lig = mol.GetConformer().GetPositions()

    d = np.linalg.norm(rec[:, None, :] - lig[None, :, :], axis=2)

    # Receptor self-clashes, in blocks so the pairwise matrix stays bounded and
    # fully vectorised so this does not become the slow step over many poses.
    # Atoms in the same or an adjacent residue of the same chain are excluded:
    # they are legitimately close.
    chains = np.array([l[21] for l in open(receptor_pdb) if l[:6] == "ATOM  "])
    resi = np.array([int(l[22:26]) for l in open(receptor_pdb) if l[:6] == "ATOM  "])
    chain_id = np.unique(chains, return_inverse=True)[1]
    step = 1500
    self_clash, self_min = 0, 99.0
    for i in range(0, len(rec), step):
        sl = slice(i, i + step)
        dd = np.linalg.norm(rec[sl][:, None, :] - rec[None, :, :], axis=2)
        rows = np.arange(i, min(i + step, len(rec)))
        upper = rows[:, None] < np.arange(len(rec))[None, :]
        near = ((chain_id[sl][:, None] == chain_id[None, :]) &
                (np.abs(resi[sl][:, None] - resi[None, :]) <= 1))
        keep = upper & ~near
        if keep.any():
            vals = dd[keep]
            self_clash += int((vals < 2.5).sum())
            self_min = min(self_min, float(vals.min()))

    return {
        "lig_rec_min_dist_A": round(float(d.min()), 2),
        "lig_rec_pairs_under_2.5A": int((d < 2.5).sum()),
        "lig_rec_pairs_under_3.0A": int((d < 3.0).sum()),
        "receptor_atoms_within_4A": int((d < 4.0).any(axis=1).sum()),
        "receptor_self_min_dist_A": round(self_min, 2),
        "receptor_self_clashes_under_2.5A": self_clash,
        "pose_physically_plausible": bool(d.min() >= 2.0 and (d < 2.5).sum() <= 2),
    }


MAX_BOND = 2.2   # angstrom, generous upper bound for any bond in these ligands
MIN_BOND = 0.9


def _read_het_atoms(lig_pdb):
    """Element symbol and xyz for each ligand atom, in file order."""
    atoms = []
    for ln in open(lig_pdb):
        if ln[:6] not in ("ATOM  ", "HETATM"):
            continue
        el = ln[76:78].strip() or ln[12:16].strip()[:1]
        el = el.capitalize()
        if el == "H":
            continue
        atoms.append((el, (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))))
    return atoms


def rebuild_ligand(lig_pdb, template_sdf, out_sdf):
    """Give the template molecule the modelled coordinates.

    RFAA takes the ligand from the SDF we supplied and writes its atoms back out
    in the same order, so the i-th HETATM record corresponds to the i-th heavy
    atom of the template. Transferring coordinates onto a copy of the template is
    therefore exact, and keeps the template's bond orders, charges and
    aromaticity rather than trying to re-perceive them.

    That is worth doing deliberately rather than relying on
    AllChem.AssignBondOrdersFromTemplate, which infers bonds from interatomic
    distances: on these models it mis-perceives the fused indole ring of IAA,
    IBA and 4-Cl-IAA and then fails to match the template at all.

    The transfer is only accepted if
      * the element sequence of the pose matches the template's heavy atoms
        position by position, and
      * every bond in the resulting molecule has a physically sensible length,
    which together would catch a reordered or truncated ligand block. If either
    check fails the function falls back to distance-based perception, and if that
    also fails it reports the pose as unusable rather than guessing.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Geometry import Point3D

    template = next((m for m in Chem.SDMolSupplier(template_sdf, removeHs=False, sanitize=True)
                     if m is not None), None)
    if template is None:
        return None, f"could not read template {template_sdf}"
    template = Chem.RemoveHs(template)

    pose_atoms = _read_het_atoms(lig_pdb)
    t_syms = [a.GetSymbol() for a in template.GetAtoms()]
    if len(pose_atoms) != len(t_syms):
        return None, f"heavy-atom mismatch: template {len(t_syms)}, pose {len(pose_atoms)}"

    p_syms = [el for el, _ in pose_atoms]
    if p_syms == t_syms:
        mol = Chem.Mol(template)
        conf = Chem.Conformer(mol.GetNumAtoms())
        for i, (_, (x, y, z)) in enumerate(pose_atoms):
            conf.SetAtomPosition(i, Point3D(x, y, z))
        conf.Set3D(True)
        mol.RemoveAllConformers()
        mol.AddConformer(conf, assignId=True)

        bad = []
        c = mol.GetConformer()
        for b in mol.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            pi, pj = c.GetAtomPosition(i), c.GetAtomPosition(j)
            d = ((pi.x - pj.x) ** 2 + (pi.y - pj.y) ** 2 + (pi.z - pj.z) ** 2) ** 0.5
            if not (MIN_BOND <= d <= MAX_BOND):
                bad.append(f"{t_syms[i]}{i}-{t_syms[j]}{j} {d:.2f}A")
        if bad:
            return None, ("coordinate transfer gave implausible bond lengths "
                          f"({', '.join(bad[:4])}); atom order may differ from the template")
        try:
            Chem.SanitizeMol(mol)
        except Exception as exc:
            return None, f"sanitisation failed after coordinate transfer: {exc}"
        method = "coordinate transfer in template atom order"
    else:
        # element order differs: fall back to distance-based perception
        pose = Chem.MolFromPDBFile(lig_pdb, removeHs=False, sanitize=False)
        if pose is None:
            return None, "element order differs from the template and RDKit could not read the PDB block"
        try:
            pose.UpdatePropertyCache(strict=False)
            Chem.FastFindRings(pose)
            mol = AllChem.AssignBondOrdersFromTemplate(template, pose)
            Chem.SanitizeMol(mol)
        except Exception as exc:
            return None, (f"element order differs from the template "
                          f"(pose {''.join(p_syms)} vs template {''.join(t_syms)}) and "
                          f"distance-based perception also failed: {exc}")
        method = "distance-based perception (atom order differed)"

    mol.SetProp("_Name", os.path.basename(out_sdf)[:-4])
    mol.SetProp("rebuild_method", method)
    w = Chem.SDWriter(out_sdf)
    w.write(mol)
    w.close()
    return out_sdf, ""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--models-dir", default=None,
                    help="directory of RFAA complexes (default: models/rfaa_seeded if it "
                         "has files, else models/holo_rfaa)")
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "rescoring", "poses"))
    ap.add_argument("--keep-nterm", action="store_true",
                    help="keep residues 1-%d in the receptor. Off by default: in the RFAA "
                         "models that segment is predicted at pLDDT ~0.24, is full of internal "
                         "clashes, and is absent from the revised annotation." % NTERM_EXT)
    ap.add_argument("--no-qc", action="store_true", help="skip the clash diagnostics")
    args = ap.parse_args()

    if args.models_dir:
        model_dir = args.models_dir if os.path.isabs(args.models_dir) \
            else os.path.join(ROOT, args.models_dir)
    else:
        seeded = os.path.join(ROOT, "models", "rfaa_seeded")
        model_dir = seeded if glob.glob(os.path.join(seeded, "HH103_*.pdb")) \
            else os.path.join(ROOT, "models", "holo_rfaa")
    print(f"models from {os.path.relpath(model_dir, ROOT)}")

    os.makedirs(args.out, exist_ok=True)
    rows, skipped = [], []

    for path in sorted(glob.glob(os.path.join(model_dir, "HH103_*.pdb"))):
        stem = os.path.basename(path)[:-4]
        m = NAME_RE.match(stem)
        if not m:
            skipped.append((stem, "name not understood"))
            continue
        state, lig, seed = m.group(1), m.group(2), m.group(3) or "0"
        if lig == "apo":
            continue
        if lig not in LIGAND_SDF:
            skipped.append((stem, f"no template SDF for ligand {lig!r}"))
            continue

        receptor, lig_pdb, n_lig, n_rec = split_complex(
            path, args.out, stem, drop_nterm=not args.keep_nterm)
        if n_lig == 0:
            skipped.append((stem, "no ligand atoms in the file"))
            continue

        out_sdf = os.path.join(args.out, f"{stem}_ligand.sdf")
        made, err = rebuild_ligand(lig_pdb, os.path.join(ROOT, LIGAND_SDF[lig]), out_sdf)
        os.remove(lig_pdb)
        if made is None:
            skipped.append((stem, err))
            continue

        row = {"complex": stem, "state": state, "ligand": lig, "seed": seed,
               "receptor": os.path.relpath(receptor, ROOT),
               "ligand_sdf": os.path.relpath(out_sdf, ROOT),
               "ligand_atoms": n_lig, "receptor_atoms": n_rec,
               "nterm_extension_kept": args.keep_nterm}
        if not args.no_qc:
            row.update(pose_quality(receptor, out_sdf))
        rows.append(row)
        flag = "" if row.get("pose_physically_plausible", True) else "   <-- CLASHES"
        print(f"  {stem:30s} {n_rec:5d} rec / {n_lig:2d} lig atoms   "
              f"min lig-rec {row.get('lig_rec_min_dist_A', '?')} A, "
              f"{row.get('lig_rec_pairs_under_2.5A', '?')} pairs <2.5 A{flag}")

    fields = ["complex", "state", "ligand", "seed", "receptor", "ligand_sdf",
              "ligand_atoms", "receptor_atoms", "nterm_extension_kept",
              "lig_rec_min_dist_A", "lig_rec_pairs_under_2.5A", "lig_rec_pairs_under_3.0A",
              "receptor_atoms_within_4A", "receptor_self_min_dist_A",
              "receptor_self_clashes_under_2.5A", "pose_physically_plausible"]
    manifest = os.path.join(args.out, "manifest.csv")
    with open(manifest, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"\n{len(rows)} poses -> {os.path.relpath(manifest, ROOT)}")

    bad = [r for r in rows if not r.get("pose_physically_plausible", True)]
    if bad:
        print(f"\n{len(bad)} of {len(rows)} poses have receptor-ligand overlap below the van der")
        print("Waals floor. A scoring function will report these as unfavourable, correctly:")
        print("the number describes the model, not the ligand's affinity. Treat their scores")
        print("as a statement about model quality and do not rank ligands with them.")
        for r in bad:
            print(f"  {r['complex']:30s} min {r['lig_rec_min_dist_A']} A, "
                  f"{r['lig_rec_pairs_under_2.5A']} pairs <2.5 A, "
                  f"receptor self-clashes {r.get('receptor_self_clashes_under_2.5A')}")

    if skipped:
        print(f"\n{len(skipped)} skipped:")
        for stem, why in skipped:
            print(f"  {stem:34s} {why}")
    if not rows:
        sys.exit("no poses prepared")


if __name__ == "__main__":
    main()
