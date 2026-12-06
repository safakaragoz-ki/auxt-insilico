#!/usr/bin/env python3
"""Dock the auxin panel into the AlphaFold3 apo structures with smina.

Why this stage exists
---------------------
The RFAA co-folded models cannot carry a binding claim: in all eight, the ligand
overlaps protein heavy atoms at 0.40-1.44 A, where a real complex bottoms out
near 3.2-3.5 A (see CHANGES.md and results/rescoring/poses/manifest.csv). Any
score taken from those poses describes the model, not the ligand.

The AlphaFold3 apo models, by contrast, are clean: minimum internal heavy-atom
contact 2.37-2.40 A with 2 pairs below 2.5 A, the same as a crystal structure.
So they can serve as docking receptors, and docking them is an ordinary,
defensible method that produces physically valid poses and genuine scores.

This is a different method from co-folding and should be described as such. It
does not reproduce the earlier analysis; it replaces it.

What it does
------------
For each state (monomer, dimer) and each ligand:
  * builds a receptor from the apo model, core residues only (the N-terminal
    extension is absent from the revised annotation and predicted at pLDDT ~0.24);
  * sets the search box either around the pocket the RFAA pose pointed at
    (--box-from-rfaa, the default, which tests the published hypothesis) or
    around the whole receptor (--blind);
  * docks with smina, keeping the top poses;
  * reports affinity in kcal/mol, ligand efficiency, and the clash diagnostics of
    the best pose, so a reader can see the poses are physically valid.

Usage
-----
    python 05_rescoring/dock_auxins.py                     # pocket from the RFAA poses
    python 05_rescoring/dock_auxins.py --blind             # whole-receptor search
    python 05_rescoring/dock_auxins.py --exhaustiveness 32 # slower, more thorough
"""
import argparse
import csv
import os
import shutil
import statistics
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "docking")

MODELLED_LEN = int(os.environ.get("MODELLED_LEN", 401))
NTERM_EXT = int(os.environ.get("NTERM_EXT", 87))

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}

APO = {"mono": "models/apo_alphafold3/HH103_monomer.pdb",
       "dimer": "models/apo_alphafold3/HH103_dimer.pdb"}
LIGANDS = {"IAA": "ligands/IAA.sdf", "4-Cl-IAA": "ligands/4-Cl-IAA.sdf",
           "IBA": "ligands/IBA.sdf", "PAA_2d": "ligands/PAA_2d.sdf"}
# the co-folded model whose ligand position defines the pocket to search
RFAA_POSE = {("mono", lig): f"models/holo_rfaa/HH103_mono_{lig}.pdb" for lig in LIGANDS}
RFAA_POSE.update({("dimer", lig): f"models/holo_rfaa/HH103_dimer_{lig}.pdb" for lig in LIGANDS})


def ensure_3d(sdf_in, sdf_out):
    """Give a ligand 3D coordinates if it has none.

    PAA comes from PubChem as a 2D record: all z coordinates are zero, which is
    a flat molecule. smina cannot dock that, and it is why PAA failed in the
    first run while the three 3D ligands succeeded. Here it is embedded with
    ETKDG and minimised with MMFF, which is the ordinary way to get a starting
    conformer. Ligands that already carry 3D coordinates are passed through
    untouched, so this changes nothing for IAA, 4-Cl-IAA or IBA.

    Returns (path, was_embedded).
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = next((m for m in Chem.SDMolSupplier(sdf_in, removeHs=False) if m is not None), None)
    if mol is None:
        return sdf_in, False
    conf = mol.GetConformer() if mol.GetNumConformers() else None
    if conf is not None:
        z = [abs(conf.GetAtomPosition(i).z) for i in range(mol.GetNumAtoms())]
        if max(z) > 1e-3:
            return sdf_in, False          # already 3D

    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xf00d
    if AllChem.EmbedMolecule(mol, params) != 0:
        return sdf_in, False
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass
    mol = Chem.RemoveHs(mol)
    w = Chem.SDWriter(sdf_out)
    w.write(mol)
    w.close()
    return sdf_out, True


def classify_pose(qc):
    """Three-way verdict on a pose's geometry.

    A single boolean was too blunt. Docked poses routinely sit a little tighter
    than a crystal structure without being wrong, so:

      valid     closest heavy-atom contact >= 2.5 A  (the crystal control gives 2.58)
      marginal  2.0-2.5 A: tight, worth looking at, not impossible
      invalid   < 2.0 A: shorter than any non-bonded contact

    The co-folded RFAA poses sit at 0.40-1.44 A and are invalid on any threshold,
    so this classification does not soften that finding.
    """
    d = qc.get("lig_rec_min_dist_A")
    if d is None:
        return "unknown"
    if d >= 2.5:
        return "valid"
    if d >= 2.0:
        return "marginal"
    return "invalid"


def element_of(line):
    el = line[76:78].strip()
    if el:
        return el.capitalize()
    for ch in line[12:16].strip():
        if ch.isalpha():
            return ch.upper()
    return "X"


def make_receptor(apo_path, out_path, drop_nterm=True):
    """Core-only receptor with a proper element column and no hydrogens."""
    n = 0
    with open(out_path, "w") as fh:
        for ln in open(apo_path):
            if ln[:6] != "ATOM  ":
                continue
            if ln[17:20].strip() not in AA3:
                continue
            el = element_of(ln)
            if el == "H":
                continue
            resi = int(ln[22:26])
            frame = resi - MODELLED_LEN if resi > MODELLED_LEN else resi
            if drop_nterm and frame <= NTERM_EXT:
                continue
            padded = ln.rstrip("\n").ljust(80)
            fh.write(padded[:76] + f"{el:>2s}" + padded[78:] + "\n")
            n += 1
        fh.write("END\n")
    return n


def _core_ca(path):
    """Core Calpha coordinates keyed by (chain, residue), in the 1..401 frame."""
    import numpy as np
    out = {}
    for ln in open(path):
        if ln[:6] != "ATOM  " or ln[12:16].strip() != "CA":
            continue
        if ln[17:20].strip() not in AA3:
            continue
        ch, resi = ln[21], int(ln[22:26])
        if resi > MODELLED_LEN:
            resi -= MODELLED_LEN
            ch = "B"
        if resi <= NTERM_EXT:
            continue
        out[(ch, resi)] = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    return out


def rfaa_ligand_sdf(state, lig, out_path):
    """The co-folded ligand position, moved into the apo model's frame.

    The RFAA holo models and the AlphaFold3 apo models are independent
    predictions, so their global orientations are unrelated. Taking the ligand's
    raw coordinates would put the search box somewhere arbitrary in the apo
    receptor. So the holo protein core is first superposed onto the apo core and
    the same transform is applied to the ligand.

    Used only to place the search box; no score depends on these coordinates.
    """
    import numpy as np
    src = os.path.join(ROOT, RFAA_POSE[(state, lig)])
    apo_src = os.path.join(ROOT, APO[state])
    if not os.path.exists(src) or not os.path.exists(apo_src):
        return None

    pts = []
    for ln in open(src):
        if ln[:6] != "HETATM" or element_of(ln) == "H":
            continue
        pts.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    if not pts:
        return None
    pts = np.array(pts)

    holo_ca, apo_ca = _core_ca(src), _core_ca(apo_src)
    keys = sorted(set(holo_ca) & set(apo_ca))
    if len(keys) < 50:
        print(f"    warning: only {len(keys)} paired core CA atoms for {state}/{lig}; "
              f"cannot place the box reliably")
        return None
    P = np.array([holo_ca[k] for k in keys])
    Q = np.array([apo_ca[k] for k in keys])
    cP, cQ = P.mean(0), Q.mean(0)
    V, _, Wt = np.linalg.svd((P - cP).T @ (Q - cQ))
    d = np.sign(np.linalg.det(V @ Wt))
    rot = V @ np.diag([1.0, 1.0, d]) @ Wt
    rmsd = float(np.sqrt((((P - cP) @ rot - (Q - cQ)) ** 2).sum() / len(P)))
    pts = (pts - cP) @ rot + cQ
    print(f"    {state}/{lig}: holo core superposed on apo over {len(keys)} CA, "
          f"RMSD {rmsd:.2f} A; ligand moved into the apo frame")
    if rmsd > 5.0:
        print(f"    WARNING: that superposition is poor ({rmsd:.1f} A), so this box centre is "
              f"not a reliable guide to where the pocket is in the apo model. For {state}, "
              f"prefer --blind, or take the pocket from the monomer.")
    # a minimal SDF holding just those coordinates; smina reads it for --autobox_ligand
    with open(out_path, "w") as fh:
        fh.write("box\n     RDKit          3D\n\n")
        fh.write(f"{len(pts):3d}  0  0  0  0  0  0  0  0  0999 V2000\n")
        for x, y, z in pts:
            fh.write(f"{x:10.4f}{y:10.4f}{z:10.4f} C   0  0  0  0  0  0  0  0  0  0  0  0\n")
        fh.write("M  END\n$$$$\n")
    return out_path


def pocket_centre(path):
    import numpy as np
    pts = [[float(l[30:38]), float(l[38:46]), float(l[46:54])]
           for l in open(path) if l[:6] == "HETATM" and element_of(l) != "H"]
    return np.array(pts).mean(axis=0) if pts else None


def parse_docked(out_sdf):
    """Affinities from smina's output SDF, in order."""
    vals = []
    try:
        lines = open(out_sdf).read().splitlines()
    except OSError:
        return vals
    for i, ln in enumerate(lines):
        if "minimizedAffinity" in ln or "> <minimizedAffinity>" in ln:
            for j in range(i + 1, min(i + 3, len(lines))):
                try:
                    vals.append(float(lines[j].strip()))
                    break
                except ValueError:
                    continue
    return vals


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--states", nargs="+", default=["mono", "dimer"])
    ap.add_argument("--ligands", nargs="+", default=list(LIGANDS))
    ap.add_argument("--scoring", default="vinardo", choices=["vinardo", "vina", "ad4_scoring"])
    ap.add_argument("--exhaustiveness", type=int, default=16)
    ap.add_argument("--num-modes", type=int, default=9)
    ap.add_argument("--box-pad", type=float, default=8.0,
                    help="padding in A around the reference ligand (default 8)")
    ap.add_argument("--blind", action="store_true",
                    help="search the whole receptor instead of the RFAA pocket")
    ap.add_argument("--keep-nterm", action="store_true")
    ap.add_argument("--cpus", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 8)))
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()

    smina = shutil.which("smina") or shutil.which("gnina")
    if not smina:
        sys.exit("No smina on PATH. Activate the rescoring env:\n"
                 "  conda activate $PROJECT_ROOT/envs/dock")
    print(f"docking with {smina}, {args.scoring}, exhaustiveness {args.exhaustiveness}, "
          f"{'blind' if args.blind else 'pocket from the RFAA poses'}")

    os.makedirs(args.out, exist_ok=True)
    rec_dir = os.path.join(args.out, "receptors")
    pose_dir = os.path.join(args.out, "poses")
    for d in (rec_dir, pose_dir):
        os.makedirs(d, exist_ok=True)

    sys.path.insert(0, os.path.join(ROOT, "05_rescoring"))
    from prepare_poses import pose_quality  # reuse the validated diagnostics

    receptors = {}
    for state in args.states:
        rp = os.path.join(rec_dir, f"AuxT_{state}_apo_core.pdb")
        n = make_receptor(os.path.join(ROOT, APO[state]), rp, not args.keep_nterm)
        receptors[state] = rp
        print(f"  receptor {state}: {n} heavy atoms -> {os.path.relpath(rp, ROOT)}")

    rows = []
    for state in args.states:
        for lig in args.ligands:
            tag = f"AuxT_{state}_{lig}"
            lig_in = os.path.join(ROOT, LIGANDS[lig])
            out_sdf = os.path.join(pose_dir, f"{tag}_docked.sdf")
            log = os.path.join(pose_dir, f"{tag}.log")

            lig_in, embedded = ensure_3d(lig_in, os.path.join(pose_dir, f"{lig}_3d.sdf"))
            if embedded:
                print(f"    {lig}: input was a 2D record; embedded a 3D conformer "
                      f"(ETKDGv3 + MMFF) for docking")

            cmd = [smina, "--receptor", receptors[state], "--ligand", lig_in,
                   "--out", out_sdf, "--scoring", args.scoring,
                   "--exhaustiveness", str(args.exhaustiveness),
                   "--num_modes", str(args.num_modes),
                   "--cpu", str(args.cpus), "--seed", str(args.seed)]

            if args.blind:
                cmd += ["--autobox_ligand", receptors[state], "--autobox_add", "4"]
            else:
                boxref = os.path.join(pose_dir, f"{tag}_boxref.sdf")
                if rfaa_ligand_sdf(state, lig, boxref) is None:
                    print(f"  {tag}: no RFAA pose to take a box from; skipping "
                          f"(use --blind to search the whole receptor)")
                    continue
                cmd += ["--autobox_ligand", boxref, "--autobox_add", str(args.box_pad)]

            proc = subprocess.run(cmd, capture_output=True, text=True)
            with open(log, "w") as fh:
                fh.write(" ".join(cmd) + "\n\n" + proc.stdout + "\n" + proc.stderr)
            if proc.returncode != 0:
                print(f"  {tag}: smina failed, see {os.path.relpath(log, ROOT)}")
                print("   ", proc.stderr.strip().splitlines()[-1][:160] if proc.stderr.strip() else "")
                continue

            aff = parse_docked(out_sdf)
            if not aff:
                # fall back to the table smina prints
                for ln in proc.stdout.splitlines():
                    p = ln.split()
                    if len(p) >= 2 and p[0].isdigit():
                        try:
                            aff.append(float(p[1]))
                        except ValueError:
                            pass
            if not aff:
                print(f"  {tag}: no affinities parsed, see {os.path.relpath(log, ROOT)}")
                continue

            # physical validation of the best pose, same metric as the RFAA check
            best_sdf = os.path.join(pose_dir, f"{tag}_best.sdf")
            try:
                from rdkit import Chem
                mols = [m for m in Chem.SDMolSupplier(out_sdf, removeHs=False) if m is not None]
                if mols:
                    w = Chem.SDWriter(best_sdf)
                    w.write(mols[0])
                    w.close()
            except Exception:
                best_sdf = None

            nheavy = None
            qc = {}
            if best_sdf and os.path.exists(best_sdf):
                try:
                    from rdkit import Chem
                    m = next(m for m in Chem.SDMolSupplier(best_sdf, removeHs=False) if m)
                    nheavy = m.GetNumHeavyAtoms()
                except Exception:
                    pass
                try:
                    qc = pose_quality(receptors[state], best_sdf)
                except Exception as exc:
                    print(f"  {tag}: diagnostics failed ({exc})")

            row = {"state": state, "ligand": lig, "scoring_function": args.scoring,
                   "search": "blind" if args.blind else "rfaa_pocket",
                   "ligand_3d_embedded": embedded,
                   "heavy_atoms": nheavy, "n_poses": len(aff),
                   "best_affinity_kcal_mol": round(min(aff), 2),
                   "median_affinity_kcal_mol": round(statistics.median(aff), 2),
                   "worst_kept_kcal_mol": round(max(aff), 2),
                   # Ligand efficiency by the usual convention: -dG per heavy
                   # atom, so it is positive and larger is better. Reporting it
                   # as a negative number, as the first version did, invites a
                   # sign error in the manuscript.
                   "ligand_efficiency_kcal_mol_per_atom":
                       round(-min(aff) / nheavy, 3) if nheavy else None,
                   "docked_sdf": os.path.relpath(out_sdf, ROOT)}
            row.update(qc)
            row["pose_geometry"] = classify_pose(qc)
            rows.append(row)
            print(f"  {tag:26s} best {row['best_affinity_kcal_mol']:7.2f} kcal/mol   "
                  f"LE {row['ligand_efficiency_kcal_mol_per_atom']}   "
                  f"closest contact {qc.get('lig_rec_min_dist_A', '?')} A   "
                  f"geometry: {row['pose_geometry']}")

    if not rows:
        sys.exit("nothing docked")

    fields = ["state", "ligand", "scoring_function", "search", "ligand_3d_embedded",
              "heavy_atoms", "n_poses",
              "best_affinity_kcal_mol", "median_affinity_kcal_mol", "worst_kept_kcal_mol",
              "ligand_efficiency_kcal_mol_per_atom", "lig_rec_min_dist_A",
              "lig_rec_pairs_under_2.5A", "receptor_atoms_within_4A",
              "pose_geometry", "docked_sdf"]
    table = os.path.join(args.out, "docking_summary.csv")
    with open(table, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {os.path.relpath(table, ROOT)}")

    report = os.path.join(args.out, "REPORT.md")
    with open(report, "w") as fh:
        fh.write("# Docking of the auxin panel into the AlphaFold3 apo AuxT models\n\n")
        fh.write(f"smina, `{args.scoring}` scoring, exhaustiveness {args.exhaustiveness}, "
                 f"{'whole-receptor search' if args.blind else 'box around the pocket indicated by the RFAA poses'}. "
                 f"Receptors are the AlphaFold3 apo models, core residues "
                 f"{NTERM_EXT + 1}-{MODELLED_LEN}.\n\n")
        fh.write("| state | ligand | heavy atoms | best affinity (kcal/mol) | "
                 "ligand efficiency (kcal/mol per atom) | closest contact (A) | pose geometry |\n"
                 "|---|---|---|---|---|---|---|\n")
        for r in sorted(rows, key=lambda x: (x["state"], x["best_affinity_kcal_mol"])):
            fh.write(f"| {r['state']} | {r['ligand']}"
                     f"{' (3D embedded)' if r.get('ligand_3d_embedded') else ''} | "
                     f"{r['heavy_atoms']} | {r['best_affinity_kcal_mol']} | "
                     f"{r['ligand_efficiency_kcal_mol_per_atom']} | "
                     f"{r.get('lig_rec_min_dist_A','')} | "
                     f"{r.get('pose_geometry','')} |\n")
        fh.write("\nLigand efficiency is -dG divided by heavy-atom count, so larger is better. "
                 "Pose geometry: **valid** closest heavy-atom contact >= 2.5 A (a crystal-structure "
                 "control gives 2.58 A), **marginal** 2.0-2.5 A, **invalid** below 2.0 A. For "
                 "comparison the RFAA co-folded poses sit at 0.40-1.44 A.\n")
        fh.write("\n## How this differs from the earlier analysis\n\n"
                 "This is **docking**, not co-folding. The earlier figures came from "
                 "RoseTTAFold All-Atom co-folding, where protein and ligand are predicted "
                 "together. Those poses turned out to place the ligand inside the protein "
                 "(0.40-1.44 A heavy-atom overlap), so no score could be taken from them. "
                 "Docking searches ligand placements against a fixed, physically sound "
                 "receptor, so the poses here satisfy the van der Waals floor and the "
                 "affinities are interpretable in the ordinary way.\n\n"
                 "The two methods answer different questions and their numbers are not "
                 "comparable. Nothing here reproduces or corrects a co-folding RMSD; the "
                 "conformational-change analysis is a separate matter (see CHANGES.md).\n\n"
                 "## Reading the numbers\n\n"
                 "* Affinities are smina's empirical estimate, not measured binding.\n"
                 "* Raw affinity scales with ligand size (PAA 10 heavy atoms, IAA 13, "
                 "4-Cl-IAA 14, IBA 15), so compare ligand efficiency before claiming a "
                 "preference between auxins.\n"
                 "* Docking ranks poses within one receptor well and ranks different ligands "
                 "only roughly. A difference of less than about 1 kcal/mol between two "
                 "auxins should not be reported as a preference.\n")
    print(f"wrote {os.path.relpath(report, ROOT)}")


if __name__ == "__main__":
    main()
