#!/usr/bin/env python3
"""Apo vs holo comparison of AuxT, with the program term separated out.

What was wrong with the first version
-------------------------------------
The published apo-holo RMSDs superposed an AlphaFold3 apo model on an RFAA holo
model. For the monomer that is tolerable; for the dimer it is not, because the
two programs place the protomers differently. Measured on the existing files
(core Calpha, residues 88-401, 628 pairs):

    dimer        whole   chainA  chainB   B after A-fit   B rotation   B COM shift
    IAA          14.02    4.62    2.60        36.44          89.8 deg     28.6 A
    4-Cl-IAA     22.37    2.30   13.89        40.91         160.6 deg     29.5 A
    IBA           5.70    1.56    4.07        15.11          36.2 deg     10.8 A
    PAA           16.13    3.17    4.98        40.16         107.8 deg     31.5 A

A 160 degree protomer rotation is a different quaternary structure, not a
ligand response. This script therefore does three things the old one did not:

1. **Same-program comparison.** With --apo-source rfaa it uses RFAA apo models
   (01_rfaa_modelling generates them), so apo and holo differ only in the
   ligand. --apo-source af3 reproduces the old, cross-program numbers for
   comparison, and labels them as such.

2. **Decomposition.** Every comparison is split into
     - intra-protomer change: each chain superposed on its own apo counterpart;
     - quaternary change: superpose on chain A, then measure how far chain B
       still is, plus its rotation angle and centre-of-mass displacement.
   These are additive in interpretation: a large whole-assembly RMSD with small
   intra-protomer terms is a rigid-body rearrangement, nothing more.

3. **A null distribution.** Replicate seeds give apo-vs-apo RMSDs under
   identical conditions with no ligand. An apo-holo value only means something
   if it exceeds that spread. Reported as an exact Mann-Whitney U test and a
   bootstrap interval on the median, not as a bare number.

Geometry is exact Kabsch superposition in numpy over paired Calpha atoms: no
outlier rejection, no refinement cycles, so the value does not depend on how
many atoms a program chose to discard. The legacy PyMOL `align` all-atom number
is also reported, when PyMOL is importable, for continuity with the published
text.

Usage
-----
    python 02_apo_holo_comparison/apo_holo_analysis.py                    # RFAA apo, all seeds
    python 02_apo_holo_comparison/apo_holo_analysis.py --apo-source af3   # reproduce the old numbers
    python 02_apo_holo_comparison/apo_holo_analysis.py --no-pymol         # geometry only

Writes, into results/apo_holo/:
    pairs.csv            every apo-holo and apo-apo comparison, one row each
    summary.csv          per state and ligand: median, interval, test against null
    contacts.csv         ligand contacts with the fraction of seeds showing them
    REPORT.md            the above in prose, with the numbers footnoted to files
"""
import argparse
import csv
import glob
import itertools
import os
import re
import sys
from collections import defaultdict

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(ROOT, "results", "apo_holo")

MODELLED_LEN = int(os.environ.get("MODELLED_LEN", 401))
NTERM_EXT = int(os.environ.get("NTERM_EXT", 87))
CONTACT_CUTOFF = float(os.environ.get("CONTACT_CUTOFF", 4.0))

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}


# --------------------------------------------------------------------------- #
#  PDB reading
# --------------------------------------------------------------------------- #
def read_model(path):
    """Return (ca, allatom, het, bfac).

    ca      {(chain, resi): xyz}        Calpha only, protomer B renumbered to 1-401
    allatom {(chain, resi, atom): xyz}  protein atoms, same renumbering
    het     [(resn, atom, xyz, b)]      ligand / non-polymer atoms
    bfac    {(chain, resi): b}          Calpha B-factor (RFAA writes pLDDT 0-1 here)

    RFAA numbers the second protomer 402-802. Subtracting the chain length puts
    both protomers in the same 1-401 frame so residues can be paired with an apo
    model whose chains are both numbered 1-401.
    """
    ca, allatom, het, bfac = {}, {}, [], {}
    with open(path) as fh:
        for ln in fh:
            rec = ln[:6]
            if rec not in ("ATOM  ", "HETATM"):
                continue
            resn = ln[17:20].strip()
            chain = ln[21]
            try:
                resi = int(ln[22:26])
            except ValueError:
                continue
            atom = ln[12:16].strip()
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            try:
                b = float(ln[60:66])
            except ValueError:
                b = 0.0

            if rec == "HETATM" or resn not in AA3:
                het.append((resn, atom, xyz, b))
                continue
            if resi > MODELLED_LEN:
                resi -= MODELLED_LEN
            allatom[(chain, resi, atom)] = xyz
            if atom == "CA":
                ca[(chain, resi)] = xyz
                bfac[(chain, resi)] = b
    return ca, allatom, het, bfac


def kabsch(P, Q):
    """Superpose P onto Q. Returns (rmsd, rotation_matrix, angle_deg, centroid_shift)."""
    P = np.asarray(P, float)
    Q = np.asarray(Q, float)
    cP, cQ = P.mean(0), Q.mean(0)
    Pc, Qc = P - cP, Q - cQ
    V, _, Wt = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(V @ Wt))
    rot = V @ np.diag([1.0, 1.0, d]) @ Wt
    rmsd = float(np.sqrt((((Pc @ rot) - Qc) ** 2).sum() / len(P)))
    angle = float(np.degrees(np.arccos(np.clip((np.trace(rot) - 1) / 2, -1, 1))))
    return rmsd, rot, angle, float(np.linalg.norm(cQ - cP))


def apply_fit(X, P_ref, Q_ref, rot):
    """Move X by the transform that takes P_ref onto Q_ref with rotation rot."""
    return (np.asarray(X, float) - P_ref.mean(0)) @ rot + Q_ref.mean(0)


# --------------------------------------------------------------------------- #
#  comparison of one pair of models
# --------------------------------------------------------------------------- #
def compare(a_ca, b_ca, core_only=True):
    """Compare model b against reference a over shared core Calpha atoms."""
    keys = sorted(k for k in b_ca if k in a_ca and (not core_only or k[1] > NTERM_EXT))
    if not keys:
        return None
    P = np.array([b_ca[k] for k in keys])
    Q = np.array([a_ca[k] for k in keys])
    whole, _, _, _ = kabsch(P, Q)

    chains = sorted({k[0] for k in keys})
    per_chain = {}
    for ch in chains:
        ks = [k for k in keys if k[0] == ch]
        per_chain[ch] = kabsch(np.array([b_ca[k] for k in ks]),
                               np.array([a_ca[k] for k in ks]))[0]

    out = {
        "n_pairs": len(keys),
        "rmsd_whole": whole,
        "rmsd_chainA": per_chain.get("A", float("nan")),
        "rmsd_chainB": per_chain.get("B", float("nan")),
        "rmsd_intra_max": max(per_chain.values()),
        "quaternary_rmsd": float("nan"),
        "protomer_rotation_deg": float("nan"),
        "protomer_com_shift": float("nan"),
    }

    if len(chains) == 2:
        kA = [k for k in keys if k[0] == "A"]
        kB = [k for k in keys if k[0] == "B"]
        PA, QA = np.array([b_ca[k] for k in kA]), np.array([a_ca[k] for k in kA])
        _, rotA, _, _ = kabsch(PA, QA)
        PB = apply_fit(np.array([b_ca[k] for k in kB]), PA, QA, rotA)
        QB = np.array([a_ca[k] for k in kB])
        out["quaternary_rmsd"] = float(np.sqrt(((PB - QB) ** 2).sum() / len(PB)))
        _, _, angB, _ = kabsch(PB, QB)
        out["protomer_rotation_deg"] = angB
        out["protomer_com_shift"] = float(np.linalg.norm(PB.mean(0) - QB.mean(0)))
    return out


def ligand_contacts(ca_all_atoms, het, cutoff):
    """Protein residues with any atom within cutoff of any ligand heavy atom."""
    lig = np.array([xyz for resn, atom, xyz, b in het if not atom.startswith("H")])
    if len(lig) == 0:
        return []
    keys = list(ca_all_atoms)
    coords = np.array([ca_all_atoms[k] for k in keys])
    # pairwise distances, chunked to keep memory flat for the dimer
    hit = np.zeros(len(keys), bool)
    for i in range(0, len(lig), 32):
        d = np.linalg.norm(coords[:, None, :] - lig[None, i:i + 32, :], axis=2)
        hit |= (d <= cutoff).any(axis=1)
    res = {(keys[i][0], keys[i][1]) for i in np.nonzero(hit)[0]}
    return sorted(res)


# --------------------------------------------------------------------------- #
#  statistics
# --------------------------------------------------------------------------- #
def mannwhitney_exact(x, y):
    """Two-sided exact Mann-Whitney U p-value. Falls back to scipy when present."""
    try:
        from scipy.stats import mannwhitneyu
        return float(mannwhitneyu(x, y, alternative="two-sided", method="exact").pvalue)
    except Exception:
        pass
    # enumeration, fine for the small n here
    x, y = list(x), list(y)
    n, m = len(x), len(y)
    if n == 0 or m == 0:
        return float("nan")
    obs = sum(1 for a in x for b in y if a > b) + 0.5 * sum(1 for a in x for b in y if a == b)
    pool = x + y
    count = total = 0
    for idx in itertools.combinations(range(n + m), n):
        xs = [pool[i] for i in idx]
        ys = [pool[i] for i in range(n + m) if i not in set(idx)]
        u = sum(1 for a in xs for b in ys if a > b) + 0.5 * sum(1 for a in xs for b in ys if a == b)
        total += 1
        if abs(u - n * m / 2) >= abs(obs - n * m / 2):
            count += 1
    return count / total if total else float("nan")


def bootstrap_median(vals, n_boot=10000, seed=0):
    vals = np.asarray(vals, float)
    if len(vals) < 2:
        return float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    meds = np.median(rng.choice(vals, (n_boot, len(vals)), replace=True), axis=1)
    return float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5))


# --------------------------------------------------------------------------- #
#  model discovery
# --------------------------------------------------------------------------- #
SEEDED = re.compile(r"^HH103_(mono|dimer)_(.+)_s(\d+)$")


def discover(apo_source):
    """Return {('apo'|ligand, state): {seed: path}} for apo and holo models."""
    models = defaultdict(dict)
    seeded_dir = os.path.join(ROOT, "models", "rfaa_seeded")
    for path in sorted(glob.glob(os.path.join(seeded_dir, "HH103_*.pdb"))):
        m = SEEDED.match(os.path.basename(path)[:-4])
        if not m:
            continue
        state, what, seed = m.group(1), m.group(2), int(m.group(3))
        models[(what, state)][seed] = path

    # Legacy single-seed holo models from the first round. Used only for a
    # condition that has no seeded model yet, so that a part-finished set of
    # reruns does not end up mixing one unseeded model into a seeded group,
    # where it would silently distort the spread.
    for path in sorted(glob.glob(os.path.join(ROOT, "models", "holo_rfaa", "HH103_*.pdb"))):
        name = os.path.basename(path)[:-4]
        state = "mono" if "_mono_" in name else "dimer"
        lig = name.split("_", 2)[2]
        if not models[(lig, state)]:
            models[(lig, state)][0] = path

    if apo_source == "af3":
        for state, fn in (("mono", "HH103_monomer.pdb"), ("dimer", "HH103_dimer.pdb")):
            p = os.path.join(ROOT, "models", "apo_alphafold3", fn)
            if os.path.exists(p):
                models[("apo", state)] = {0: p}
    return models


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--apo-source", choices=["rfaa", "af3"], default="rfaa",
                    help="rfaa: same-program apo models from 01_rfaa_modelling (default). "
                         "af3: the AlphaFold3 apo models, i.e. reproduce the published "
                         "cross-program numbers.")
    ap.add_argument("--no-pymol", action="store_true",
                    help="skip the legacy PyMOL all-atom align values")
    ap.add_argument("--out", default=OUT_DIR)
    ap.add_argument("--cutoff", type=float, default=CONTACT_CUTOFF)
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    models = discover(args.apo_source)

    apo_states = {st for (what, st) in models if what == "apo"}
    if not apo_states:
        sys.exit("No apo models found. Either run 01_rfaa_modelling to make RFAA apo "
                 "models, or pass --apo-source af3 to use the AlphaFold3 ones.")

    cross_program = args.apo_source == "af3"
    print(f"apo source: {args.apo_source}"
          + ("   (CROSS-PROGRAM: differences include the AF3-vs-RFAA term)" if cross_program else ""))
    for (what, state), seeds in sorted(models.items()):
        print(f"  {state:5s} {what:10s} seeds {sorted(seeds)}")

    cache = {}

    def get(path):
        if path not in cache:
            cache[path] = read_model(path)
        return cache[path]

    pair_rows, contact_counts, contact_totals = [], defaultdict(set), defaultdict(int)

    for state in sorted(apo_states):
        apo_seeds = models[("apo", state)]

        # --- null: apo vs apo across seeds -------------------------------- #
        for s1, s2 in itertools.combinations(sorted(apo_seeds), 2):
            r = compare(get(apo_seeds[s1])[0], get(apo_seeds[s2])[0])
            if r:
                pair_rows.append(dict(comparison="apo_vs_apo", state=state, ligand="",
                                      ref_seed=s1, model_seed=s2, **r))

        # --- apo vs holo ---------------------------------------------------- #
        for (what, st), seeds in sorted(models.items()):
            if st != state or what == "apo":
                continue
            lig = what
            for hs, hpath in sorted(seeds.items()):
                h_ca, h_all, h_het, h_b = get(hpath)

                for aseed, apath in sorted(apo_seeds.items()):
                    r = compare(get(apath)[0], h_ca)
                    if r:
                        pair_rows.append(dict(comparison="apo_vs_holo", state=state,
                                              ligand=lig, ref_seed=aseed, model_seed=hs, **r))

                # contacts, counted per seed so a frequency can be reported
                contact_totals[(state, lig)] += 1
                for ch, resi in ligand_contacts(h_all, h_het, args.cutoff):
                    contact_counts[(state, lig, ch, resi)].add(hs)

            # holo vs holo across seeds: within-condition reproducibility
            for s1, s2 in itertools.combinations(sorted(seeds), 2):
                r = compare(get(seeds[s1])[0], get(seeds[s2])[0])
                if r:
                    pair_rows.append(dict(comparison="holo_vs_holo", state=state,
                                          ligand=lig, ref_seed=s1, model_seed=s2, **r))

    # residue names for the contact table
    resname = {}
    for (what, state), seeds in models.items():
        for path in seeds.values():
            with open(path) as fh:
                for ln in fh:
                    if ln[:6] == "ATOM  " and ln[12:16].strip() == "CA":
                        resn, ch = ln[17:20].strip(), ln[21]
                        resi = int(ln[22:26])
                        if resi > MODELLED_LEN:
                            resi -= MODELLED_LEN
                        resname[(state, ch, resi)] = resn

    # --- legacy PyMOL all-atom align ------------------------------------- #
    pymol_vals = {}
    if not args.no_pymol:
        try:
            from pymol import cmd
            cmd.feedback("disable", "all", "everything")
            for (what, state), seeds in sorted(models.items()):
                if what == "apo":
                    continue
                for hs, hpath in sorted(seeds.items()):
                    for aseed, apath in sorted(models[("apo", state)].items()):
                        cmd.reinitialize()
                        cmd.feedback("disable", "all", "everything")
                        cmd.load(apath, "apo")
                        cmd.load(hpath, "holo")
                        out = cmd.align("holo and polymer", "apo")
                        pymol_vals[(state, what, aseed, hs)] = (round(out[0], 2), out[1])
            print(f"PyMOL align: {len(pymol_vals)} comparisons")
        except ImportError:
            print("PyMOL not importable; skipping the legacy all-atom align values")

    for row in pair_rows:
        key = (row["state"], row["ligand"], row["ref_seed"], row["model_seed"])
        v = pymol_vals.get(key)
        row["pymol_align_rmsd"] = v[0] if v else ""
        row["pymol_align_atoms"] = v[1] if v else ""

    # --- write pairs.csv -------------------------------------------------- #
    fields = ["comparison", "state", "ligand", "ref_seed", "model_seed", "n_pairs",
              "rmsd_whole", "rmsd_chainA", "rmsd_chainB", "rmsd_intra_max",
              "quaternary_rmsd", "protomer_rotation_deg", "protomer_com_shift",
              "pymol_align_rmsd", "pymol_align_atoms"]
    pairs_path = os.path.join(args.out, "pairs.csv")
    with open(pairs_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in pair_rows:
            w.writerow({k: (round(v, 3) if isinstance(v, float) else v)
                        for k, v in r.items() if k in fields})

    # --- summary with the test against the null --------------------------- #
    by = defaultdict(list)
    for r in pair_rows:
        by[(r["comparison"], r["state"], r["ligand"])].append(r)

    summary = []
    for state in sorted(apo_states):
        null = [r["rmsd_whole"] for r in by.get(("apo_vs_apo", state, ""), [])]
        null_intra = [r["rmsd_intra_max"] for r in by.get(("apo_vs_apo", state, ""), [])]
        for (comp, st, lig), rows in sorted(by.items()):
            if comp != "apo_vs_holo" or st != state:
                continue
            vals = [r["rmsd_whole"] for r in rows]
            intra = [r["rmsd_intra_max"] for r in rows]
            lo, hi = bootstrap_median(vals)
            ilo, ihi = bootstrap_median(intra)
            summary.append({
                "state": state, "ligand": lig, "n_comparisons": len(vals),
                "rmsd_whole_median": round(float(np.median(vals)), 2),
                "rmsd_whole_ci_low": round(lo, 2), "rmsd_whole_ci_high": round(hi, 2),
                "rmsd_intra_median": round(float(np.median(intra)), 2),
                "rmsd_intra_ci_low": round(ilo, 2), "rmsd_intra_ci_high": round(ihi, 2),
                "quaternary_median": round(float(np.nanmedian(
                    [r["quaternary_rmsd"] for r in rows])), 2) if state == "dimer" else "",
                "protomer_rotation_median_deg": round(float(np.nanmedian(
                    [r["protomer_rotation_deg"] for r in rows])), 1) if state == "dimer" else "",
                "null_n": len(null),
                "null_rmsd_whole_median": round(float(np.median(null)), 2) if null else "",
                "null_rmsd_intra_median": round(float(np.median(null_intra)), 2) if null_intra else "",
                "p_whole_vs_null": (round(mannwhitney_exact(vals, null), 4) if len(null) >= 2 else ""),
                "p_intra_vs_null": (round(mannwhitney_exact(intra, null_intra), 4) if len(null_intra) >= 2 else ""),
                "apo_source": args.apo_source,
            })

    summary_path = os.path.join(args.out, "summary.csv")
    with open(summary_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()) if summary else ["state"])
        w.writeheader()
        w.writerows(summary)

    # --- contacts with seed frequency ------------------------------------- #
    contacts_path = os.path.join(args.out, "contacts.csv")
    with open(contacts_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["state", "ligand", "chain", "residue", "number_401aa", "number_314aa",
                    "n_seeds_with_contact", "n_seeds", "fraction"])
        for (state, lig, ch, resi), seeds in sorted(contact_counts.items()):
            tot = contact_totals[(state, lig)]
            # resi is already in the modelled 1-401 frame (protomer B was
            # renumbered down by the chain length when the file was read), so
            # the revised-annotation number is resi minus the N-terminal
            # extension. Residues inside the extension have no revised number.
            revised = resi - NTERM_EXT if resi > NTERM_EXT else "N-terminal extension"
            w.writerow([state, lig, ch, resname.get((state, ch, resi), "?"),
                        resi, revised, len(seeds), tot,
                        round(len(seeds) / tot, 2) if tot else ""])

    for p in (pairs_path, summary_path, contacts_path):
        print("wrote", os.path.relpath(p, ROOT))

    # --- console summary --------------------------------------------------- #
    print()
    hdr = f"{'state':6s}{'ligand':10s}{'n':>4}{'whole':>8}{'intra':>8}{'quatern':>9}{'rot°':>7}{'null':>7}{'p_intra':>9}"
    print(hdr)
    print("-" * len(hdr))
    for s in summary:
        print(f"{s['state']:6s}{s['ligand']:10s}{s['n_comparisons']:4d}"
              f"{s['rmsd_whole_median']:8.2f}{s['rmsd_intra_median']:8.2f}"
              f"{str(s['quaternary_median']):>9s}{str(s['protomer_rotation_median_deg']):>7s}"
              f"{str(s['null_rmsd_whole_median']):>7s}{str(s['p_intra_vs_null']):>9s}")

    write_report(args, summary, pair_rows, cross_program)


def ci(med, lo, hi):
    """Format 'median [lo-hi]', or just the median when there is no interval."""
    try:
        if lo != lo or hi != hi:   # NaN: fewer than two comparisons
            return f"{med}"
    except TypeError:
        pass
    if lo in ("", None) or hi in ("", None):
        return f"{med}"
    return f"{med} [{lo}-{hi}]"


def write_report(args, summary, pair_rows, cross_program):
    path = os.path.join(args.out, "REPORT.md")
    dimer = [s for s in summary if s["state"] == "dimer"]
    have_null = any(s["null_n"] >= 2 for s in summary)
    with open(path, "w") as fh:
        fh.write("# AuxT apo vs holo comparison\n\n")
        fh.write(f"Apo models: **{args.apo_source}**. "
                 f"Core Calpha atoms, residues {NTERM_EXT + 1}-{MODELLED_LEN}, "
                 f"exact Kabsch superposition, no outlier rejection.\n\n")
        if cross_program:
            fh.write("> **Caution.** The apo models here are AlphaFold3 and the holo models are "
                     "RFAA, so every difference below contains a program term as well as any "
                     "ligand effect. For the dimer the program term dominates. These numbers "
                     "reproduce the published values; they should not be described as "
                     "ligand-induced conformational change.\n\n")
        fh.write("## Per-condition summary\n\n")
        fh.write("| state | ligand | n | whole (A) | intra-protomer (A) | quaternary (A) | "
                 "protomer rotation | null whole (A) | p (intra vs null) |\n")
        fh.write("|---|---|---|---|---|---|---|---|---|\n")
        for s in summary:
            fh.write(f"| {s['state']} | {s['ligand']} | {s['n_comparisons']} | "
                     f"{ci(s['rmsd_whole_median'], s['rmsd_whole_ci_low'], s['rmsd_whole_ci_high'])} | "
                     f"{ci(s['rmsd_intra_median'], s['rmsd_intra_ci_low'], s['rmsd_intra_ci_high'])} | "
                     f"{s['quaternary_median']} | {s['protomer_rotation_median_deg']} | "
                     f"{s['null_rmsd_whole_median']} | {s['p_intra_vs_null']} |\n")
        if have_null:
            fh.write("\nIntervals are 2.5-97.5 percentile bootstrap on the median. "
                     "The null is apo vs apo across replicate seeds: same program, same "
                     "conditions, no ligand.\n\n")
        else:
            fh.write("\nOnly one model per condition was available, so there is no bootstrap "
                     "interval and no null distribution. Run 01_rfaa_modelling with replicate "
                     "seeds to obtain both.\n\n")
        fh.write("## How to read it\n\n"
                 "* **whole** is the RMSD of the whole assembly after one superposition. For a "
                 "dimer it mixes intra-protomer change with protomer rearrangement.\n"
                 "* **intra-protomer** is the larger of the two per-chain RMSDs, each chain "
                 "superposed on its own apo counterpart. This is the term that reflects a "
                 "conformational change within a subunit.\n"
                 "* **quaternary** superposes chain A, then measures how far chain B still is. "
                 "Together with the rotation angle it says how much of **whole** is rigid-body.\n"
                 "* A conformational claim needs **intra-protomer** above the null, not **whole**.\n\n")
        if dimer:
            fh.write("## Dimer\n\n")
            if not have_null:
                fh.write("**No conclusion can be drawn yet.** Without replicate seeds there is "
                         "no ligand-free null, so the dimer RMSDs cannot be tested. What the "
                         "decomposition already shows is that most of the whole-assembly value "
                         "is rigid-body: the quaternary term is "
                         f"{min(s['quaternary_median'] for s in dimer)}-"
                         f"{max(s['quaternary_median'] for s in dimer)} A with protomer "
                         f"rotations of {min(s['protomer_rotation_median_deg'] for s in dimer)}-"
                         f"{max(s['protomer_rotation_median_deg'] for s in dimer)} degrees, "
                         "while the intra-protomer term is "
                         f"{min(s['rmsd_intra_median'] for s in dimer)}-"
                         f"{max(s['rmsd_intra_median'] for s in dimer)} A. A rotation of that "
                         "size is a different quaternary arrangement, not a ligand response.\n\n")
            else:
                big = [s for s in dimer if isinstance(s["p_intra_vs_null"], float)
                       and s["p_intra_vs_null"] < 0.05]
                if big:
                    fh.write("Ligands whose intra-protomer change exceeds the seed-to-seed null "
                             f"at p < 0.05: {', '.join(s['ligand'] for s in big)}. "
                             "These are the only ones for which a ligand-induced conformational "
                             "change can be claimed, and the claim is about the protomer, not "
                             "the whole assembly.\n\n")
                else:
                    fh.write("No ligand produced an intra-protomer change that exceeds the "
                             "seed-to-seed null. On this evidence the dimer RMSDs do not support "
                             "a ligand-specific conformational switch, and the text should say "
                             "so.\n\n")
        fh.write("## Files\n\n"
                 "* `pairs.csv` - every comparison, one row each\n"
                 "* `summary.csv` - the table above\n"
                 "* `contacts.csv` - ligand contacts with the fraction of seeds showing each\n")
    print("wrote", os.path.relpath(path, ROOT))


if __name__ == "__main__":
    main()
