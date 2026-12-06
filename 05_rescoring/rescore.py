#!/usr/bin/env python3
"""Score the RFAA auxin poses so the ligand comparison has a number behind it.

Why
---
RFAA co-folds protein and ligand; it returns no binding score of any kind. A
ranking of IAA, IBA, 4-Cl-IAA and PAA therefore cannot come out of RFAA, and the
earlier draft's ranking had no computed basis. This stage supplies one, from an
empirical scoring function applied to the modelled poses.

What it computes, per complex
-----------------------------
score_only      the Vinardo/Vina score of the pose exactly as RFAA built it
local_only      the score after local minimisation in the receptor field, which
                relieves the small clashes a co-folding model usually carries
                and is the fairer number to compare between ligands
ligand_efficiency  local_only divided by the ligand's heavy-atom count

Ligand efficiency matters here and is the reason to be careful with any ranking.
PAA has 10 heavy atoms, IAA 13, 4-Cl-IAA 14, IBA 15. Raw affinity scores grow
with ligand size almost mechanically, so a raw ranking largely recovers the
atom-count order. Only the efficiency column separates "binds better" from
"is bigger".

Replicate seeds give a spread per ligand, so the output is a median with an
interval rather than one number, and the report states plainly whether the
ligands are actually distinguishable.

A caution that belongs in the manuscript, not just here: scoring a co-folded
pose with a function trained on crystallographic complexes is a re-scoring
exercise, not a docking experiment. It supports a relative statement about these
poses. It is not a measured affinity and should not be presented as one.

Usage
-----
    python 05_rescoring/rescore.py
    python 05_rescoring/rescore.py --scoring vina --exhaustiveness 16
"""
import argparse
import csv
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(ROOT, "results", "rescoring")

AFFINITY_RE = re.compile(r"^\s*(?:Affinity|1)\s*[:\s]\s*(-?\d+\.?\d*)", re.M)
TERM_RE = re.compile(r"^##\s+(\S.*)$", re.M)


def find_smina():
    for exe in ("smina", "smina.static", "gnina"):
        p = shutil.which(exe)
        if p:
            return p, exe
    return None, None


def parse_affinity(out):
    """Pull the affinity in kcal/mol out of smina/gnina stdout."""
    m = re.search(r"^Affinity:\s*(-?\d+\.?\d*)", out, re.M)
    if m:
        return float(m.group(1))
    # table form: "1  -7.123  0.000  0.000"
    for ln in out.splitlines():
        parts = ln.split()
        if len(parts) >= 2 and parts[0] == "1":
            try:
                return float(parts[1])
            except ValueError:
                pass
    return None


def parse_cnn(out):
    vals = {}
    for key, pat in (("cnn_score", r"CNNscore:\s*(-?\d+\.?\d*)"),
                     ("cnn_affinity", r"CNNaffinity:\s*(-?\d+\.?\d*)")):
        m = re.search(pat, out)
        if m:
            vals[key] = float(m.group(1))
    return vals


def run_smina(exe, receptor, ligand, mode, scoring, cpus, extra=()):
    cmd = [exe, "--receptor", receptor, "--ligand", ligand,
           "--scoring", scoring, "--cpu", str(cpus), "--seed", "42"]
    if mode == "score_only":
        cmd.append("--score_only")
    elif mode == "local_only":
        cmd += ["--local_only", "--minimize"]
    cmd += list(extra)
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        return None, {}, proc.stderr.strip()[:400]
    return parse_affinity(proc.stdout), parse_cnn(proc.stdout), ""


def heavy_atoms(sdf):
    try:
        from rdkit import Chem
        m = next((x for x in Chem.SDMolSupplier(sdf, removeHs=False) if x is not None), None)
        return m.GetNumHeavyAtoms() if m else None
    except Exception:
        n = 0
        with open(sdf) as fh:
            lines = fh.readlines()
        try:
            count = int(lines[3][:3])
            for ln in lines[4:4 + count]:
                if ln[31:34].strip() != "H":
                    n += 1
            return n
        except Exception:
            return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", default=os.path.join(OUT_DIR, "poses", "manifest.csv"))
    ap.add_argument("--scoring", default="vinardo", choices=["vinardo", "vina", "ad4_scoring"],
                    help="empirical scoring function (default vinardo, which handles "
                         "co-folded poses better than vina in our hands)")
    ap.add_argument("--cpus", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 8)))
    ap.add_argument("--out", default=OUT_DIR)
    args = ap.parse_args()

    exe, kind = find_smina()
    if not exe:
        sys.exit("No smina or gnina on PATH. Build the rescoring env:\n"
                 "    bash 00_setup/make_envs.sh rescore\n"
                 "and note that conda-forge ships smina for x86-64 only, so this stage "
                 "belongs on a CPU node, not a GH200.")
    print(f"scoring with {kind} at {exe}, function {args.scoring}")

    if not os.path.exists(args.manifest):
        sys.exit(f"no manifest at {args.manifest}; run 05_rescoring/prepare_poses.py first")

    rows = list(csv.DictReader(open(args.manifest)))
    os.makedirs(args.out, exist_ok=True)
    results, failures = [], []

    for r in rows:
        rec = os.path.join(ROOT, r["receptor"])
        lig = os.path.join(ROOT, r["ligand_sdf"])
        nheavy = heavy_atoms(lig)

        sc, _, err1 = run_smina(exe, rec, lig, "score_only", args.scoring, args.cpus)
        lo, cnn, err2 = run_smina(exe, rec, lig, "local_only", args.scoring, args.cpus)
        if sc is None and lo is None:
            failures.append((r["complex"], err1 or err2 or "no affinity parsed"))
            print(f"  {r['complex']:34s} FAILED: {(err1 or err2)[:80]}")
            continue

        row = {"complex": r["complex"], "state": r["state"], "ligand": r["ligand"],
               "seed": r["seed"], "scoring_function": args.scoring,
               "heavy_atoms": nheavy,
               "score_only_kcal_mol": sc, "local_only_kcal_mol": lo,
               "ligand_efficiency_kcal_mol_per_atom":
                   round(lo / nheavy, 4) if (lo is not None and nheavy) else None}
        row.update(cnn)
        results.append(row)
        print(f"  {r['complex']:34s} score {sc}  local {lo}"
              + (f"  LE {row['ligand_efficiency_kcal_mol_per_atom']}" if row[
                  'ligand_efficiency_kcal_mol_per_atom'] else ""))

    if not results:
        sys.exit("nothing scored")

    fields = ["complex", "state", "ligand", "seed", "scoring_function", "heavy_atoms",
              "score_only_kcal_mol", "local_only_kcal_mol",
              "ligand_efficiency_kcal_mol_per_atom", "cnn_score", "cnn_affinity"]
    per_pose = os.path.join(args.out, "scores_per_pose.csv")
    with open(per_pose, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(results)

    # --- per ligand and state ------------------------------------------- #
    grouped = defaultdict(list)
    for r in results:
        grouped[(r["state"], r["ligand"])].append(r)

    summary = []
    for (state, lig), rs in sorted(grouped.items()):
        locs = [r["local_only_kcal_mol"] for r in rs if r["local_only_kcal_mol"] is not None]
        les = [r["ligand_efficiency_kcal_mol_per_atom"] for r in rs
               if r["ligand_efficiency_kcal_mol_per_atom"] is not None]
        summary.append({
            "state": state, "ligand": lig, "n_poses": len(rs),
            "heavy_atoms": rs[0]["heavy_atoms"],
            "local_median_kcal_mol": round(statistics.median(locs), 2) if locs else "",
            "local_min_kcal_mol": round(min(locs), 2) if locs else "",
            "local_max_kcal_mol": round(max(locs), 2) if locs else "",
            "local_stdev": round(statistics.stdev(locs), 2) if len(locs) > 1 else "",
            "ligand_efficiency_median": round(statistics.median(les), 4) if les else "",
        })

    summary_path = os.path.join(args.out, "scores_summary.csv")
    with open(summary_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    print(f"\nwrote {os.path.relpath(per_pose, ROOT)}")
    print(f"wrote {os.path.relpath(summary_path, ROOT)}")

    # --- report ----------------------------------------------------------- #
    report = os.path.join(args.out, "REPORT.md")
    with open(report, "w") as fh:
        fh.write("# Rescoring of the RFAA auxin poses\n\n")
        fh.write(f"Scored with **{kind}**, `{args.scoring}` scoring function. "
                 "`local_only` is the pose after local minimisation in the receptor field "
                 "and is the column to compare between ligands.\n\n")
        fh.write("| state | ligand | heavy atoms | n | local (kcal/mol) | range | sd | "
                 "ligand efficiency |\n|---|---|---|---|---|---|---|---|\n")
        for s in summary:
            fh.write(f"| {s['state']} | {s['ligand']} | {s['heavy_atoms']} | {s['n_poses']} | "
                     f"{s['local_median_kcal_mol']} | "
                     f"{s['local_min_kcal_mol']} to {s['local_max_kcal_mol']} | "
                     f"{s['local_stdev']} | {s['ligand_efficiency_median']} |\n")
        fh.write("\n## Reading this honestly\n\n"
                 "* These are **re-scores of co-folded poses**, not docking results and not "
                 "measured affinities. They support relative statements about these models "
                 "and nothing more.\n"
                 "* Raw scores track ligand size. Compare the ligand-efficiency column before "
                 "claiming one auxin is preferred: if the efficiency column does not separate "
                 "the ligands, the raw ranking is an atom count.\n"
                 "* If the spread across replicate seeds overlaps between two ligands, they are "
                 "not distinguishable by this method and the text should not rank them.\n")
    print(f"wrote {os.path.relpath(report, ROOT)}")

    if failures:
        with open(os.path.join(args.out, "failures.json"), "w") as fh:
            json.dump(dict(failures), fh, indent=2)
        print(f"\n{len(failures)} pose(s) failed; see results/rescoring/failures.json")


if __name__ == "__main__":
    main()
