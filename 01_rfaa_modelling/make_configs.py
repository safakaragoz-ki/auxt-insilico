#!/usr/bin/env python3
"""Generate the full set of RFAA inference configs, apo and holo, with replicate seeds.

Why this exists
---------------
In the first round the ligand-free (apo) models came from the AlphaFold3 server
and the ligand-bound (holo) models from RoseTTAFold All-Atom. Superposing one on
the other measures the difference between two programs as well as the effect of
the ligand, and for the dimer the program term dominates: protomer B sits
36-161 degrees rotated and 11-31 A displaced between the two, while each
protomer taken alone changes only 1.6-4.6 A. Any apo-holo RMSD computed that way
cannot be read as a ligand-induced conformational change.

This script therefore writes:

  * apo configs  - protein only, no `sm_inputs`, for the monomer and the dimer;
  * holo configs - protein plus one auxin ligand, as before;

both over a set of replicate seeds, so that the apo-apo spread across seeds
gives the null distribution that an apo-holo difference has to beat. Without
that null a single RMSD number has no error bar and no referee can judge it.

Usage
-----
    python 01_rfaa_modelling/make_configs.py                     # all jobs
    python 01_rfaa_modelling/make_configs.py --only apo          # just the apo set
    python 01_rfaa_modelling/make_configs.py --seeds 1 2 3 4 5   # more replicates

Writes configs/<job>.yaml and configs/joblist_<which>.txt (one job name per
line, consumed by the sbatch array).
"""
import argparse
import os
import textwrap

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CONFIG_DIR = os.path.join(ROOT, "01_rfaa_modelling", "configs")

# The sequence actually modelled. Kept at 401 aa, i.e. the original annotation
# including the N-terminal extension, so that the new models are directly
# comparable with the existing holo models and with the published residue
# numbering. Subtract 87 for the revised 314-aa numbering.
FASTA = "sequences/AuxT_HH103_401aa.fasta"

LIGANDS = {
    "IAA":      "ligands/IAA.sdf",
    "4-Cl-IAA": "ligands/4-Cl-IAA.sdf",
    "IBA":      "ligands/IBA.sdf",
    "PAA_2d":   "ligands/PAA_2d.sdf",
}
# chain letters: protein chains first, then the ligand chain
CHAINS = {"mono": ["A"], "dimer": ["A", "B"]}
LIG_CHAIN = {"mono": "B", "dimer": "C"}


def write_config(job, state, ligand=None):
    """One RFAA config. Omitting sm_inputs entirely gives a protein-only run."""
    lines = ["defaults:", "  - base", "", f'job_name: "{job}"', "", "protein_inputs:"]
    for ch in CHAINS[state]:
        lines += [f"  {ch}:", f"    fasta_file: {FASTA}"]
    if ligand is not None:
        lines += ["", "sm_inputs:", f"  {LIG_CHAIN[state]}:",
                  f"    input: {LIGANDS[ligand]}", '    input_type: "sdf"']
    lines.append("")
    path = os.path.join(CONFIG_DIR, f"{job}.yaml")
    with open(path, "w") as fh:
        fh.write("\n".join(lines))
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3],
                    help="replicate seeds (default: 1 2 3)")
    ap.add_argument("--states", nargs="+", default=["mono", "dimer"])
    ap.add_argument("--ligands", nargs="+", default=list(LIGANDS))
    ap.add_argument("--only", choices=["apo", "holo", "both"], default="both")
    args = ap.parse_args()

    os.makedirs(CONFIG_DIR, exist_ok=True)
    apo_jobs, holo_jobs = [], []

    for state in args.states:
        for seed in args.seeds:
            if args.only in ("apo", "both"):
                job = f"HH103_{state}_apo_s{seed}"
                write_config(job, state, None)
                apo_jobs.append((job, seed))
            if args.only in ("holo", "both"):
                for lig in args.ligands:
                    job = f"HH103_{state}_{lig}_s{seed}"
                    write_config(job, state, lig)
                    holo_jobs.append((job, seed))

    # joblist lines are "<job> <seed>"; the array script splits on whitespace
    written = []
    for which, jobs in (("apo", apo_jobs), ("holo", holo_jobs)):
        if not jobs:
            continue
        path = os.path.join(CONFIG_DIR, f"joblist_{which}.txt")
        with open(path, "w") as fh:
            for job, seed in jobs:
                fh.write(f"{job} {seed}\n")
        written.append((which, len(jobs), path))
    if apo_jobs and holo_jobs:
        path = os.path.join(CONFIG_DIR, "joblist_all.txt")
        with open(path, "w") as fh:
            for job, seed in apo_jobs + holo_jobs:
                fh.write(f"{job} {seed}\n")
        written.append(("all", len(apo_jobs) + len(holo_jobs), path))

    for which, n, path in written:
        print(f"{which:5s} {n:3d} jobs -> {os.path.relpath(path, ROOT)}")

    n_dimer = sum(1 for j, _ in apo_jobs + holo_jobs if "_dimer_" in j)
    n_mono = len(apo_jobs) + len(holo_jobs) - n_dimer
    print(textwrap.dedent(f"""
        {n_mono} monomer jobs (401 residues) and {n_dimer} dimer jobs (802 residues).
        Budget roughly 0.5-1 GPU-h per monomer and 3-5 GPU-h per dimer on a GH200,
        so about {n_mono * 1 + n_dimer * 5} GPU-hours worst case. Submit the apo set
        first if you want the dimer question answered before spending the rest.
    """).strip())


if __name__ == "__main__":
    main()
