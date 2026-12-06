#!/usr/bin/env python3
"""Assemble manuscript-ready tables and a methods paragraph from the result files.

Everything written here is read out of results/, so a number in the manuscript can
always be traced to the CSV and the script that produced it. Nothing is hard-coded
except the column layout.

Writes into results/manuscript/:
    table_apo_holo.csv        apo vs holo, as it should appear in the paper
    table_homologs.csv        AuxT vs the Foldseek hits
    table_rescoring.csv       ligand scores and efficiencies
    methods_insilico.md       a methods paragraph with the actual parameters
    NUMBERS.md                every number with its source file, for checking
"""
import csv
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "manuscript")

MODELLED_LEN = int(os.environ.get("MODELLED_LEN", 401))
NTERM_EXT = int(os.environ.get("NTERM_EXT", 87))
CONTACT_CUTOFF = float(os.environ.get("CONTACT_CUTOFF", 4.0))
REVISED_LEN = MODELLED_LEN - NTERM_EXT


def read(path):
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh))


def num(x, nd=2):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return ""
    if v != v:          # NaN
        return ""
    return f"{v:.{nd}f}"


def ci(med, lo, hi, nd=2):
    """'median [lo-hi]', or the median alone when there is no usable interval."""
    m, l, h = num(med, nd), num(lo, nd), num(hi, nd)
    return f"{m} [{l}-{h}]" if (m and l and h) else m


def main():
    os.makedirs(OUT, exist_ok=True)
    sources, made = [], []

    # ---------------- apo / holo ------------------------------------------- #
    summary = read(os.path.join(RES, "apo_holo", "summary.csv"))
    if summary:
        p = os.path.join(OUT, "table_apo_holo.csv")
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Oligomeric state", "Ligand", "n comparisons",
                        "Intra-protomer Ca RMSD (A), median [95% CI]",
                        "Whole-assembly Ca RMSD (A), median [95% CI]",
                        "Quaternary term (A)", "Protomer rotation (deg)",
                        "Ligand-free null, intra-protomer (A)",
                        "p (intra-protomer vs null)"])
            for s in summary:
                w.writerow([
                    "monomer" if s["state"] == "mono" else "dimer", s["ligand"],
                    s["n_comparisons"],
                    ci(s["rmsd_intra_median"], s["rmsd_intra_ci_low"], s["rmsd_intra_ci_high"]),
                    ci(s["rmsd_whole_median"], s["rmsd_whole_ci_low"], s["rmsd_whole_ci_high"]),
                    num(s.get("quaternary_median", "")),
                    num(s.get("protomer_rotation_median_deg", ""), 1),
                    num(s.get("null_rmsd_intra_median", "")),
                    s.get("p_intra_vs_null", ""),
                ])
        made.append(p)
        sources.append(("apo/holo RMSDs", "results/apo_holo/summary.csv",
                        "02_apo_holo_comparison/apo_holo_analysis.py"))

    # ---------------- homologs -------------------------------------------- #
    hom = read(os.path.join(RES, "structural_homologs", "structural_alignment_summary.csv"))
    if hom:
        p = os.path.join(OUT, "table_homologs.csv")
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["UniProt", "Description", "Residues",
                        "All-atom RMSD (A)", "Aligned atoms",
                        "Ca RMSD (A)", "Aligned Ca"])
            for r in hom:
                w.writerow([r.get("uniprot", ""), r.get("description", ""),
                            r.get("homolog_residues", ""),
                            num(r.get("rmsd_all_atom_A")), r.get("aligned_atoms", ""),
                            num(r.get("rmsd_calpha_A")), r.get("aligned_calpha", "")])
        made.append(p)
        sources.append(("structural homolog RMSDs",
                        "results/structural_homologs/structural_alignment_summary.csv",
                        "04_structural_homologs/align_homologs.py"))

    # ---------------- rescoring ------------------------------------------- #
    sc = read(os.path.join(RES, "rescoring", "scores_summary.csv"))
    if sc:
        p = os.path.join(OUT, "table_rescoring.csv")
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Oligomeric state", "Ligand", "Heavy atoms", "n poses",
                        "Score after local minimisation (kcal/mol), median",
                        "Range", "SD", "Ligand efficiency (kcal/mol/atom)"])
            for r in sc:
                w.writerow(["monomer" if r["state"] == "mono" else "dimer", r["ligand"],
                            r["heavy_atoms"], r["n_poses"],
                            num(r["local_median_kcal_mol"]),
                            f"{num(r['local_min_kcal_mol'])} to {num(r['local_max_kcal_mol'])}",
                            num(r["local_stdev"]), num(r["ligand_efficiency_median"], 4)])
        made.append(p)
        sources.append(("ligand scores", "results/rescoring/scores_summary.csv",
                        "05_rescoring/rescore.py"))

    # ---------------- methods paragraph ----------------------------------- #
    apo_source = summary[0].get("apo_source", "rfaa") if summary else "rfaa"
    n_seeds = ""
    pairs = read(os.path.join(RES, "apo_holo", "pairs.csv"))
    if pairs:
        seeds = {r["model_seed"] for r in pairs} | {r["ref_seed"] for r in pairs}
        n_seeds = len(seeds)

    p = os.path.join(OUT, "methods_insilico.md")
    with open(p, "w") as fh:
        fh.write("# In silico methods, as actually run\n\n")
        fh.write("Replace the corresponding passage in Materials and Methods with this. "
                 "Every number is read from the result files; see NUMBERS.md.\n\n---\n\n")
        fh.write(
            f"Three-dimensional structural models of the monomeric, dimeric and tetrameric "
            f"forms of AuxT were generated using AlphaFold3. The tetrameric form was excluded "
            f"from subsequent ligand modelling, as eukaryotic structural homologs do not "
            f"exhibit biological activity in this oligomeric state (Ung et al., 2022). "
            f"Ligand-bound models of the monomeric and dimeric forms were generated with "
            f"RoseTTAFold All-Atom (RFAA; Krishna et al., 2024) for a panel of auxin-family "
            f"ligands (IAA, 4-Cl-IAA, IBA and PAA), which performs full-atom co-modelling of "
            f"protein and ligand rather than rigid-backbone docking. ")
        if apo_source == "rfaa":
            fh.write(
                f"Ligand-free (apo) reference models were generated with RFAA under identical "
                f"settings with the ligand omitted, so that apo and holo models differ only in "
                f"the presence of the ligand; comparing an RFAA holo model with an "
                f"AlphaFold3 apo model would confound the ligand effect with a difference "
                f"between the two programs. ")
        else:
            fh.write(
                "Ligand-free (apo) reference models were the AlphaFold3 models. Apo-holo "
                "comparisons therefore contain a program term in addition to any ligand "
                "effect, and are reported as such. ")
        fh.write(
            f"All models were built from the {MODELLED_LEN}-residue sequence of the original "
            f"genome annotation; residue numbers below follow that sequence, and subtracting "
            f"{NTERM_EXT} gives the numbering of the revised {REVISED_LEN}-residue annotation. ")
        # The geometry sentence is always true; the replicate and null sentences
        # are only true once there is more than one model per condition. Writing
        # them regardless would describe statistics that were never run.
        if n_seeds and n_seeds > 1:
            fh.write(
                f"Each model was generated in {n_seeds} independent replicates with different "
                f"random seeds. ")
        fh.write(
            f"Conformational differences were quantified as the C-alpha RMSD over the "
            f"transporter core (residues {NTERM_EXT + 1}-{MODELLED_LEN}) after exact "
            f"least-squares superposition without outlier rejection, computed separately as "
            f"an intra-protomer term (each chain superposed on its own apo counterpart) and a "
            f"quaternary term (chain B displacement after superposition on chain A, with its "
            f"rotation angle and centre-of-mass shift). ")
        if n_seeds and n_seeds > 1:
            fh.write(
                "Apo-apo comparisons across replicate seeds provided the ligand-free null "
                "distribution against which apo-holo differences were tested (two-sided exact "
                "Mann-Whitney U); medians are reported with bootstrap 95% intervals. ")
        else:
            fh.write(
                "Only a single model was available per condition, so no replicate-based null "
                "distribution or confidence interval is reported; the values below are single "
                "measurements. ")
        fh.write(
            f"Residues contacting the ligand were defined as those with any atom within "
            f"{CONTACT_CUTOFF} A of any ligand heavy atom")
        fh.write(", and are reported with the fraction of replicates in which the contact was "
                 "observed. " if (n_seeds and n_seeds > 1) else ". ")
        if sc:
            fn = read(os.path.join(RES, "rescoring", "scores_per_pose.csv"))
            func = fn[0]["scoring_function"] if fn else "vinardo"
            fh.write(
                f"Because RFAA returns no binding score, the modelled poses were re-scored "
                f"with smina using the {func} scoring function, after local minimisation in "
                f"the receptor field; scores are reported both as absolute values and as "
                f"ligand efficiency (score divided by ligand heavy-atom count), since "
                f"absolute scores scale with ligand size. These values are re-scores of "
                f"co-folded poses and are not measured affinities. ")
        fh.write(
            "To identify structural homologs, the predicted AuxT structure was queried "
            "against the AlphaFold Protein Structure Database using Foldseek "
            "(van Kempen et al., 2024). Pairwise structural alignments between AuxT and the "
            "identified homologs were performed in PyMOL (DeLano, 2002) using the align "
            "function with its default outlier-rejection cycles, and RMSD values are reported "
            "with the number of aligned atoms retained after refinement. For these alignments "
            f"the AuxT reference was the monomer model truncated to residues "
            f"{NTERM_EXT + 1}-{MODELLED_LEN}, i.e. the revised {REVISED_LEN}-residue protein. "
            "All scripts and input files for the in silico analysis are available at "
            "https://github.com/safakaragoz-ki/auxt-insilico.\n")
    made.append(p)

    # ---------------- provenance ------------------------------------------ #
    p = os.path.join(OUT, "NUMBERS.md")
    with open(p, "w") as fh:
        fh.write("# Where each number comes from\n\n")
        fh.write("| Quantity | Result file | Script |\n|---|---|---|\n")
        for what, f, s in sources:
            fh.write(f"| {what} | `{f}` | `{s}` |\n")
        fh.write(f"\n## Fixed parameters\n\n"
                 f"* modelled sequence length: {MODELLED_LEN} aa\n"
                 f"* N-terminal extension absent from the revised annotation: {NTERM_EXT} aa\n"
                 f"* revised annotation length: {REVISED_LEN} aa\n"
                 f"* contact cutoff: {CONTACT_CUTOFF} A\n"
                 f"* apo model source: {apo_source}\n")
        if n_seeds:
            fh.write(f"* replicate seeds: {n_seeds}\n")
    made.append(p)

    for m in made:
        print("wrote", os.path.relpath(m, ROOT))
    if not summary and not hom and not sc:
        sys.exit("No result files found. Run the analysis stages first.")


if __name__ == "__main__":
    main()
