# What changed, and which manuscript statements it affects

Checked against `Moreno-de Castro et al., 2026_FINAL.docx` (the version circulated
2 December 2026) and the files in this repository. Numbers below are reproducible
with the commands given.

---

## Already fixed in the FINAL manuscript

These were raised on 27 November and the FINAL text has absorbed them. No action.

* **Apo model provenance.** M&M now says the monomer, dimer and tetramer came from
  AlphaFold and that only the ligand-bound models are RFAA.
* **RMSD method.** M&M now says PyMOL `align` over all atoms with outlier
  rejection, rather than Cα RMSD or "RFAA-integrated tools".
* **Binding residues.** W192, Y194 and F361 no longer appear. Those positions are
  Ala, Thr and Gly in the model.
* **Sequence lengths.** The figures 351, 81 and 320 are gone; the text says 314 aa
  / ~33 kDa throughout, consistent with the revised annotation.
* **Docking-score ranking.** The IAA > IBA > 4-Cl-IAA > PAA ranking and its figure
  panel have been removed. Figure 4C is now nodule auxin content.
* **New Foldseek hits.** The three new accessions and their RMSDs are in Results
  and match `results/structural_homologs/structural_alignment_summary.csv`.

---

## Still outstanding

### 1. The dimer conformational-change claim — needs the reruns

Results currently reads:

> "the dimer underwent profound ligand-specific conformational changes […] IAA and
> 4-Cl-IAA induced large-scale rearrangements (RMSD 14.40 Å and 13.38 Å
> respectively), PAA the most dramatic shift (16.56 Å), and IBA a more modest,
> closed conformation (5.75 Å). The marked contrast between monomeric (< 1.36 Å)
> and dimeric (up to 16.56 Å) RMSDs demonstrates that dimerization is essential
> for conformational dynamics and ligand responsiveness"

The apo models are AlphaFold3 and the holo models are RFAA. Decomposing the
difference (core Cα, residues 88–401, 628 pairs, exact superposition):

| dimer | whole | chain A alone | chain B alone | B after fitting A | B rotation | B COM shift |
|---|---|---|---|---|---|---|
| IAA | 14.02 | 4.62 | 2.60 | 36.44 | 89.8° | 28.6 Å |
| 4-Cl-IAA | 22.37 | 2.30 | 13.89 | 40.91 | 160.6° | 29.5 Å |
| IBA | 5.70 | 1.56 | 4.07 | 15.11 | 36.2° | 10.8 Å |
| PAA | 16.13 | 3.17 | 4.98 | 40.16 | 107.8° | 31.5 Å |

Reproduce: `python 02_apo_holo_comparison/apo_holo_analysis.py --apo-source af3`

A protomer rotation of 36–161° with an 11–31 Å centre-of-mass translation is a
different quaternary arrangement, which is what one expects when two different
programs build the same dimer. Each protomer individually changes 1.6–4.6 Å, with
one outlier at 13.9 Å. The monomer-versus-dimer contrast that the sentence rests
on is therefore not evidence about dimerization: the monomer comparison has no
quaternary degree of freedom to contribute, so it is bound to be smaller whatever
the ligand does.

**What to do.** Run the RFAA apo models (`bash submit_all.sh --stage rfaa-apo`,
about 18 GPU-hours) and rewrite the passage from
`results/apo_holo/summary.csv`. Then the comparison is apo-versus-holo within one
program, the intra-protomer and quaternary terms are separate, and each number has
a ligand-free null behind it.

If the reruns show no intra-protomer change beyond the seed-to-seed null, the
honest version of the claim is that the dimer is the oligomeric state in which the
ligand binds at the subunit interface — which the contact analysis does support —
without asserting a ligand-specific conformational switch.

### 2. "a PIN3" is not what UniProt says — needs a text fix

Results calls the top *G. max* hit "a PIN3 (Uniprot: A0A0R0ILJ6)". UniProt gives
A0A0R0ILJ6 as **"Auxin efflux carrier component"**, gene **LOC100801456**,
unreviewed, 358 aa, auxin efflux carrier (TC 2.A.69.1) family. There is no PIN
number in the entry. The *previous* hit, I1K2H7, was annotated **PIN11a** — the
PIN naming belonged to the old accession set.

**What to do.** Either drop the PIN number and call it an auxin efflux carrier
(AEC/PIN family) component, or establish the PIN assignment independently — a
phylogenetic placement against the named *G. max* PIN set would do it — and cite
that. Also check the keyword "PIN-Like transporters" and the title's framing
against whatever you settle on.

### 3. "three of the top ten hits were PIN-family transporters from *G. max*" — needs Table S4

This rests on Table S4, which I do not have. With the revised annotation the hit
list changed and *Zea mays* dropped out. Please check the claim against the current
Foldseek output, and that Table S4 in the submitted version is the new list and not
the 2024 one.

### 4. The 401-aa versus 314-aa discrepancy should be stated, not just corrected

Results describes a 314-aa protein. Every model in this repository, including all
the ligand-bound ones, was built from the 401-aa sequence of the original
annotation. That is a defensible choice — the extension is low-confidence
(mean pLDDT 0.18–0.24, against 0.66–0.84 for the core) and contacts no ligand in
the monomer models — but as the text stands a reader comparing the methods with the
deposited models will find a 87-residue difference and no explanation.

**What to do.** One sentence in M&M: models were built from the 401-residue
original annotation, residue numbers follow that sequence, subtract 87 for the
revised numbering, and the extension is low-confidence and ligand-free. The
generated `results/manuscript/methods_insilico.md` already contains this wording.

### 5. Ligand contacts are reported from single models

The contact list is from one model per complex. The rebuilt stage reports each
contact with the fraction of replicate seeds in which it appears, which is a much
harder statement to argue with and costs nothing once the reruns exist.

The current 4 Å contact list for IAA in the monomer, which reproduces exactly:
Y156, F191, A192, N193, T194, V195, F196, L218, H221, G361, V362 (401-aa
numbering; subtract 87, so Y69, F104, A105, N106, T107, V108, F109, L131, H134,
G274, V275).

---

## 6. The RFAA ligand poses are not physically valid — this supersedes the rescoring plan

Found while rescoring. Every one of the eight co-folded models places the ligand
inside the protein: receptor-ligand heavy-atom contacts at 0.40-1.44 A, where a
real complex bottoms out near 3.2-3.5 A and a covalent C-C bond is 1.54 A.

| model | min lig-receptor contact | pairs < 2.5 A | receptor self-clashes (core) | ligand pLDDT |
|---|---|---|---|---|
| 1STP streptavidin-biotin (control) | 2.58 A | 0 | 2 | — |
| AlphaFold3 apo monomer | — | — | 2 | — |
| mono IBA | 1.44 A | 9 | 13 | 0.50 |
| mono PAA | 1.28 A | 25 | 18 | 0.45 |
| mono 4-Cl-IAA | 0.99 A | 32 | 15 | 0.41 |
| mono IAA | 0.69 A | 27 | 15 | 0.38 |
| dimer IBA | 0.48 A | 47 | 376 | 0.25 |
| dimer 4-Cl-IAA | 0.49 A | 90 | 3095 | 0.28 |
| dimer IAA | 0.40 A | 66 | 1737 | 0.27 |
| dimer PAA | 0.40 A | 123 | 2129 | 0.25 |

Reproduce: `python 05_rescoring/prepare_poses.py` (the diagnostics are in
`results/rescoring/poses/manifest.csv`).

Two separate problems, measured on heavy atoms only, with the same code path
validated against a crystal structure:

* **The ligand placement is invalid in all eight models.** This is not confined
  to the low-confidence N-terminal extension; it persists after that segment is
  removed from the receptor. RFAA's own confidence in the ligand is 0.25-0.50.
* **The dimer protein models are badly packed in the core**, 376-3095 internal
  heavy-atom clashes at residues 88-401. The monomer cores are acceptable
  (13-18, against 2 for AlphaFold3 and the crystal control), and their damage is
  confined to the N-terminal extension, which is absent from the revised
  annotation anyway.

Backbone bond lengths are correct throughout (N-CA 1.46 A, CA-C 1.52 A), so the
files are not corrupt; the local chemistry is right and the global packing is
wrong. In the monomers the sequential CA-CA spacing is regular in the core
(sd 0.07-0.09 A) and scattered in the extension (sd 1.5-1.7 A); in the dimers it
is irregular in the core too.

### What this means for the manuscript

The passages that rest on these poses cannot stand as written:

* "IAA bound within the central inward-facing cavity formed by transmembrane
  helices 3, 4, 6 and 7" — the pose has the ligand overlapping protein atoms.
* "the ligand positioned at the dimer interface" — in a dimer model with
  hundreds to thousands of core clashes.
* "provide computational support for auxin binding and transport capacity".
* The 4 A contact lists include atom pairs at 0.4-1.4 A. Those are overlaps, not
  contacts. The pocket identified may still be the right one, but the residue
  lists cannot be presented as contacts from these models.

### What this means for the reruns

Generating more RFAA models with replicate seeds, as section 1 proposed, would
produce more models with the same defect. The seeded-RFAA plan should not be run
until the cause is known. Three routes, cheapest first:

1. **Dock into the AlphaFold3 apo structures instead.** Those models are clean
   (minimum internal contact 2.37-2.40 A, 2 clashes, the same as a crystal
   structure). Docking the four auxins into them with smina gives physically
   valid poses, genuine scores, a defensible ranking and an entirely standard
   method. Costs CPU minutes, no GPU and no RFAA. This is the recommended route
   and it answers the editor's quality comment directly.
2. **Re-run RFAA from the 314-aa sequence**, without the N-terminal extension.
   The extension is 87 disordered residues at pLDDT 0.24 that interpenetrate the
   core, and they are a plausible cause of the global packing failure. One seed
   per state is enough to test it. Cheap, and worth knowing either way.
3. **Energy-minimise the existing complexes** before rescoring. This relieves the
   clashes but is rescuing a model whose provenance is already in question.

Route 1 changes the stated method from co-folding to docking, which is an
authors' decision, not a technical one.

### Corrections to earlier advice in this file

Section "Stage 05, rescoring" below was written on the assumption that the poses
were physically sound and only needed a scoring function. They are not, so no
ligand ranking can be taken from them, and the ligand-efficiency argument below
does not apply to these poses. Any smina numbers produced from them before this
section was written describe model quality, not affinity, and must not be used.

---

## Added

### Stage 05, rescoring — new supporting data

RFAA produces no binding score, so the deleted ranking could not have been
recovered; it had to be computed from something else. Stage 05 re-scores the
modelled poses with smina and reports raw score, locally minimised score and
ligand efficiency.

Ligand efficiency is not decoration. Heavy-atom counts are PAA 10, IAA 13,
4-Cl-IAA 14, IBA 15, and empirical scores grow with ligand size, so a raw ranking
substantially recovers the atom-count order. If the efficiency column does not
separate the ligands, there is no preference to report.

This is a re-scoring exercise on co-folded poses, not docking and not measured
affinity. The generated methods paragraph says so, and the manuscript should too.

### Statistics

Every apo-holo comparison now carries replicate seeds, a ligand-free null from
apo-versus-apo comparisons across seeds, a two-sided exact Mann-Whitney test
against that null, and bootstrap intervals on medians. This is the part of the
editor's comment about having the statistics reviewed that applies to the in silico
work; the experimental replication the editor also asks about (wild-type in all
experiments, biological and technical replicate counts) is not something this
repository can address.

---

## Not addressed here

* The editor asks for *S. fredii* HH103 wild type in all experiments and for
  replicate counts per treatment. Experimental, not in silico.
* The editor asks for a language edit. The generated
  `results/manuscript/methods_insilico.md` is written in publication register and
  can go in as-is, but the rest of the manuscript needs a native-speaker pass.
* Reviewer comments and the revised manuscript were requested on 27 November and
  not received; some of the above may already be resolved in a version I have not
  seen.
