# AuxT in silico analysis — revised pipeline

Scripts, input files and structural models for the in silico analysis of the auxin
transporter AuxT of *Sinorhizobium fredii* HH103.

> Moreno-de Castro N, Karagöz MS, Herrero Gómez I, Ayala-García P, Sievers S,
> Müsken M, Giner-Lamia J, Jiménez-Guerrero I, Pérez-Montaño F, Borrero-de Acuña JM.
> *A rhizobial extracellular vesicle-conveyed auxin transporter mediates phytohormone
> mobilization and optimizes rhizobium-legume symbiosis.*

This revision exists to fix one methodological problem and to add one thing the
manuscript was missing. Both are described in `CHANGES.md`; the short version:

**The problem.** The published apo-holo RMSDs compared AlphaFold3 apo models with
RFAA holo models. For the dimer, almost all of the reported change is the two
programs placing the protomers differently, not the ligand:

| dimer | whole assembly | each protomer alone | protomer B after fitting A | B rotation | B centre-of-mass shift |
|---|---|---|---|---|---|
| IAA | 14.02 Å | 4.62 / 2.60 Å | 36.44 Å | 89.8° | 28.6 Å |
| 4-Cl-IAA | 22.37 Å | 2.30 / 13.89 Å | 40.91 Å | 160.6° | 29.5 Å |
| IBA | 5.70 Å | 1.56 / 4.07 Å | 15.11 Å | 36.2° | 10.8 Å |
| PAA | 16.13 Å | 3.17 / 4.98 Å | 40.16 Å | 107.8° | 31.5 Å |

(core Cα, residues 88–401, 628 pairs, exact superposition; reproduce with
`python 02_apo_holo_comparison/apo_holo_analysis.py --apo-source af3`)

A 160° protomer rotation with a 30 Å translation is a different quaternary
structure. The fix is to generate the apo models in RFAA too, under identical
settings with the ligand omitted, with replicate seeds so that the ligand-free
seed-to-seed spread gives a null distribution.

**The addition.** RFAA returns no binding score of any kind, so a ranking of the
four auxins cannot come from it. Stage 05 re-scores the modelled poses with smina
and reports ligand efficiency alongside raw score, because raw scores track
ligand size (PAA 10 heavy atoms, IAA 13, 4-Cl-IAA 14, IBA 15).

---

## Layout

| Path | What it is |
|---|---|
| `00_setup/` | `cluster.conf` (all site settings and analysis parameters), `make_envs.sh` |
| `lib/` | shell helpers: submission, conda activation |
| `sequences/` | AuxT as modelled (401 aa, original annotation) and the revised 314-aa sequence (residues 88–401) |
| `ligands/` | SDF files from PubChem: IAA (CID 802), 4-Cl-IAA (CID 100413), IBA (CID 8617), PAA (2D record) |
| `models/apo_alphafold3/` | the original AlphaFold3 ligand-free monomer, dimer, tetramer |
| `models/holo_rfaa/` | the original RFAA ligand-bound models (single run each) |
| `models/rfaa_seeded/` | **new**: RFAA models from stage 01, apo and holo, one per seed |
| `models/homologs_2024/` | AlphaFold DB models from the first round of alignments |
| `01_rfaa_modelling/` | config generator, seed wrapper, SLURM array script |
| `02_apo_holo_comparison/` | apo/holo comparison with decomposition and null distribution |
| `03_complex_figures/` | PyMOL rendering of the models |
| `04_structural_homologs/` | pairwise alignment with the Foldseek hits |
| `05_rescoring/` | pose preparation with clash diagnostics, smina rescoring, and docking into the apo models (`dock_auxins.py`) |
| `06_report/` | manuscript tables, a methods paragraph, and a provenance list |
| `results/` | everything the scripts write |
| `submit_all.sh` | one driver for the whole pipeline |

Residue numbers in model files follow the modelled 401-aa sequence. **Subtract 87**
for the revised 314-aa numbering. The result tables carry both columns.

---

## Running it on Arrhenius

Arrhenius has two node types and they are not interchangeable: CPU nodes are AMD
Turin x86-64, GPU nodes are NVIDIA GH200 with Arm Grace CPUs (aarch64). The login
node is a CPU node. **An environment built on the login node will not run on a GPU
node.** This is the single most common way to lose a day here.

### 0. Settings

Edit `00_setup/cluster.conf`, or override from the environment. The things you will
actually need to change:

```bash
export NAISS_PROJECT=naiss2026-4-805                                     # your allocation
export PROJECT_ROOT=/nobackup/proj/disk/multiomics-gnn/personal/karagoz/auxt
export RFAA_HOME=$PROJECT_ROOT/RoseTTAFold-All-Atom                      # your RFAA checkout
```

Confirm the GPU request syntax your site wants (`GPU_REQUEST`, default `--gpus=1`)
and the partition names with `sinfo -s`.

### 1. Environments

```bash
cd $PROJECT_ROOT/auxt-insilico

# CPU-only envs, fine on the login node
bash 00_setup/make_envs.sh analysis
bash 00_setup/make_envs.sh rescore      # smina is x86-64 only, so it belongs here

# RFAA env must be built on a GPU node
interactive -A naiss2026-4-805-gpu --partition gpu --gpus 1
bash 00_setup/make_envs.sh miniforge    # aarch64 miniforge, once
bash 00_setup/make_envs.sh rfaa
exit
```

If the RFAA step reports `torch.cuda.is_available() False`, install the aarch64
CUDA wheel and RFAA itself as the script prints:

```bash
pip install --index-url https://download.pytorch.org/whl/cu124 torch
cd $RFAA_HOME && pip install -e .
cd rf2aa/SE3Transformer && pip install --no-cache-dir -r requirements.txt && python setup.py install
```

### 2. Look before you spend anything

```bash
bash submit_all.sh --dry-run
```

This prints every `sbatch` line and submits nothing. Read it.

### 3. The apo reruns — this is the stage that answers Natalia's point (c)

```bash
python 01_rfaa_modelling/make_configs.py --seeds 1 2 3
bash submit_all.sh --stage rfaa-apo
```

6 jobs: monomer and dimer, three seeds each. Roughly 0.5–1 GPU-h per monomer and
3–5 GPU-h per dimer, so about 18 GPU-hours. Do this before anything else: it is
cheap relative to the holo set and it settles whether the dimer claim survives.

When it finishes:

```bash
bash submit_all.sh --stage analysis --local     # or submit it, as you prefer
cat results/apo_holo/REPORT.md
```

At this point `results/apo_holo/summary.csv` has, for each ligand, the
intra-protomer change, the quaternary term, the ligand-free null and an exact
Mann-Whitney p. **That p is the number the editor's "have the statistics reviewed"
comment is asking for.**

### 4. The holo reruns

Only worth it if step 3 shows something to measure, or if you want the holo side on
the same footing with its own error bars.

```bash
bash submit_all.sh --stage rfaa-holo        # 24 jobs, roughly 70 GPU-hours
```

### 5. Everything downstream

```bash
bash submit_all.sh --from analysis          # analysis, homologs, poses, rescore, tables
```

Stages are chained with `afterok`, so this can go in immediately after step 4 and
will wait.

### Or, all in one go

```bash
bash submit_all.sh --seeds "1 2 3"
```

Useful flags: `--dry-run`, `--local`, `--stage NAME`, `--from NAME`,
`--seeds "1 2 3 4 5"`, `--no-chain`. Watch with `squeue -u $USER`; logs land in
`logs/`.

---

## What each stage writes

| Stage | Output |
|---|---|
| `rfaa-apo` / `rfaa-holo` | `models/rfaa_seeded/<job>.pdb` |
| `analysis` | `results/apo_holo/{pairs,summary,contacts}.csv`, `REPORT.md` |
| `homologs` | `results/structural_homologs/` — table, PNGs, `.pse` sessions |
| `poses` | `results/rescoring/poses/` — receptor PDB + ligand SDF per complex |
| `rescore` | `results/rescoring/{scores_per_pose,scores_summary}.csv`, `REPORT.md` |
| `tables` | `results/manuscript/` — the tables, `methods_insilico.md`, `NUMBERS.md` |

`results/manuscript/NUMBERS.md` maps every number to the file and script that
produced it, so anything in the manuscript can be traced back.

---

## Notes on the methods

**Sequence and numbering.** All models are built from the 401-aa sequence of the
original genome annotation. The first 87 residues are the N-terminal extension
absent from the revised annotation; they are predicted with low confidence (mean
pLDDT 0.18–0.24 in the holo models, against 0.66–0.84 for the core) and do not
contact the ligands in the monomer models. All geometry is computed over the core,
residues 88–401.

**RMSD.** Stage 02 uses exact Kabsch superposition over paired core Cα atoms, with
no outlier rejection, so the value does not depend on how many atoms a program
chose to discard. The PyMOL `align` all-atom value is also reported when PyMOL is
importable, for continuity with the published text. Stage 04 keeps PyMOL `align`
with its default refinement, as the manuscript describes, and reports the aligned
atom count with every RMSD.

**Decomposition.** For a dimer, the whole-assembly RMSD is split into an
intra-protomer term (each chain superposed on its own apo counterpart) and a
quaternary term (chain B displacement after superposing chain A, with its rotation
angle and centre-of-mass shift). A conformational claim needs the intra-protomer
term to exceed the null, not the whole-assembly value.

**Ligand contacts.** Residues with any atom within 4.0 Å of any ligand heavy atom,
reported with the fraction of replicate seeds in which the contact appears. The
lists in `02_apo_holo_comparison/original_outputs/binding_sites/` are from the
first analysis, which used a 2 Å cutoff; in those files the last entry of each list
(residue number > 401 in the monomer, > 802 in the dimer) is the ligand itself.

**Ligand rebuilding.** RFAA writes the ligand as `LG1` HETATM records with no bond
orders. Stage 05 restores the chemistry by giving the input template molecule the
modelled coordinates, relying on RFAA preserving the template's atom order, and
accepts the result only if the element sequence matches position by position and
every bond length is physically sensible. Distance-based perception
(`AssignBondOrdersFromTemplate`) is the fallback, not the default: it mis-reads the
fused indole ring of IAA, IBA and 4-Cl-IAA.

**Scoring.** `local_only` scores, i.e. after local minimisation in the receptor
field, are the ones to compare between ligands. These are re-scores of co-folded
poses, not docking results and not measured affinities. Compare the
ligand-efficiency column before claiming a preference between auxins.

**Reproducibility.** `01_rfaa_modelling/seedwrap/sitecustomize.py` seeds Python,
NumPy and PyTorch from `$RFAA_SEED` at interpreter start-up, so the seed applies
whether or not your rf2aa checkout exposes a `seed` config key. RFAA's SE3 layers
are not fully deterministic even so, which is the reason for replicates rather
than a single run.

**RFAA configs.** The YAML files in `01_rfaa_modelling/configs/` are generated by
`make_configs.py`. The originals from the first round were not archived; the
templates in the previous version of this repository were reconstructions.

---

## Requirements

- Linux HPC with SLURM. Developed for NSC *Arrhenius* (GH200 / aarch64 GPU nodes,
  x86-64 CPU nodes); any CUDA site works with the settings in `cluster.conf`.
- aarch64 miniforge for the GPU environment.
- [RoseTTAFold All-Atom](https://github.com/baker-laboratory/RoseTTAFold-All-Atom)
  with its weights, for stage 01.
- Python ≥ 3.9 with numpy, scipy, pandas, RDKit and open-source PyMOL for the
  analysis stages; smina for stage 05.

Stages 02, 04, 05 and 06 run on a laptop against the models already in the
repository — only stage 01 needs a GPU.

## Licence

MIT, see `LICENSE`.
