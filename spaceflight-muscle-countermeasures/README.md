# Spaceflight muscle countermeasures: a cross-mission reproducibility audit

Do the gene changes reported in spaceflight muscle studies reproduce across
independent missions — and do the drug targets built on them survive that test?

This project re-analyses three NASA Rodent Research missions from scratch under
one identical pipeline, measures how far their results agree, and uses a
within-mission positive control to show that any disagreement is biological
rather than methodological. It then carries the genes that *do* reproduce
through to pathway, network, target and docking analysis.

**Data are courtesy of the NASA Open Science Data Repository (OSDR).**
This is a student research project. Nothing here is medical advice, and no
result here identifies a treatment for anyone.

---

## Headline result

| Comparison | Genes agreeing on direction | Effect-size correlation |
|---|---|---|
| Same mission, split into two halves of mice (6 random splits) | **95.2 %** | 0.59 |
| Different missions, held-out test | **50.5 %** | 0.03 |

A coin flip gives 50 %. The method detects a real effect at 95 % when one is
present, and finds nothing across missions.

Two further numbers decide how to read this:

- Genes pointing the same way in all three missions: **24.4 %**. Chance alone
  gives **25 %**. So "all three missions agree" is, on its own, not evidence.
- Restricting to genes whose combined change is large (≥ 2-fold), agreement on
  a held-out mission rises to **56–71 %**, and 80.7 % of them agree across all
  three (3.2× chance).

**Reproducible signal in these data exists, but only in large-effect genes.**
Consensus gene lists built without an effect-size floor are largely noise.

![Reproducibility check](figures/reproducibility_check.png)

---

## Repository layout

```
├── README.md                 this file
├── notebook.ipynb            every cell that was run, with its real output
├── environment.yml           conda environment (R + Python + docking)
├── data/README.md            how to download the OSDR data (none is committed)
├── scripts/
│   ├── 01_differential_expression.R   DESeq2, one mission at a time
│   ├── 02_meta_analysis.py            DerSimonian–Laird + the chance control
│   └── 03_docking_rescore.py          docking validation and rescoring
├── results/                  every table, as CSV
└── figures/                  every figure, as PNG
```

`notebook.ipynb` is the authoritative record: it is assembled from the runs
themselves, so the code in it is the code that produced these numbers. The
scripts in `scripts/` are cleaned-up, parameterised versions of the same steps,
written to be run from a terminal.

## Reproducing it

```bash
conda env create -f environment.yml
conda activate spaceflight-muscle

# 1. download the three counts tables and build groups.csv — see data/README.md

# 2. differential expression, once per mission
Rscript scripts/01_differential_expression.R \
        data/GLDS-104_counts.csv data/osd104_groups.csv results/rr1.csv

# 3. meta-analysis across the three, with the chance control
python scripts/02_meta_analysis.py results/rr1.csv results/rr23.csv results/rr4.csv \
        --out results/consensus_three_missions.csv
```

---

## Datasets

All three are mouse hindlimb muscle, flight versus ground control, from OSDR.

| Mission | Accession | Muscle | Design | Sex | Duration |
|---|---|---|---|---|---|
| RR-1 | OSD-104 | Soleus | 6 flight vs 6 ground | Female | 37 d |
| RR-23 | OSD-576 (GLDS-570) | Tibialis anterior | 9 flight vs 9 habitat ground | Male | 38 d |
| RR-4 | OSD-326 | Quadriceps | 4 flight vs 4 ground | Male | ~4 weeks |

Missions, not tissues, are the unit of replication. RR-23's vivarium control
group was excluded in favour of the habitat ground control, which matches the
flight hardware.

---

## Method

1. **Uniform differential expression.** RSEM expected counts rounded to
   integers; ERCC spike-in rows removed (RR-23 ships 92 of them, and they
   otherwise dominate the top hits); genes kept with ≥ 10 counts in at least
   as many samples as the smaller group; DESeq2 with `~ condition`, contrast
   flight vs ground, alpha 0.05.
2. **Validation against NASA.** Our fold changes were compared with OSDR's own
   differential-expression tables: Pearson r = 0.968 (OSD-104) and r = 0.914
   (OSD-326), with 97.9 % direction agreement among large-effect genes.
3. **Positive control.** RR-23 (9 v 9) was split into random halves six times.
   Genes called changed in one half were checked for direction in the other.
4. **Cross-mission meta-analysis.** Random-effects (DerSimonian–Laird) over the
   three per-mission log2 fold changes and standard errors, with I² recorded per
   gene and Benjamini–Hochberg FDR across 13,558 commonly measured genes.
5. **Leave-one-mission-out.** The signature was rebuilt from two missions and
   tested on the third, against a random-gene null (2,000 draws).
6. **Reproducible core.** FDR < 0.05, |log2FC| > 0.5, same direction in all
   three missions → **171 genes** (96 up, 75 down).
7. **Human orthologs.** Ensembl BioMart, one-to-one only → **142 genes**
   (136 high-confidence).
8. **Pathways and network.** Reactome gene sets (hypergeometric test computed
   locally) and STRING v12.0 functional associations.
9. **Target and docking.** ChEMBL for druggability and known binders; AutoDock
   Vina against the ACVR2B kinase domain (PDB 2QLU, 2.0 Å), box centred on the
   adenine in the ATP site; RDKit for 3D conformers and drug-likeness; smina
   for rescoring under alternative scoring functions.

---

## What the reproducible core contains

**A coherent circadian shift.** The clock's two opposing limbs move in opposite
directions, consistently across all three missions:

| Gene | Direction in space | Combined change |
|---|---|---|
| *CIART* | down | 5.5× |
| *PER2* | down | 2.3× |
| *BHLHE41* | down | 1.6× |
| *BMAL1* (*ARNTL*) | up | 1.5× |
| *NPAS2* | up | 2.1× |

These five are also the most connected genes in the STRING network, and they
carry its highest-confidence links (up to 0.999). The top-ranked Reactome
pathway is *The CRY:PER:kinase complex represses transactivation by the
BMAL:CLOCK complex* (p = 1.6 × 10⁻⁴). **Caveat: no pathway clears FDR < 0.05**
(best FDR 0.23), and 46 of 142 genes are absent from Reactome's gene sets, so
the gene-level evidence is the stronger evidence.

**Both canonical muscle-wasting routes.** *DDIT4* (REDD1) and *FKBP5*
(glucocorticoid signalling) and *ACVR2B* (the activin/myostatin receptor) are
all in the core and all up in space, alongside *EDA2R*, a known atrophy marker,
and *PERM1*, a mitochondrial-biogenesis regulator, down.

**An independent check on the method.** ACVR2B was recovered blind. ChEMBL
records its only antagonist as bimagrumab (BYM338, Phase 3), whose stated
mechanism is preventing myostatin- or activin-induced atrophy. The analysis
surfaced the target of a real anti-muscle-wasting drug without being told it
existed.

![Core signature biology](figures/core_signature_biology.png)

---

## Docking: which half failed, and why

Thirteen compounds with measured affinity for the ACVR2B kinase domain
(3 nM to 912 nM) were docked into PDB 2QLU with AutoDock Vina. Two validation
tests were run before interpreting any score, and both are reported here
whichever way they came out.

| Test | Vina | Verdict |
|---|---|---|
| Do scores rank the known binders by measured potency? | Spearman ρ = +0.13 (p = 0.68) | **No** |
| Re-docking the native ligand: top-ranked pose vs crystal | 4.31 Å (4.5–4.9 Å across 12, 16, 24 Å boxes) | **No** |
| Re-docking: is a near-native pose found *at all*? | 1.21 Å, ranked 2nd of 9 | **Yes** |

The third row is what makes the failure diagnosable rather than merely
disappointing. Three near-native poses (1.21, 1.27, 1.29 Å) are among the nine
returned, so **the search is working and the scoring function is the limiting
step.** Box size made no difference, which rules out an over-permissive search
volume as the explanation.

### Rescoring

That diagnosis makes a specific prediction: keep Vina's poses, change only the
function that ranks them, and the pose test should pass. It does.

| Scoring function | Top-ranked pose | Potency ρ |
|---|---|---|
| Vina (default) | 4.31 Å — **fail** | +0.126 (wrong direction) |
| Vinardo | 2.11 Å — borderline | −0.214 |
| **dkoes_scoring** | **1.21 Å — pass** | −0.143 |

**The pose half is fixed.** `dkoes_scoring` ranks the near-native pose first
from the identical nine poses Vina generated.

**The potency half is not.** Vinardo and dkoes at least point the right way —
a better score going with a higher pChEMBL, which Vina's +0.126 did not — but
neither is significant. At n = 13, |ρ| > **0.553** is required for p < 0.05, and
the best observed is 0.214. Thirteen compounds spanning 2.5 log units, measured
across three assay formats, is too small and too heterogeneous a set for this
test to have had much power in the first place.

**The practical consequence for this project is unchanged: docking scores are
not used to rank or prioritise any compound.** All 13 scored between −7.8 and
−10.3 kcal/mol under Vina, consistent with genuine ATP-site binding, and that is
the only claim the data support.

One scope note worth stating plainly. Bimagrumab, the Phase 3 drug that makes
ACVR2B interesting, is an antibody against the **extracellular** ligand-binding
domain. The docking here targets the **intracellular kinase** domain. These are
two different sites on the same receptor, and nothing in this docking bears on
bimagrumab's mechanism.

Drug-likeness was computed with RDKit for the same set
(`results/acvr2b_docking_results.csv`): molecular weight, cLogP, TPSA, H-bond
donors and acceptors, and rotatable bonds, for Lipinski and Veber assessment.

![Docking validation](figures/docking_validation.png)

---

## Limitations

- **Three missions is few.** Each leave-one-out test rests on two.
- **Mission, sex, muscle and timing are confounded.** RR-1 is female soleus;
  RR-4 and RR-23 are male quadriceps and tibialis anterior. No design here can
  separate these.
- **RR-23 flight mice were dissected about a day after returning to Earth**, and
  the three groups were dissected on different days (14, 17 and 20 Jan 2021), so
  readaptation and batch are confounded with flight. RR-23 is also the mission
  that agrees least with the others.
- **RR-4 has 4 mice per group**, so its individual gene calls are weak.
- **Reactome enrichment does not survive multiple-testing correction.**
- **No scoring function ranked the known binders by potency**, so no compound
  here is prioritised by docking. Only 13 compounds were available, spanning
  2.5 log units, measured in three different assay formats (kinobead Kd,
  TR-FRET IC50, binding Kd) — a set too small to detect a score–potency
  relationship even if one were there.
- **The receptor was treated as rigid and waters were removed**, both standard
  simplifications that cost accuracy at kinase hinge sites.
- **The docked site is not the drugged site.** See the scope note above.
- **No wet-lab validation.** Every target here is a hypothesis for testing.
- **Novelty not established.** Cross-mission OSDR analyses, muscle-atrophy
  meta-analyses and LINCS-based countermeasure screens all already exist. The
  contribution claimed here is the reproducibility audit with a within-mission
  positive control, not the idea of a consensus signature.

---

## Files

| File | What it holds |
|---|---|
| `results/deseq2_flight_vs_ground.csv` | RR-1 (OSD-104) differential expression |
| `results/osd576_deseq2_flight_vs_habitat_ground.csv` | RR-23 (OSD-576) differential expression |
| `results/osd326_deseq2_flight_vs_ground.csv` | RR-4 (OSD-326) differential expression |
| `results/consensus_three_missions.csv` | Meta-analysis across all three, with I² and tiers |
| `results/reproducible_core_signature.csv` | The 171-gene core |
| `results/mouse_to_human_orthologs.csv` | The 142 human orthologs |
| `results/leave_one_mission_out.csv` | Held-out validation results |
| `results/split_half_positive_control.csv` | Within-mission positive control |
| `results/three_mission_agreement.csv` | Per-gene direction agreement across missions |
| `results/ours_vs_nasa.csv` | Our fold changes against NASA's own |
| `results/reactome_enrichment_core.csv` | Pathway enrichment |
| `results/string_nodes_core.csv`, `results/string_edges_core.csv` | Network |
| `results/acvr2b_known_binders.csv` | Known ACVR2B binders from ChEMBL |
| `results/acvr2b_docking_results.csv` | Vina scores and drug-likeness properties |
| `results/docking_validation.csv` | Score–potency correlation and re-docking RMSD |
| `results/docking_redock_boxsize.csv` | Re-docking RMSD at 12, 16 and 24 Å boxes |
| `results/docking_rescoring_poses.csv` | The 9 native-ligand poses under 3 scoring functions |
| `results/docking_rescoring_potency.csv` | The 13 binders under 3 scoring functions |
| `figures/reproducibility_check.png` | Figure 1 — the headline result |
| `figures/core_signature_biology.png` | Figure 2 — clock shift and network |
| `figures/docking_validation.png` | Figure 3 — what docking could and could not do |
| `figures/*_pca_volcano.png` | Per-mission PCA and volcano plots |

## Sources

- NASA Open Science Data Repository — https://osdr.nasa.gov/bio/
- Ensembl BioMart release 116; Reactome release 99; STRING v12.0
- ChEMBL; RCSB PDB entry 2QLU
- DESeq2 (Love, Huber & Anders 2014); AutoDock Vina; smina; RDKit; Open Babel
