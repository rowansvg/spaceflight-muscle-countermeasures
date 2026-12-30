# Data

No raw data is committed to this repository. OSDR is the canonical source, the
files are large, and mirroring them would only risk them drifting out of date.

All three datasets are public and free. Download them from the NASA Open Science
Data Repository: https://osdr.nasa.gov/bio/

**Data are courtesy of the NASA Open Science Data Repository (OSDR).**

## What to download

| Mission | OSDR accession | GeneLab ID | Muscle |
|---|---|---|---|
| RR-1 | OSD-104 | GLDS-104 | Soleus |
| RR-23 | OSD-576 | **GLDS-570** | Tibialis anterior |
| RR-4 | OSD-326 | GLDS-326 | Quadriceps femoris |

Note that OSD-576's files are named `GLDS-570`, not `GLDS-576`. This is not an
error on OSDR's part — the two identifier systems are separate — but it is the
easiest thing to get wrong when downloading.

For each study, take:

1. `*_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv`
   from the study's **Raw Counts Tables** folder. This is the input to
   `scripts/01_differential_expression.R`.

2. `*_rna_seq_differential_expression_GLbulkRNAseq.csv`
   from **Differential Gene Expression Analysis**. Not needed to run the
   pipeline — used only to check our fold changes against NASA's own.

3. `OSD-<n>_metadata_OSD-<n>-ISA.zip`
   the ISA-Tab metadata archive, which assigns each sample to Space Flight,
   Ground Control or Vivarium. This is where the `groups.csv` files come from.

## Group assignment

`scripts/01_differential_expression.R` takes a two-column `groups.csv`:

```
sample,condition
Mmus_C57-6J_SOL_FLT_Rep1,Space Flight
Mmus_C57-6J_SOL_GC_Rep1,Ground Control
```

`condition` must read exactly `Space Flight` or `Ground Control`.

Read these from `s_*.txt` inside the ISA archive — do not infer them from
sample names, which are not consistently formatted across missions.

**RR-23 has three groups, not two.** Use the *habitat* Ground Control, which
matches the flight hardware, and exclude the Vivarium group. Including the
vivarium mice would compare flight against standard cages and confound the
spaceflight effect with the housing effect.

## Two things that will silently corrupt the result

**ERCC spike-ins.** RR-23's counts table contains 92 rows beginning `ERCC-`.
These are synthetic RNAs added at fixed concentrations, not genes. Left in,
they dominate the top hits. `01_differential_expression.R` removes them, and
reports how many it removed.

**Fold-change direction.** NASA's differential expression tables carry both
`Log2fc_(Space Flight)v(Ground Control)` and
`Log2fc_(Ground Control)v(Space Flight)`. These are negatives of each other.
Comparing against the wrong one gives a correlation of about **-0.91** instead
of **+0.91** — a number that looks like a catastrophic pipeline bug and is
actually a column-name mistake.
