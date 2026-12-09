# Data availability

The data are **not** stored in this repository — they are too large and belong in a data
repository. All sequencing data and the annotated AnnData objects are deposited at NCBI GEO
under accession **[GSE358463](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358463)**.

Deposited per sample: raw reads (FASTQ, via SRA), CellRanger gene-expression matrices,
hashtag (HTO) count matrices and TCR contig/clonotype files.

## Series-level supplementary files

| File | Content | Produced by |
|---|---|---|
| `03_celltypist.h5ad` | Primary cohort, annotated T cells (25,231 cells x 20,365 genes) | `primary_cohort/preprocessing/03_celltypist.ipynb` |
| `04_tcr_analysis.h5ad` | Secondary cohort, annotated T cells with clonotypes and CagA labels (47,993 cells x 22,110 genes) | `secondary_cohort/preprocessing/04_tcr_analysis.ipynb` |
| `GUT_v2_clustered.h5ad` | Secondary cohort, GUT subset (INT + COL) re-clustered | `secondary_cohort/downstream/secondary_cohort_downstream.ipynb`, section 13.1 |
| `metadata_samples_tidy.csv` | Sample metadata, one row per demultiplexed sample | see `metadata/README.md` |

`03_celltypist.h5ad` is the input for `primary_cohort/downstream/`,
`04_tcr_analysis.h5ad` the input for `secondary_cohort/downstream/`.

## Expected folder layout

The notebooks read from and write to `data/`, which is excluded from version control
(see `.gitignore`). Download the CellRanger outputs from GEO and place them as follows:

```
data/
├── primary_cohort/
│   └── raw/
│       └── HP_TCR1 ... HP_TCR4/
│           ├── sample_filtered_feature_bc_matrix/   # gene expression + hashtags
│           └── all_contig_annotations.json          # TCR
└── secondary_cohort/
    ├── 3M/raw/annotated/
    │   ├── GEX_1 ... GEX_8/outs/filtered_feature_bc_matrix/
    │   └── VDJ_1 ... VDJ_8/outs/all_contig_annotations.json
    └── 1M6M/raw/annotated/                          # same layout
```

## GEO samples and folder names

### Primary cohort (12 weeks) — 4 reactions, one per organ

| GEO reaction | Folder | Organ | GEX | HTO | TCR |
|---|---|---|---|---|---|
| 1 | `HP_TCR1` | Stomach | GSM10263651 | GSM10263652 | GSM10263653 |
| 2 | `HP_TCR2` | Intestine | GSM10263654 | GSM10263655 | GSM10263656 |
| 3 | `HP_TCR3` | Colon | GSM10263657 | GSM10263658 | GSM10263659 |
| 4 | `HP_TCR4` | MLN + Peyer's patches | GSM10263660 | GSM10263661 | GSM10263662 |

Four mice are hashtag-pooled into one reaction per organ.

### Secondary cohort, 12 weeks — run `3M`, 8 reactions

| GEO reaction | Folder | Sort | GEX | HTO | TCR |
|---|---|---|---|---|---|
| 1 | `GEX_1` / `VDJ_1` | CD4, mouse 1 | GSM10263663 | GSM10263664 | GSM10263665 |
| 2 | `GEX_2` / `VDJ_2` | CD4, mouse 2 | GSM10263666 | GSM10263667 | GSM10263668 |
| 3 | `GEX_3` / `VDJ_3` | CD4, mouse 3 | GSM10263669 | GSM10263670 | GSM10263671 |
| 4 | `GEX_4` / `VDJ_4` | CD4, mouse 4 | GSM10263672 | GSM10263673 | GSM10263674 |
| 5 | `GEX_5` / `VDJ_5` | CD8, mouse 1 | GSM10263675 | GSM10263676 | GSM10263677 |
| 6 | `GEX_6` / `VDJ_6` | CD8, mouse 2 | GSM10263678 | GSM10263679 | GSM10263680 |
| 7 | `GEX_7` / `VDJ_7` | CD8, mouse 3 | GSM10263681 | GSM10263682 | GSM10263683 |
| 8 | `GEX_8` / `VDJ_8` | CD8, mouse 4 | GSM10263684 | GSM10263685 | GSM10263686 |

### Secondary cohort, 4 and 24 weeks — run `1M6M`, 8 reactions

| GEO reaction | Folder | Sort | GEX | HTO | TCR |
|---|---|---|---|---|---|
| 1 | `GEX_1` / `VDJ_1` | CD4, mouse 1 | GSM10263687 | GSM10263688 | GSM10263689 |
| 2 | `GEX_2` / `VDJ_2` | CD4, mouse 2 | GSM10263690 | GSM10263691 | GSM10263692 |
| 3 | `GEX_3` / `VDJ_3` | CD4, mouse 3 | GSM10263693 | GSM10263694 | GSM10263695 |
| 4 | `GEX_4` / `VDJ_4` | CD4, mouse 4 | GSM10263696 | GSM10263697 | GSM10263698 |
| 5 | `GEX_5` / `VDJ_5` | CD8, mouse 1 | GSM10263699 | GSM10263700 | GSM10263701 |
| 6 | `GEX_6` / `VDJ_6` | CD8, mouse 2 | GSM10263702 | GSM10263703 | GSM10263704 |
| 7 | `GEX_7` / `VDJ_7` | CD8, mouse 3 | GSM10263705 | GSM10263706 | GSM10263707 |
| 8 | `GEX_8` / `VDJ_8` | CD8, mouse 4 | GSM10263708 | GSM10263709 | GSM10263710 |

Reactions 1-8 are read in the order `CD4_Mouse_1-4`, `CD8_Mouse_1-4`.
Within each reaction, the organs are resolved by the cell-hashing design; see
`metadata/README.md`.

## Citation

If you use this code, please cite both:

**Manuscript** — Engelsberger V\*, Koch MRA\*, Hafner L, et al. Dissemination of
CagA-specific CD8+ T cells from the stomach to the gut mucosa promotes *H. pylori*-associated
colorectal carcinogenesis. *bioRxiv* (2026). https://doi.org/10.64898/2026.12.03.768610

**Code** — https://doi.org/10.5281/zenodo.24907405
