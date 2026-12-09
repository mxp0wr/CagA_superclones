# Sample metadata

`metadata_samples_tidy.csv` / `.xlsx` — one row per demultiplexed sample (245 samples),
decoded from the cell-hashing design key. The `.csv` is also deposited as a series-level
supplementary file at GEO (see `../data/README.md`).

`hashtag_matrices/3M_hashtag_matrix.xlsx` and `hashtag_matrices/1M6M_hashtag_matrix_5.xlsx`
define which hashtag combination belongs to which sample in each reaction of the secondary
cohort. They are read by `../secondary_cohort/preprocessing/{3M,1M6M}/02_demultiplexing.ipynb`.

## Columns

| Column | Values |
|---|---|
| `cohort` | primary, secondary |
| `timepoint` | 4 weeks (1M), 12 weeks (3M), 24 weeks (6M) |
| `group_code` | U, I, A, D |
| `infection_group` | U = uninfected (control); I = *H. pylori* PMSS1; A = *H. pylori* PMSS1 + antibiotics; D = *H. pylori* PMSS1-delta-CagA |
| `treatment` | none, ABX |
| `compartment_code` | STO/SIE, INT/IIE, COL/CIE, PP, MLN, GLN, BLO, SPL |
| `tissue` | Resolved tissue (stomach, intestine, colon, Peyer's patches, mesenteric/gastric lymph nodes, blood, spleen) |
| `cell_fraction` | IEL, LPL, IEL+LPL (pooled), empty = lymphoid/circulation |
| `mouse` | Mouse number within group (1-4; ALL = pooled) |
| `hashtags` | Cell-hashing HTO IDs assigned to this sample |
| `reaction` | 10x reaction/lane (each yields a paired GEX + TCR library) |
| `sample_id` | Original code from the design key |
| `note` | Special cases |

## Sample counts

| Cohort | Timepoint | Samples | Reactions |
|---|---|---|---|
| primary | 12 weeks | 32 | RXN 1-4 |
| secondary | 4 weeks | 44 | RXN 1 & 5 ... 4 & 8 |
| secondary | 12 weeks | 93 | RXN 1 & 5 ... 4 & 8 |
| secondary | 24 weeks | 76 | RXN 1 & 5 ... 4 & 8 |

## Decoding notes

- IEL fractions are coded separately only in the **secondary 12-week** block
  (SIE = stomach IEL, IIE = intestine IEL, CIE = colon IEL). There, STO/INT/COL of group I
  are LPL.
- In the **secondary 4/24-week** block there are no separate IEL codes, so STO/INT/COL are
  IEL+LPL (pooled).
- `ALL SPLEENS` (secondary 12 weeks, RXN 4 & 8) is a pooled spleen sample.

## Citation

If find this code useful, please cite both:

**Manuscript** — Engelsberger V\*, Koch MRA\*, Hafner L, et al. Dissemination of
CagA-specific CD8+ T cells from the stomach to the gut mucosa promotes *H. pylori*-associated
colorectal carcinogenesis. *bioRxiv* (2026). https://doi.org/10.64898/2026.12.03.768610

**Code** — https://doi.org/10.5281/zenodo.24907405
