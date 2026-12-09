# Primary cohort — preprocessing, QC and annotation

Notebooks for the primary cohort (12 weeks post-infection), sequenced in one run with four
reactions: `HP_TCR1` = stomach, `HP_TCR2` = intestine, `HP_TCR3` = colon,
`HP_TCR4` = MLN + Peyer's patches. The notebooks start from the CellRanger outputs
(CellRanger itself is not part of this repository) and end with the annotated object
`03_celltypist.h5ad`, the input for `../downstream/primary_cohort_downstream.ipynb`.

## Run order

Run every notebook from its own folder. The paths inside the notebooks are written
relative to the notebook's own folder and resolve to `data/` and `output/` at the
repository root.
Data is read from and written to `data/primary_cohort/`, figures go to
`output/primary_cohort/`.

| # | Notebook | What it does | Writes (in `data/primary_cohort/`) |
|---|----------|--------------|------------------------------------|
| 1 | `00_demultiplexing.ipynb` | Read the CellRanger matrices, assign mice (hashtags 1-4) with HashSolo, split IEL/LPL and MLN/PP with hashtag cutoffs set in the notebook, drop doublets and negatives | `00_demultiplexed.h5ad` |
| 2 | `01_add_tcr_data.ipynb` | Add the TCR (VDJ) contigs with scirpy | `01_raw.h5ad` |
| 3 | `02_preprocessing.ipynb` | QC filtering, Scrublet doublet detection, normalisation, PCA, UMAP | `02_preprocessed.h5ad` |
| 4 | `03_celltypist.ipynb` | CellTypist (`Adult_Mouse_Gut.pkl`, model v2) plus marker-based manual annotation, keep T cells only | `03_celltypist.h5ad` |

## Inputs

CellRanger outputs, placed as described in `data/README.md`, which also maps the four
reactions to their GEO accessions.

The CellTypist model is downloaded in `03_celltypist.ipynb`. The published results used
`Adult_Mouse_Gut.pkl` version v2.

Create the figure folder once before the first run (from the repository root):

```bash
mkdir -p output/primary_cohort
```

## Environment

`environments/environment_preprocessing_LH.yml`

## Citation

If you find this code useful, please cite both:

**Manuscript** — Engelsberger V\*, Koch MRA\*, Hafner L, et al. Dissemination of
CagA-specific CD8+ T cells from the stomach to the gut mucosa promotes *H. pylori*-associated
colorectal carcinogenesis. *bioRxiv* (2026). https://doi.org/10.64898/2026.12.03.768610

**Code** — https://doi.org/10.5281/zenodo.24907405
