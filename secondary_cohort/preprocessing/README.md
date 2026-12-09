# Secondary cohort — preprocessing, QC and annotation

Notebooks for the secondary cohort (4, 12 and 24 weeks post-infection). The cohort was
sequenced in two runs: `3M` (12 weeks) and `1M6M` (4 and 24 weeks). The notebooks start from
the CellRanger outputs (CellRanger itself is not part of this repository) and end with
`04_tcr_analysis.h5ad`, the input for
`../downstream/secondary_cohort_downstream.ipynb`.

## Run order

Run every notebook from its own folder. The paths inside the notebooks are written
relative to the notebook's own folder and resolve to `data/` and `output/` at the
repository root.
Data is read from and written to `data/secondary_cohort/`, figures go to
`output/secondary_cohort/`.

| # | Notebook | What it does | Writes (in `data/secondary_cohort/`) |
|---|----------|--------------|--------------------------------------|
| 1 | `3M/01_create_anndata.ipynb`, `1M6M/01_create_anndata.ipynb` | Read the CellRanger matrices (GEX + HTO) of the 8 reactions per run | `{3M,1M6M}/raw_h5ad/*.h5ad` |
| 2 | `3M/02_demultiplexing.ipynb`, `1M6M/02_demultiplexing.ipynb` | Call hashtags with per-reaction cutoffs (`hto_expr_thresholds.json`) and map hashtag combinations to samples using the hashtag matrix | `{3M,1M6M}/demultiplexed/gene_expression.h5ad`, `hto_counts.h5ad` |
| 3 | `01_add_tcr_data.ipynb` | Merge both runs and add the TCR (VDJ) contigs with scirpy | `01_raw.h5ad` |
| 4 | `02_preprocessing.ipynb` | Split sample labels into timepoint / group / organ / mouse, exclude mice `3M_D_1` and `6M_D_3`, QC filtering, Scrublet doublet detection, normalisation, PCA, UMAP | `02_preprocessed.h5ad` |
| 5 | `03_celltypist.ipynb` | CellTypist (`Adult_Mouse_Gut.pkl`, model v2) plus marker-based manual annotation, keep T cells only, mark multimer+ cells from the sort design | `03_celltypist.h5ad` |
| 6 | `04_tcr_analysis.ipynb` | TCR chain QC, clonotype definition, label every cell of a clonotype with >= 4 multimer+ cells as CagA-specific | `04_tcr_analysis.h5ad` |

## Inputs

CellRanger outputs, placed as described in `data/README.md`, which also maps the reactions
of both runs to their GEO accessions.

Also needed:

- `metadata/hashtag_matrices/3M_hashtag_matrix.xlsx` and `1M6M_hashtag_matrix_5.xlsx`:
  which hashtag combination belongs to which sample in each reaction.
- `3M/hto_expr_thresholds.json`, `1M6M/hto_expr_thresholds.json`: hashtag cutoffs per reaction.
- The CellTypist model, which `03_celltypist.ipynb` downloads. The published results used
  `Adult_Mouse_Gut.pkl` version v2.

Create the intermediate folders once before the first run (from the repository root):

```bash
mkdir -p data/secondary_cohort/{3M,1M6M}/{raw_h5ad,demultiplexed}
mkdir -p output/secondary_cohort
```

## Environment

`environments/environment_preprocessing_LH.yml`

## Citation

If you find this code useful, please cite both:

**Manuscript** — Engelsberger V\*, Koch MRA\*, Hafner L, et al. Dissemination of
CagA-specific CD8+ T cells from the stomach to the gut mucosa promotes *H. pylori*-associated
colorectal carcinogenesis. *bioRxiv* (2026). https://doi.org/10.64898/2026.12.03.768610

**Code** — https://doi.org/10.5281/zenodo.24907405
