# Primary cohort — downstream analysis (Figure 3)

Single-cell T cell receptor and transcriptome analysis for Figure 3 of the manuscript.
T cells were sorted from the stomach, small intestine, colon, Peyer's patches and mesenteric
lymph nodes of four *H. pylori*-infected mice, with four mice hashtag-pooled into one 10x
reaction per organ.

The analysis starts from the annotated AnnData object `03_celltypist.h5ad` produced by
`../preprocessing/` and reproduces every figure panel and exported table of the murine
figures. The object is deposited at GEO under accession
**[GSE358463](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358463)**;
see `data/README.md`.

## Files

| File | Description |
|---|---|
| `primary_cohort_downstream.ipynb` | The analysis, top to bottom, with each figure placed after the analysis it comes from |
| `primary_cohort_downstream.html` | Read-only HTML export of the notebook, including all figures |
| `clone_tables.py` | Clone-level tidy tables (`tcr_obs`, `clone_summary`, `clone_freq`, `compartment_stats`, `rarefy`, `track_clones`, `correct_hashtag_spillover`) |
| `figdefs.py` | Subtype annotation, marker panels, the super-clone definition, the re-expressed/CagA TCR table and the pre-specified gene modules |

## Upstream preprocessing (see `../preprocessing/`)

Exclusion of low-quality events; normalization and log transformation; hashtag-based
demultiplexing into the four donor mice; concatenation of the 10x reactions of the five
organs; addition of sample metadata; Scrublet doublet scoring; V(D)J data attached in AIRR
format; PCA, neighbor graph and UMAP embedding; CellTypist annotation and manual
CD4/CD8/DPT assignment.

## This analysis

- Removal of one low-quality Leiden cluster and of cells stranded in the embedding by the
  UMAP optimization. The embedding itself is deliberately not recomputed, so all panels share
  one set of coordinates.
- TCR quality filtering and clonotype definition across both receptor arms, keeping cells
  with a secondary chain.
- Control for hashtag misassignment by comparing within-mouse and between-mouse clone sharing
  before correcting, then re-assigning each clone to the mouse holding its majority.
- Leiden clustering, within-cluster sub-clustering of the heterogeneous clusters and
  annotation into twelve T cell subtypes.
- Clone-level tidy tables: per clone, per clone x compartment and per compartment, including
  rarefaction to a common depth.
- Clonality per subtype, dissemination of the dominant gastric clones across organs, and
  post-hoc linkage of re-expressed CagA-specific TCRs to the current clonotypes.
- Definition of the gastric super-clones and their re-embedding on their own.
- Differential expression and scoring of seven pre-specified gene modules across four
  populations, tested at mouse level over the four animals.

## How to run

Set the three paths in section 0 of the notebook, place `03_celltypist.h5ad` where `datafile`
points, and run top to bottom. Each panel is written to its own `.svg` and `.png`; there are
no compound figures.

## Environment

`environments/environment_downstream_MK.yml`

```bash
conda env create -f environments/environment_downstream_MK.yml
conda activate caga_downstream_mk
```

Key versions: Python 3.13.2, scanpy 1.11.1, scirpy 0.22.0, anndata 0.11.4, numpy 2.2.5,
scipy 1.15.2, pandas 2.2.3, scikit-learn 1.5.2, leidenalg 0.10.2, CellTypist 1.6.3.
The full dependency list is printed by `sc.logging.print_header()` in the first cell of the
notebook.

## Citation

If you find this code useful, please cite both:

**Manuscript** — Engelsberger V\*, Koch MRA\*, Hafner L, et al. Dissemination of
CagA-specific CD8+ T cells from the stomach to the gut mucosa promotes *H. pylori*-associated
colorectal carcinogenesis. *bioRxiv* (2026). https://doi.org/10.64898/2026.12.03.768610

**Code** — https://doi.org/10.5281/zenodo.24907405
