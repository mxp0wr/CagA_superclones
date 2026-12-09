# CagA_superclones

Single-cell 5' gene-expression and paired TCR (VDJ) sequencing analysis (10x Genomics
Chromium) for the manuscript *Dissemination of CagA-specific CD8+ T cells from the stomach
to the gut mucosa promotes H. pylori-associated colorectal carcinogenesis*
(Engelsberger, Koch et al.).

## Repository layout

The repository is organised by cohort:

- **`primary_cohort/`** — 12 weeks post-infection
- **`secondary_cohort/`** — 4, 12 and 24 weeks post-infection

Each cohort folder contains:

```
<cohort>/
├── preprocessing/   CellRanger outputs -> QC, normalisation, clustering,
│                    cell-type annotation -> annotated .h5ad
└── downstream/      UMAPs, clonotype analyses, signature scores, bystander analyses
```

The pipeline runs `preprocessing` -> `downstream`. The annotated `.h5ad` produced by
preprocessing is the input to the downstream notebook and is deposited at GEO
(see `data/README.md`).

Supporting folders:

| Folder | Contents |
|---|---|
| `data/` | Where the data goes (the data itself is not in this repository) |
| `metadata/` | Sample metadata and cell-hashing matrices |
| `environments/` | Conda environment specifications |
| `tcr_from_10x/` | Supplementary stand-alone script: clonotype-resolved TCR variable-region sequences from 10x V(D)J data |

## Data availability

Raw (FASTQ), processed (CellRanger matrices, TCR contig/clonotype files) and the final
annotated `.h5ad` objects are deposited at NCBI GEO under accession
**[GSE358463](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358463)**.
See `data/README.md` for the mapping between GEO samples and the folder names used here.

## Environments

Each contribution has its own environment in `environments/`:

| File | Used for | Key versions |
|---|---|---|
| `environment_preprocessing_LH.yml` | Preprocessing, QC, annotation (both cohorts) | Python 3.13, scanpy, scirpy, CellTypist |
| `environment_downstream_MK.yml` | Primary cohort downstream analysis | Python 3.13.2, scanpy 1.11.1, scirpy 0.22.0 |
| `environment_downstream_VE.yml` | Secondary cohort downstream analysis | Python 3.10.20, scanpy 1.11.5, anndata 0.11.4 |
| `requirements_downstream_VE.txt` | pip fallback for the above | — |

Recreate an environment with:

```bash
conda env create -f environments/<file>.yml
```

## Author contributions

|Author| Contribution | Folders |
|---|---|---|
|L.Hafner| Preprocessing, QC, cell-type annotation (both cohorts) | `*/preprocessing/` |
|M.R.A.Koch| Primary cohort downstream analysis and figures & TCR Extraction | `primary_cohort/downstream/` `tcr_from_10x/` |
|V.Engelsberger| Secondary cohort downstream analysis and figures | `secondary_cohort/downstream/` |

See `CITATION.cff` for authors and affiliations.

## Citation

If you find this code useful, please cite both:

**Manuscript** — Engelsberger V\*, Koch MRA\*, Hafner L, et al. Dissemination of
CagA-specific CD8+ T cells from the stomach to the gut mucosa promotes *H. pylori*-associated
colorectal carcinogenesis. *bioRxiv* (2026). https://doi.org/10.64898/2026.12.03.768610

**Code** — https://doi.org/10.5281/zenodo.24907405

`CITATION.cff` in this folder holds the same information in machine-readable form.

## License

MIT License — see `LICENSE`.
