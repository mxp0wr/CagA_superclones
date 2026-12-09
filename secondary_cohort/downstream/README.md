# Secondary cohort — downstream analysis (Figures 4–6)

Jupyter notebook for the downstream analysis of the secondary cohort (4, 12 and 24 weeks) of the accompanying manuscript. The notebook starts from the processed and annotated AnnData object (QC and cell-type annotation were done in preprocessing, see `../preprocessing/`) and produces the figures and tables for CagA-specific and unspecific T cells across tissues, groups and time points.

## Files

| File | Description |
|---|---|
| `secondary_cohort_downstream.ipynb` | Analysis notebook with stored outputs |
| `secondary_cohort_downstream.html` | Read-only HTML export of the notebook, including all figures |
| `README.md` | This file |

## Requirements

- Python 3.10 with scanpy 1.11.5 and anndata 0.11.4. The complete package list is in `environments/environment_downstream_VE.yml`.
- Create the environment and register the kernel:
  ```bash
  conda env create -f environments/environment_downstream_VE.yml
  conda activate sc_tcr
  python -m ipykernel install --user --name sc_tcr --display-name "Python (sc_tcr)"
  ```

## Data

The input is the processed AnnData object of the secondary cohort (47,993 cells x 22,110 genes), deposited at NCBI GEO under accession **[GSE358463](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358463)** as `04_tcr_analysis.h5ad` (see `data/README.md`). Download the `.h5ad` file and either place it next to the notebook or change `DATA_FILE` in section 1.

`adata.X` holds log-normalised expression; the layers `counts` and `lognorm` are available and `.raw` is not used (`use_raw=False` throughout).

## How to run

1. Open the notebook with the `sc_tcr` kernel.
2. Check `DATA_FILE` and `OUTDIR` in section 1 (`OUTDIR` defaults to `output/` and is created automatically).
3. Run all cells from top to bottom (*Kernel > Restart & Run All*). The cells depend on each other, so the order matters.

The stored outputs were generated in one top-to-bottom run (*Restart & Run All*, kernel `sc_tcr`). Section 13.1 clusters the GUT subset anew (`RECOMPUTE = True`) and writes `output/GUT_v2_clustered.h5ad`. Random seeds are fixed (`random_state=0`; fixed seeds for plot jitter), and repeated runs gave identical cluster sizes. Set `RECOMPUTE = False` to load an existing `GUT_v2_clustered.h5ad` from `OUTDIR` instead.

## Metadata key

| Column | Values |
|---|---|
| `group` | U = uninfected, I = PMSS1, A = PMSS1 + antibiotics, D = PMSS1ΔCagA |
| `timepoint` | 1M = 4 weeks, 3M = 12 weeks, 6M = 24 weeks |
| `organ` | STO stomach, INT intestine, COL colon, GLN gastric lymph nodes, MLN mesenteric lymph nodes, PP Peyer's patches, BLO blood, SPL spleen. GUT = INT + COL |
| `celltype` | CD8, CD4, DPT (double-positive T cells) |
| `CagA-spec.` | `CagA-spec.` or `unspec.` (cell-level label, see section 3-6) |

## Notebook structure

| Section | Content |
|---|---|
| 1 | Load packages and data |
| 2-6 | CagA-specific clone labels: look-up of 21 curated clones, clone-level labelling, clones with cells in group D, relabelling of group-D cells |
| 7-9 | UMAP overview of all data, tissues (STO, INT, COL) and secondary lymphoid organs and circulation |
| 10 | Shared clonotypes between stomach and gut |
| 11 | CagA-specific versus unspecific CD8+ T cells across organs, 1 month |
| 12 | Activation score of CagA-specific versus unspecific CD8+ T cells in GUT, PP and MLN |
| 13 | GUT only: Leiden clustering and CD8 sub-clustering, cell-type annotation, UMAP, composition across groups |
| 14 | UMAPs of the GUT subset and marker dotplot per Leiden cluster |
| 15 | Homing markers in tissues and circulation |
| 16 | CD8+ T cells in GUT: group I versus D and I versus A |

## Definitions and analysis notes

- **CagA-specific clone**: a clone with at least one cell labelled `CagA-spec.`. Labels are applied to all cells of a clone (section 4). `CagA-spec.` is restricted to groups I and A; cells of group D that belong to a CagA-specific clone are set to `unspec.` (section 6).
- **Clonotype IDs** (`adata.obs["clonotype"]`) are specific to the input file. The curated clone list in sections 2 and 4 refers to the IDs of this file and must not be transferred to other versions of the clonotype table.
- **GUT** is the union of intestine (INT) and colon (COL).
- **Clustering** (section 13.1): 15 neighbours, UMAP (`min_dist=0.5`), Leiden (scanpy default backend, `leidenalg` 0.11.0) at resolution 0.5 for the GUT subset and 0.6 for its CD8 T cells. The input file also contains a `leiden` column from preprocessing; it is replaced in the GUT object by the new clustering.
- **Signature scores** are calculated with `scanpy.tl.score_genes` on log-normalised expression. Genes that are not part of the dataset (for example `Znf683`) are skipped and listed in the cell output.
- **Dotplots** show the fraction of expressing cells (dot size) and mean log-normalised expression (colour); expression is scaled per gene (`standard_scale="var"`), except for `CD8_markers_dotplot_byLeiden_ABSOLUTE`, which shows absolute mean log-normalised expression.
- **Statistics**: p-values and significance stars are calculated on single cells (Mann-Whitney U, Kruskal-Wallis, Wilcoxon rank-sum) and are descriptive annotations. Mice are the biological replicates.

## Output files

All files are written to `output/` (figures as `.png`, `.pdf` and `.svg` unless stated otherwise).

| Section | Files |
|---|---|
| 5 | `CagAspec_clones_in_D.csv`<br>`CagAspec_clones_in_D.{png,pdf,svg}` |
| 7 | `UMAP_all_data.pdf`<br>`UMAP_all_data.jpg` |
| 8 | `UMAP_tissue_STO_INT_COL.pdf`<br>`UMAP_tissue_STO_INT_COL.jpg`<br>`UMAP_tissue_CagA_by_timepoint_organ.pdf`<br>`UMAP_tissue_CagA_by_timepoint_organ.jpg`<br>`UMAP_tissue_CagA_by_timepoint_organ.svg` |
| 9 | `UMAP_circulation_BLO_SPL_GLN_MLN_PP.pdf`<br>`UMAP_circulation_BLO_SPL_GLN_MLN_PP.jpg`<br>`UMAP_circulation_CagA_by_timepoint_organ.pdf`<br>`UMAP_circulation_CagA_by_timepoint_organ.jpg`<br>`UMAP_circulation_CagA_by_timepoint_organ.svg` |
| 10 | `TCR_strip_STOvsGUT_CD8_overall.{png,pdf,svg}`<br>`TCR_strip_STOvsGUT_CD8_groups.{png,pdf,svg}` |
| 11 | `umap_CagAspec_allComp_{tp}.{png,pdf,svg}`<br>`boxrow_allComp_CagAspec_vs_{REF}_{TP}_grp{GRP}.{png,pdf,svg}`<br>`boxrow_allComp_CagAspec_vs_{REF}_{TP}_grp{GRP}_data.csv`<br>`dotplot_allMarkers_allComp_{TP}_grp{GRP}.{png,pdf,svg}` |
| 12 | `activation_CagAvsUnspec_GUT_PP_MLN_stats.csv`<br>`activation_CagAvsUnspec_GUT_PP_MLN.{png,pdf,svg}`<br>`dotplot_activationGenes_GUT_PP_MLN.{png,pdf,svg}` |
| 13.1 | `GUT_v2_clustered.h5ad`<br>`GUT_v2_CD8_markers_dotplot.png`<br>`CD8_rankgenes_top10_perCluster.csv`<br>`CD8_markers_dotplot_byLeiden_ABSOLUTE.{png,pdf,svg}`<br>`CD8_signatureScores_perCluster.csv`<br>`GUT_CD8_markers_dotplot_byLeiden_grouped.{png,pdf,svg}` |
| 13.2 | `UMAP_GUT_celltype_final_annot.{png,pdf,svg}` |
| 13.3 | `GUT_CD8composition_6M_IAD_qual.{png,pdf,svg}` |
| 14 | `UMAP_GUT_leiden.{png,pdf,svg}`<br>`UMAP_GUT_celltype_final.{png,pdf,svg}`<br>`UMAP_GUT_organ.{png,pdf,svg}`<br>`UMAP_GUT_group.{png,pdf,svg}`<br>`UMAP_GUT_timepoint.{png,pdf,svg}`<br>`UMAP_GUT_CD8_subtypes.{png,pdf,svg}`<br>`UMAP_GUT_CD8_CagAspec_overlay.{png,pdf,svg}`<br>`UMAP_GUT_leiden_allcells.{png,pdf,svg}`<br>`GUT_markers_dotplot_byLeiden_annotated.{png,pdf,svg}` |
| 15 | `homing_CagA_CD8_4x3.{png,pdf,svg}`<br>`homing_CagA_CD8_4x3_significance.csv` |
| 16.1 | `volcano_{tp}_pmss1-wt_vs_pmss1-dcaga.png`<br>`volcano_{tp}_pmss1-wt_vs_pmss1-dcaga.pdf`<br>`results_{tp}_pmss1-wt_vs_pmss1-dcaga.csv`<br>`scores_gutCD8_I_vs_D_{tp}.{png,pdf,svg}`<br>`scores_gutCD8_I_vs_D_{tp}_stats.csv`<br>`dotplot_markergenes_D_vs_I_{tp}.{png,pdf,svg}` |
| 16.2 | `scores_gutCD8_I_overTime_perCell_{tag}.{png,pdf,svg}`<br>`scores_gutCD8_I_overTime_perCell_{tag}_kruskal.csv`<br>`scores_gutCD8_I_overTime_perCell_{tag}_posthoc.csv`<br>`scores_gutCD8_I_overTime_perCell_{tag}_values.csv` |
| 16.3 | `scores_gutCD8_I_vs_A_{tp}.{png,pdf,svg}`<br>`scores_gutCD8_I_vs_A_{tp}_stats.csv`<br>`dotplot_markergenes_I_vs_A_{tp}.{png,pdf,svg}` |

## Citation

If you use this code, please cite both:

**Manuscript** — Engelsberger V\*, Koch MRA\*, Hafner L, et al. Dissemination of
CagA-specific CD8+ T cells from the stomach to the gut mucosa promotes *H. pylori*-associated
colorectal carcinogenesis. *bioRxiv* (2026). https://doi.org/10.64898/2026.12.03.768610

**Code** — https://doi.org/10.5281/zenodo.24907405

The code is released under the MIT license; see `LICENSE` and `CITATION.cff` in the
repository root.
