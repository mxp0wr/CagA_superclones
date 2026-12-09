# tcr_from_10x — clonotype-resolved TCR variable-region sequences

Supplementary command-line script. Assembles full-length TCR variable-region
sequences, grouped by clonotype, from 10x Genomics V(D)J data.

This script is **not part of the analysis pipeline** of the two cohorts. It is a
stand-alone utility that reads the output of that pipeline; it can be run on any
10x V(D)J dataset and has no dependency on the rest of this repository.

## Role in this study

This script implements the step described in the STAR Methods section
*In silico assembly of scRNA/TCR-seq-derived TCR sequences*. It was used to
recover the complete variable-region sequences of the six gastric super-clone
TCRs, which were then re-expressed in Jurkat triple-parameter reporter cells by
orthotopic TCR replacement and screened against the CagA peptide library
(Figure 3J-3O).

## Purpose

Single-cell analysis tools such as scanpy and scirpy assign cell barcodes to
**clonotypes**, but typically retain only a condensed representation of each
receptor, such as its CDR3 amino acid sequence. Downstream tasks — including TCR
re-expression, cloning, and structural modelling — require the complete
nucleotide and amino acid sequences of the variable region. These sequences are
available in the per-contig AIRR tables produced by Cell Ranger, but those tables
are keyed by cell barcode, not **clonotype**.

`tcr_from_10x.py` closes that gap. For each clonotype, it

1. collects its assigned cell barcodes;
2. retrieves the corresponding receptor contigs from the Cell Ranger AIRR table;
3. extracts the rearranged variable region from each contig;
4. collapses redundant sequences to retain the distinct chains, typically one
   alpha and one beta; and
5. annotates each sequence with the clonotype's metadata.

The output is a single CSV with **one row per unique receptor chain per clonotype**.

## Installation

Python >= 3.8 and pandas are all that is needed — none of the conda environments
in `environments/` are required:

```bash
pip install pandas
```

## Input

### 1. Clonotype table (`--clonotypes`)

A CSV export of `adata.obs`:

```python
adata.obs.to_csv("obs_export.csv")
```

Requirements:

* The **index** holds the cell barcodes. Because several 10x reactions are
  normally concatenated into one AnnData object, the barcodes are expected to
  carry the sample/reaction as a prefix — `<sample>_<barcode>`, for example
  `1M6M_CD4_M1_AAACCTGAGAAACCAT-1`. That prefix is what links a cell back to the
  AIRR table it came from.
* One column holds the clonotype ID (`--clone-column`, default
  `clonotype_exact`).
* All remaining columns are treated as cell-level metadata and are carried over
  to the output, condensed to one value per clonotype.

For this study, the clonotype tables were exported from the annotated objects of
the two cohorts (`03_celltypist.h5ad` and `04_tcr_analysis.h5ad`, both deposited
at GEO; see `data/README.md`).

### 2. AIRR manifest (`--airr-manifest`)

A CSV with the columns `sample` and `airr_path`, listing one
`outs/airr_rearrangement.tsv` per 10x V(D)J reaction. The `sample` values must
match the barcode prefixes of the clonotype table exactly. Relative paths are
resolved relative to the manifest file, so a manifest can travel with the data
it describes. See [`example/airr_manifest.csv`](example/airr_manifest.csv).

```csv
sample,airr_path
1M6M_CD4_M1,cellranger/10X_1_6M/RXN1/outs/airr_rearrangement.tsv
1M6M_CD4_M2,cellranger/10X_1_6M/RXN2/outs/airr_rearrangement.tsv
```

These columns of the AIRR table are used: `cell_id`, `sequence`, `sequence_aa`,
`junction`, `junction_aa`, `c_call`, `v_sequence_start`, `j_sequence_end`.

`airr_rearrangement.tsv` is written by `cellranger vdj` into the `outs/` folder
of each V(D)J reaction. The GEO deposit (see `data/README.md`) provides the
contig annotations of each V(D)J library; if the AIRR table itself is not among
the files you have, re-run `cellranger vdj` on the raw reads to regenerate it.
The mapping from reaction number to the sample prefixes used here is given in
`data/README.md`.

## Usage

```bash
python tcr_from_10x.py --clonotypes obs_export.csv --airr-manifest airr_manifest.csv --out clone_TCR_sequences.csv
```

| Option | Default | Meaning |
| --- | --- | --- |
| `--clonotypes` | required | CSV export of `adata.obs` (barcodes as index). |
| `--airr-manifest` | required | CSV mapping sample prefix to `airr_rearrangement.tsv`. |
| `--out` | required | Path of the resulting CSV. |
| `--clone-column` | `clonotype_exact` | Column holding the clonotype ID. |
| `--mouse-column` | `mouse` | Column identifying the animal/donor, used for the public/private label. Pass `""` to skip. |
| `--dedup-column` | `fullVar_nt` | Sequence column on which duplicate contigs of a clonotype are collapsed; `none` keeps every contig. |
| `--require-constant` | off | Drop contigs without a constant-region call (`c_call`), which are mostly truncated. |
| `--quiet` | off | Report warnings and errors only. |

## Output

### Main table (`--out`)

| Column | Content |
| --- | --- |
| `clone_id` | Clonotype the sequence belongs to. |
| `Constant` | Constant-region call (`c_call`). For mouse and human TCR this identifies the chain: `TRAC` = alpha, `TRBC1`/`TRBC2` = beta. |
| `CDR3_nt` | Junction nucleotide sequence (`junction`). |
| `CDR3_aa` | Junction amino acid sequence (`junction_aa`). |
| `fullVar_nt` | Contig nucleotides from the start of the V gene alignment to the end of the J gene alignment, i.e. the rearranged variable region (V-J for alpha, V-D-J for beta). |
| `fullVar_aa` | Amino acid sequence of the contig as reported by Cell Ranger (`sequence_aa`). |
| *metadata columns* | One column per column of the clonotype table, condensed per clonotype. |
| `public_clone` | `public` if the clonotype occurs in more than one mouse, otherwise `private`. |

Two side reports are written next to the main table:

* `<out>_missing_barcodes.csv` — barcodes of the clonotype table for which no
  receptor contig exists. A certain fraction is expected: these cells were
  called in the gene-expression library but no contig was assembled for them in
  the V(D)J library.
* `<out>_clones_without_sequence.csv` — clonotypes for which not a single
  sequence could be retrieved.

## Things to keep in mind

* **`fullVar_aa` is not a translation of `fullVar_nt`.** `fullVar_nt` is cut
  from `v_sequence_start` to `j_sequence_end`, whereas `fullVar_aa` is taken
  from the AIRR field `sequence_aa`, which Cell Ranger reports for the whole
  contig. Translate `fullVar_nt` yourself if you need the two to correspond
  exactly.
* **Metadata is a majority vote.** Each metadata column is reduced to its most
  frequent value across the cells of a clonotype. Metadata that genuinely
  differs between those cells (for example the tissue a cell was sorted from) is
  therefore not preserved; only the dominant value is reported. The mouse column
  is the exception: for public clonotypes all contributing mice are listed.
* **Collapsing on `fullVar_nt`** assumes that the cells of a clonotype carry
  identical variable regions. If sequencing errors or differing contig lengths
  keep near-identical chains apart, collapse on `CDR3_nt` instead
  (`--dedup-column CDR3_nt`).
* **The same 10x barcode occurs in several reactions.** This is normal — the
  barcode whitelist is reused — and is the reason the sample prefix decides
  which AIRR table a cell is looked up in.
* **Incomplete rearrangements are skipped.** Contigs without
  `v_sequence_start`/`j_sequence_end` have no defined variable region and are
  not written out; the counts appear in the log.

## Citation

If you use this code, please cite both:

**Manuscript** — Engelsberger V\*, Koch MRA\*, Hafner L, et al. Dissemination of
CagA-specific CD8+ T cells from the stomach to the gut mucosa promotes *H. pylori*-associated
colorectal carcinogenesis. *bioRxiv* (2026). https://doi.org/10.64898/2026.12.03.768610

**Code** — https://doi.org/10.5281/zenodo.24907405
