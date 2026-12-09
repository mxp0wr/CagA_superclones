#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Assemble clonotype-resolved TCR sequences from 10x Genomics V(D)J data.

Purpose
-------
Single-cell analysis tools (scanpy / scirpy) assign every cell barcode to a
*clonotype*, but they keep only a condensed representation of the receptor
(usually the CDR3 amino acid sequence). For downstream work such as TCR
re-expression, cloning or structural modelling, the full nucleotide and amino
acid sequence of the variable region is needed. Those sequences are present in
the per-contig AIRR tables written by Cell Ranger, but they are keyed by cell
barcode and not by clonotype.

This script closes that gap: it walks through every clonotype of an annotation
table, looks up all cell barcodes belonging to that clonotype, retrieves their
receptor contigs from the matching Cell Ranger AIRR table, removes redundant
sequences, and writes one tidy table in which every row is one unique receptor
chain sequence annotated with its clonotype and the clonotype's metadata.

Input
-----
1. ``--clonotypes``: a CSV export of ``adata.obs`` (scanpy) whose index holds
   the cell barcodes and which contains at least a clonotype-ID column. Because
   several 10x reactions are usually concatenated into one AnnData object, the
   index entries are expected to be prefixed with the sample/reaction they came
   from, i.e. ``<sample>_<barcode>`` (for example
   ``1M6M_CD4_M1_AAACCTGAGAAACCAT-1``). That prefix is what links a cell back to
   the AIRR table it originates from. All remaining columns are treated as
   cell-level metadata and are condensed to one value per clonotype (see below).
2. ``--airr-manifest``: a two-column CSV (``sample,airr_path``) listing one
   ``outs/airr_rearrangement.tsv`` per 10x V(D)J reaction. The ``sample`` values
   must be exactly the prefixes used in the clonotype table's index.

Output
------
1. The main table (``--out``), one row per unique receptor chain and clonotype:
      ``clone_id``    clonotype ID the sequence belongs to
      ``Constant``    constant-region call (``c_call``); for mouse/human TCR
                      this identifies the chain: ``TRAC`` = alpha,
                      ``TRBC1``/``TRBC2`` = beta
      ``CDR3_nt``     junction nucleotide sequence (``junction``)
      ``CDR3_aa``     junction amino acid sequence (``junction_aa``)
      ``fullVar_nt``  contig nucleotides from the start of the V gene alignment
                      to the end of the J gene alignment, i.e. the rearranged
                      variable region (V-J for alpha, V-D-J for beta)
      ``fullVar_aa``  amino acid sequence of the contig as reported by Cell
                      Ranger (``sequence_aa``) -- note that this is the full
                      contig translation and is therefore *not* a strict
                      translation of ``fullVar_nt``
      plus one column per column of the clonotype table, and ``public_clone``.
2. ``*_missing_barcodes.csv``: barcodes of the clonotype table that are not
   present in any of the supplied AIRR tables (cells with gene-expression but
   without a recovered receptor contig).
3. ``*_clones_without_sequence.csv``: clonotypes for which not a single
   sequence could be retrieved.

How clonotype metadata is condensed
-----------------------------------
A clonotype spans many cells, so each metadata column is reduced to its most
frequent value across the cells of that clonotype (a simple majority vote;
missing values take part in the vote). The mouse column is treated separately:
if a clonotype is observed in more than one mouse it is labelled ``public`` and
all contributing mice are listed, otherwise it is labelled ``private``.

Usage
-----
    python tcr_from_10x.py \
        --clonotypes  obs_export.csv \
        --airr-manifest airr_manifest.csv \
        --out         clone_TCR_sequences.csv

Dependencies: Python >= 3.8 and pandas.
"""

from __future__ import annotations

import argparse
import logging
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import pandas as pd

LOGGER = logging.getLogger("tcr_from_10x")

# ---------------------------------------------------------------------------
# Column names of the AIRR Rearrangement schema as written by Cell Ranger
# (``outs/airr_rearrangement.tsv``).
# ---------------------------------------------------------------------------
COL_CELL_ID = "cell_id"
COL_SEQUENCE = "sequence"
COL_SEQUENCE_AA = "sequence_aa"
COL_JUNCTION_NT = "junction"
COL_JUNCTION_AA = "junction_aa"
COL_C_CALL = "c_call"
COL_V_START = "v_sequence_start"
COL_J_END = "j_sequence_end"

REQUIRED_AIRR_COLUMNS: Tuple[str, ...] = (
    COL_CELL_ID,
    COL_SEQUENCE,
    COL_SEQUENCE_AA,
    COL_JUNCTION_NT,
    COL_JUNCTION_AA,
    COL_C_CALL,
    COL_V_START,
    COL_J_END,
)

# Sequence columns of the output table, in output order.
SEQUENCE_FIELDS: Tuple[str, ...] = (
    "Constant",
    "CDR3_nt",
    "CDR3_aa",
    "fullVar_nt",
    "fullVar_aa",
)


# ---------------------------------------------------------------------------
# Loading of the input files
# ---------------------------------------------------------------------------
def read_airr_manifest(manifest_path: Path) -> Dict[str, Path]:
    """Read the manifest that maps a sample prefix to an AIRR table.

    The manifest is a CSV with the columns ``sample`` and ``airr_path``. Every
    ``sample`` must match the prefix that was added to the cell barcodes when
    the individual 10x reactions were concatenated into one AnnData object.
    Relative paths are resolved relative to the manifest file itself, so a
    manifest can be moved together with the data it describes.
    """
    manifest = pd.read_csv(manifest_path)
    missing = {"sample", "airr_path"} - set(manifest.columns)
    if missing:
        raise ValueError(
            f"{manifest_path}: manifest is missing the column(s) {sorted(missing)}; "
            "expected a CSV with the columns 'sample' and 'airr_path'"
        )

    duplicated = manifest["sample"][manifest["sample"].duplicated()].unique()
    if len(duplicated):
        raise ValueError(
            f"{manifest_path}: sample name(s) listed more than once: {list(duplicated)}"
        )

    paths: Dict[str, Path] = {}
    for sample, airr_path in zip(manifest["sample"], manifest["airr_path"]):
        path = Path(str(airr_path)).expanduser()
        if not path.is_absolute():
            path = (manifest_path.parent / path).resolve()
        paths[str(sample)] = path
    return paths


def load_airr_tables(
    airr_paths: Dict[str, Path],
) -> Dict[str, Dict[str, pd.DataFrame]]:
    """Load every AIRR table and index it by cell barcode.

    Returns a nested lookup ``{sample: {cell_id: contigs_of_that_cell}}``. The
    per-cell grouping is done once here so that the main loop over clonotypes
    can retrieve a cell's contigs by dictionary lookup instead of filtering the
    whole table again for every barcode.
    """
    tables: Dict[str, Dict[str, pd.DataFrame]] = {}
    for sample, path in airr_paths.items():
        if not path.exists():
            raise FileNotFoundError(f"AIRR table for sample '{sample}' not found: {path}")
        airr = pd.read_csv(path, sep="\t")

        missing = [col for col in REQUIRED_AIRR_COLUMNS if col not in airr.columns]
        if missing:
            raise ValueError(f"{path}: AIRR table is missing the column(s) {missing}")

        by_cell = {str(cell_id): rows for cell_id, rows in airr.groupby(COL_CELL_ID)}
        tables[sample] = by_cell
        LOGGER.info(
            "loaded %s: %d contigs for %d cells", sample, len(airr), len(by_cell)
        )
    return tables


# ---------------------------------------------------------------------------
# Barcode handling
# ---------------------------------------------------------------------------
def split_prefixed_barcode(
    prefixed_barcode: str, known_samples: Iterable[str]
) -> Tuple[Optional[str], str]:
    """Split ``<sample>_<barcode>`` into its sample prefix and the barcode.

    The prefix is matched against the known sample names rather than simply cut
    at the last underscore, because both sample names (``1M6M_CD4_M1``) and, in
    principle, barcodes may contain underscores. The longest matching sample
    name wins, which keeps the result unambiguous when one sample name is a
    prefix of another. If no sample matches, ``(None, barcode-after-the-last-
    underscore)`` is returned and the caller reports the barcode as unassigned.
    """
    matches = [
        sample
        for sample in known_samples
        if prefixed_barcode.startswith(f"{sample}_")
    ]
    if matches:
        sample = max(matches, key=len)
        return sample, prefixed_barcode[len(sample) + 1 :]
    return None, prefixed_barcode.rpartition("_")[2]


# ---------------------------------------------------------------------------
# Sequence extraction
# ---------------------------------------------------------------------------
def variable_region_nt(contig: pd.Series) -> Optional[str]:
    """Cut the rearranged variable region out of a contig's nucleotide sequence.

    Cell Ranger reports the full assembled contig, which also contains 5' UTR
    and leader sequence as well as part of the constant region. The alignment
    coordinates ``v_sequence_start`` and ``j_sequence_end`` delimit the
    rearranged variable region; they are 1-based and inclusive in the AIRR
    schema, hence the ``-1`` on the start when slicing the 0-based Python
    string. Contigs without V or J alignment coordinates (incomplete
    rearrangements) yield ``None`` and are skipped.
    """
    start = contig[COL_V_START]
    end = contig[COL_J_END]
    if pd.isna(start) or pd.isna(end):
        return None
    return str(contig[COL_SEQUENCE])[int(start) - 1 : int(end)]


def collect_clone_sequences(
    barcodes: Iterable[str],
    airr_tables: Dict[str, Dict[str, pd.DataFrame]],
    require_constant: bool = False,
) -> Tuple[pd.DataFrame, Dict[str, int], List[str]]:
    """Gather all receptor contigs of the cells of one clonotype.

    Returns the collected sequences as a data frame, a small dictionary of
    counters for the log, and the list of barcodes that could not be found in
    any AIRR table.
    """
    records: List[Dict[str, Optional[str]]] = []
    stats = {
        "cells": 0,
        "cells_without_contig": 0,
        "contigs": 0,
        "contigs_skipped": 0,
    }
    unknown_barcodes: List[str] = []

    for prefixed_barcode in barcodes:
        stats["cells"] += 1
        sample, barcode = split_prefixed_barcode(prefixed_barcode, airr_tables)

        if sample is None:
            # The barcode carries no prefix that matches one of the manifest's
            # samples, so there is no AIRR table to look it up in.
            LOGGER.warning(
                "barcode '%s' has no sample prefix listed in the manifest", prefixed_barcode
            )
            unknown_barcodes.append(prefixed_barcode)
            stats["cells_without_contig"] += 1
            continue

        contigs = airr_tables[sample].get(barcode)
        if contigs is None or contigs.empty:
            # Expected for a fraction of cells: the cell was called in the
            # gene-expression library but no receptor contig was assembled for
            # it in the V(D)J library.
            unknown_barcodes.append(prefixed_barcode)
            stats["cells_without_contig"] += 1
            continue

        for _, contig in contigs.iterrows():
            stats["contigs"] += 1
            if require_constant and pd.isna(contig[COL_C_CALL]):
                # Without a constant-region call the contig is most likely
                # truncated and the chain cannot be assigned to alpha or beta.
                stats["contigs_skipped"] += 1
                continue

            full_var_nt = variable_region_nt(contig)
            if full_var_nt is None:
                stats["contigs_skipped"] += 1
                continue

            records.append(
                {
                    "Constant": contig[COL_C_CALL],
                    "CDR3_nt": contig[COL_JUNCTION_NT],
                    "CDR3_aa": contig[COL_JUNCTION_AA],
                    "fullVar_nt": full_var_nt,
                    "fullVar_aa": contig[COL_SEQUENCE_AA],
                }
            )

    sequences = pd.DataFrame(records, columns=list(SEQUENCE_FIELDS))
    return sequences, stats, unknown_barcodes


# ---------------------------------------------------------------------------
# Clonotype-level metadata
# ---------------------------------------------------------------------------
def majority_annotation(clone_obs: pd.DataFrame) -> Dict[str, object]:
    """Condense the cell-level metadata of one clonotype to one value per column.

    Every column is reduced to its most frequent value across the cells of the
    clonotype. This is a deliberate simplification: metadata that genuinely
    differs between the cells of a clonotype (for example the tissue a cell was
    sorted from) is lost here, and only the dominant value is reported.
    """
    annotation: Dict[str, object] = {}
    for column in clone_obs.columns:
        counts = Counter(clone_obs[column].tolist())
        if not counts:
            continue
        annotation[column] = counts.most_common(1)[0][0]
    return annotation


def mouse_annotation(
    clone_obs: pd.DataFrame, mouse_column: Optional[str]
) -> Dict[str, object]:
    """Label a clonotype as ``public`` or ``private`` with respect to the mice.

    A clonotype found in more than one mouse is called *public*: the same
    receptor arose independently in different animals, which makes it a strong
    candidate for a shared, antigen-driven response. For such clonotypes the
    majority vote of :func:`majority_annotation` would hide the other mice, so
    the mouse column is overwritten with the full list. Missing values (for
    example cells from a sample without a mouse assignment) are ignored.
    """
    if mouse_column is None or mouse_column not in clone_obs.columns:
        return {}

    mice = [
        str(value)
        for value in clone_obs[mouse_column].unique()
        if not pd.isna(value)
    ]
    if len(mice) > 1:
        return {"public_clone": "public", mouse_column: ", ".join(sorted(mice))}
    return {"public_clone": "private"}


# ---------------------------------------------------------------------------
# Main routine
# ---------------------------------------------------------------------------
def build_tcr_table(
    clonotypes: pd.DataFrame,
    airr_tables: Dict[str, Dict[str, pd.DataFrame]],
    clone_column: str,
    mouse_column: Optional[str],
    dedup_column: Optional[str] = "fullVar_nt",
    require_constant: bool = False,
) -> Tuple[pd.DataFrame, pd.DataFrame, List[object]]:
    """Build the clonotype/sequence table.

    Returns the main table, a table of barcodes without a receptor contig, and
    the list of clonotypes for which no sequence at all could be retrieved.
    """
    clone_ids = clonotypes[clone_column].unique().tolist()
    LOGGER.info("%d clonotypes in %s", len(clone_ids), clone_column)

    per_clone_tables: List[pd.DataFrame] = []
    missing_barcodes: List[str] = []
    missing_barcode_clones: List[object] = []
    clones_without_sequence: List[object] = []

    for clone_id in clone_ids:
        clone_obs = clonotypes[clonotypes[clone_column] == clone_id]
        barcodes = clone_obs.index.unique().tolist()

        sequences, stats, unknown = collect_clone_sequences(
            barcodes, airr_tables, require_constant=require_constant
        )
        missing_barcodes.extend(unknown)
        missing_barcode_clones.extend([clone_id] * len(unknown))

        LOGGER.info(
            "clone %s: %d cells, %d without contig, %d contigs (%d skipped)",
            clone_id,
            stats["cells"],
            stats["cells_without_contig"],
            stats["contigs"],
            stats["contigs_skipped"],
        )

        if sequences.empty:
            clones_without_sequence.append(clone_id)
            continue

        # One clonotype is by definition one receptor, so all cells carry the
        # same chains. Collapsing on the variable-region nucleotide sequence
        # therefore reduces the many contigs of a clonotype to its distinct
        # chains (typically one alpha and one beta). Collapse on 'CDR3_nt'
        # instead if sequencing errors in the flanks keep near-identical
        # variable regions apart.
        if dedup_column:
            sequences = sequences.drop_duplicates(subset=dedup_column, keep="first")

        sequences = sequences.copy()
        sequences["clone_id"] = clone_id
        # The clonotype column itself is dropped here because its content is
        # already carried by 'clone_id'.
        metadata = clone_obs.drop(columns=[clone_column])
        for column, value in majority_annotation(metadata).items():
            sequences[column] = value
        for column, value in mouse_annotation(clone_obs, mouse_column).items():
            sequences[column] = value

        per_clone_tables.append(sequences)

    if per_clone_tables:
        tcr_table = pd.concat(per_clone_tables, ignore_index=True)
    else:
        tcr_table = pd.DataFrame(columns=["clone_id", *SEQUENCE_FIELDS])

    # Put the identifying columns first, keep the metadata columns behind them.
    leading = ["clone_id", *SEQUENCE_FIELDS]
    tcr_table = tcr_table[
        leading + [col for col in tcr_table.columns if col not in leading]
    ]

    missing = pd.DataFrame(
        {"barcode": missing_barcodes, "clone_id": missing_barcode_clones}
    )
    return tcr_table, missing, clones_without_sequence


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Assemble clonotype-resolved TCR variable-region sequences from "
            "Cell Ranger AIRR tables and a scanpy clonotype annotation."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--clonotypes",
        required=True,
        type=Path,
        help="CSV export of adata.obs; the index must hold <sample>_<barcode>.",
    )
    parser.add_argument(
        "--airr-manifest",
        required=True,
        type=Path,
        help="CSV with the columns 'sample' and 'airr_path'.",
    )
    parser.add_argument(
        "--out",
        required=True,
        type=Path,
        help="Path of the resulting CSV table.",
    )
    parser.add_argument(
        "--clone-column",
        default="clonotype_exact",
        help="Column of the clonotype table that holds the clonotype ID.",
    )
    parser.add_argument(
        "--mouse-column",
        default="mouse",
        help=(
            "Column that identifies the animal/donor, used for the "
            "public/private annotation. Pass an empty string to skip it."
        ),
    )
    parser.add_argument(
        "--dedup-column",
        default="fullVar_nt",
        choices=[*SEQUENCE_FIELDS, "none"],
        help="Sequence column on which duplicate contigs of a clonotype are collapsed.",
    )
    parser.add_argument(
        "--require-constant",
        action="store_true",
        help="Drop contigs without a constant-region call (c_call).",
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="Only report warnings and errors.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[List[str]] = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.WARNING if args.quiet else logging.INFO,
        format="%(levelname)s %(message)s",
        stream=sys.stderr,
    )

    clonotypes = pd.read_csv(args.clonotypes, index_col=0)
    clonotypes.index = clonotypes.index.astype(str)
    if args.clone_column not in clonotypes.columns:
        raise ValueError(
            f"{args.clonotypes}: no column '{args.clone_column}'; available columns: "
            f"{list(clonotypes.columns)}"
        )
    LOGGER.info("%d annotated cells in %s", len(clonotypes), args.clonotypes)

    airr_tables = load_airr_tables(read_airr_manifest(args.airr_manifest))

    tcr_table, missing, clones_without_sequence = build_tcr_table(
        clonotypes=clonotypes,
        airr_tables=airr_tables,
        clone_column=args.clone_column,
        mouse_column=args.mouse_column or None,
        dedup_column=None if args.dedup_column == "none" else args.dedup_column,
        require_constant=args.require_constant,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    tcr_table.to_csv(args.out, index=False)

    missing_path = args.out.with_name(f"{args.out.stem}_missing_barcodes.csv")
    missing.to_csv(missing_path, index=False)

    failed_path = args.out.with_name(f"{args.out.stem}_clones_without_sequence.csv")
    pd.DataFrame({"clone_id": clones_without_sequence}).to_csv(failed_path, index=False)

    LOGGER.warning(
        "%d sequences for %d clonotypes written to %s",
        len(tcr_table),
        tcr_table["clone_id"].nunique() if len(tcr_table) else 0,
        args.out,
    )
    LOGGER.warning(
        "%d cells without a receptor contig written to %s", len(missing), missing_path
    )
    LOGGER.warning(
        "%d clonotypes without any sequence written to %s",
        len(clones_without_sequence),
        failed_path,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
