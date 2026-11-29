"""Mark QC genes in an AnnData object for scanpy."""

from __future__ import annotations

import os
import re
import warnings
from collections.abc import Iterable, Mapping
from typing import Any

import pandas as pd

from ._data import data_dir
from ._load import load, select

# The column names of the scanpy tutorials.
COLUMNS = {
    "mito": "mt",
    "ribosomal": "ribo",
    "hemoglobin": "hb",
    "mito_ribosomal": "mito_ribo",
}
# Ensembl IDs with a version, such as ENSG00000198888.2.
VERSION = re.compile(r"^(ENS[A-Z]*G[0-9]+)\.[0-9]+$")


def strip_versions(ids: pd.Index) -> pd.Index:
    """Remove the version from Ensembl gene IDs."""
    return ids.str.replace(VERSION, r"\1", regex=True)


def annotate(
    adata: Any,
    genome: str,
    source: str | None = None,
    categories: Iterable[str] | None = None,
    *,
    pseudogenes: bool = True,
    biotypes: Iterable[str] | None = None,
    columns: Mapping[str, str] | None = None,
    key: str | None = None,
    by: str | None = None,
    path: str | os.PathLike | None = None,
) -> dict[str, int]:
    """Add a boolean column to adata.var for each QC category.

    The columns default to mt, ribo, hb, and mito_ribo. They fit
    scanpy.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"]).
    columns maps a category to another column name. genome, source,
    categories, pseudogenes, biotypes, and path work as in load().

    The genes of adata come from adata.var_names. key names a column of
    adata.var to use instead. by is gene_id or Name. It says which field
    of the lists to match. Without it the field that matches more genes
    wins. Matching on Name warns, because symbols are not unique.
    Ensembl versions such as .2 are ignored.

    Return the number of genes marked in each column.
    """
    root = data_dir(path)
    bundle, wanted = select(genome, source, categories, root)
    genes = load(
        bundle,
        categories=wanted,
        pseudogenes=pseudogenes,
        biotypes=biotypes,
        path=root,
    )
    names = {**COLUMNS, **(columns or {})}
    # Some genes have no Name. An empty value must not match.
    genes = genes.replace({"gene_id": {"": None}, "Name": {"": None}})
    ids = pd.Index(adata.var_names if key is None else adata.var[key], dtype=str)
    ids = strip_versions(ids)

    if by is None:
        hits = {field: ids.isin(genes[field]).sum() for field in ("gene_id", "Name")}
        by = max(hits, key=hits.get)
    elif by not in ("gene_id", "Name"):
        raise ValueError(f"by must be gene_id or Name, not {by!r}")
    if by == "Name":
        warnings.warn(
            "Matching genes by symbol. Symbols can be ambiguous. "
            "Pass key with a gene ID column to match by ID.",
            stacklevel=2,
        )

    counts = {}
    for category in wanted:
        column = names.get(category, category)
        marked = ids.isin(genes.loc[genes["category"] == category, by])
        adata.var[column] = marked
        counts[column] = int(marked.sum())
        if not counts[column]:
            warnings.warn(f"No gene of adata is in the {category} list.", stacklevel=2)
    return counts
