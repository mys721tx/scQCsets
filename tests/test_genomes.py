"""Check annotate() against hardcoded genes of every genome.

tests/data/genomes.tsv holds good and bad genes for each bundle of the
pinned release. Good genes are list members. They cover named and
unnamed genes, pseudogenes, and biotypes other than protein_coding. Bad
genes come from the same annotation but are in no list. Many look like
QC genes, such as RPL9P14, rps6ka1, and the plastid rps19 of Arabidopsis.
The categories column names the lists a good gene belongs to.

The test reads the lists of the pinned release. It skips when the release
cannot be read.
"""

import warnings
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest
import scanpy as sc

import scqcsets
from scqcsets._annotate import COLUMNS

GENES = pd.read_csv(
    Path(__file__).parent / "data" / "genomes.tsv",
    sep="\t",
    dtype=str,
    keep_default_na=False,
)

REASON = ""
try:
    CATEGORIES = scqcsets.genomes().set_index("bundle")["categories"].to_dict()
except OSError as error:
    CATEGORIES = {}
    REASON = f"the data release is unavailable: {error}"

pytestmark = pytest.mark.skipif(not CATEGORIES, reason=REASON)
BUNDLES = sorted(GENES["bundle"].unique())


def rows(bundle):
    return GENES[GENES["bundle"] == bundle].reset_index(drop=True)


def expected(table, bundle):
    """Return the expected column of each category of a bundle."""
    member = table["categories"].str.split(",")
    return {
        COLUMNS[category]: member.apply(lambda found, c=category: c in found).to_numpy()
        for category in CATEGORIES[bundle]
    }


def adata_of(table, names):
    counts = np.add.outer(np.arange(1, 6), np.arange(len(table)) % 7 + 1)
    var = pd.DataFrame({"gene_ids": table["gene_id"].to_numpy()}, index=names)
    # Symbols repeat in some annotations. The tests make them unique.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Variable names are not unique")
        return anndata.AnnData(counts.astype(np.float32), var=var)


def check(adata, wanted):
    for column, mask in wanted.items():
        assert np.array_equal(adata.var[column].to_numpy(), mask), column


def test_every_bundle_has_genes():
    assert BUNDLES == sorted(CATEGORIES)
    for bundle in BUNDLES:
        table = rows(bundle)
        assert (table["categories"] != "").any()
        assert (table["categories"] == "").any()


@pytest.mark.parametrize("bundle", BUNDLES)
def test_gene_ids(bundle):
    table = rows(bundle)
    adata = adata_of(table, table["gene_id"].to_numpy())
    scqcsets.annotate(adata, bundle)
    check(adata, expected(table, bundle))


@pytest.mark.parametrize("bundle", BUNDLES)
def test_versioned_ensembl_ids(bundle):
    table = rows(bundle)
    ids = table["gene_id"].where(~table["gene_id"].str.match(r"ENS[A-Z]*G\d+$"))
    ids = ids.fillna(table["gene_id"] + ".7")
    adata = adata_of(table, ids.to_numpy())
    scqcsets.annotate(adata, bundle)
    check(adata, expected(table, bundle))


@pytest.mark.parametrize("bundle", BUNDLES)
def test_tenx_layout(bundle):
    """Symbols as var_names and IDs in gene_ids, as Cell Ranger writes them."""
    table = rows(bundle)
    names = table["Name"].where(table["Name"] != "", table["gene_id"])
    adata = adata_of(table, names.to_numpy())
    adata.var_names_make_unique()
    scqcsets.annotate(adata, bundle, key="gene_ids")
    check(adata, expected(table, bundle))


@pytest.mark.parametrize("bundle", BUNDLES)
def test_symbols(bundle):
    table = rows(bundle)
    names = table["Name"].where(table["Name"] != "", table["gene_id"])
    adata = adata_of(table, names.to_numpy())
    adata.var_names_make_unique()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        scqcsets.annotate(adata, bundle, by="Name")
    kept = (adata.var_names == table["Name"].to_numpy()) & (table["Name"] != "")
    for column, mask in expected(table, bundle).items():
        marked = adata.var[column].to_numpy()
        assert (marked[kept & mask]).all(), column
        assert not marked[(table["categories"] == "").to_numpy()].any(), column


@pytest.mark.parametrize("bundle", BUNDLES)
def test_pseudogene_filter(bundle):
    table = rows(bundle)
    adata = adata_of(table, table["gene_id"].to_numpy())
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        scqcsets.annotate(adata, bundle, pseudogenes=False)
    pseudo = table["biotype"].str.contains("pseudogene").to_numpy()
    wanted = {
        column: mask & ~pseudo for column, mask in expected(table, bundle).items()
    }
    check(adata, wanted)


@pytest.mark.parametrize("bundle", BUNDLES)
def test_qc_metrics(bundle):
    table = rows(bundle)
    adata = adata_of(table, table["gene_id"].to_numpy())
    scqcsets.annotate(adata, bundle)
    wanted = expected(table, bundle)
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=list(wanted), percent_top=None, out=False, log1p=True
    )
    total = adata.X.sum(axis=1)
    for column, mask in wanted.items():
        share = adata.X[:, mask].sum(axis=1) / total * 100
        assert adata.obs[f"pct_counts_{column}"].to_numpy() == pytest.approx(share)
