from types import SimpleNamespace

import anndata
import numpy as np
import pandas as pd
import pytest
import scanpy as sc

import scqcsets

REFSEQ = "GCF_000001405.40__RefSeq-RS_2026_11"


def fake(names, **var):
    """Return an object with the var and var_names of an AnnData."""
    index = pd.Index(names)
    return SimpleNamespace(var=pd.DataFrame(var, index=index), var_names=index)


def test_marks_gene_ids(data):
    adata = fake(["4535", "3043", "9999"])
    counts = scqcsets.annotate(adata, REFSEQ, path=data)
    assert counts == {"mt": 1, "hb": 1}
    assert list(adata.var["mt"]) == [True, False, False]
    assert list(adata.var["hb"]) == [False, True, False]


def test_symbols_warn(data):
    adata = fake(["ND1", "HBB", "GAPDH"])
    with pytest.warns(UserWarning, match="symbol"):
        counts = scqcsets.annotate(adata, REFSEQ, path=data)
    assert counts == {"mt": 1, "hb": 1}


def test_key_with_ensembl_versions(data):
    adata = fake(
        ["MT-ND1", "MT-RNR2", "X"],
        gene_ids=["ENSG00000198888.2", "ENSG00000210082", "ENSG1"],
    )
    counts = scqcsets.annotate(adata, "hg38", "Ensembl", key="gene_ids", path=data)
    assert counts == {"mt": 2}


def test_columns_and_by(data):
    adata = fake(["ND1", "4535"])
    counts = scqcsets.annotate(
        adata,
        REFSEQ,
        categories=["mito"],
        columns={"mito": "MT"},
        by="gene_id",
        path=data,
    )
    assert counts == {"MT": 1}
    assert list(adata.var["MT"]) == [False, True]


def test_empty_names_do_not_match(data):
    adata = fake(["", "HBB"])
    with pytest.warns(UserWarning):
        scqcsets.annotate(
            adata, REFSEQ, categories=["hemoglobin"], by="Name", path=data
        )
    assert list(adata.var["hb"]) == [False, True]


def test_filtered_category_keeps_its_column(data):
    adata = fake(["4535"])
    with pytest.warns(UserWarning, match="list"):
        counts = scqcsets.annotate(adata, REFSEQ, biotypes=["rRNA"], path=data)
    assert counts == {"mt": 0, "hb": 0}
    assert list(adata.var.columns) == ["mt", "hb"]


def test_bad_by(data):
    with pytest.raises(ValueError, match="gene_id or Name"):
        scqcsets.annotate(fake(["1"]), REFSEQ, by="symbol", path=data)


def test_scanpy_qc_metrics(data):
    counts = np.array([[1, 3, 6], [0, 2, 8]], dtype=np.float32)
    adata = anndata.AnnData(counts, var=pd.DataFrame(index=["4535", "3043", "7"]))
    scqcsets.annotate(adata, REFSEQ, path=data)
    # percent_top must stay below the number of genes.
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt", "hb"], percent_top=None, out=False, log1p=True
    )
    assert list(adata.obs["pct_counts_mt"]) == pytest.approx([10.0, 0.0])
    assert list(adata.obs["pct_counts_hb"]) == pytest.approx([30.0, 20.0])
