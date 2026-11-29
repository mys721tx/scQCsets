import pytest

import scqcsets

REFSEQ = "GCF_000001405.40__RefSeq-RS_2026_11"
ENSEMBL = "GCA_000001405.29__Ensembl-116"


def test_genomes_lists_bundles(data):
    table = scqcsets.genomes(data)
    assert sorted(table["bundle"]) == sorted([REFSEQ, ENSEMBL])
    releases = dict(zip(table["bundle"], table["release"], strict=True))
    assert releases[ENSEMBL] == "116"


def test_load_by_bundle_id(data):
    genes = scqcsets.load(REFSEQ, path=data)
    assert list(genes.columns) == ["gene_id", "Name", "biotype", "category"]
    assert len(genes) == 6
    assert set(genes["category"]) == {"mito", "hemoglobin"}


def test_gene_ids_stay_strings(data):
    genes = scqcsets.load(REFSEQ, categories=["mito"], path=data)
    assert list(genes["gene_id"]) == ["4535", "4549"]


@pytest.mark.parametrize("genome", ["GRCh38", "grch38.p14", "hg38", "GCA_000001405.29"])
def test_alias_with_source(data, genome):
    genes = scqcsets.load(genome, source="ensembl", path=data)
    assert list(genes["Name"]) == ["MT-ND1", "MT-RNR2"]


def test_source_with_release(data):
    genes = scqcsets.load("hg38", source="RefSeq-RS_2026_11", path=data)
    assert set(genes["category"]) == {"mito", "hemoglobin"}


def test_ambiguous_alias(data):
    with pytest.raises(ValueError, match="several bundles"):
        scqcsets.load("hg38", path=data)


def test_unknown_genome(data):
    with pytest.raises(KeyError, match="no bundle"):
        scqcsets.load("mm39", path=data)


def test_missing_category(data):
    with pytest.raises(KeyError, match="no hemoglobin list"):
        scqcsets.load(ENSEMBL, categories=["hemoglobin"], path=data)


def test_drop_pseudogenes(data):
    genes = scqcsets.load(
        REFSEQ, categories=["hemoglobin"], pseudogenes=False, path=data
    )
    assert list(genes["Name"]) == ["HBB", "HBQ1", ""]


def test_keep_biotypes(data):
    genes = scqcsets.load(REFSEQ, biotypes=["protein_coding"], path=data)
    assert list(genes["Name"]) == ["ND1", "HBB", "HBQ1"]


def test_environment_variable(data, monkeypatch):
    monkeypatch.setenv("SCQCSETS_DATA", str(data))
    assert len(scqcsets.load(ENSEMBL)) == 2
