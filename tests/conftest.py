import pytest
import yaml

REFERENCES = {
    "GCF_000001405.40__RefSeq-RS_2026_11": {
        "organism": "Homo sapiens",
        "taxid": 9606,
        "assembly": {
            "accession": "GCF_000001405.40",
            "name": "GRCh38.p14",
            "aliases": ["GCA_000001405.29", "hg38"],
        },
        "annotation": {"source": "RefSeq", "release": "RS_2026_11"},
        "categories": ["mito", "hemoglobin"],
    },
    "GCA_000001405.29__Ensembl-116": {
        "organism": "Homo sapiens",
        "taxid": 9606,
        "assembly": {
            "accession": "GCA_000001405.29",
            "name": "GRCh38.p14",
            "aliases": ["GCF_000001405.40", "hg38"],
        },
        "annotation": {"source": "Ensembl", "release": "116"},
        "categories": ["mito"],
    },
}

LISTS = {
    "GCF_000001405.40__RefSeq-RS_2026_11/mito.tsv": [
        ("4535", "ND1", "protein_coding"),
        ("4549", "RNR2", "rRNA"),
    ],
    "GCF_000001405.40__RefSeq-RS_2026_11/hemoglobin.tsv": [
        ("3043", "HBB", "protein_coding"),
        ("3049", "HBQ1", "protein_coding"),
        ("3044", "HBBP1", "transcribed_pseudogene"),
        ("100", "", ""),
    ],
    "GCA_000001405.29__Ensembl-116/mito.tsv": [
        ("ENSG00000198888", "MT-ND1", "protein_coding"),
        ("ENSG00000210082", "MT-RNR2", "Mt_rRNA"),
    ],
}


@pytest.fixture
def data(tmp_path):
    """Write a small scQCsets-data directory."""
    (tmp_path / "references.yaml").write_text("categories: {}\n")
    (tmp_path / "references").mkdir()
    for bundle, ref in REFERENCES.items():
        (tmp_path / "references" / f"{bundle}.yaml").write_text(yaml.safe_dump(ref))
    for name, rows in LISTS.items():
        path = tmp_path / "bundles" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        lines = ["gene_id\tName\tbiotype"] + ["\t".join(row) for row in rows]
        path.write_text("\n".join(lines) + "\n")
    return tmp_path
