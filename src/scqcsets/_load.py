"""Look up reference genomes and load their gene lists."""

from __future__ import annotations

import os
import re
from collections.abc import Iterable

import pandas as pd

from ._data import data_dir, manifest

COLUMNS = ["gene_id", "Name", "biotype", "category"]
PATCH = re.compile(r"\.p[0-9]+$")


def genomes(path: str | os.PathLike | None = None) -> pd.DataFrame:
    """Return one row for each reference genome with lists.

    The columns are bundle, organism, taxid, accession, assembly,
    aliases, source, release, and categories.
    """
    rows = []
    for bundle, ref in manifest(data_dir(path))["references"].items():
        rows.append(
            {
                "bundle": bundle,
                "organism": ref["organism"],
                "taxid": ref["taxid"],
                "accession": ref["assembly"]["accession"],
                "assembly": ref["assembly"]["name"],
                "aliases": list(ref["assembly"].get("aliases") or []),
                "source": ref["annotation"]["source"],
                "release": str(ref["annotation"]["release"]),
                "categories": list(ref["categories"]),
            }
        )
    return pd.DataFrame(rows)


def names(ref: dict) -> set[str]:
    """Return the lowercase names a genome answers to."""
    assembly = ref["assembly"]
    found = {assembly["accession"], assembly["name"]}
    found.add(PATCH.sub("", assembly["name"]))
    found.update(assembly.get("aliases") or [])
    return {str(name).lower() for name in found}


def resolve(genome: str, source: str | None, references: dict) -> str:
    """Return the one bundle that matches a genome and an optional source.

    A bundle ID matches itself. Otherwise the genome must equal the
    accession, the assembly name, or an alias. The assembly name also
    matches without its patch, so GRCh38 matches GRCh38.p14. The source
    must equal the annotation source or SOURCE-RELEASE. Case does not
    matter.
    """
    if genome in references and source is None:
        return genome
    wanted = genome.lower()
    matches = []
    for bundle, ref in references.items():
        if bundle.lower() != wanted and wanted not in names(ref):
            continue
        annotation = ref["annotation"]
        label = f"{annotation['source']}-{annotation['release']}".lower()
        if source is None or source.lower() in (
            str(annotation["source"]).lower(),
            label,
        ):
            matches.append(bundle)
    if len(matches) == 1:
        return matches[0]
    if not matches:
        raise KeyError(f"no bundle matches {genome!r} with source {source!r}")
    listed = ", ".join(matches)
    raise ValueError(f"{genome!r} matches several bundles: {listed}. Pass source.")


def select(
    genome: str,
    source: str | None,
    categories: Iterable[str] | None,
    root: os.PathLike,
) -> tuple[str, list[str]]:
    """Return the bundle of a genome and the categories to load from it."""
    references = manifest(root)["references"]
    bundle = resolve(genome, source, references)
    available = list(references[bundle]["categories"])
    wanted = available if categories is None else list(categories)
    if missing := [name for name in wanted if name not in available]:
        listed = ", ".join(available)
        raise KeyError(f"{bundle} has no {', '.join(missing)} list. It has {listed}.")
    return bundle, wanted


def is_pseudogene(biotype: pd.Series) -> pd.Series:
    """Return which biotypes name a pseudogene.

    Sources spell pseudogenes in many ways. Examples are pseudogene,
    processed_pseudogene, and transcribed_unprocessed_pseudogene.
    """
    return biotype.str.contains("pseudogene", case=False, regex=False)


def load(
    genome: str,
    source: str | None = None,
    categories: Iterable[str] | None = None,
    *,
    pseudogenes: bool = True,
    biotypes: Iterable[str] | None = None,
    path: str | os.PathLike | None = None,
) -> pd.DataFrame:
    """Return the QC genes of a reference genome.

    genome is a bundle ID, an accession, an assembly name, or an alias.
    source picks the annotation when the genome has several. Examples
    are RefSeq, Ensembl, and Ensembl-116. categories limits the lists to
    load. All lists of the bundle load by default.

    pseudogenes=False drops genes whose biotype names a pseudogene.
    biotypes keeps only genes with one of the given biotypes. Genes
    without a biotype pass the pseudogene filter. They fail a biotypes
    filter.

    The result has the columns gene_id, Name, biotype, and category. All
    values are strings. A gene in several categories has one row for
    each.
    """
    root = data_dir(path)
    bundle, wanted = select(genome, source, categories, root)
    frames = []
    for category in wanted:
        frame = pd.read_csv(
            root / "bundles" / bundle / f"{category}.tsv",
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        frames.append(frame.assign(category=category))
    genes = pd.concat(frames, ignore_index=True)[COLUMNS]

    if not pseudogenes:
        genes = genes[~is_pseudogene(genes["biotype"])]
    if biotypes is not None:
        genes = genes[genes["biotype"].isin(list(biotypes))]
    return genes.reset_index(drop=True)
