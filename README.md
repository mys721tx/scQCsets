# scQCsets

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

scQCsets is a collection of genes for single-cell transcriptomics quality
control.

The gene lists come from
[scQCsets-data](https://github.com/mys721tx/scQCsets-data).

## Usage

```python
import scqcsets

scqcsets.genomes()  # one row for each reference genome
genes = scqcsets.load("GRCh38", source="Ensembl", pseudogenes=False)
mito = set(genes.loc[genes["category"] == "mito", "gene_id"])
```

`load` takes a bundle ID, an accession, an assembly name, or an alias such
as `hg38`. Pass `source` when several annotations share the assembly.
`categories` picks the lists. `pseudogenes=False` drops pseudogenes.
`biotypes` keeps only the given biotypes. The result has the columns
`gene_id`, `Name`, `biotype`, and `category`.

### With scanpy

`annotate` adds a boolean column to `adata.var` for each list. The
columns are `mt`, `ribo`, `hb`, and `mito_ribo`.

```python
import scanpy as sc
import scqcsets

scqcsets.annotate(adata, "GRCh38", source="Ensembl", key="gene_ids")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], out=False, log1p=True)
```

`key` names the `adata.var` column with gene IDs. Cell Ranger writes it as
`gene_ids`. Without `key`, `annotate` matches `adata.var_names`. It picks
gene IDs or symbols by which matches more genes. Matching symbols warns.
`columns` renames the columns. scanpy 1.13 deprecates `inplace=True` in
`calculate_qc_metrics`. Use `out=False` instead.

### Data

Each scqcsets release pins a scQCsets-data release. The first call
downloads it into a cache directory. `SCQCSETS_CACHE` moves the cache. To
read a local scQCsets-data checkout instead, set `SCQCSETS_DATA` or pass
`path`.

## Development

`requirements.txt` pins the dependencies for development and CI. Black
formats the code. Ruff lints it. Run these checks from the repository
root:

```
pip install -r requirements.txt
black --check src tests
ruff check src tests
pytest --cov=scqcsets
```

## Commits

`.pre-commit-config.yaml` checks line endings, final newlines, links, and
file names before each commit. It also runs black and ruff. It runs gitlint
on each commit message. gitlint checks the commit rules of
`AGENTS.md` that a program can check. Install the hooks once:

```
uv tool install pre-commit
pre-commit install
```

## License

[GNU General Public License, version 3](http://www.gnu.org/licenses/gpl-3.0.html)
