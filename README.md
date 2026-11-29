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

## License

[GNU General Public License, version 3](http://www.gnu.org/licenses/gpl-3.0.html)
