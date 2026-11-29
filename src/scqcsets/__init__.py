"""Single-cell quality-control gene lists for each reference genome."""

from ._data import DATA_RELEASE
from ._load import genomes, load

__all__ = ["DATA_RELEASE", "genomes", "load"]
__version__ = "0.0.1"
