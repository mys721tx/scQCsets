"""Single-cell quality-control gene lists for each reference genome."""

from ._annotate import annotate
from ._data import DATA_RELEASE
from ._load import genomes, load

__all__ = ["DATA_RELEASE", "annotate", "genomes", "load"]
__version__ = "0.0.1"
