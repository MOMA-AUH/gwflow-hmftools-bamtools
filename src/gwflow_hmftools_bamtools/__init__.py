"""One BAMTOOLS Task per indexed alignment."""

from gwflow_genomics import BamSample

from .inputs import BamToolsReference
from .task import bamtools

__all__ = ["BamSample", "BamToolsReference", "bamtools"]
