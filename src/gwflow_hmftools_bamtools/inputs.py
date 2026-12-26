from dataclasses import dataclass, fields
from pathlib import Path


@dataclass(frozen=True)
class BamToolsReference:
    """GRCh38 reference, Ensembl tables, and driver gene panel."""

    fasta: str | Path
    fai: str | Path
    sequence_dict: str | Path
    gene_data: str | Path
    trans_exon_data: str | Path
    driver_panel: str | Path

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, (str, Path)) or not Path(value).name:
                raise ValueError(f"{field.name} requires a file path")
