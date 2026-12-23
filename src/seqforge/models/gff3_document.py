from dataclasses import dataclass

from seqforge.models.feature import Feature
from seqforge.models.sequence import Sequence


@dataclass
class Gff3Document:
    """Keep annotation rows and embedded FASTA records in their input order."""

    features: list[Feature]
    sequences: list[Sequence]
