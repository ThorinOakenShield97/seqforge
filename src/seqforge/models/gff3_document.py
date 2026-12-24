from dataclasses import dataclass, field

from seqforge.models.feature import Feature
from seqforge.models.sequence import Sequence


@dataclass
class Gff3Document:
    """Store annotations, embedded FASTA records and declared 1-based inclusive regions."""

    features: list[Feature]
    sequences: list[Sequence]
    sequence_regions: dict[str, tuple[int, int]] = field(default_factory=dict)
