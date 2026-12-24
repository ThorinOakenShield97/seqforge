from dataclasses import dataclass, field

from seqforge.models.feature import Feature
from seqforge.models.sequence import Sequence


@dataclass
class Gff3Document:
    """Store annotations, embedded FASTA records and declared 1-based inclusive regions."""

    features: list[Feature]
    sequences: list[Sequence]
    sequence_regions: dict[str, tuple[int, int]] = field(default_factory=dict)

    @property
    def circular_lengths(self) -> dict[str, int]:
        """Return lengths of declared references with a full-length circular landmark."""
        lengths = {}
        for feature in self.features:
            if feature.attributes.get("Is_circular") != "true":
                continue
            if feature.start == 1 and self.sequence_regions.get(feature.seqid) == (1, feature.end):
                lengths[feature.seqid] = feature.end
        return lengths
