from collections.abc import Iterable
from dataclasses import dataclass


@dataclass
class Feature:
    """Represent one annotation row using 1-based inclusive GFF3 coordinates."""

    seqid: str
    source:str
    type: str
    start: int
    end: int
    score: float | None
    strand: str
    phase: int | None
    attributes: dict[str, str | list[str]]

    @property
    def id(self) -> str | None:
        value = self.attributes.get("ID")

        if isinstance(value,str):
            return value
        
        return None

    @property
    def name(self) -> str | None:

        name = self.attributes.get("Name")

        if isinstance(name,str):
            return name

        return None

    @property
    def parent(self) -> str | list[str] | None:

        parent = self.attributes.get("Parent")

        if isinstance(parent,str) or isinstance(parent,list):
            return parent

        return None


def features_in_region(features: Iterable[Feature], seqid: str, start: int, end: int,
                       *, circular_length: int | None = None) -> list[Feature]:
    """Find annotation rows overlapping a 1-based inclusive region.

    Args:
        features: GFF3 annotations in input order.
        seqid: Reference sequence identifier to match exactly.
        start: First position in the query.
        end: Last position in the query, extended past the length when crossing the origin.
        circular_length: Length of the circular reference, if known.

    Returns:
        Matching features in input order, including those touching either endpoint.

    Raises:
        TypeError: If a coordinate is not an integer.
        ValueError: If coordinates are below one or start exceeds end.
    """
    if type(start) is not int or type(end) is not int:
        raise TypeError('Region coordinates must be integers')
    if start < 1 or end < 1:
        raise ValueError('Region coordinates must be positive')
    if start > end:
        raise ValueError('Region start cannot exceed end')

    if circular_length is not None and (start > circular_length or end - start >= circular_length):
        raise ValueError('A circular query must start on the reference and span at most one full turn')

    results = []
    for feature in features:
        if feature.seqid != seqid:
            continue
        if feature.start <= end and feature.end >= start:
            results.append(feature)
        elif circular_length is not None and (feature.end - circular_length >= start
                                              or end - circular_length >= feature.start):
            results.append(feature)
    return results


def count_features_by_type(features: Iterable[Feature]) -> dict[str, dict[str, int]]:
    """Count annotation rows by reference sequence and feature type.

    Args:
        features: GFF3 annotations. Each row contributes one count, including
            separate segments that share a feature ID.

    Returns:
        Counts keyed first by seqid and then by feature type.
    """
    counts: dict[str, dict[str, int]] = {}
    for feature in features:
        if feature.seqid not in counts:
            counts[feature.seqid] = {}
        type_counts = counts[feature.seqid]
        type_counts[feature.type] = type_counts.get(feature.type, 0) + 1
    return counts


def children_of(features: Iterable[Feature], parent_id: str) -> list[Feature]:
    """Find annotation rows that name the given ID in their Parent attribute.

    Args:
        features: Parsed GFF3 annotations in input order.
        parent_id: Decoded identifier of the parent to match exactly.

    Returns:
        Direct child rows in input order, including all segments of a split feature.
    """
    results = []
    for feature in features:
        parent = feature.parent
        if parent == parent_id or (isinstance(parent, list) and parent_id in parent):
            results.append(feature)
    return results


def features_by_id(features: Iterable[Feature], feature_id: str) -> list[Feature]:
    """Return every row with the exact decoded ID in file order."""
    return [feature for feature in features if feature.id == feature_id]


def parents_of(features: list[Feature], feature_id: str) -> list[Feature]:
    """Return all rows of the feature's direct parents in file order."""
    parent_ids = set()
    for feature in features:
        if feature.id == feature_id:
            parent = feature.parent
            if isinstance(parent, list):
                parent_ids.update(parent)
            elif parent is not None:
                parent_ids.add(parent)

    return [feature for feature in features if feature.id in parent_ids]
