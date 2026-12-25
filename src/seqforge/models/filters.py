from seqforge.models.sequence import Sequence
from seqforge.models.fastq_read import FastqRead
from collections.abc import Iterable

def filter_by_length(sequences: Iterable[Sequence | FastqRead], min_length: int | None = None, max_length: int | None = None) -> list[Sequence | FastqRead]:
    """Filter sequences by their length.

    Args:
        sequences: Collection of sequences to filter.
        min_length: Minimum accepted sequence length, inclusive.
        max_length: Maximum accepted sequence length, inclusive.

    Returns:
        A list containing the sequences that satisfy the specified length limits.

    Raises:
        ValueError: If no length limit is provided, if a limit is negative,
            or if min_length is greater than max_length.
    """
        
    if min_length is None and max_length is None:
        raise ValueError('No length limits were provided')
    if min_length is not None and min_length < 0:
        raise ValueError('Minimum length cannot be lower than 0')
    if max_length is not None and max_length < 0:
        raise ValueError('Maximum length cannot be lower than 0')
    if min_length is not None and max_length is not None and min_length > max_length:
        raise ValueError('Minimum length must not be higher than maximum length')

    results = []
    for sequence in sequences:
        length = len(sequence.sequence)
        if min_length is not None and length < min_length:
            continue
        if max_length is not None and length > max_length:
            continue
        results.append(sequence)

    return results

def filter_by_motif(sequences: Iterable[Sequence | FastqRead], motif: str) -> list[Sequence | FastqRead]:

    """Filter sequences that contain a given motif.

    Args:
        sequences: Collection of sequences to filter.
        motif: Motif that must be present in each accepted sequence.

    Returns:
        A list containing the sequences that contain the specified motif.

    Raises:
        ValueError: If motif is empty.
    """

    if not motif:
        raise ValueError('Empty Motif')
    motif = motif.upper()
    results = []
    for sequence in sequences:
        if motif in sequence.sequence.upper():
            results.append(sequence)
    return results

def filter_by_quality(sequences: Iterable[FastqRead], min_quality: int,) -> list[FastqRead]:    
    """Filter FASTQ reads by their minimum mean quality.

    Args:
        sequences: Collection of FASTQ reads to filter.
        min_quality: Minimum accepted mean quality score, inclusive.

    Returns:
        A list containing the reads whose mean quality meets or exceeds
        the specified threshold.

    Raises:
        ValueError: If min_quality is None or negative.
    """

    if min_quality is not None:
        if min_quality < 0:
            raise ValueError('Minimum quality cannot be lower than 0')
    elif min_quality is None:
        raise ValueError('Minimum quality must be specified')

    results = []
    for sequence in sequences:
        quality = sequence.mean_quality()

        if quality >= min_quality:
            results.append(sequence)

    return results
    