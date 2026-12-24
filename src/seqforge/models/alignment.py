from seqforge.models.sequence import Sequence

def global_alignment(seq1: Sequence, seq2: Sequence, match:int =1, mismatch:int =-1, gap:int =-1) -> tuple[str,str]:
    """Globally align two biological sequences.

    Args:
        seq1: First sequence to align.
        seq2: Second sequence to align.
        match: Score assigned to matching symbols.
        mismatch: Score assigned to mismatching symbols.
        gap: Score assigned to introducing a gap.

    Returns:
        A tuple containing the two aligned sequences.

    Raises:
        ValueError: If the sequences have different molecule types.
    """
    
    if seq1.molecule_type != seq2.molecule_type:
        raise ValueError('Sequences must have the same molecule type')

    first = seq1.sequence
    second = seq2.sequence
    scores = [[0] * (len(second) + 1) for _ in range(len(first) + 1)]
    for i in range(len(first)):
        scores[i][-1] = (len(first) - i) * gap
    for j in range(len(second)):
        scores[-1][j] = (len(second) - j) * gap

    # Fill suffix scores so traceback keeps the original tie order from the start.
    for i in reversed(range(len(first))):
        for j in reversed(range(len(second))):
            score = match if first[i].upper() == second[j].upper() else mismatch
            scores[i][j] = max(scores[i + 1][j + 1] + score,
                               scores[i + 1][j] + gap, scores[i][j + 1] + gap)

    i = 0
    j = 0

    aligned_seq1 = ''
    aligned_seq2 = ''

    while i < len(seq1.sequence) and j < len(seq2.sequence):
        if first[i].upper() == second[j].upper():
            score = match
        else:
            score = mismatch

        if scores[i][j] == scores[i + 1][j + 1] + score:
            aligned_seq1 += seq1.sequence[i]
            aligned_seq2 += seq2.sequence[j]
            i += 1
            j += 1
        elif scores[i][j] == scores[i + 1][j] + gap:
            aligned_seq1 += seq1.sequence[i]
            aligned_seq2 += '-'
            i += 1
        else:
            aligned_seq1 += '-'
            aligned_seq2 += seq2.sequence[j]
            j+= 1

    while i < len(seq1.sequence):
        aligned_seq1 += seq1.sequence[i]
        aligned_seq2 += '-'
        i += 1

    while j < len(seq2.sequence):
        aligned_seq1 += '-'
        aligned_seq2 += seq2.sequence[j]
        j += 1

    return aligned_seq1, aligned_seq2

def multiple_alignment(sequences: list[Sequence], match: int = 1, mismatch: int = -1, gap: int = -1) -> list[str]:
    """Align multiple biological sequences progressively.

    Args:
        sequences: Sequences to align. The first sequence is used as the
        reference for progressive alignment.
        match: Score for matching symbols.
        mismatch: Score for mismatching symbols.
        gap: Score for each gap.

    Returns:
        A list containing the aligned sequences.

    Raises:
        ValueError: If no sequences are provided or the sequences have
        incompatible molecule types.
    """

    if not sequences:
        raise ValueError('No sequences in list to be aligned')

    if len(sequences) == 1:
        return [sequences[0].sequence]

    aligned = global_alignment(sequences[0], sequences[1], match, mismatch, gap)
    aligned = list(aligned)

    for seq in sequences[2:]:
        aligned_reference, aligned_new = global_alignment(sequences[0], seq, match, mismatch, gap)

        i = 0
        j = 0

        while i < len(aligned[0]) and j < len(aligned_reference):
            if aligned[0][i] == aligned_reference[j]:
                i += 1
                j += 1   

            elif aligned_reference[j] == '-':
                insert_pos = i
                for k in range(len(aligned)):
                    aligned[k] = (aligned[k][:insert_pos] + '-' + aligned[k][insert_pos:])
                i += 1
                j += 1 

            elif aligned[0][i] == '-':
                aligned_new = aligned_new[:i] + '-' + aligned_new[i:]
                i += 1

        # Remaining columns in the existing reference are trailing gaps.
        aligned_new += '-' * (len(aligned[0]) - i)

        while j < len(aligned_reference):
            if aligned_reference[j] == '-':
                for k in range(len(aligned)):
                    aligned[k] = aligned[k] + '-'
            j += 1

        aligned.append(aligned_new)   

    return aligned

def local_alignment(seq1: Sequence, seq2: Sequence, match: int = 1, mismatch: int = -1,
                    gap: int = -1) -> tuple[str, str]:
    """Return one highest-scoring local alignment, or two empty strings for a score of zero."""
    rows, _ = local_alignment_with_offsets(seq1, seq2, match, mismatch, gap)
    return rows


def local_alignment_with_offsets(seq1: Sequence, seq2: Sequence, match: int = 1, mismatch: int = -1,
                                 gap: int = -1) -> tuple[tuple[str, str], tuple[int, int]]:
    """Return local alignment rows and their zero-based starting offsets from traceback."""
    if seq1.molecule_type != seq2.molecule_type:
        raise ValueError('Sequences must have the same molecule type')
    if gap > 0:
        raise ValueError('Local alignment requires a non-positive gap score')

    first = seq1.sequence
    second = seq2.sequence
    scores = [[0] * (len(second) + 1) for _ in range(len(first) + 1)]
    best_score = 0
    best_i = best_j = 0

    for i, a in enumerate(first, start=1):
        for j, b in enumerate(second, start=1):
            score = match if a.upper() == b.upper() else mismatch
            scores[i][j] = max(0, scores[i - 1][j - 1] + score,
                               scores[i - 1][j] + gap, scores[i][j - 1] + gap)
            if scores[i][j] > best_score:
                best_score = scores[i][j]
                best_i, best_j = i, j

    aligned_first = []
    aligned_second = []
    i, j = best_i, best_j
    while scores[i][j] > 0:
        score = match if first[i - 1].upper() == second[j - 1].upper() else mismatch
        if scores[i][j] == scores[i - 1][j - 1] + score:
            aligned_first.append(first[i - 1])
            aligned_second.append(second[j - 1])
            i -= 1
            j -= 1
        elif scores[i][j] == scores[i - 1][j] + gap:
            aligned_first.append(first[i - 1])
            aligned_second.append('-')
            i -= 1
        else:
            aligned_first.append('-')
            aligned_second.append(second[j - 1])
            j -= 1

    rows = ''.join(reversed(aligned_first)), ''.join(reversed(aligned_second))
    return rows, (i, j)
