import typer

from seqforge.commands.input import InputSource, resolve_input
from seqforge.models.sequence import Sequence
from seqforge.models.alignment import local_alignment_with_offsets, multiple_alignment
from seqforge.exceptions import InvalidFastqError, InvalidFastaError

def _show_details(records, alignments, offsets, match, mismatch, gap):
    for record, row, offset in zip(records, alignments, offsets):
        length = len(record.sequence)
        covered = len(row) - row.count('-')
        coverage = 100 * covered / length if length else 0
        interval = f'{offset + 1}-{offset + covered}' if covered else 'none'
        typer.echo(f'{record.id}: {interval} of {length} ({coverage:.1f}% coverage)')

    first, second = alignments
    columns = len(first)
    gaps = first.count('-') + second.count('-')
    matches = sum(a.upper() == b.upper() for a, b in zip(first, second))
    score = matches * match + gaps * gap + (columns - matches - gaps) * mismatch
    identity = 100 * matches / columns if columns else 0
    typer.echo(f'Identity: {matches}/{columns} ({identity:.1f}%)')
    typer.echo(f'Score: {score}')


def align(sequence:str, molecule_type: str = "DNA", match: int = 1, mismatch: int = -1, gap: int = -1,
          local: bool = False, details: bool = False) -> None:
    """
    Align multiple biological sequences.

    Args:
        sequence: Literal sequence or path to a FASTA or FASTQ file.
        molecule_type: Molecule type shared by all input sequences.
            Defaults to DNA.
        match: Score for matching symbols.
        mismatch: Score for mismatching symbols.
        gap: Score for each gap.
        local: Align the best-scoring segments of exactly two sequences.
        details: Show pairwise coordinates, coverage, identity and score.

    Raises:
        InvalidFastaError: If the FASTA input is invalid.
        InvalidFastqError: If the FASTQ input is invalid.
        FileNotFoundError: If the input file does not exist.
        ValueError: If the molecule type or sequence data is invalid.
    """

    try:
        results = resolve_input(sequence, molecule_type)

        if results.source == InputSource.FASTQ:
            records = [Sequence(id = record.id, sequence = record.sequence, molecule_type = molecule_type) for record in results.records]

        else:
            records = results.records
    
        if details and len(records) != 2:
            raise ValueError('Alignment details require exactly two sequences')

        offsets = (0, 0)
        if local:
            if len(records) != 2:
                raise ValueError('Local alignment requires exactly two sequences')
            alignments, offsets = local_alignment_with_offsets(records[0], records[1], match, mismatch, gap)
            if alignments == ('', ''):
                typer.echo('No positive-scoring local alignment.')
                if details:
                    typer.echo('Score: 0')
                return
        else:
            alignments = multiple_alignment(records, match, mismatch, gap)

        for alignment in alignments:
            print(alignment)
        if details:
            _show_details(records, alignments, offsets, match, mismatch, gap)

    except InvalidFastaError as e:
            typer.echo(f"Error: {e}", err=True)
            raise typer.Exit(code=1)
    except FileNotFoundError as e:
        typer.echo(f"Error: {e}", err=True)
        raise typer.Exit(code=1)
    except ValueError as e:
        typer.echo(f"Error: {e}", err=True)
        raise typer.Exit(code=1)
    except InvalidFastqError as e:
        typer.echo(f"Error: {e}", err=True)
        raise typer.Exit(code=1)