import typer

from seqforge.commands.input import InputSource, resolve_input
from seqforge.models.sequence import Sequence
from seqforge.models.alignment import local_alignment, multiple_alignment
from seqforge.exceptions import InvalidFastqError, InvalidFastaError

def align(sequence:str, molecule_type: str = "DNA", match: int = 1, mismatch: int = -1, gap: int = -1,
          local: bool = False) -> None:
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
    
        if local:
            if len(records) != 2:
                raise ValueError('Local alignment requires exactly two sequences')
            alignments = local_alignment(records[0], records[1], match, mismatch, gap)
            if alignments == ('', ''):
                typer.echo('No positive-scoring local alignment.')
                return
        else:
            alignments = multiple_alignment(records, match, mismatch, gap)

        for alignment in alignments:
            print(alignment)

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