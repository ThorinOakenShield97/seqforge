from os.path import isfile
from pathlib import Path
from typing import Annotated

import typer

from seqforge.commands.input import FASTQ_EXTENSIONS
from seqforge.exceptions import IncompatibleProviderInputError, InvalidFastaError, InvalidProteinError, InvalidPredictionResultError
from seqforge.services.prediction_jobs import prepare_alphafold_batch, prepare_alphafold_sequence
from seqforge.services.prediction_results import import_alphafold_result
from seqforge.services.structure_view import write_structure_view


def prepare(
    sequence: Annotated[str, typer.Argument(help="Protein sequence or path to a protein FASTA file.")],
    output: Annotated[Path, typer.Option(help="Directory for prepared jobs.")] = Path("predictions"),
) -> None:
    """Prepare one JSON file per protein for upload to AlphaFold Server."""
    path = Path(sequence)
    try:
        if path.suffix.lower() in FASTQ_EXTENSIONS:
            raise ValueError('Use a protein FASTA file or a protein sequence. FASTQ is unsupported.')
        from_file = isfile(path)
        if not from_file and (path.suffix or sequence != path.name):
            raise FileNotFoundError(f'Input file not found: {sequence}')

        output.mkdir(parents=True, exist_ok=True)
        if from_file:
            batch = prepare_alphafold_batch(path, output)
            jobs = batch.jobs
            failures = batch.failed_predictions
        else:
            jobs = [prepare_alphafold_sequence(sequence, output)]
            failures = []
    except (OSError, ValueError, InvalidFastaError, InvalidProteinError, IncompatibleProviderInputError) as error:
        typer.echo(f'Error: {error}', err=True)
        raise typer.Exit(code=1)

    if jobs:
        typer.echo('Upload to AlphaFold Server:')
        for job in jobs:
            typer.echo(f'{job.sequence_id}: {job.request_path}')

    for failure in failures:
        label = f'Record {failure.record_index}'
        if failure.sequence_id is not None:
            label += f' ({failure.sequence_id})'
        typer.echo(f'{label}: {failure.message}', err=True)
    if failures:
        raise typer.Exit(code=1)


def import_result(
    archive: Annotated[Path, typer.Argument(help="Results ZIP downloaded from AlphaFold Server.")],
    output: Annotated[Path, typer.Option(help="Directory used for protein prepare.")] = Path("predictions"),
) -> None:
    """Save the top-ranked model and its confidence summary for a prepared job."""
    try:
        result = import_alphafold_result(archive, output)
    except (OSError, InvalidPredictionResultError) as error:
        typer.echo(f'Error: {error}', err=True)
        raise typer.Exit(code=1)
    typer.echo(str(result.structure_path))


def view(
    model: Annotated[Path, typer.Argument(help="Imported single-chain mmCIF model.")],
    output: Annotated[Path | None, typer.Option(help="New HTML file for the viewer.")] = None,
    reference: Annotated[Path | None, typer.Option(help="Experimental structure to superpose.")] = None,
    chain: Annotated[str | None, typer.Option(help="Reference chain identifier (author numbering).")] = None,
) -> None:
    """Create an interactive 3D view to open in your browser."""
    if output is None:
        output = model.with_suffix('.html')
    try:
        write_structure_view(model, output, reference, chain)
    except (OSError, ValueError) as error:
        typer.echo(f'Error: {error}', err=True)
        raise typer.Exit(code=1)
    typer.echo(str(output))
