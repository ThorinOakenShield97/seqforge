import json
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from seqforge.exceptions import InvalidFastaError, InvalidProteinError, IncompatibleProviderInputError
from seqforge.models.molecule_type import MoleculeType
from seqforge.models.sequence import Sequence
from seqforge.models.prediction import (
    BatchResult, FailedPrediction, PredictionJob, PredictionRequest, PredictionStage,
)
from seqforge.parsers.fasta import iter_fasta_record_lines, parse_fasta_records
from seqforge.providers.alphafold.server import write_alphafold_request


def prepare_alphafold_job(
    request: PredictionRequest, output_dir: Path, batch_id: str, record_index: int
) -> PredictionJob:
    """Prepare and register an AlphaFold Server job for one input record.

    Args:
        request: Protein and optional server job name.
        output_dir: Existing directory for prepared jobs.
        batch_id: Identifier shared by the records in this batch.
        record_index: Original record position, starting at one.

    Returns:
        The prepared job with the path to its uploadable JSON file.

    Raises:
        ValueError: If the batch identifier, record position or job name is invalid.
        InvalidProteinError: If the protein is invalid.
        IncompatibleProviderInputError: If the protein is incompatible with the server.
        OSError: If the request and its metadata cannot be saved.
    """
    job_id = uuid4().hex
    job_dir = output_dir / job_id

    # Publish both files together by renaming a directory on the same filesystem.
    with TemporaryDirectory(dir=output_dir, prefix='.prepare-') as temporary:
        staged_dir = Path(temporary) / job_id
        staged_dir.mkdir()
        request_path = staged_dir / 'request.json'
        write_alphafold_request(request, request_path, job_id=job_id)

        job = PredictionJob(
            job_id=job_id,
            batch_id=batch_id,
            sequence_id=request.sequence.id,
            record_index=record_index,
            request_path=request_path,
            provider='alphafoldserver',
        )
        metadata = {
            "job_id": job.job_id,
            "batch_id": job.batch_id,
            "sequence_id": job.sequence_id,
            "record_index": job.record_index,
            "request_path": request_path.name,
            "provider": job.provider,
            "status": job.status.value,
        }
        metadata_path = staged_dir / 'job.json'
        metadata_path.write_text(json.dumps(metadata, indent=2) + '\n', encoding='utf-8')
        if job_dir.exists():
            raise FileExistsError(job_dir)
        staged_dir.rename(job_dir)

    job.request_path = job_dir / request_path.name
    return job


def prepare_alphafold_sequence(sequence: str, output_dir: Path) -> PredictionJob:
    """Prepare a single protein given directly by the user."""
    protein = Sequence(id='cli', sequence=sequence, molecule_type=MoleculeType.PROTEIN)
    return prepare_alphafold_job(PredictionRequest(protein), output_dir, uuid4().hex, record_index=1)


def _protein_request_from_record(lines: list[str]) -> PredictionRequest:
    """Parse one FASTA record using the existing protein alphabet validation."""
    try:
        sequences = parse_fasta_records(lines, MoleculeType.PROTEIN)
    except ValueError as error:
        # Sequence reports an incompatible residue as a ValueError.
        raise InvalidProteinError(str(error)) from error
    return PredictionRequest(sequences[0])


def prepare_alphafold_batch(fasta_path: Path, output_dir: Path) -> BatchResult:
    """Prepare an independent AlphaFold Server job for each valid FASTA record.

    Args:
        fasta_path: Input protein FASTA file.
        output_dir: Existing directory for prepared jobs.

    Returns:
        The prepared jobs and individual failures in their original record order.

    Raises:
        InvalidFastaError: If the input contains no records.
        OSError: If the input cannot be read or the output directory cannot be used.
    """
    batch_id = uuid4().hex
    jobs = []
    failures = []
    with fasta_path.open(encoding='utf-8') as file:
        if not output_dir.is_dir():
            raise NotADirectoryError(output_dir)
        for index, lines in enumerate(iter_fasta_record_lines(file), start=1):
            sequence_id = None
            if lines[0].startswith('>'):
                sequence_id = lines[0][1:].strip() or None
            try:
                request = _protein_request_from_record(lines)
                job = prepare_alphafold_job(request, output_dir, batch_id, index)
            except (InvalidFastaError, InvalidProteinError, IncompatibleProviderInputError) as error:
                failures.append(FailedPrediction(
                    index, sequence_id, PredictionStage.VALIDATION, type(error).__name__, str(error)
                ))
            except FileExistsError as error:
                failures.append(FailedPrediction(
                    index, sequence_id, PredictionStage.PREPARATION, type(error).__name__, str(error)
                ))
            else:
                jobs.append(job)

    if not jobs and not failures:
        raise InvalidFastaError('FASTA file contains no records')
    return BatchResult(batch_id, jobs, failures)
