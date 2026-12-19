import json
from pathlib import Path
from tempfile import TemporaryDirectory

from filelock import FileLock

from seqforge.exceptions import InvalidPredictionResultError
from seqforge.models.prediction import PredictionResult, PredictionStatus, StructureFormat
from seqforge.providers.alphafold.results import read_alphafold_result


def import_alphafold_result(archive_path: Path, jobs_dir: Path) -> PredictionResult:
    """Save the top-ranked structure and confidence summary of an existing job.

    Args:
        archive_path: Results ZIP downloaded from AlphaFold Server.
        jobs_dir: Directory containing the prepared jobs.

    Returns:
        The imported result, also returned on repeat imports of the same files.

    Raises:
        InvalidPredictionResultError: If validation fails or a different result is stored.
        OSError: If the download or local files cannot be read or written.
    """
    job_dir, model, summary, scores = read_alphafold_result(archive_path, jobs_dir)
    metadata_path = job_dir / 'job.json'
    result_dir = job_dir / 'result'
    model_path = result_dir / 'model_0.cif'
    summary_path = result_dir / 'summary_confidences_0.json'

    with FileLock(job_dir / '.import.lock'):
        metadata = json.loads(metadata_path.read_bytes())
        status = metadata.get('status')
        if status not in (PredictionStatus.PREPARED.value, PredictionStatus.COMPLETED.value):
            raise InvalidPredictionResultError('Unexpected local job status')
        if not isinstance(metadata.get('sequence_id'), str) or not metadata['sequence_id'].strip():
            raise InvalidPredictionResultError('Missing sequence identifier in local job metadata')
        result = PredictionResult(
            job_id=job_dir.name, sequence_id=metadata['sequence_id'], structure_path=model_path,
            format=StructureFormat.MMCIF, provider=metadata['provider'], confidence_metrics=scores,
        )
        stored = result_dir.exists()
        if stored:
            if result_dir.is_symlink() or model_path.is_symlink() or summary_path.is_symlink():
                raise InvalidPredictionResultError('Expected regular local result files')
            if model_path.read_bytes() != model or summary_path.read_bytes() != summary:
                raise InvalidPredictionResultError('A different result is already stored for this job')
        if status == PredictionStatus.COMPLETED.value:
            if not stored:
                raise InvalidPredictionResultError('Saved result files are missing')
            return result

        with TemporaryDirectory(dir=job_dir, prefix='.import-') as temporary:
            stage = Path(temporary)
            metadata['status'] = PredictionStatus.COMPLETED.value
            metadata['result'] = {
                'structure_path': model_path.relative_to(job_dir).as_posix(),
                'summary_path': summary_path.relative_to(job_dir).as_posix(),
                'format': result.format.value,
            }
            staged_metadata = stage / 'job.json'
            staged_metadata.write_text(json.dumps(metadata, indent=2) + '\n', encoding='utf-8')
            staged_result = stage / 'result'
            if not stored:
                staged_result.mkdir()
                (staged_result / model_path.name).write_bytes(model)
                (staged_result / summary_path.name).write_bytes(summary)
                staged_result.rename(result_dir)
            # Updating job.json last lets a retry finish after an interrupted import.
            try:
                staged_metadata.replace(metadata_path)
            except OSError:
                if not stored:
                    result_dir.rename(staged_result)
                raise
    return result
