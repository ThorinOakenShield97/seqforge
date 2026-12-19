import json
import math
import re
from pathlib import Path
from zipfile import BadZipFile, ZipFile, ZipInfo
from zlib import error as ZlibError

import gemmi

from seqforge.exceptions import InvalidPredictionResultError


def _read_request(contents: bytes) -> dict:
    """Read the single job description expected for a SeqForge request."""
    try:
        jobs = json.loads(contents)
    except (ValueError, RecursionError) as error:
        raise InvalidPredictionResultError('Invalid job request JSON') from error
    if not isinstance(jobs, list) or len(jobs) != 1 or not isinstance(jobs[0], dict):
        raise InvalidPredictionResultError('Expected one job in the request')
    return jobs[0]


def _protein_sequence(job: dict) -> str:
    """Return the sequence of a single unmodified protein chain."""
    entities = job.get('sequences')
    if not isinstance(entities, list) or len(entities) != 1 or not isinstance(entities[0], dict):
        raise InvalidPredictionResultError('Expected a single protein chain')
    if set(entities[0]) != {'proteinChain'}:
        raise InvalidPredictionResultError('Expected a protein chain')
    chain = entities[0]['proteinChain']
    if not isinstance(chain, dict) or type(chain.get('count')) is not int or chain['count'] != 1:
        raise InvalidPredictionResultError('Expected one copy of the protein')
    if chain.get('glycans') or chain.get('modifications'):
        raise InvalidPredictionResultError('Expected an unmodified protein')
    sequence = chain.get('sequence')
    if not isinstance(sequence, str) or not sequence:
        raise InvalidPredictionResultError('Missing protein sequence in the request')
    return sequence


def _read_member(archive: ZipFile, member: ZipInfo, max_size: int) -> bytes:
    """Read a single bounded member without extracting archive paths."""
    if member.file_size > max_size or member.flag_bits & 1:
        raise InvalidPredictionResultError(f'Encrypted or oversized ZIP member: {member.filename}')
    try:
        return archive.read(member)
    except (NotImplementedError, ZlibError, EOFError) as error:
        raise InvalidPredictionResultError('Unreadable ZIP member') from error


def _archive_request(archive: ZipFile) -> tuple[str, dict]:
    requests = [item for item in archive.infolist() if item.filename.endswith('_job_request.json')]
    if len(requests) != 1:
        raise InvalidPredictionResultError('Expected exactly one job request in the ZIP file')
    member = requests[0]
    return member.filename, _read_request(_read_member(archive, member, 1024 * 1024))


def find_alphafold_job(archive_path: Path, jobs_dir: Path) -> Path:
    """Find the prepared job corresponding to an AlphaFold Server download.

    Args:
        archive_path: Downloaded results ZIP file.
        jobs_dir: Directory containing the prepared SeqForge jobs.

    Returns:
        The matching local job directory.

    Raises:
        InvalidPredictionResultError: If the request is invalid or does not match.
        OSError: If the archive or local files cannot be read.
    """
    try:
        with ZipFile(archive_path) as archive:
            _, downloaded = _archive_request(archive)
    except BadZipFile as error:
        raise InvalidPredictionResultError('Invalid results ZIP file') from error
    return _match_job(downloaded, jobs_dir)


def _match_job(downloaded: dict, jobs_dir: Path) -> Path:
    """Match the downloaded job ID and single chain to the original request."""
    name = downloaded.get('name')
    if not isinstance(name, str) or not re.match(r'^[0-9a-f]{32}_', name):
        raise InvalidPredictionResultError('The downloaded job name has no SeqForge job ID')
    job_id = name.split('_', 1)[0]
    job_dir = jobs_dir / job_id
    if job_dir.is_symlink():
        raise InvalidPredictionResultError('Expected a local job directory')
    try:
        metadata = json.loads((job_dir / 'job.json').read_bytes())
        prepared = _read_request((job_dir / 'request.json').read_bytes())
    except FileNotFoundError as error:
        raise InvalidPredictionResultError(f'Prepared job {job_id} not found in {jobs_dir}') from error
    except (ValueError, RecursionError) as error:
        raise InvalidPredictionResultError('Invalid local job metadata') from error
    if not isinstance(metadata, dict) or metadata.get('job_id') != job_id or metadata.get('provider') != 'alphafoldserver':
        raise InvalidPredictionResultError('Local job metadata does not match the download')
    local_name = prepared.get('name')
    if not isinstance(local_name, str) or not local_name.startswith(job_id + '_'):
        raise InvalidPredictionResultError('Local request does not match the job ID')
    if _protein_sequence(downloaded) != _protein_sequence(prepared):
        raise InvalidPredictionResultError('Downloaded protein differs from the prepared sequence')
    return job_dir


def _validate_model(contents: bytes, sequence: str) -> None:
    """Check that the mmCIF atom coordinates describe the requested protein."""
    residues = {}
    chains = set()
    try:
        block = gemmi.cif.read_string(contents).sole_block()
        atoms = block.find('_atom_site.', ['label_asym_id', 'label_seq_id', 'label_comp_id',
                                           'label_atom_id', 'Cartn_x', 'Cartn_y', 'Cartn_z'])
        for chain, index, residue, atom, x, y, z in atoms:
            position = int(index)
            code = gemmi.find_tabulated_residue(residue).one_letter_code
            if not 1 <= position <= len(sequence) or code != sequence[position - 1]:
                raise InvalidPredictionResultError('Model residues differ from the prepared protein')
            if not gemmi.cif.as_string(atom) or not all(math.isfinite(float(v)) for v in (x, y, z)):
                raise InvalidPredictionResultError('Invalid atom coordinates in the model')
            chains.add(chain)
            residues[position] = code
    except (ValueError, RuntimeError) as error:
        raise InvalidPredictionResultError('Invalid mmCIF structure') from error
    if len(chains) != 1 or len(residues) != len(sequence):
        raise InvalidPredictionResultError('Expected coordinates for one complete protein chain')


def _confidence_metrics(contents: bytes) -> dict[str, float]:
    """Read scalar confidence scores while retaining the original summary separately."""
    try:
        summary = json.loads(contents)
        if not isinstance(summary, dict) or type(summary.get('ranking_score')) not in (int, float):
            raise ValueError('Missing numeric ranking_score')
        # Also reject non-finite numbers in the nested per-chain summaries.
        json.dumps(summary, allow_nan=False)
        return {key: float(value) for key, value in summary.items() if type(value) in (int, float)}
    except (ValueError, OverflowError, RecursionError) as error:
        raise InvalidPredictionResultError('Invalid confidence summary') from error


def read_alphafold_result(archive_path: Path, jobs_dir: Path) -> tuple[Path, bytes, bytes, dict[str, float]]:
    """Read and validate the rank-zero model and its matching confidence summary."""
    try:
        with ZipFile(archive_path) as archive:
            request_name, request = _archive_request(archive)
            job_dir = _match_job(request, jobs_dir)
            prefix = request_name.removesuffix('_job_request.json')
            contents = []
            for suffix, limit in [('_model_0.cif', 64 * 1024 * 1024), ('_summary_confidences_0.json', 1024 * 1024)]:
                matches = [item for item in archive.infolist() if item.filename == prefix + suffix]
                if len(matches) != 1:
                    raise InvalidPredictionResultError(f'Expected exactly one file ending in {suffix} for this job')
                contents.append(_read_member(archive, matches[0], limit))
    except BadZipFile as error:
        raise InvalidPredictionResultError('Invalid results ZIP file') from error
    model, summary = contents
    _validate_model(model, _protein_sequence(request))
    return job_dir, model, summary, _confidence_metrics(summary)
