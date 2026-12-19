import json
from pathlib import Path
from unittest.mock import patch
from uuid import uuid4

import pytest

from seqforge.exceptions import IncompatibleProviderInputError
from seqforge.models.molecule_type import MoleculeType
from seqforge.models.prediction import PredictionRequest, PredictionStatus
from seqforge.models.sequence import Sequence
from seqforge.services.prediction_jobs import prepare_alphafold_job


def test_prepare_alphafold_job_tracks_duplicate_fasta_identifiers(tmp_path: Path) -> None:
    batch_id = str(uuid4())
    seq = Sequence(id="../duplicate", sequence="ACDE", molecule_type=MoleculeType.PROTEIN)
    request = PredictionRequest(seq)

    first = prepare_alphafold_job(request, tmp_path, batch_id, record_index=1)
    second = prepare_alphafold_job(request, tmp_path, batch_id, record_index=2)

    assert first.job_id != second.job_id
    assert first.request_path.parent != second.request_path.parent
    for index, job in enumerate([first, second], start=1):
        assert job.request_path.resolve().is_relative_to(tmp_path)
        metadata_path = job.request_path.parent / "job.json"
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        assert job.status is PredictionStatus.PREPARED
        assert metadata["status"] == "prepared"
        assert metadata["provider"] == job.provider == "alphafoldserver"
        assert metadata["batch_id"] == batch_id
        assert metadata["record_index"] == index
        assert metadata["sequence_id"] == "../duplicate"
        assert metadata["job_id"] == job.job_id
        assert metadata_path.parent / metadata["request_path"] == job.request_path

        payload = json.loads(job.request_path.read_text(encoding="utf-8"))
        assert job.job_id in payload[0]["name"]


def test_prepare_alphafold_job_leaves_no_files_for_invalid_input(tmp_path: Path) -> None:
    seq = Sequence(id="short", sequence="ACD", molecule_type=MoleculeType.PROTEIN)
    request = PredictionRequest(seq)

    with pytest.raises(IncompatibleProviderInputError):
        prepare_alphafold_job(request, tmp_path, str(uuid4()), record_index=1)

    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("record_index", [0, -1])
def test_prepare_alphafold_job_requires_positive_record_index(tmp_path: Path, record_index: int) -> None:
    seq = Sequence(id="protein1", sequence="ACDE", molecule_type=MoleculeType.PROTEIN)

    with pytest.raises(ValueError):
        prepare_alphafold_job(PredictionRequest(seq), tmp_path, str(uuid4()), record_index)

    assert list(tmp_path.iterdir()) == []


def test_prepare_alphafold_job_can_retry_after_metadata_write_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    seq = Sequence(id="protein1", sequence="ACDE", molecule_type=MoleculeType.PROTEIN)
    request = PredictionRequest(seq, job_name="First trial")
    batch_id = str(uuid4())

    def fail_write(path: Path, data: str, encoding: str) -> int:
        assert path.name == "job.json"
        assert (path.parent / "request.json").is_file()
        raise OSError("Metadata write failed")

    with monkeypatch.context() as patch:
        patch.setattr(Path, "write_text", fail_write)
        with pytest.raises(OSError, match="Metadata write failed"):
            prepare_alphafold_job(request, tmp_path, batch_id, record_index=1)

    assert list(tmp_path.iterdir()) == []
    job = prepare_alphafold_job(request, tmp_path, batch_id, record_index=1)
    assert job.request_path.is_file()
    assert (job.request_path.parent / "job.json").is_file()
    assert request.job_name == "First trial"


def test_prepare_alphafold_job_preserves_existing_job_on_id_collision(tmp_path: Path) -> None:
    seq = Sequence(id="protein1", sequence="ACDE", molecule_type=MoleculeType.PROTEIN)
    batch_id = str(uuid4())

    with patch("seqforge.services.prediction_jobs.uuid4", return_value=uuid4()):
        job = prepare_alphafold_job(PredictionRequest(seq), tmp_path, batch_id, record_index=1)
        with pytest.raises(FileExistsError):
            prepare_alphafold_job(PredictionRequest(seq), tmp_path, batch_id, record_index=2)

    assert list(tmp_path.iterdir()) == [job.request_path.parent]
    metadata = json.loads((job.request_path.parent / "job.json").read_text(encoding="utf-8"))
    assert metadata["record_index"] == 1
