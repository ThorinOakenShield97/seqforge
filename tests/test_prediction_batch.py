import json
from pathlib import Path
from unittest.mock import patch

import pytest

from seqforge.exceptions import InvalidFastaError
from seqforge.models.prediction import PredictionJob, PredictionRequest, PredictionStage
from seqforge.services.prediction_jobs import prepare_alphafold_batch, prepare_alphafold_job


def test_prepare_batch_keeps_valid_records_in_order(tmp_path: Path) -> None:
    fasta = tmp_path / "proteins.fa"
    fasta.write_text(">same\naC\ndE\n>bad\nACDX\n>same\nFGHI\n", encoding="utf-8")

    batch = prepare_alphafold_batch(fasta, tmp_path)

    assert batch.total_records == 3
    assert [job.record_index for job in batch.jobs] == [1, 3]
    assert [job.sequence_id for job in batch.jobs] == ["same", "same"]
    assert all(job.batch_id == batch.batch_id for job in batch.jobs)
    assert batch.jobs[0].job_id != batch.jobs[1].job_id
    for job, expected in zip(batch.jobs, ["ACDE", "FGHI"]):
        payload = json.loads(job.request_path.read_text(encoding="utf-8"))
        assert payload[0]["sequences"][0]["proteinChain"]["sequence"] == expected

    failure, = batch.failed_predictions
    assert failure.record_index == 2
    assert failure.sequence_id == "bad"
    assert failure.stage == PredictionStage.VALIDATION
    assert failure.error_type and failure.message


def test_prepare_batch_recovers_after_malformed_and_short_records(tmp_path: Path) -> None:
    fasta = tmp_path / "proteins.fa"
    fasta.write_text("ACDE\n>\nFGHI\n>empty\n>short\nACD\n>good\nACDE\n>last\n")

    batch = prepare_alphafold_batch(fasta, tmp_path)

    assert batch.total_records == 6
    assert [job.record_index for job in batch.jobs] == [5]
    assert [(f.record_index, f.sequence_id) for f in batch.failed_predictions] == [
        (1, None), (2, None), (3, "empty"), (4, "short"), (6, "last"),
    ]
    assert all(f.stage == PredictionStage.VALIDATION for f in batch.failed_predictions)
    assert batch.failed_predictions[3].error_type == "IncompatibleProviderInputError"


def test_prepare_batch_continues_after_job_collision(tmp_path: Path) -> None:
    fasta = tmp_path / "proteins.fa"
    fasta.write_text(">one\nACDE\n>two\nFGHI\n")

    def prepare(
        request: PredictionRequest, output_dir: Path, batch_id: str, record_index: int
    ) -> PredictionJob:
        if record_index == 1:
            raise FileExistsError("Job directory already exists")
        return prepare_alphafold_job(request, output_dir, batch_id, record_index)

    with patch("seqforge.services.prediction_jobs.prepare_alphafold_job", side_effect=prepare):
        batch = prepare_alphafold_batch(fasta, tmp_path)

    failure, = batch.failed_predictions
    assert failure.record_index == 1
    assert failure.stage == PredictionStage.PREPARATION
    assert failure.error_type == "FileExistsError"
    assert [job.record_index for job in batch.jobs] == [2]


def test_prepare_batch_reports_empty_or_missing_file(tmp_path: Path) -> None:
    fasta = tmp_path / "empty.fa"
    with pytest.raises(FileNotFoundError):
        prepare_alphafold_batch(fasta, tmp_path)

    fasta.write_text("")
    with pytest.raises(InvalidFastaError):
        prepare_alphafold_batch(fasta, tmp_path)


def test_prepare_batch_returns_failures_when_every_protein_is_invalid(tmp_path: Path) -> None:
    fasta = tmp_path / "proteins.fa"
    fasta.write_text(">bad\nACDX\n>short\nACD\n")

    batch = prepare_alphafold_batch(fasta, tmp_path)

    assert batch.total_records == 2
    assert batch.jobs == []
    assert [f.sequence_id for f in batch.failed_predictions] == ["bad", "short"]
    assert list(tmp_path.iterdir()) == [fasta]


@pytest.mark.parametrize("error", [OSError("Disk full"), ValueError("Unexpected job error")])
def test_prepare_batch_propagates_global_and_unexpected_errors(tmp_path: Path, error: Exception) -> None:
    fasta = tmp_path / "proteins.fa"
    fasta.write_text(">one\nACDE\n")
    with patch("seqforge.services.prediction_jobs.prepare_alphafold_job", side_effect=error):
        with pytest.raises(type(error), match=str(error)):
            prepare_alphafold_batch(fasta, tmp_path)
