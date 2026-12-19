import json
from pathlib import Path
from zipfile import ZipFile

import pytest

from seqforge.exceptions import InvalidPredictionResultError
from seqforge.providers.alphafold.results import find_alphafold_job
from seqforge.services.prediction_jobs import prepare_alphafold_sequence


def test_find_alphafold_job_uses_request_inside_renamed_zip(tmp_path: Path) -> None:
    prepare_alphafold_sequence("ACDE", tmp_path)
    job = prepare_alphafold_sequence("ACDE", tmp_path)
    request = json.loads(job.request_path.read_text(encoding="utf-8"))
    request[0]["modelSeeds"] = ["123"]
    archive_path = tmp_path / "my download.zip"
    with ZipFile(archive_path, "w") as archive:
        archive.writestr("download/fold_job_job_request.json", json.dumps(request))

    assert find_alphafold_job(archive_path, tmp_path) == job.request_path.parent
    metadata = json.loads((job.request_path.parent / "job.json").read_text(encoding="utf-8"))
    assert metadata["status"] == "prepared"


@pytest.mark.parametrize("change", ["unknown_job", "different_sequence", "second_copy", "extra_entity"])
def test_find_alphafold_job_rejects_mismatched_download(tmp_path: Path, change: str) -> None:
    job = prepare_alphafold_sequence("ACDE", tmp_path)
    request = json.loads(job.request_path.read_text(encoding="utf-8"))
    chain = request[0]["sequences"][0]["proteinChain"]
    if change == "unknown_job":
        request[0]["name"] = "0" * 32 + "_cli"
    elif change == "different_sequence":
        chain["sequence"] = "FGHI"
    elif change == "second_copy":
        chain["count"] = 2
    else:
        request[0]["sequences"].append({"proteinChain": {"sequence": "FGHI", "count": 1}})
    archive_path = tmp_path / "download.zip"
    with ZipFile(archive_path, "w") as archive:
        archive.writestr("fold_job_job_request.json", json.dumps(request))

    with pytest.raises(InvalidPredictionResultError):
        find_alphafold_job(archive_path, tmp_path)


@pytest.mark.parametrize("entries", [[], ["bad JSON"], ["[]", "[]"]])
def test_find_alphafold_job_rejects_unusable_request(tmp_path: Path, entries: list[str]) -> None:
    archive_path = tmp_path / "download.zip"
    with ZipFile(archive_path, "w") as archive:
        for index, content in enumerate(entries):
            archive.writestr(f"fold_{index}_job_request.json", content)

    with pytest.raises(InvalidPredictionResultError):
        find_alphafold_job(archive_path, tmp_path)
