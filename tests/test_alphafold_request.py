import json
from pathlib import Path

import pytest

from seqforge.exceptions import IncompatibleProviderInputError, InvalidProteinError
from seqforge.models.molecule_type import MoleculeType
from seqforge.models.prediction import PredictionRequest
from seqforge.models.sequence import Sequence
from seqforge.providers.alphafold.server import write_alphafold_request


@pytest.mark.parametrize("job_name", [None, 'Trial "A"'])
def test_write_alphafold_request_for_one_protein(tmp_path: Path, job_name: str | None) -> None:
    seq = Sequence(id="protein1", sequence="aCdE", molecule_type=MoleculeType.PROTEIN)
    request = PredictionRequest(sequence=seq, job_name=job_name)
    path = tmp_path / "request.json"

    write_alphafold_request(request, path)

    assert json.loads(path.read_text(encoding="utf-8")) == [{
        "name": "Trial_A" if job_name is not None else "protein1",
        "modelSeeds": [],
        "sequences": [{"proteinChain": {"sequence": "ACDE", "count": 1}}],
        "dialect": "alphafoldserver",
        "version": 1,
    }]
    assert seq.sequence == "aCdE"


def test_write_alphafold_request_rejects_short_protein(tmp_path: Path) -> None:
    seq = Sequence(id="protein1", sequence="ACD", molecule_type=MoleculeType.PROTEIN)
    path = tmp_path / "request.json"

    with pytest.raises(IncompatibleProviderInputError):
        write_alphafold_request(PredictionRequest(seq), path)

    assert not path.exists()


def test_write_alphafold_request_rechecks_changed_sequence(tmp_path: Path) -> None:
    seq = Sequence(id="protein1", sequence="ACDE", molecule_type=MoleculeType.PROTEIN)
    request = PredictionRequest(seq)
    seq.sequence = "ACDX"
    path = tmp_path / "request.json"

    with pytest.raises(InvalidProteinError):
        write_alphafold_request(request, path)

    assert not path.exists()


def test_write_alphafold_request_preserves_existing_file(tmp_path: Path) -> None:
    seq = Sequence(id="protein1", sequence="ACDE", molecule_type=MoleculeType.PROTEIN)
    path = tmp_path / "request.json"
    path.write_text("original", encoding="utf-8")

    with pytest.raises(FileExistsError):
        write_alphafold_request(PredictionRequest(seq), path)

    assert path.read_text(encoding="utf-8") == "original"



def test_server_name_for_rcsb_fasta_title(tmp_path: Path) -> None:
    title = "1AO6_1|Chains A, B|SERUM ALBUMIN|Homo sapiens (9606)"
    seq = Sequence(id=title, sequence="ACDE", molecule_type=MoleculeType.PROTEIN)
    path = tmp_path / "request.json"
    job_id = "a" * 32
    write_alphafold_request(PredictionRequest(seq), path, job_id=job_id)

    name = json.loads(path.read_text())[0]["name"]
    assert name.startswith(job_id + "_1AO6_1")
    assert set(name) <= set("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")
    assert seq.id == title
