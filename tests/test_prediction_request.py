import pytest

from seqforge.exceptions import InvalidProteinError
from seqforge.models.molecule_type import MoleculeType
from seqforge.models.prediction import PredictionRequest
from seqforge.models.sequence import Sequence


def test_prediction_request_accepts_protein_without_job_name() -> None:
    seq = Sequence(id="protein1", sequence="aCd", molecule_type=MoleculeType.PROTEIN)

    request = PredictionRequest(sequence=seq)

    assert request.sequence is seq
    assert request.job_name is None


def test_prediction_request_keeps_job_name() -> None:
    seq = Sequence(id="protein1", sequence="ACDE", molecule_type=MoleculeType.PROTEIN)

    request = PredictionRequest(sequence=seq, job_name="First prediction")

    assert request.job_name == "First prediction"


@pytest.mark.parametrize("job_name", ["", "   "])
def test_prediction_request_rejects_blank_job_name(job_name: str) -> None:
    seq = Sequence(id="protein1", sequence="ACDE", molecule_type=MoleculeType.PROTEIN)

    with pytest.raises(ValueError):
        PredictionRequest(sequence=seq, job_name=job_name)


def test_prediction_request_rejects_non_protein_sequence() -> None:
    seq = Sequence(id="seq1", sequence="ACGT", molecule_type=MoleculeType.DNA)

    with pytest.raises(InvalidProteinError):
        PredictionRequest(sequence=seq)


@pytest.mark.parametrize("residue", ["X", "ß"])
def test_prediction_request_rechecks_residues_after_sequence_changes(residue: str) -> None:
    seq = Sequence(id="protein1", sequence="ACDE", molecule_type="protein")
    seq.sequence = "ACD" + residue

    with pytest.raises(InvalidProteinError):
        PredictionRequest(sequence=seq)


def test_prediction_request_accepts_valid_protein_with_string_molecule_type() -> None:
    seq = Sequence(id="protein1", sequence="aCdE", molecule_type="protein")

    request = PredictionRequest(sequence=seq)

    assert request.sequence is seq
    assert seq.sequence == "aCdE"


def test_prediction_request_rejects_non_string_job_name() -> None:
    seq = Sequence(id="protein1", sequence="ACDE", molecule_type=MoleculeType.PROTEIN)

    with pytest.raises(TypeError):
        PredictionRequest(sequence=seq, job_name=1)
