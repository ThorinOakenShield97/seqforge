import pytest

from seqforge.exceptions import InvalidProteinError
from seqforge.models.molecule_type import MoleculeType
from seqforge.models.sequence import Sequence
from seqforge.services.structure_prediction import ProteinValidator


def test_protein_validator_rejects_empty_sequence() -> None:
    seq = Sequence(
        id="protein1",
        sequence="",
        molecule_type=MoleculeType.PROTEIN,
    )

    with pytest.raises(InvalidProteinError):
        ProteinValidator().validate(seq)


def test_protein_validator_rejects_string_input() -> None:
    with pytest.raises(TypeError):
        ProteinValidator().validate("ACD")


@pytest.mark.parametrize("molecule_type", [MoleculeType.DNA, MoleculeType.RNA])
def test_protein_validator_rejects_non_protein_sequence(molecule_type: MoleculeType) -> None:
    seq = Sequence(
        id="seq1",
        sequence="ACG",
        molecule_type=molecule_type,
    )

    with pytest.raises(InvalidProteinError):
        ProteinValidator().validate(seq)


@pytest.mark.parametrize("sequence_id", ["", "   "])
def test_protein_validator_rejects_blank_identifier(sequence_id: str) -> None:
    seq = Sequence(
        id=sequence_id,
        sequence="ACD",
        molecule_type=MoleculeType.PROTEIN,
    )

    with pytest.raises(InvalidProteinError):
        ProteinValidator().validate(seq)


def test_protein_validator_accepts_protein_without_changing_it() -> None:
    seq = Sequence(
        id=" protein1 ",
        sequence="aCd",
        molecule_type=MoleculeType.PROTEIN,
    )

    assert ProteinValidator().validate(seq) is None
    assert seq.id == " protein1 "
    assert seq.sequence == "aCd"
    assert seq.molecule_type == MoleculeType.PROTEIN
