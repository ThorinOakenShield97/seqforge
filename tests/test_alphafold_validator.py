import pytest

from seqforge.exceptions import IncompatibleProviderInputError
from seqforge.models.molecule_type import MoleculeType
from seqforge.models.sequence import Sequence
from seqforge.providers.alphafold.server import AlphaFoldValidator


@pytest.mark.parametrize("length", [3, 5001])
def test_alphafold_validator_rejects_unsupported_length(length: int) -> None:
    seq = Sequence(id="protein1", sequence="A" * length, molecule_type=MoleculeType.PROTEIN)

    with pytest.raises(IncompatibleProviderInputError):
        AlphaFoldValidator().validate(seq)


@pytest.mark.parametrize("length", [4, 5000])
def test_alphafold_validator_accepts_length_at_limits(length: int) -> None:
    seq = Sequence(id="protein1", sequence="A" * length, molecule_type=MoleculeType.PROTEIN)

    assert AlphaFoldValidator().validate(seq) is None
