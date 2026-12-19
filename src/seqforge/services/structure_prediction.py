from seqforge.exceptions import InvalidProteinError
from seqforge.models.molecule_type import MoleculeType
from seqforge.models.sequence import AMINOACIDS, Sequence


class ProteinValidator:
    """Validate protein sequences for structure prediction."""

    def validate(self, sequence: Sequence) -> None:
        """Check that the input is a protein Sequence with residues and an identifier.

        Args:
            sequence: Protein sequence to validate.

        Raises:
            TypeError: If the input is not a Sequence object.
            InvalidProteinError: If the molecule type is not PROTEIN, the identifier
                is blank, or the sequence is empty or contains an invalid amino acid.
        """
        if not isinstance(sequence, Sequence):
            raise TypeError('Expected a Sequence object')

        if sequence.molecule_type != MoleculeType.PROTEIN:
            raise InvalidProteinError('Expected a protein sequence')

        if sequence.length() == 0:
            raise InvalidProteinError('Protein sequence cannot be empty')

        if not sequence.id.strip():
            raise InvalidProteinError('Protein identifier cannot be blank')

        # Sequence skips the alphabet check when constructed with a string molecule type.
        for residue in sequence.sequence:
            if not residue.isascii() or residue.upper() not in AMINOACIDS:
                raise InvalidProteinError(f'Invalid amino acid in protein: {residue!r}')
