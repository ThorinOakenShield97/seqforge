from collections.abc import Iterable, Iterator
from pathlib import Path
from seqforge.models.sequence import Sequence,MoleculeType
from seqforge.exceptions import InvalidFastaError


def iter_fasta_record_lines(lines: Iterable[str]) -> Iterator[list[str]]:
    """Group lines by FASTA header so each record can be parsed independently.

    Sequence data before the first header is yielded as one malformed record.
    """
    record = []
    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith('>') and record:
            yield record
            record = []
        record.append(line)
    if record:
        yield record

def parse_fasta(path: Path, molecule_type: MoleculeType = MoleculeType.DNA) -> list[Sequence]:
    """Parse a FASTA file and return its sequences.
    Args:
        path: Path to the FASTA file.
        molecule_type: Molecule type assigned to each parsed sequence. Defaults to DNA.

    Returns:
        A list of parsed Sequence objects

    Raises:
        InvalidFastaError: If the FASTA structure is invalid.
        ValueError: If a parsed sequence is incompatible with molecule_type.
        """
    records = []
    current_id = None
    with open(path,'r') as file:
        current_seq = ''
        for line in file: 
            # A new FASTA record begins. Save the previous sequence before starting a new one.
            if line.startswith('>'):
                if len(current_seq) != 0:
                    my_seq = Sequence(id = current_id, sequence = current_seq, molecule_type = molecule_type)
                    records.append(my_seq)
                    current_seq = ''
                current_id = line[1:].strip()
            else:
                if current_id:
                    current_seq += line.strip()
                else:
                    raise InvalidFastaError('Missing FASTA header.')
 

        # Save the last sequence after reaching the end of the file.
        if len(current_seq) == 0:
            raise InvalidFastaError('Missing sequence')
        my_seq = Sequence(id = current_id, sequence = current_seq, molecule_type = molecule_type)
        records.append(my_seq)

        
    return records

    

def parse_fasta_records(
    lines,
    molecule_type: MoleculeType = MoleculeType.DNA
) -> list[Sequence]:
    """Parse FASTA records from an iterable of lines."""

    records = []
    current_id = None
    current_seq = ''

    for line in lines:
        # Remove leading and trailing whitespace and newline characters.
        line = line.strip()

        # A new FASTA record starts whenever a header line is encountered.
        if line.startswith('>'):

            # Save the previous record before starting the next one.
            if current_id is not None:
                if not current_seq:
                    raise InvalidFastaError('Missing sequence')

                my_seq = Sequence(
                    id=current_id,
                    sequence=current_seq,
                    molecule_type=molecule_type
                )
                records.append(my_seq)

            # Extract the sequence identifier from the header.
            current_id = line[1:].strip()

            # Reject headers without an identifier.
            if not current_id:
                raise InvalidFastaError('Missing FASTA header.')

            # Reset the sequence buffer for the new record.
            current_seq = ''

        else:
            # Sequence data cannot appear before the first FASTA header.
            if current_id is None:
                raise InvalidFastaError('Missing FASTA header.')

            # Append the current line to the sequence being processed.
            current_seq += line

    # Ensure that at least one FASTA header was found.
    if current_id is None:
        raise InvalidFastaError('Missing FASTA header.')

    # The final record must contain sequence data.
    if not current_seq:
        raise InvalidFastaError('Missing sequence')

    # Save the last record, which is not followed by another header.
    my_seq = Sequence(
        id=current_id,
        sequence=current_seq,
        molecule_type=molecule_type
    )
    records.append(my_seq)

    return records

