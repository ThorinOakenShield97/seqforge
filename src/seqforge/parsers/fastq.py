from pathlib import Path
from seqforge.models.sequence import Sequence, MoleculeType
from seqforge.exceptions import InvalidFastqError
from seqforge.models.fastq_read import FastqRead


def parse_fastq(path: Path, molecule_type: MoleculeType = MoleculeType.DNA) -> list[FastqRead]:
    """Parse a FASTQ file and return its reads.

    Args:
        path: Path to the FASTQ file.
        molecule_type: Alphabet for the read sequences.

    Returns:
        A list of FastqRead objects.

    Raises:
        InvalidFastqError: If the FASTQ format is invalid.
    """
    records = []

    with open(path, 'r') as file:
        for header in file:
            header = header.strip()
            current_seq = file.readline().strip()
            separator = file.readline().strip()
            current_quality = file.readline().rstrip('\r\n')

            if not header.startswith('@'):
                raise InvalidFastqError('Invalid Header')

            if not header[1:].strip():
                raise InvalidFastqError('Empty id')
            
            if separator not in ('+', '+' + header[1:]):
                raise InvalidFastqError('Invalid FASTQ separator')

            if len(current_seq) != len(current_quality):
                raise InvalidFastqError('Invalid FASTQ format')

            try:
                Sequence(id=header[1:], sequence=current_seq, molecule_type=molecule_type)
                my_seq = FastqRead(id = header[1:], sequence = current_seq, quality = current_quality)
            except ValueError as error:
                raise InvalidFastqError(f'{header[1:]}: {error}') from error
            records.append(my_seq)
            
    return records