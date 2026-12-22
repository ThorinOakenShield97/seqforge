import re
from pathlib import Path
from urllib.parse import unquote

from seqforge.models.feature import Feature
from seqforge.exceptions import InvalidGff3Error
from seqforge.parsers.fasta import parse_fasta_records


def parse_gff3_line(line: str) -> Feature:
    """Parse the nine tab-separated columns of one GFF3 feature.

    Args:
        line: A feature row, optionally ending in a newline.

    Returns:
        A feature with the original 1-based inclusive coordinates.
        Missing scores and phases are represented by None.

    Raises:
        InvalidGff3Error: If a column or attribute fails validation.
    """

    fields = line.rstrip('\r\n').split('\t')

    if len(fields) != 9:
        raise InvalidGff3Error('Invalid number of columns')

    if '' in fields:
        raise InvalidGff3Error('Empty column or columns.')



    seq_id = fields[0]
    source = fields[1]
    feature_type = fields[2]
    start = fields[3]
    end = fields[4]
    score = fields[5]
    strand = fields[6]
    if strand not in('+','-','.','?'):
        raise InvalidGff3Error('Invalid strand')
    phase = fields[7]
    attributes = fields[8].strip().split(';')

    try:
        start = int(start)
        if start < 1:
            raise InvalidGff3Error('Invalid start number.')

        end = int(end)
        if end < 1:
            raise InvalidGff3Error('Invalid end number.')

        if start > end:
            raise InvalidGff3Error('Start never can be greater than end.')
        
    except ValueError as e:
        raise InvalidGff3Error(e)
    

    if len(attributes) == 1 and attributes[0] == ".":
        results = {}
    else:
        results = {}
        for attribute in attributes:
            field = attribute.split('=')
            if len(field) != 2 or not field[0] or not field[1]:
                raise InvalidGff3Error(f'Expected tag=value in attribute {attribute!r}')
            # unquote checks UTF-8 but leaves malformed percent escapes untouched.
            if re.search(r'%(?![0-9A-Fa-f]{2})', attribute):
                raise InvalidGff3Error(f'Invalid percent escape in attribute {attribute!r}')
            try:
                key = unquote(field[0], errors='strict')
                value = field[1]
                # Split before decoding: %2C can be part of a single parent ID.
                if key == 'Parent' and ',' in value:
                    parents = value.split(',')
                    if '' in parents:
                        raise InvalidGff3Error(f'Empty Parent identifier in attribute {attribute!r}')
                    results[key] = [unquote(parent, errors='strict') for parent in parents]
                else:
                    results[key] = unquote(value, errors='strict')
            except UnicodeDecodeError as error:
                raise InvalidGff3Error(f'Invalid UTF-8 in attribute {attribute!r}') from error

    if score == '.':
        score = None 
    else:
        try:
            score = float(score)
        except ValueError as e:
            raise InvalidGff3Error(e)

    is_cds = feature_type in ('CDS', 'SO:0000316')
    if not is_cds and phase != '.':
        raise InvalidGff3Error('Phase must be "." for non-CDS features.')

    if phase == '.':
        phase = None
        if is_cds:
            raise InvalidGff3Error('Phase must be a number for CDS features.')
    else:
        try:
            phase = int(phase)
            if phase > 2 or phase < 0:
                raise InvalidGff3Error('Invalid phase number.')
            
        except ValueError as e:
            raise InvalidGff3Error(e)

    annotation = Feature(seqid = seq_id, source = source, type = feature_type, start = start, end = end, score = score, strand = strand, phase = phase, attributes = results)
    
    return annotation


def parse_gff3(path: Path) -> list[Feature]:
    """Parse a GFF3 file and return its annotated features.

    Args:
        path: Path to the GFF3 file.

    Returns:
        A list of parsed Feature objects.

    Raises:
        InvalidGff3Error: If the GFF3 structure or version directive is invalid.
        InvalidFastaError: If the embedded FASTA section is invalid.
        FileNotFoundError: If the specified file does not exist.
        ValueError: If an embedded sequence is incompatible with the molecule type.
    """
    results = []

    with open(path, "r", encoding="utf-8") as file:
        first = file.readline().strip()

        if first != "##gff-version 3":
            raise InvalidGff3Error("Line 1: expected ##gff-version 3")

        for line_number, line in enumerate(file, start=2):
            stripped = line.strip()

            if stripped == "##FASTA":
                # Validate the sequence section to EOF even though this API returns only features.
                parse_fasta_records(file)
                break

            # Skip comments, directives and empty lines.
            if stripped.startswith("#") or not stripped:
                continue

            # Keep the original tabs so empty columns remain visible to the row parser.
            try:
                feature = parse_gff3_line(line)
            except InvalidGff3Error as error:
                raise InvalidGff3Error(f"Line {line_number}: {error}") from error
            results.append(feature)

    return results
