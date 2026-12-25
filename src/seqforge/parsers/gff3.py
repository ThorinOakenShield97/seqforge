import re
from graphlib import CycleError, TopologicalSorter
from itertools import chain
from pathlib import Path
from urllib.parse import unquote

from seqforge.models.feature import Feature
from seqforge.models.molecule_type import MoleculeType
from seqforge.models.gff3_document import Gff3Document
from seqforge.exceptions import InvalidGff3Error
from seqforge.parsers.fasta import parse_fasta_records


MULTIVALUE_ATTRIBUTES = {'Parent', 'Alias', 'Note', 'Dbxref', 'Ontology_term'}
SEQID_PATTERN = re.compile(r'(?:[a-zA-Z0-9.:^*$@!+_?|-]|%[0-9a-fA-F]{2})+')


def _parse_seqid(value: str) -> str:
    if not SEQID_PATTERN.fullmatch(value):
        raise InvalidGff3Error(f'Invalid character or escape in seqid {value!r}')
    try:
        return unquote(value, errors='strict')
    except UnicodeDecodeError as error:
        raise InvalidGff3Error(f'Invalid UTF-8 in seqid {value!r}') from error


def parse_gff3_line(line: str) -> Feature:
    """Parse the nine tab-separated columns of one GFF3 feature.

    Args:
        line: A feature row, optionally ending in a newline.

    Returns:
        A feature with the original 1-based inclusive coordinates.
        Missing scores and phases are represented by None.
        Multivalued attributes are lists when more than one value is present.

    Raises:
        InvalidGff3Error: If a column or attribute fails validation.
    """

    fields = line.rstrip('\r\n').split('\t')

    if len(fields) != 9:
        raise InvalidGff3Error('Invalid number of columns')

    if '' in fields:
        raise InvalidGff3Error('Empty column or columns.')



    seq_id = _parse_seqid(fields[0])
    source = fields[1]
    feature_type = fields[2]
    start = fields[3]
    end = fields[4]
    score = fields[5]
    strand = fields[6]
    if strand not in('+','-','.','?'):
        raise InvalidGff3Error('Invalid strand')
    phase = fields[7]
    attributes = fields[8].strip().removesuffix(';').split(';')

    try:
        start = int(start)
    except ValueError as error:
        raise InvalidGff3Error(f'Expected an integer in the start column, got {start!r}') from error
    if start < 1:
        raise InvalidGff3Error('Invalid start number.')

    try:
        end = int(end)
    except ValueError as error:
        raise InvalidGff3Error(f'Expected an integer in the end column, got {end!r}') from error
    if end < 1:
        raise InvalidGff3Error('Invalid end number.')

    if start > end:
        raise InvalidGff3Error('Start never can be greater than end.')
    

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
                # Split before decoding because %2C belongs to the individual value.
                if key in MULTIVALUE_ATTRIBUTES and ',' in value:
                    values = value.split(',')
                    if '' in values:
                        reason = 'Empty Parent identifier' if key == 'Parent' else 'Empty value'
                        raise InvalidGff3Error(f'{reason} in attribute {attribute!r}')
                    results[key] = [unquote(item, errors='strict') for item in values]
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


def _validate_sequence_regions(document: Gff3Document, line_numbers: list[int]) -> None:
    """Check declared bounds after reading all directives and circular landmarks."""
    circular_lengths = document.circular_lengths
    for feature, line_number in zip(document.features, line_numbers):
        if feature.seqid not in document.sequence_regions:
            continue
        start, end = document.sequence_regions[feature.seqid]
        max_end = end
        if feature.seqid in circular_lengths:
            # A feature crossing the origin can span up to one full reference.
            max_end = feature.start + end - 1
        if not start <= feature.start <= end or feature.end > max_end:
            raise InvalidGff3Error(f"Line {line_number}: feature {feature.start}..{feature.end} "
                                   f"outside sequence-region {feature.seqid!r} {start}..{end}")


def _validate_parent_links(features: list[Feature]) -> None:
    graph = TopologicalSorter()
    for feature in features:
        parent = feature.parent
        if feature.id and parent:
            parents = parent if isinstance(parent, list) else [parent]
            graph.add(feature.id, *parents)

    try:
        graph.prepare()
    except CycleError as error:
        # graphlib reports the cycle from parent to child.
        cycle = " -> ".join(reversed(error.args[1]))
        raise InvalidGff3Error(f"Parent cycle: {cycle}") from error


def parse_gff3_document(path: Path, molecule_type: MoleculeType | str = MoleculeType.DNA) -> Gff3Document:
    """Read GFF3 annotations and any embedded FASTA records in a single pass.

    Args:
        path: Path to the GFF3 file.
        molecule_type: Alphabet shared by the embedded FASTA records.

    Returns:
        The features, embedded reference sequences and declared sequence regions.

    Raises:
        InvalidGff3Error: If the GFF3 structure or version directive is invalid.
        InvalidFastaError: If the embedded FASTA section is invalid.
        FileNotFoundError: If the specified file does not exist.
        ValueError: If an embedded sequence is incompatible with the molecule type.
    """
    if isinstance(molecule_type, str):
        molecule_type = MoleculeType(molecule_type.lower())
    features = []
    line_numbers = []
    sequences = []
    sequence_regions = {}

    with open(path, "r", encoding="utf-8") as file:
        first = file.readline().strip()

        if not re.fullmatch(r'##gff-version[ \t]+3(?:\.[0-9]+){0,2}', first):
            raise InvalidGff3Error("Line 1: expected a GFF3 version directive, e.g. ##gff-version 3")

        for line_number, line in enumerate(file, start=2):
            stripped = line.strip()

            if stripped == "##FASTA":
                sequences = parse_fasta_records(file, molecule_type)
                break

            # A nine-column row still needs validation, including its seqid.
            if line.startswith(">") and line.count("\t") != 8:
                sequences = parse_fasta_records(chain([line], file), molecule_type)
                break

            if re.match(r"^##gff-version(?:[ \t]|$)", stripped):
                raise InvalidGff3Error(f"Line {line_number}: duplicate GFF3 version directive")

            if re.match(r"^##sequence-region(?:[ \t]|$)", stripped):
                fields = stripped.split()
                if len(fields) != 4:
                    raise InvalidGff3Error(f"Line {line_number}: expected ##sequence-region seqid start end")
                try:
                    seqid = _parse_seqid(fields[1])
                    if not all(re.fullmatch(r"[0-9]+", value) for value in fields[2:]):
                        raise ValueError
                    start, end = int(fields[2]), int(fields[3])
                except InvalidGff3Error as error:
                    raise InvalidGff3Error(f"Line {line_number}: {error}") from error
                except ValueError as error:
                    raise InvalidGff3Error(f"Line {line_number}: expected integer sequence-region coordinates") from error
                if start < 1 or end < start:
                    raise InvalidGff3Error(f"Line {line_number}: invalid sequence-region interval {start}..{end}")
                if seqid in sequence_regions:
                    raise InvalidGff3Error(f"Line {line_number}: duplicate sequence-region for {seqid!r}")
                sequence_regions[seqid] = (start, end)
                continue

            # Skip comments, other directives and empty lines.
            if stripped.startswith("#") or not stripped:
                continue

            # Keep the original tabs so empty columns remain visible to the row parser.
            try:
                feature = parse_gff3_line(line)
            except InvalidGff3Error as error:
                raise InvalidGff3Error(f"Line {line_number}: {error}") from error
            features.append(feature)
            line_numbers.append(line_number)

    document = Gff3Document(features=features, sequences=sequences, sequence_regions=sequence_regions)
    if sequence_regions:
        _validate_sequence_regions(document, line_numbers)

    _validate_parent_links(features)
    return document


def parse_gff3(path: Path, molecule_type: MoleculeType | str = MoleculeType.DNA) -> list[Feature]:
    """Return annotation rows in file order after validating the whole file."""
    return parse_gff3_document(path, molecule_type).features
