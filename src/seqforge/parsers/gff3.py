from pathlib import Path

from seqforge.models.feature import Feature
from seqforge.exceptions import InvalidGff3Error


def parse_gff3_line(line: str) -> Feature:
    """
    """

    fields = line.split('\t')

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
            if len(field) != 2:
                raise InvalidGff3Error()
            if not field[0] or not field[1]:
                raise InvalidGff3Error()
            if field[0] == 'Parent':
                if ',' not in field[1]:
                    results[field[0]] = field[1]
                else:
                    results[field[0]] = field[1].split(',')
            else:
                results[field[0]] = field[1]

    if score == '.':
        score = None 
    else:
        try:
            score = float(score)
        except ValueError as e:
            raise InvalidGff3Error(e)

    if feature_type != 'CDS' and phase != '.':
        raise InvalidGff3Error('Phase must be "." for non-CDS features.')

    if phase == '.':
        phase = None
        if feature_type == 'CDS' and not phase:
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

    results = []
    with open(path, "r", encoding="utf-8") as file:
        first = file.readline().strip()
        if first != "##gff-version 3":
            raise InvalidGff3Error("No directive in file")
        
        for line in file:
            line = line.strip()
            
            if line.startswith("#") or not line:
                continue
            
            my_seq = parse_gff3_line(line)

            results.append(my_seq)

    return results