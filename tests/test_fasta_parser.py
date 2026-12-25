from pathlib import Path

from seqforge.parsers.fasta import parse_fasta, parse_fasta_records
from seqforge.exceptions import InvalidFastaError

import pytest


def test_parse_single_sequence():
    records = parse_fasta(Path("tests/data/single_sequence.fasta"))
    # There is exactly one sequence.
    # The identifier is seq1.
    # The sequence is ATGC.
    assert len(records) == 1
    assert records[0].id == "seq1"
    assert records[0].sequence == "ATGC"

def test_parse_multiple_sequences():
    records = parse_fasta(Path("tests/data/multiple_sequence.fasta"))

    # There are two sequences.
    # The first and second identifiers are seq1 and seq2.
    # The sequences are ATGC and TTTT.
    assert len(records) == 2
    assert records[0].id == "seq1"
    assert records[0].sequence == "ATGC"
    assert records[1].id == 'seq2'
    assert records[1].sequence == 'TTTT'

def test_parse_multiline_sequence():
    records = parse_fasta(Path("tests/data/multiline_sequence.fasta"))

    # There is exactly one sequence.
    # The identifier is seq1.
    # The sequence spans multiple lines.    
    # The sequence is ATGCGGGGTTTT.
    assert len(records) == 1
    assert records[0].id == "seq1"
    assert records[0].sequence == "ATGCGGGGTTTT"

def test_parse_missing_header():
    with pytest.raises(InvalidFastaError):
        parse_fasta(Path("tests/data/invalid_missing_header.fasta"))


def test_parse_header_without_sequence():
    with pytest.raises(InvalidFastaError):
        parse_fasta(Path("tests/data/header_without_sequence.fasta"))

def test_parse_empty_file():
    with pytest.raises(InvalidFastaError):
        parse_fasta(Path("tests/data/empty_file.fasta"))

def test_parse_empty_header():
    with pytest.raises(InvalidFastaError):
        parse_fasta(Path("tests/data/empty_header.fasta"))


def test_parse_fasta_records_single_sequence():
    lines = [
        ">seq001\n",
        "ATGCGTACGT\n",
    ]

    records = parse_fasta_records(lines)

    assert len(records) == 1
    assert records[0].id == "seq001"
    assert records[0].sequence == "ATGCGTACGT"


def test_parse_fasta_records_multiple_sequences():
    lines = [
        ">seq001\n",
        "ATGC\n",
        "GTAC\n",
        ">seq002\n",
        "TTAA\n",
        "GGCC\n",
    ]

    records = parse_fasta_records(lines)

    assert len(records) == 2
    assert records[0].id == "seq001"
    assert records[0].sequence == "ATGCGTAC"
    assert records[1].id == "seq002"
    assert records[1].sequence == "TTAAGGCC"


def test_parse_fasta_records_rejects_missing_header():
    lines = [
        "ATGCGTACGT\n",
    ]

    with pytest.raises(InvalidFastaError):
        parse_fasta_records(lines)



@pytest.mark.parametrize("before,after", [
    ("", ">last\nAC\n"), (">first\nAC\n", ">last\nGT\n"), (">first\nAC\n", ""),
])
def test_empty_record_reports_identifier(tmp_path, before, after):
    path = tmp_path / "records.fa"
    path.write_text(before + ">empty_record\n" + after)
    with pytest.raises(InvalidFastaError, match="empty_record"):
        parse_fasta(path)
