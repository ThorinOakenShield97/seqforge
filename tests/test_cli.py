import csv
import json
from pathlib import Path

import pytest

from typer.testing import CliRunner
from seqforge.cli import app
from importlib.metadata import version
from seqforge.commands.input import resolve_input
from seqforge.exceptions import InvalidFastaError
from seqforge.commands.input import (InputSource, resolve_input)
from seqforge.models.molecule_type import MoleculeType


def test_version_command():
    runner = CliRunner()

    result = runner.invoke(app, ["version"])

    assert result.exit_code == 0


def test_version_command_shows_package_version():
    runner = CliRunner()
    result = runner.invoke(app, ["version"])
    assert f"Version: {version('seqforge')}" in result.stdout


def test_gc_command():
    runner = CliRunner()
    result = runner.invoke(app, ["gc", "ATGC"])

    assert result.exit_code == 0
    assert result.stdout.strip() == "GC content: 50.0%"

def test_gc_command_rejects_empty_sequence():
    runner = CliRunner()

    result = runner.invoke(app, ["gc", ""])

    assert result.exit_code != 0
    assert "Cannot calculate GC content of an empty sequence." in result.output

def test_translate_command():
    runner = CliRunner()

    result = runner.invoke(app, ["translate", "ATGAAATAG"])

    assert result.exit_code == 0
    assert result.stdout.strip() == "Protein: MK"

def test_translate_command_without_start_codon():
    runner = CliRunner()

    result = runner.invoke(app, ["translate", "CCCGGG"])

    assert result.exit_code == 0
    assert result.stdout.strip() == "No start codon found."

def test_translate_command_with_frame():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["translate", "AATGAAATAG", "--frame", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == "Protein: MK"

def test_orf_command():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", "ATGAAATAG"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == "ATGAAATAG"

def test_orf_command_with_frame():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", "AATGAAATAG", "--frame", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == "ATGAAATAG"

def test_orf_command_with_reverse_strand():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", "CGACTACATGTGA", "--strand", "reverse"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == "ATGTAG"

def test_orf_command_with_both_strands():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", "CGACTACATGTGA", "--strand", "both"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "Forward:",
        "ATGTGA",
        "Reverse:",
        "ATGTAG",
    ]

def test_orf_command_with_both_strands_and_frame():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", "CGACTACATGTGA", "--strand", "both", "--frame", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "Forward:",
        "ATGTGA",
        "Reverse:",
        "ATGTAG",
    ]

def test_orf_command_rejects_invalid_frame():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", "ATGAAATAG", "--frame", "4"],
    )

    assert result.exit_code != 0
    assert "Invalid Frame" in result.output

def test_stats_command():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["stats", "ATGC"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == (
        "Length: 4\n"
        "GC content: 50.0%\n"
        "Base counts:\n"
        "A: 1\n"
        "C: 1\n"
        "G: 1\n"
        "T: 1\n"
        "Base frequencies:\n"
        "A: 25.0%\n"
        "C: 25.0%\n"
        "G: 25.0%\n"
        "T: 25.0%"
    )

def test_stats_command_rejects_empty_sequence():
    runner = CliRunner()

    result = runner.invoke(app, ["stats", ""])

    assert result.exit_code != 0
    assert "Cannot calculate statistics for an empty sequence." in result.output

def test_stats_command_accepts_fasta_file(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nATGC\n")

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout.strip() == (
        ">seq1\n"
        "Length: 4\n"
        "GC content: 50.0%\n"
        "Base counts:\n"
        "A: 1\n"
        "C: 1\n"
        "G: 1\n"
        "T: 1\n"
        "Base frequencies:\n"
        "A: 25.0%\n"
        "C: 25.0%\n"
        "G: 25.0%\n"
        "T: 25.0%"
    )

def test_stats_command_accepts_multiple_fasta_records(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\n"
        "ATGC\n"
        ">seq2\n"
        "AATT\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout.strip() == (
        ">seq1\n"
        "Length: 4\n"
        "GC content: 50.0%\n"
        "Base counts:\n"
        "A: 1\n"
        "C: 1\n"
        "G: 1\n"
        "T: 1\n"
        "Base frequencies:\n"
        "A: 25.0%\n"
        "C: 25.0%\n"
        "G: 25.0%\n"
        "T: 25.0%\n"
        ">seq2\n"
        "Length: 4\n"
        "GC content: 0.0%\n"
        "Base counts:\n"
        "A: 2\n"
        "T: 2\n"
        "Base frequencies:\n"
        "A: 50.0%\n"
        "T: 50.0%"
    )

def test_stats_command_rejects_missing_input_file():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["stats", "does-not-exist.fasta"],
    )

    assert result.exit_code != 0
    assert "Input file not found: does-not-exist.fasta" in result.output

def test_stats_command_rejects_invalid_fasta(tmp_path):
    fasta = tmp_path / "invalid.fasta"
    fasta.write_text("ATGC\n")

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fasta)])

    assert result.exit_code != 0
    assert "Missing FASTA header." in result.output

def test_resolve_input_accepts_literal_sequence():
    resolved = resolve_input("ATGC")

    assert resolved.source == InputSource.LITERAL
    assert len(resolved.sequences) == 1
    assert resolved.sequences[0].id == "cli"
    assert resolved.sequences[0].sequence == "ATGC"

def test_resolve_input_reads_fasta(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nATGC\n")

    resolved = resolve_input(str(fasta))

    assert resolved.source == InputSource.FASTA
    assert len(resolved.sequences) == 1
    assert resolved.sequences[0].id == "seq1"
    assert resolved.sequences[0].sequence == "ATGC"

def test_resolve_input_rejects_missing_fasta_file():
    with pytest.raises(FileNotFoundError, match="Input file not found: missing.fasta"):
        resolve_input("missing.fasta")

def test_resolve_input_rejects_invalid_fasta(tmp_path):
    fasta = tmp_path / "invalid.fasta"
    fasta.write_text("ATGC\n")

    with pytest.raises(InvalidFastaError):
        resolve_input(str(fasta))

def test_gc_command_accepts_fasta_file(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nATGC\n")

    runner = CliRunner()
    result = runner.invoke(app, ["gc", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout.strip() == (
        ">seq1\n"
        "GC content: 50.0%"
    )

def test_gc_command_accepts_multiple_fasta_records(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\n"
        "ATGC\n"
        ">seq2\n"
        "AATT\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["gc", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "GC content: 50.0%",
        ">seq2",
        "GC content: 0.0%",
    ]
def test_translate_command_accepts_fasta_file(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">gene1\nATGAAATAG\n")

    runner = CliRunner()
    result = runner.invoke(app, ["translate", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout.strip() == (
        ">gene1\n"
        "Protein: MK"
    )

def test_translate_command_accepts_multiple_fasta_records(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">gene1\n"
        "ATGAAATAG\n"
        ">gene2\n"
        "ATGCCCTAA\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["translate", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">gene1",
        "Protein: MK",
        ">gene2",
        "Protein: MP",
    ]

def test_translate_command_handles_missing_start_in_fasta(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">gene1\n"
        "ATGAAATAG\n"
        ">gene2\n"
        "CCCGGG\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["translate", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">gene1",
        "Protein: MK",
        ">gene2",
        "No start codon found.",
    ]

def test_orf_command_accepts_fasta_file(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nATGAAATAG\n")

    runner = CliRunner()
    result = runner.invoke(app, ["orf", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout.strip() == (
        ">seq1\n"
        "ATGAAATAG"
    )

def test_orf_command_accepts_multiple_fasta_records(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\n"
        "ATGAAATAG\n"
        ">seq2\n"
        "ATGCCCTAA\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["orf", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "ATGAAATAG",
        ">seq2",
        "ATGCCCTAA",
    ]

def test_orf_command_with_both_strands_without_reverse_orf():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", "AATGTAAAA", "--strand", "both", "--frame", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "Forward:",
        "ATGTAA",
        "Reverse:",
        "No ORFs found.",
    ]

def test_gc_command_rejects_invalid_fasta(tmp_path):
    fasta = tmp_path / "invalid.fasta"
    fasta.write_text("ATGC\n")

    runner = CliRunner()
    result = runner.invoke(app, ["gc", str(fasta)])

    assert result.exit_code != 0
    assert "Missing FASTA header." in result.output

def test_translate_command_rejects_invalid_fasta(tmp_path):
    fasta = tmp_path / "invalid.fasta"
    fasta.write_text("ATGC\n")

    runner = CliRunner()
    result = runner.invoke(app, ["translate", str(fasta)])

    assert result.exit_code != 0
    assert "Missing FASTA header." in result.output

def test_translate_command_rejects_missing_input_file():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["translate", "missing.fasta"],
    )

    assert result.exit_code != 0
    assert "Input file not found: missing.fasta" in result.output

def test_orf_command_rejects_invalid_fasta(tmp_path):
    fasta = tmp_path / "invalid.fasta"
    fasta.write_text("ATGC\n")

    runner = CliRunner()
    result = runner.invoke(app, ["orf", str(fasta)])

    assert result.exit_code != 0
    assert "Missing FASTA header." in result.output

def test_orf_command_rejects_missing_input_file():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", "missing.fasta"],
    )

    assert result.exit_code != 0
    assert "Input file not found: missing.fasta" in result.output

def test_transcribe_command():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["transcribe", "ATGC"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == "AUGC"

def test_transcribe_command_with_template_strand():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["transcribe", "GCAT", "--strand", "template"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == "AUGC"

def test_transcribe_command_accepts_fasta_with_template_strand(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nGCAT\n")

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["transcribe", str(fasta), "--strand", "template"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "AUGC",
    ]
def test_transcribe_command_accepts_multiple_fasta_records(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\n"
        "ATGC\n"
        ">seq2\n"
        "GCAT\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["transcribe", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "AUGC",
        ">seq2",
        "GCAU",
    ]

def test_transcribe_command_rejects_invalid_fasta(tmp_path):
    fasta = tmp_path / "invalid.fasta"
    fasta.write_text("ATGC\n")

    runner = CliRunner()
    result = runner.invoke(app, ["transcribe", str(fasta)])

    assert result.exit_code != 0
    assert "Missing FASTA header." in result.output

def test_transcribe_command_rejects_missing_input_file():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["transcribe", "missing.fasta"],
    )

    assert result.exit_code != 0
    assert "Input file not found: missing.fasta" in result.output

def test_transcribe_command_with_both_strands():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["transcribe", "ATGC", "--strand", "both"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "Coding:",
        "AUGC",
        "Template:",
        "GCAU",
    ]

def test_transcribe_command_with_both_strands_fasta(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nATGC\n")

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["transcribe", str(fasta), "--strand", "both"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "Coding:",
        "AUGC",
        "Template:",
        "GCAU",
    ]

def test_transcribe_command_with_both_strands_multiple_fasta_records(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\n"
        "ATGC\n"
        ">seq2\n"
        "GCAT\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["transcribe", str(fasta), "--strand", "both"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "Coding:",
        "AUGC",
        "Template:",
        "GCAU",
        ">seq2",
        "Coding:",
        "GCAU",
        "Template:",
        "AUGC",
    ]

def test_resolve_input_reads_fastq(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
    )

    resolved = resolve_input(str(fastq))

    assert resolved.source == InputSource.FASTQ
    assert len(resolved.records) == 1
    assert resolved.records[0].id == "read1"

def test_stats_command_accepts_fastq_file(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fastq)])

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@read1",
        "Length: 4",
        "GC content: 50.0%",
        "Mean quality: 40.0",
        "Min quality: 40",
        "Max quality: 40",
        "Reads: 1",
        "Mean read length: 4.0",
        "Overall mean quality: 40.0",
        "Mean GC content: 50.0%",
        "Min read length: 4",
        "Max read length: 4"
    ]

def test_stats_command_reports_fastq_quality(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IHGF\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fastq)])

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@read1",
        "Length: 4",
        "GC content: 50.0%",
        "Mean quality: 38.5",
        "Min quality: 37",
        "Max quality: 40",
        "Reads: 1",
        "Mean read length: 4.0",
        "Overall mean quality: 38.5",
        "Mean GC content: 50.0%",
        "Min read length: 4",
        "Max read length: 4"
    ]

def test_gc_command_accepts_fastq_file(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["gc", str(fastq)])

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@read1",
        "GC content: 50.0%"
    ]

def test_gc_command_accepts_multiple_fastq_records(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
        "@read2\n"
        "AATT\n"
        "+\n"
        "HHHH\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["gc", str(fastq)])

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@read1",
        "GC content: 50.0%",
        "@read2",
        "GC content: 0.0%",
    ]

def test_stats_command_reports_fastq_read_count(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
        "@read2\n"
        "AATT\n"
        "+\n"
        "HHHH\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fastq)])

    assert result.exit_code == 0
    assert "Reads: 2" in result.stdout

def test_stats_command_reports_mean_fastq_read_length(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
        "@read2\n"
        "AATTGG\n"
        "+\n"
        "HHHHHH\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fastq)])

    assert result.exit_code == 0
    assert "Reads: 2" in result.stdout
    assert "Mean read length: 5.0" in result.stdout

def test_stats_command_reports_mean_fastq_quality(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
        "@read2\n"
        "AATT\n"
        "+\n"
        "HHHH\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fastq)])

    assert result.exit_code == 0
    assert "Reads: 2" in result.stdout
    assert "Mean read length: 4.0" in result.stdout
    assert "Overall mean quality: 39.5" in result.stdout

def test_stats_command_reports_mean_fastq_gc_content(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
        "@read2\n"
        "AATT\n"
        "+\n"
        "HHHH\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fastq)])

    assert result.exit_code == 0
    assert "Reads: 2" in result.stdout
    assert "Mean read length: 4.0" in result.stdout
    assert "Overall mean quality: 39.5" in result.stdout
    assert "Mean GC content: 25.0%" in result.stdout

def test_kmer_command():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "ATGC", "--k", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "AT",
        "TG",
        "GC",
    ]

def test_kmer_command_accepts_fasta_file(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nATGC\n")

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fasta), "--k", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "AT",
        "TG",
        "GC",
    ]

def test_kmer_command_accepts_multiple_fasta_records(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\n"
        "ATGC\n"
        ">seq2\n"
        "AATT\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fasta), "--k", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "AT",
        "TG",
        "GC",
        ">seq2",
        "AA",
        "AT",
        "TT",
    ]

def test_kmer_command_with_counts():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "ATAT", "--k", "2", "--counts"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "AT: 2",
        "TA: 1",
    ]

def test_kmer_command_with_counts_accepts_fasta_file(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nATAT\n")

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fasta), "--k", "2", "--counts"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "AT: 2",
        "TA: 1",
    ]

def test_kmer_command_with_counts_multiple_fasta_records(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\n"
        "ATAT\n"
        ">seq2\n"
        "AATT\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fasta), "--k", "2", "--counts"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "AT: 2",
        "TA: 1",
        ">seq2",
        "AA: 1",
        "AT: 1",
        "TT: 1",
    ]

def test_kmer_command_accepts_fastq_file(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATAT\n"
        "+\n"
        "IIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fastq), "--k", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@read1",
        "AT",
        "TA",
        "AT",
    ]

def test_kmer_command_with_counts_accepts_fastq_file(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATAT\n"
        "+\n"
        "IIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fastq), "--k", "2", "--counts"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@read1",
        "AT: 2",
        "TA: 1",
    ]

def test_kmer_command_accepts_multiple_fastq_records(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATAT\n"
        "+\n"
        "IIII\n"
        "@read2\n"
        "AATT\n"
        "+\n"
        "HHHH\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fastq), "--k", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@read1",
        "AT",
        "TA",
        "AT",
        "@read2",
        "AA",
        "AT",
        "TT",
    ]

def test_kmer_command_rejects_non_positive_k():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "ATGC", "--k", "0"],
    )

    assert result.exit_code != 0

def test_stats_command_reports_min_fastq_read_length(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
        "@read2\n"
        "AATTGG\n"
        "+\n"
        "HHHHHH\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fastq)])

    assert result.exit_code == 0
    assert "Min read length: 4" in result.stdout

def test_stats_command_reports_max_fastq_read_length(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
        "@read2\n"
        "AATTGG\n"
        "+\n"
        "HHHHHH\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["stats", str(fastq)])

    assert result.exit_code == 0
    assert "Max read length: 6" in result.stdout

def test_translate_command_accepts_rna_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["translate", "AUGAAAUAG", "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == "Protein: MK"

def test_resolve_input_accepts_molecule_type():
    resolved = resolve_input("AUGC", molecule_type="RNA")

    assert resolved.sequences[0].molecule_type == MoleculeType.RNA

def test_resolve_input_reads_fasta_with_molecule_type(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nAUGC\n")

    resolved = resolve_input(str(fasta), molecule_type="RNA")

    assert resolved.sequences[0].molecule_type == MoleculeType.RNA

def test_gc_command_accepts_rna_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["gc", "AUGC", "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == "GC content: 50.0%"

def test_gc_command_rejects_protein_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["gc", "MKWVTF", "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code != 0
    assert "Proteins do not have Gs or Cs" in result.output

def test_stats_command_accepts_rna_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["stats", "AUGC", "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert "Length: 4" in result.stdout
    assert "GC content: 50.0%" in result.stdout
    assert "U: 1" in result.stdout

def test_orf_command_accepts_rna_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", "AUGAAAUAG", "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == "AUGAAAUAG"

def test_orf_command_rejects_protein_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", "MKWVTF", "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code != 0

def test_transcribe_command_rejects_rna_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["transcribe", "AUGC", "--molecule-type", "RNA"],
    )

    assert result.exit_code != 0

def test_transcribe_command_rejects_protein_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["transcribe", "MKWVTF", "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code != 0

def test_kmer_command_accepts_protein_sequence():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "MKWVTF", "--k", "2", "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "MK",
        "KW",
        "WV",
        "VT",
        "TF",
    ]

def test_stats_command_accepts_protein_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["stats", "MKWVTFM", "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code == 0
    assert "Length: 7" in result.stdout
    assert "Amino acid counts:" in result.stdout
    assert "M: 2" in result.stdout
    assert "F: 1" in result.stdout
    assert "Amino acid frequencies:" in result.stdout
    assert "M: " in result.stdout

def test_translate_command_accepts_rna_fasta_with_molecule_type(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">gene1\nAUGAAAUAG\n")

    runner = CliRunner()

    result = runner.invoke(
        app,
        ["translate", str(fasta), "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">gene1",
        "Protein: MK",
    ]

def test_translate_command_accepts_fastq_rna(tmp_path):
    fastq = tmp_path / "rna.fastq"
    fastq.write_text(
        "@seq1\nAUGAAAUAG\n+\nIIIIIIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["translate", str(fastq), "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "Protein: MK\n"
    )

def test_gc_command_accepts_rna_fasta_with_molecule_type(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nAUGC\n")

    runner = CliRunner()

    result = runner.invoke(
        app,
        ["gc", str(fasta), "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "GC content: 50.0%",
    ]

def test_orf_command_accepts_rna_fasta_with_molecule_type(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nAUGAAAUAG\n")

    runner = CliRunner()

    result = runner.invoke(
        app,
        ["orf", str(fasta), "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "AUGAAAUAG",
    ]

def test_orf_command_accepts_fastq(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@seq1\nATGAAATAG\n+\nIIIIIIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["orf", str(fastq)],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "ATGAAATAG\n"
    )

def test_orf_command_accepts_fastq_multiple_records(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@seq1\nATGAAATAG\n+\nIIIIIIIII\n"
        "@seq2\nATGCCCTAA\n+\nIIIIIIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["orf", str(fastq)])

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "ATGAAATAG\n"
        "@seq2\n"
        "ATGCCCTAA\n"
    )

def test_orf_command_fastq_accepts_rna(tmp_path):
    fastq = tmp_path / "rna.fastq"
    fastq.write_text(
        "@seq1\nAUGAAAUAA\n+\nIIIIIIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["orf", str(fastq), "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "AUGAAAUAA\n"
    )

def test_orf_command_fastq_reverse_strand(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@seq1\nTTATTTCAT\n+\nIIIIIIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["orf", str(fastq), "--strand", "reverse"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "ATGAAATAA\n"
    )

def test_transcribe_command_fastq_forward_strand(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@seq1\nATGC\n+\nIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["transcribe", str(fastq), "--strand", "coding"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "AUGC\n"
    )

def test_transcribe_command_fastq_both_strands(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@seq1\nATGC\n+\nIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["transcribe", str(fastq), "--strand", "both"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "Coding:\n"
        "AUGC\n"
        "Template:\n"
        "GCAU\n"
    )

def test_stats_command_accepts_rna_fastq_with_molecule_type(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "AUGC\n"
        "+\n"
        "IIII\n"
    )

    runner = CliRunner()

    result = runner.invoke(
        app,
        ["stats", str(fastq), "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert "GC content: 50.0%" in result.stdout

def test_gc_command_accepts_rna_fastq_with_molecule_type(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "AUGC\n"
        "+\n"
        "IIII\n"
    )

    runner = CliRunner()

    result = runner.invoke(
        app,
        ["gc", str(fastq), "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@read1",
        "GC content: 50.0%",
    ]

def test_stats_command_accepts_protein_fastq_with_molecule_type(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "MKWVTF\n"
        "+\n"
        "IIIIII\n"
    )

    runner = CliRunner()

    result = runner.invoke(
        app,
        ["stats", str(fastq), "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code == 0
    assert "Length: 6" in result.stdout
    assert "Amino acid counts:" in result.stdout
    assert "M: 1" in result.stdout

def test_filter_command_fasta_by_min_length(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">short\n"
        "AT\n"
        ">medium\n"
        "ATGC\n"
        ">long\n"
        "ATGCGG\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["filter", str(fasta), "--min-length", "4"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">medium",
        "ATGC",
        ">long",
        "ATGCGG",
    ]


def test_filter_command_fasta_by_motif(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\n"
        "ATGCGT\n"
        ">seq2\n"
        "GGGCCC\n"
        ">seq3\n"
        "TTATGC\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["filter", str(fasta), "--motif", "ATG"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "ATGCGT",
        ">seq3",
        "TTATGC",
    ]


def test_filter_command_fasta_by_min_and_max_length(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">short\n"
        "AT\n"
        ">valid1\n"
        "ATGC\n"
        ">valid2\n"
        "ATGCG\n"
        ">long\n"
        "ATGCGGC\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        [
            "filter",
            str(fasta),
            "--min-length",
            "4",
            "--max-length",
            "5",
        ],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">valid1",
        "ATGC",
        ">valid2",
        "ATGCG",
    ]


def test_filter_command_combines_criteria_with_and(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">short_motif\n"
        "ATG\n"
        ">long_no_motif\n"
        "GGGGGG\n"
        ">long_motif\n"
        "ATGCGC\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        [
            "filter",
            str(fasta),
            "--min-length",
            "4",
            "--motif",
            "ATG",
        ],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">long_motif",
        "ATGCGC",
    ]


def test_filter_command_fastq_by_min_quality(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@low\n"
        "ATGC\n"
        "+\n"
        "!!!!\n"
        "@high\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["filter", str(fastq), "--min-quality", "40"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@high",
        "ATGC",
        "+",
        "IIII",
    ]


def test_filter_command_rejects_min_quality_for_fasta(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nATGC\n")

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["filter", str(fasta), "--min-quality", "30"],
    )

    assert result.exit_code != 0



def test_filter_command_requires_at_least_one_filter(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(">seq1\nATGC\n")

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["filter", str(fasta)],
    )

    assert result.exit_code != 0

def test_filter_command_literal_sequence_by_min_length():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["filter", "ATGC", "--min-length", "4"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
    "ATGC",
    ]

def test_filter_command_literal_sequence_by_motif():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["filter", "ATGCGT", "--motif", "ATG"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "ATGCGT",
    ]

def test_filter_command_literal_sequence_without_matching_motif():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["filter", "ATGCGT", "--motif", "CCC"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == ""

def test_filter_command_literal_combines_length_and_motif():
    runner = CliRunner()

    result = runner.invoke(
        app,
        [
            "filter",
            "ATGCGT",
            "--min-length",
            "6",
            "--motif",
            "ATG",
        ],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == "ATGCGT"

def test_filter_command_literal_sequence_by_max_length():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["filter", "ATGCGT", "--max-length", "5"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip() == ""

def test_filter_command_rejects_min_quality_for_literal():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["filter", "ATGC", "--min-quality", "30"],
    )

    assert result.exit_code != 0

def test_gc_command_with_window_size(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(
        ">seq1\n"
        "ATGCATGC\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["gc", str(fasta), "--window-size", "4"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "positions 1 to 4: 50.0%",
        "positions 2 to 5: 50.0%",
        "positions 3 to 6: 50.0%",
        "positions 4 to 7: 50.0%",
        "positions 5 to 8: 50.0%",
    ]

def test_gc_command_with_window_size_multiple_fasta_records(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\n"
        "ATGC\n"
        ">seq2\n"
        "GGGG\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["gc", str(fasta), "--window-size", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        ">seq1",
        "positions 1 to 2: 0.0%",
        "positions 2 to 3: 50.0%",
        "positions 3 to 4: 100.0%",
        ">seq2",
        "positions 1 to 2: 100.0%",
        "positions 2 to 3: 100.0%",
        "positions 3 to 4: 100.0%",
    ]

def test_gc_command_literal_with_window_size():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["gc", "ATGC", "--window-size", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "positions 1 to 2: 0.0%",
        "positions 2 to 3: 50.0%",
        "positions 3 to 4: 100.0%",
    ]

def test_gc_command_fastq_with_window_size(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["gc", str(fastq), "--window-size", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@read1",
        "positions 1 to 2: 0.0%",
        "positions 2 to 3: 50.0%",
        "positions 3 to 4: 100.0%",
    ]

def test_gc_command_fastq_with_window_size_multiple_records(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@read1\n"
        "ATGC\n"
        "+\n"
        "IIII\n"
        "@read2\n"
        "GGGG\n"
        "+\n"
        "IIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["gc", str(fastq), "--window-size", "2"],
    )

    assert result.exit_code == 0
    assert result.stdout.strip().splitlines() == [
        "@read1",
        "positions 1 to 2: 0.0%",
        "positions 2 to 3: 50.0%",
        "positions 3 to 4: 100.0%",
        "@read2",
        "positions 1 to 2: 100.0%",
        "positions 2 to 3: 100.0%",
        "positions 3 to 4: 100.0%",
    ]

def test_align_command_fasta_multiple_sequences(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\nATGC\n"
        ">seq2\nATC\n"
        ">seq3\nATGC\n"
    )

    runner = CliRunner()

    result = runner.invoke(
        app,
        ["align", str(fasta)],
    )
    print(result.output)

    assert result.exit_code == 0
    assert result.stdout == (
        "ATGC\n"
        "AT-C\n"
        "ATGC\n"
    )

def test_align_command_fastq_multiple_sequences(tmp_path):
    fastq = tmp_path / "sequences.fastq"
    fastq.write_text(
    "@seq1\nATGC\n"
    "+\nIIII\n"
    "@seq2\nATC\n"
    "+\nIII\n"
    "@seq3\nATGC\n"
    "+\nIIII\n"
    )

    runner = CliRunner()

    result = runner.invoke(
        app,
        ["align", str(fastq)],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "ATGC\n"
        "AT-C\n"
        "ATGC\n"
    )

def test_align_command_literal():
    runner = CliRunner()

    result = runner.invoke(app, ["align", "ATGC"])

    assert result.exit_code == 0
    assert result.stdout == "ATGC\n"

def test_align_command_fasta_multiple_gaps(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\nATGC\n"
        ">seq2\nAGC\n"
        ">seq3\nATC\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["align", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout == (
        "ATGC\n"
        "A-GC\n"
        "AT-C\n"
    )

def test_align_command_accepts_rna(tmp_path):
    fasta = tmp_path / "rna.fasta"
    fasta.write_text(
        ">seq1\nAUGC\n"
        ">seq2\nAUCC\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["align", str(fasta), "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "AUGC\n"
        "AUCC\n"
    )

def test_align_command_accepts_protein(tmp_path):
    fasta = tmp_path / "protein.fasta"
    fasta.write_text(
        ">seq1\nMKWV\n"
        ">seq2\nMKLV\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["align", str(fasta), "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "MKWV\n"
        "MKLV\n"
    )

def test_align_command_rejects_invalid_molecule_type(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\nATGC\n"
        ">seq2\nATCC\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["align", str(fasta), "--molecule-type", "CARROT"],
    )

    assert result.exit_code != 0

def test_motif_command_literal():
    runner = CliRunner()

    result = runner.invoke(app, ["motif", "ATGATG", "ATG"])

    assert result.exit_code == 0
    assert result.stdout == "positions: [1, 4]\n"

def test_motif_command_fasta_multiple_sequences(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\nATGATG\n"
        ">seq2\nCCCATG\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["motif", str(fasta), "ATG"])

    assert result.exit_code == 0
    assert result.stdout == (
        "positions: [1, 4]\n"
        "positions: [4]\n"
    )

def test_motif_command_literal_overlapping():
    runner = CliRunner()

    result = runner.invoke(app, ["motif", "AAAA", "AA"])

    assert result.exit_code == 0
    assert result.stdout == "positions: [1, 2, 3]\n"

def test_motif_command_literal_not_found():
    runner = CliRunner()

    result = runner.invoke(app, ["motif", "ATGC", "AAA"])

    assert result.exit_code == 0
    assert result.stdout == "positions: []\n"

def test_motif_command_fastq_multiple_sequences(tmp_path):
    fastq = tmp_path / "sequences.fastq"
    fastq.write_text(
        "@seq1\nATGATG\n"
        "+\nIIIIII\n"
        "@seq2\nCCCATG\n"
        "+\nIIIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["motif", str(fastq), "ATG"])

    assert result.exit_code == 0
    assert result.stdout == (
        "positions: [1, 4]\n"
        "positions: [4]\n"
    )

def test_motif_command_accepts_rna():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["motif", "AUGCAUGC", "AUG", "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout == "positions: [1, 5]\n"

def test_motif_command_accepts_protein():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["motif", "MKWVMKWV", "WV", "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code == 0
    assert result.stdout == "positions: [3, 7]\n"

def test_motif_command_rejects_invalid_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["motif", "ATGC", "AT", "--molecule-type", "CARROT"],
    )

    assert result.exit_code != 0

def test_reverse_transcribe_command_literal():
    runner = CliRunner()

    result = runner.invoke(app, ["reverse-transcribe", "AUGCCU"])

    assert result.exit_code == 0
    assert result.stdout == "TACGGA\n"

def test_resolve_input_accepts_rna_literal():
    result = resolve_input("AUGCCU", molecule_type=MoleculeType.RNA)

    assert result.records[0].molecule_type == MoleculeType.RNA

def test_reverse_transcribe_command_fasta_multiple_sequences(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\nAUGCCU\n"
        ">seq2\nUUAGGC\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["reverse-transcribe", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout == (
        "TACGGA\n"
        "AATCCG\n"
    )

def test_reverse_transcribe_command_fastq_multiple_sequences(tmp_path):
    fastq = tmp_path / "sequences.fastq"
    fastq.write_text(
        "@seq1\nAUGCCU\n"
        "+\nIIIIII\n"
        "@seq2\nUUAGGC\n"
        "+\nIIIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["reverse-transcribe", str(fastq)])

    assert result.exit_code == 0
    assert result.stdout == (
        "TACGGA\n"
        "AATCCG\n"
    )

def test_transcribe_command_accepts_fastq(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@seq1\nATGC\n+\nIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["transcribe", str(fastq)],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "AUGC\n"
    )

def test_transcribe_command_accepts_fastq_multiple_records(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@seq1\nATGC\n+\nIIII\n"
        "@seq2\nGCAT\n+\nIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["transcribe", str(fastq)],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "AUGC\n"
        "@seq2\n"
        "GCAU\n"
    )

def test_transcribe_command_fastq_template_strand(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        "@seq1\nGCAT\n+\nIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["transcribe", str(fastq), "--strand", "template"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "AUGC\n"
    )

def test_kmer_command_frequencies():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "ATGATG", "--k", "3", "--frequencies"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "ATG: 0.5\n"
        "TGA: 0.25\n"
        "GAT: 0.25\n"
    )

def test_kmer_command_frequencies_fasta_multiple_sequences(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\nATGATG\n"
        ">seq2\nTTT\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fasta), "--k", "3", "--frequencies"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        ">seq1\n"
        "ATG: 0.5\n"
        "TGA: 0.25\n"
        "GAT: 0.25\n"
        ">seq2\n"
        "TTT: 1.0\n"
    )

def test_kmer_command_frequencies_fastq_multiple_sequences(tmp_path):
    fastq = tmp_path / "sequences.fastq"
    fastq.write_text(
        "@seq1\nATGATG\n"
        "+\nIIIIII\n"
        "@seq2\nTTT\n"
        "+\nIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fastq), "--k", "3", "--frequencies"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "ATG: 0.5\n"
        "TGA: 0.25\n"
        "GAT: 0.25\n"
        "@seq2\n"
        "TTT: 1.0\n"
    )

def test_kmer_command_find():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "ATGC", "--k", "2", "--find", "AT", "--find", "TG"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "AT: [1]\n"
        "TG: [2]\n"
    )

def test_kmer_command_find_fasta_multiple_sequences(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\nATGCAT\n"
        ">seq2\nGGATG\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fasta), "--k", "3", "--find", "ATG", "--find", "TGC"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        ">seq1\n"
        "ATG: [1]\n"
        "TGC: [2]\n"
        ">seq2\n"
        "ATG: [3]\n"
        "TGC: []\n"
    )

def test_kmer_command_rejects_counts_and_frequencies_together():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "ATGATG", "--k", "3", "--counts", "--frequencies"],
    )

    assert result.exit_code != 0

def test_kmer_command_rejects_counts_and_find_together():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "ATGC", "--k", "2", "--counts", "--find", "AT"],
    )

    assert result.exit_code != 0

def test_kmer_command_rejects_frequencies_and_find_together():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "ATGC", "--k", "2", "--frequencies", "--find", "AT"],
    )

    assert result.exit_code != 0

def test_kmer_command_find_without_k():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "ATGC", "--find", "AT"],
    )

    assert result.exit_code == 0
    assert result.stdout == "AT: [1]\n"

def test_kmer_command_find_fastq_multiple_sequences(tmp_path):
    fastq = tmp_path / "sequences.fastq"
    fastq.write_text(
        "@seq1\nATGCAT\n"
        "+\nIIIIII\n"
        "@seq2\nGGATG\n"
        "+\nIIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["kmer", str(fastq), "--find", "ATG", "--find", "TGC"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "@seq1\n"
        "ATG: [1]\n"
        "TGC: [2]\n"
        "@seq2\n"
        "ATG: [3]\n"
        "TGC: []\n"
    )

def test_kmer_command_accepts_rna():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "AUGC", "--k", "2", "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "AU\n"
        "UG\n"
        "GC\n"
    )

def test_kmer_command_accepts_protein():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "MKWV", "--k", "2", "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code == 0
    assert result.stdout == (
        "MK\n"
        "KW\n"
        "WV\n"
    )

def test_kmer_command_rejects_invalid_molecule_type():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["kmer", "ATGC", "--k", "2", "--molecule-type", "CARROT"],
    )

    assert result.exit_code != 0

def test_distance_command_literal():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["distance", "ATGC", "ATCC"],
    )

    assert result.exit_code == 0
    assert result.stdout == "distance: 1\n"

def test_distance_command_accepts_rna():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["distance", "AUGC", "AUCC", "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout == "distance: 1\n"

def test_distance_command_accepts_protein():
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["distance", "MKWV", "MKLV", "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code == 0
    assert result.stdout == "distance: 1\n"


def test_distances_command_fasta_multiple_sequences(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\nATGC\n"
        ">seq2\nATCC\n"
        ">seq3\nAAAA\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["distances", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout == (
        "seq1, seq2: 1\n"
        "seq1, seq3: 3\n"
        "seq2, seq3: 3\n"
    )

def test_distances_command_fastq_multiple_sequences(tmp_path):
    fastq = tmp_path / "sequences.fastq"
    fastq.write_text(
        "@seq1\nATGC\n+\nIIII\n"
        "@seq2\nATCC\n+\nIIII\n"
        "@seq3\nAAAA\n+\nIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["distances", str(fastq)])

    assert result.exit_code == 0
    assert result.stdout == (
        "seq1, seq2: 1\n"
        "seq1, seq3: 3\n"
        "seq2, seq3: 3\n"
    )

def test_distances_command_accepts_rna(tmp_path):
    fasta = tmp_path / "rna.fasta"
    fasta.write_text(
        ">seq1\nAUGC\n"
        ">seq2\nAUCC\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["distances", str(fasta), "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout == "seq1, seq2: 1\n"


@pytest.mark.parametrize("sequence", ["aCdE", "A" * 5000], ids=["mixed-case", "long-protein"])
def test_protein_prepare_literal(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, sequence: str) -> None:
    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(app, ["protein", "prepare", sequence])

    assert result.exit_code == 0
    path, = Path("predictions").glob("*/request.json")
    assert str(path) in result.stdout
    assert "AlphaFold Server" in result.stdout
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert payload[0]["sequences"][0]["proteinChain"]["sequence"] == sequence.upper()


def test_protein_prepare_fasta_reports_failed_record(tmp_path: Path) -> None:
    fasta = tmp_path / "proteins.faa"
    fasta.write_text(">first\nACDE\n>short\nACD\n>last\nFGHI\n")
    output = tmp_path / "results"

    result = CliRunner().invoke(app, ["protein", "prepare", str(fasta), "--output", str(output)])

    assert result.exit_code == 1
    paths = list(output.glob("*/request.json"))
    assert len(paths) == 2
    assert all(str(path) in result.stdout for path in paths)
    assert "Record 2 (short)" in result.stderr
    assert "4 to 5000 residues" in result.stderr


def test_protein_prepare_successful_fasta(tmp_path: Path) -> None:
    fasta = tmp_path / "proteins.fa"
    fasta.write_text(">protein1\nACDE\n")
    result = CliRunner().invoke(app, ["protein", "prepare", str(fasta), "--output", str(tmp_path)])

    assert result.exit_code == 0
    path, = tmp_path.glob("*/request.json")
    assert str(path) in result.stdout


@pytest.mark.parametrize("value, message", [
    ("missing.faa", "Input file not found"), ("reads.fastq", "FASTQ"), ("ACD", "4 to 5000 residues"),
])
def test_protein_prepare_input_errors(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, value: str, message: str) -> None:
    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(app, ["protein", "prepare", value])

    assert result.exit_code == 1
    assert message in result.stderr
    assert not list(tmp_path.rglob("request.json"))

def test_distances_command_accepts_protein(tmp_path):
    fasta = tmp_path / "protein.fasta"
    fasta.write_text(
        ">seq1\nMKWV\n"
        ">seq2\nMKLV\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["distances", str(fasta), "--molecule-type", "PROTEIN"],
    )

    assert result.exit_code == 0
    assert result.stdout == "seq1, seq2: 1\n"

def test_distances_command_rejects_invalid_molecule_type(tmp_path):
    fasta = tmp_path / "sequences.fasta"
    fasta.write_text(
        ">seq1\nATGC\n"
        ">seq2\nATCC\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["distances", str(fasta), "--molecule-type", "CARROT"],
    )

    assert result.exit_code != 0

def test_distances_command_single_sequence(tmp_path):
    fasta = tmp_path / "sequence.fasta"
    fasta.write_text(
        ">seq1\nATGC\n"
    )

    runner = CliRunner()
    result = runner.invoke(app, ["distances", str(fasta)])

    assert result.exit_code == 0
    assert result.stdout == ""

def test_distances_command_fastq_accepts_rna(tmp_path):
    fastq = tmp_path / "rna.fastq"
    fastq.write_text(
        "@seq1\nAUGC\n+\nIIII\n"
        "@seq2\nAUCC\n+\nIIII\n"
    )

    runner = CliRunner()
    result = runner.invoke(
        app,
        ["distances", str(fastq), "--molecule-type", "RNA"],
    )

    assert result.exit_code == 0
    assert result.stdout == "seq1, seq2: 1\n"


@pytest.mark.parametrize("save", [False, True])
def test_gff3_summary_outputs_counts(tmp_path: Path, save: bool) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\n"
                    "chr1\t.\tCDS\t1\t6\t.\t+\t0\tID=c\n"
                    "chr2\t.\tgene\t1\t9\t.\t+\t.\t.\n"
                    "chr1\t.\tCDS\t10\t15\t.\t+\t0\tID=c\n")
    output = tmp_path / "summary.tsv"
    args = ["gff3", "summary", str(path)]
    if save:
        args.extend(["--output", str(output)])
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    assert result.stdout == "seqid\ttype\trows\nchr1\tCDS\t2\nchr2\tgene\t1\n"
    if save:
        assert output.read_bytes() == result.stdout.encode()


def test_gff3_summary_reports_invalid_input(tmp_path: Path) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\nbad row\n")
    output = tmp_path / "summary.tsv"
    result = CliRunner().invoke(app, ["gff3", "summary", str(path), "--output", str(output)])
    assert result.exit_code == 1
    assert "Line 2" in result.stderr
    assert not output.exists()


def test_gff3_region_outputs_overlaps_in_order(tmp_path: Path) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\n"
                    "chr1\t.\texon\t200\t220\t.\t-\t.\tID=e2\n"
                    "chr2\t.\tgene\t120\t130\t.\t+\t.\t.\n"
                    "chr1\t.\texon\t80\t100\t.\t+\t.\tID=e1\n")
    output = tmp_path / "region.tsv"
    result = CliRunner().invoke(app, ["gff3", "region", str(path), "chr1", "100", "200", "--output", str(output)])
    assert result.exit_code == 0, result.output
    assert output.read_bytes() == result.stdout.encode()
    with output.open(newline="") as file:
        rows = list(csv.DictReader(file, delimiter="\t"))
    assert [row["start"] for row in rows] == ["200", "80"]
    assert [json.loads(row["attributes"])["ID"] for row in rows] == ["e2", "e1"]


def test_gff3_region_no_hits_and_invalid_interval(tmp_path: Path) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\n")
    args = ["gff3", "region", str(path), "chr1", "2"]
    runner = CliRunner()
    result = runner.invoke(app, args + ["2"])
    assert result.exit_code == 0
    assert result.stdout.splitlines() == ["seqid\tsource\ttype\tstart\tend\tscore\tstrand\tphase\tattributes"]
    result = runner.invoke(app, args + ["1"])
    assert result.exit_code == 1
    assert "start cannot exceed end" in result.stderr


def test_gff3_children_outputs_direct_matches(tmp_path: Path) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\n"
                    "chr1\t.\tCDS\t2\t10\t.\t+\t0\tID=c;Parent=tx1\n"
                    "chr1\t.\texon\t1\t12\t.\t+\t.\tParent=tx2,tx1\n"
                    "chr1\t.\tmRNA\t1\t90\t.\t+\t.\tID=tx1;Parent=g1\n"
                    "chr1\t.\tCDS\t20\t25\t.\t+\t0\tID=c;Parent=tx1\n")
    output = tmp_path / "children.tsv"
    runner = CliRunner()
    args = ["gff3", "children", str(path)]
    result = runner.invoke(app, args + ["tx1", "--output", str(output)])
    assert result.exit_code == 0, result.output
    assert output.read_bytes() == result.stdout.encode()
    with output.open(newline="") as file:
        rows = list(csv.DictReader(file, delimiter="\t"))
    assert [row["start"] for row in rows] == ["2", "1", "20"]
    assert json.loads(rows[1]["attributes"])["Parent"] == ["tx2", "tx1"]

    missing = runner.invoke(app, args + ["unknown"])
    assert missing.exit_code == 0
    assert missing.stdout.splitlines() == result.stdout.splitlines()[:1]


def test_align_command_uses_custom_scores_for_each_sequence(tmp_path: Path):
    path = tmp_path / "sequences.fasta"
    path.write_text(">first\nA\n>second\nC\n>third\nC\n")
    result = CliRunner().invoke(app, ["align", str(path), "--match", "2", "--mismatch", "-5", "--gap", "-1"])

    assert result.exit_code == 0
    assert result.stdout.splitlines() == ["A-", "-C", "-C"]


def test_align_local_reads_two_fastq_records(tmp_path: Path):
    path = tmp_path / "pair.fastq"
    path.write_text("@first\nGGACGTCC\n+\nIIIIIIII\n@second\nTTACAGTAA\n+\nIIIIIIIII\n")
    result = CliRunner().invoke(app, ["align", str(path), "--local", "--match", "2"])
    assert result.exit_code == 0
    assert result.stdout.splitlines() == ["AC-GT", "ACAGT"]


@pytest.mark.parametrize("records", [">a\nAC\n", ">a\nAC\n>b\nAC\n>c\nAC\n"])
def test_align_local_requires_two_sequences(tmp_path: Path, records: str):
    path = tmp_path / "input.fasta"
    path.write_text(records)
    result = CliRunner().invoke(app, ["align", str(path), "--local"])
    assert result.exit_code == 1
    assert "exactly two sequences" in result.stderr


def test_local_alignment_details(tmp_path: Path):
    path = tmp_path / "pair.fasta"
    path.write_text(">first\nGGACGTCC\n>second\nTTACAGTAA\n")
    result = CliRunner().invoke(app, ["align", str(path), "--local", "--details", "--match", "2"])
    assert result.exit_code == 0
    assert result.stdout.splitlines() == [
        "AC-GT", "ACAGT", "first: 3-6 of 8 (50.0% coverage)",
        "second: 3-7 of 9 (55.6% coverage)", "Identity: 4/5 (80.0%)", "Score: 7",
    ]


def test_global_alignment_details(tmp_path: Path):
    path = tmp_path / "pair.fasta"
    path.write_text(">first\nACG\n>second\nATG\n")
    result = CliRunner().invoke(app, ["align", str(path), "--details", "--mismatch", "0"])
    assert result.exit_code == 0
    assert result.stdout.splitlines() == [
        "ACG", "ATG", "first: 1-3 of 3 (100.0% coverage)",
        "second: 1-3 of 3 (100.0% coverage)", "Identity: 2/3 (66.7%)", "Score: 2",
    ]


def test_alignment_details_require_a_pair():
    result = CliRunner().invoke(app, ["align", "ACGT", "--details"])
    assert result.exit_code == 1
    assert "exactly two sequences" in result.stderr


def test_local_details_without_positive_score(tmp_path: Path):
    path = tmp_path / "pair.fasta"
    path.write_text(">first\nAA\n>second\nCC\n")
    result = CliRunner().invoke(app, ["align", str(path), "--local", "--details"])
    assert result.exit_code == 0
    assert result.stdout.splitlines() == ["No positive-scoring local alignment.", "Score: 0"]


@pytest.mark.parametrize("options", [[], ["--local"]])
def test_align_details_ignores_case_and_keeps_input_letters(tmp_path: Path, options):
    path = tmp_path / "pair.fastq"
    path.write_text("@first description\nACGT\n+first description\nIIII\n@second\nacgt\n+\nIIII\n")
    result = CliRunner().invoke(app, ["align", str(path), "--details", *options])
    assert result.exit_code == 0
    assert result.stdout.splitlines()[:2] == ["ACGT", "acgt"]
    assert result.stdout.splitlines()[-2:] == ["Identity: 4/4 (100.0%)", "Score: 4"]


@pytest.mark.parametrize("filename", ["missing.fastq", "missing.FQ"])
def test_missing_fastq_reports_path(tmp_path, filename):
    path = tmp_path / filename
    result = CliRunner().invoke(app, ["align", str(path)])
    assert result.exit_code == 1
    assert f"Input file not found: {path}" in result.stderr


def test_resolve_input_reads_fasta_once(tmp_path, monkeypatch):
    from unittest.mock import Mock
    from seqforge.commands import input as input_module

    path = tmp_path / "input.fa"
    path.write_text(">first\nACGT\n")
    reader = Mock(wraps=input_module.parse_fasta)
    monkeypatch.setattr(input_module, "parse_fasta", reader)
    resolved = resolve_input(str(path))
    reader.assert_called_once_with(path, MoleculeType.DNA)
    assert resolved.records == resolved.sequences


def test_filter_fastq_combines_length_motif_and_quality(tmp_path):
    path = tmp_path / "input.fq"
    path.write_text("@keep\naCgT\n+\nIJKL\n@short\nAC\n+\nII\n"
                    "@other\nTTTT\n+\nIIII\n@low\nACGT\n+\n!!!!\n")
    result = CliRunner().invoke(app, ["filter", str(path), "--min-length", "4", "--max-length", "4",
                                      "--motif", "ac", "--min-quality", "30"])
    assert result.exit_code == 0
    assert result.stdout == "@keep\naCgT\n+\nIJKL\n"
