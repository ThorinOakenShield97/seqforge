import csv
from io import StringIO
from pathlib import Path

from typer.testing import CliRunner

from seqforge.cli import app


def test_summary_writes_the_same_tsv_to_stdout_and_file(tmp_path: Path) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\n"
                    "chr1\ttest\tCDS\t1\t6\t.\t+\t0\tID=c1\n"
                    "chr%09A\ttest\tgene\t1\t6\t.\t+\t.\t.\n"
                    "chr1\ttest\tCDS\t7\t12\t.\t+\t0\tID=c1\n")
    output = tmp_path / "summary.tsv"
    result = CliRunner().invoke(app, ["gff3", "summary", str(path), "--output", str(output)])

    assert result.exit_code == 0
    assert result.stdout_bytes == output.read_bytes()
    assert list(csv.reader(StringIO(result.stdout), delimiter="\t")) == [
        ["seqid", "type", "rows"], ["chr1", "CDS", "2"], ["chr\tA", "gene", "1"],
    ]


def test_summary_empty_annotations_print_only_header(tmp_path: Path) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\n")
    result = CliRunner().invoke(app, ["gff3", "summary", str(path)])

    assert result.exit_code == 0
    assert result.stdout.splitlines() == ["seqid\ttype\trows"]


def test_summary_invalid_row_reports_error_without_output_file(tmp_path: Path) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\nbroken\n")
    output = tmp_path / "summary.tsv"
    result = CliRunner().invoke(app, ["gff3", "summary", str(path), "--output", str(output)])

    assert result.exit_code == 1
    assert "Line 2" in result.stderr
    assert result.stdout == ""
    assert not output.exists()
