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


def test_region_finds_both_parts_of_a_circular_annotation(tmp_path: Path) -> None:
    path = tmp_path / "circular.gff3"
    path.write_text("##gff-version 3\n##sequence-region chr1 1 100\n"
                    "chr1\t.\tgene\t95\t105\t.\t+\t.\tID=g1\n"
                    "chr1\t.\texon\t2\t4\t.\t+\t.\tID=e1\n"
                    "chr1\t.\tregion\t1\t100\t.\t.\t.\tIs_circular=true\n")

    for start, end, expected in [
        (5, 5, ["gene", "region"]),
        (6, 94, ["region"]),
        (95, 95, ["gene", "region"]),
        (1, 100, ["gene", "exon", "region"]),
        (99, 102, ["gene", "exon", "region"]),
    ]:
        result = CliRunner().invoke(app, ["gff3", "region", str(path), "chr1", str(start), str(end)])
        assert result.exit_code == 0
        rows = list(csv.DictReader(StringIO(result.stdout), delimiter="\t"))
        assert [row["type"] for row in rows] == expected
        if "gene" in expected:
            assert (rows[0]["start"], rows[0]["end"]) == ("95", "105")


def test_parents_lists_direct_parent_rows_in_file_order(tmp_path: Path) -> None:
    path = tmp_path / "parents.gff3"
    path.write_text("##gff-version 3\n"
                    "chr1\t.\tmRNA\t1\t20\t.\t+\t.\tID=tx2;Parent=g\n"
                    "chr1\t.\texon\t2\t5\t.\t+\t.\tID=e%201;Parent=tx1,tx2\n"
                    "chr1\t.\texon\t8\t9\t.\t+\t.\tID=e%201;Parent=tx1,tx2\n"
                    "chr1\t.\tmRNA\t2\t10\t.\t+\t.\tID=tx1;Parent=g\n"
                    "chr1\t.\tgene\t1\t40\t.\t+\t.\tID=g\n"
                    "chr1\t.\tmRNA\t25\t40\t.\t+\t.\tID=tx2;Parent=g\n")
    output = tmp_path / "parents.tsv"
    runner = CliRunner()
    result = runner.invoke(app, ["gff3", "parents", str(path), "e 1", "--output", str(output)])

    assert result.exit_code == 0
    assert output.read_bytes() == result.stdout_bytes
    rows = list(csv.DictReader(StringIO(result.stdout), delimiter="\t"))
    assert [(row["type"], row["start"]) for row in rows] == [("mRNA", "1"), ("mRNA", "2"), ("mRNA", "25")]

    for feature_id, expected in [("tx1", ["gene"]), ("g", []), ("unknown", [])]:
        result = runner.invoke(app, ["gff3", "parents", str(path), feature_id])
        assert result.exit_code == 0
        assert [row["type"] for row in csv.DictReader(StringIO(result.stdout), delimiter="\t")] == expected


def test_feature_finds_all_segments_by_exact_decoded_id(tmp_path: Path) -> None:
    path = tmp_path / "features.gff3"
    path.write_text("##gff-version 3\n"
                    "chr1\t.\tCDS\t2\t4\t.\t+\t0\tID=c%201\n"
                    "chr1\t.\tgene\t1\t20\t.\t+\t.\tID=c%2010;Name=c%201\n"
                    "chr1\t.\texon\t6\t9\t.\t+\t.\tParent=c%201\n"
                    "chr1\t.\tCDS\t8\t10\t.\t+\t0\tID=c%201\n")
    output = tmp_path / "feature.tsv"
    runner = CliRunner()
    result = runner.invoke(app, ["gff3", "feature", str(path), "c 1", "--output", str(output)])

    assert result.exit_code == 0
    assert output.read_bytes() == result.stdout_bytes
    rows = list(csv.DictReader(StringIO(result.stdout), delimiter="\t"))
    assert [(row["type"], row["start"]) for row in rows] == [("CDS", "2"), ("CDS", "8")]

    missing = runner.invoke(app, ["gff3", "feature", str(path), "unknown"])
    assert missing.exit_code == 0
    assert missing.stdout.splitlines() == result.stdout.splitlines()[:1]


def test_summary_with_embedded_protein(tmp_path):
    path = tmp_path / "protein.gff3"
    path.write_text("##gff-version 3\nref\t.\tregion\t1\t4\t.\t.\t.\t.\n##FASTA\n>ref\nMKWE\n")
    result = CliRunner().invoke(app, ["gff3", "summary", str(path), "--molecule-type", "PROTEIN"])
    assert result.exit_code == 0
    assert result.stdout.splitlines() == ["seqid\ttype\trows", "ref\tregion\t1"]
