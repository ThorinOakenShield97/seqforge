
import pytest

from seqforge.exceptions import InvalidGff3Error
from seqforge.models.feature import Feature
from seqforge.parsers.gff3 import parse_gff3_line


def test_parse_gff3_valid_feature_line():
    line = (
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t."
        "\tID=gene001;Name=TP53"
    )

    feature = parse_gff3_line(line)

    assert isinstance(feature, Feature)
    assert feature.seqid == "chr1"
    assert feature.source == "Ensembl"
    assert feature.type == "gene"
    assert feature.start == 100
    assert feature.end == 900
    assert feature.score is None
    assert feature.strand == "+"
    assert feature.phase is None
    assert feature.attributes == {
        "ID": "gene001",
        "Name": "TP53",
    }

def test_parse_gff3_feature_with_multiple_parents():
    line = (
        "chr1\tEnsembl\texon\t100\t200\t.\t+\t."
        "\tID=exon001;Parent=transcript001,transcript002"
    )

    feature = parse_gff3_line(line)

    assert feature.attributes["ID"] == "exon001"
    assert feature.attributes["Parent"] == [
        "transcript001",
        "transcript002",
    ]

def test_parse_gff3_feature_with_single_parent():
    line = (
        "chr1\tEnsembl\texon\t100\t200\t.\t+\t."
        "\tID=exon001;Parent=transcript001"
    )

    feature = parse_gff3_line(line)

    assert feature.attributes["ID"] == "exon001"
    assert feature.attributes["Parent"] == "transcript001"

def test_parse_gff3_line_rejects_missing_column():
    line = "chr1\tEnsembl\tgene\t100\t900\t.\t+\t."

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_empty_column():
    line = (
        "chr1\tEnsembl\tgene\t100\t900\t\t+\t."
        "\tID=gene001;Name=TP53"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_handles_trailing_newline():
    line = (
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t."
        "\tID=gene001;Name=TP53\n"
    )

    feature = parse_gff3_line(line)

    assert feature.attributes["ID"] == "gene001"
    assert feature.attributes["Name"] == "TP53"

def test_parse_gff3_line_rejects_non_integer_start():
    line = (
        "chr1\tEnsembl\tgene\tabc\t900\t.\t+\t."
        "\tID=gene001;Name=TP53"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_non_integer_end():
    line = (
        "chr1\tEnsembl\tgene\t100\tabc\t.\t+\t."
        "\tID=gene001;Name=TP53"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_non_numeric_score():
    line = (
        "chr1\tEnsembl\tgene\t100\t900\tabc\t+\t."
        "\tID=gene001;Name=TP53"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_non_integer_phase():
    line = (
        "chr1\tEnsembl\tCDS\t100\t900\t.\t+\tabc"
        "\tID=cds001"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_invalid_strand():
    line = (
        "chr1\tEnsembl\tgene\t100\t900\t.\tx\t."
        "\tID=gene001;Name=TP53"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_invalid_cds_phase():
    line = (
        "chr1\tEnsembl\tCDS\t100\t900\t.\t+\t3"
        "\tID=cds001"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_zero_start():
    line = (
        "chr1\tEnsembl\tgene\t0\t900\t.\t+\t."
        "\tID=gene001;Name=TP53"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_zero_end():
    line = (
        "chr1\tEnsembl\tgene\t1\t0\t.\t+\t."
        "\tID=gene001;Name=TP53"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_start_greater_than_end():
    line = (
        "chr1\tEnsembl\tgene\t900\t100\t.\t+\t."
        "\tID=gene001;Name=TP53"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_missing_cds_phase():
    line = (
        "chr1\tEnsembl\tCDS\t100\t900\t.\t+\t."
        "\tID=cds001"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_phase_for_non_cds():
    line = (
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t0"
        "\tID=gene001;Name=TP53"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_attribute_without_equals():
    line = (
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t."
        "\tIDgene001;Name=TP53"
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)

def test_parse_gff3_line_rejects_attribute_without_value():
    line = (
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t."
        "\tID=gene001;Name="
    )

    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(line)
