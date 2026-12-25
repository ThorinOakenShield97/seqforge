
from pathlib import Path

import pytest

from seqforge.exceptions import InvalidGff3Error, InvalidFastaError
from seqforge.models.feature import Feature
from seqforge.parsers.gff3 import parse_gff3_line, parse_gff3, parse_gff3_document


def test_gff3_decodes_seqid_once() -> None:
    row = "chr%20A+%253B|1\ttest\tgene\t1\t6\t.\t+\t.\tID=g1"
    assert parse_gff3_line(row).seqid == "chr A+%3B|1"


@pytest.mark.parametrize("seqid", ["chr A", ">chr1", "chr%2", "chr%FF"])
def test_gff3_reports_invalid_seqid(tmp_path: Path, seqid: str) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text(f"##gff-version 3\n{seqid}\ttest\tgene\t1\t6\t.\t+\t.\tID=g1\n")
    with pytest.raises(InvalidGff3Error, match="Line 2: .*seqid"):
        parse_gff3(path)


@pytest.mark.parametrize("start, end, column", [
    ("abc", "6", "start"), ("1", "abc", "end"),
])
def test_gff3_reports_invalid_coordinate(tmp_path: Path, start: str, end: str, column: str) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text(f"##gff-version 3\nchr1\ttest\tgene\t{start}\t{end}\t.\t+\t.\tID=g1\n")
    with pytest.raises(InvalidGff3Error) as error:
        parse_gff3(path)

    assert str(error.value) == f"Line 2: Expected an integer in the {column} column, got 'abc'"


def test_gff3_decodes_attribute_names_and_values_once() -> None:
    row = "chr1\ttest\tgene\t1\t6\t.\t+\t.\t"
    feature = parse_gff3_line(row + "Name=A%3BB;custom%3Dkey=%CE%B2+C%253B")

    assert feature.name == "A;B"
    assert feature.attributes["custom=key"] == "β+C%3B"


@pytest.mark.parametrize("value, expected", [
    ("rna%2C1", "rna,1"),
    ("rna%2C1,rna%3D2", ["rna,1", "rna=2"]),
])
def test_gff3_decodes_parent_after_splitting(value: str, expected: str | list[str]) -> None:
    feature = parse_gff3_line(f"chr1\ttest\texon\t1\t6\t.\t+\t.\tParent={value}")

    assert feature.parent == expected


@pytest.mark.parametrize("key", ["Alias", "Note", "Dbxref", "Ontology_term"])
def test_gff3_reads_multivalue_attributes(key: str) -> None:
    row = f"chr1\ttest\tgene\t1\t6\t.\t+\t.\t{key}="
    assert parse_gff3_line(row + "DB:a%2Cb").attributes[key] == "DB:a,b"
    assert parse_gff3_line(row + "DB:a%2Cb,DB:c").attributes[key] == ["DB:a,b", "DB:c"]


def test_gff3_reports_empty_alias(tmp_path: Path) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\nchr1\ttest\tgene\t1\t6\t.\t+\t.\tAlias=a,,b\n")
    with pytest.raises(InvalidGff3Error, match="Line 2: .*Alias=a,,b"):
        parse_gff3(path)


@pytest.mark.parametrize("value", [",rna1", "rna1,,rna2", "rna1,"])
def test_gff3_rejects_empty_parent_in_list(value: str) -> None:
    row = f"chr1\ttest\texon\t1\t6\t.\t+\t.\tParent={value}"
    with pytest.raises(InvalidGff3Error, match="Empty Parent identifier"):
        parse_gff3_line(row)


def test_gff3_reports_invalid_escaped_utf8(tmp_path: Path) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\nchr1\ttest\tgene\t1\t6\t.\t+\t.\tName=%FF\n")
    with pytest.raises(InvalidGff3Error, match="Line 2: .*UTF-8"):
        parse_gff3(path)


@pytest.mark.parametrize("attribute", ["Name=100%", "Name=A%3", "bad%ZZ=value", "Parent=p1,p%2G"])
def test_gff3_reports_malformed_percent_escape(tmp_path: Path, attribute: str) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text(f"##gff-version 3\nchr1\ttest\tgene\t1\t6\t.\t+\t.\t{attribute}\n")
    with pytest.raises(InvalidGff3Error) as error:
        parse_gff3(path)

    assert str(error.value) == f"Line 2: Invalid percent escape in attribute {attribute!r}"


@pytest.mark.parametrize("leading, trailing", [("\t", ""), ("", "\t")])
def test_gff3_reports_extra_column(tmp_path: Path, leading: str, trailing: str) -> None:
    row = "chr1\ttest\tgene\t1\t6\t.\t+\t.\tID=g1"
    path = tmp_path / "annotations.gff3"
    path.write_text(f"##gff-version 3\n# comment\n{leading}{row}{trailing}\n")
    with pytest.raises(InvalidGff3Error, match="Line 3: .*columns"):
        parse_gff3(path)


@pytest.mark.parametrize("attribute", ["Broken", "Name=", "=value"])
def test_gff3_reports_invalid_attribute(tmp_path: Path, attribute: str) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text(f"##gff-version 3\n\nchr1\ttest\tgene\t1\t6\t.\t+\t.\tID=g1;{attribute}\n")
    with pytest.raises(InvalidGff3Error, match=f"Line 3: .*{attribute}"):
        parse_gff3(path)


def test_gff3_cds_accession_requires_phase() -> None:
    row = "chr1\ttest\tSO:0000316\t1\t6\t.\t+\t"
    feature = parse_gff3_line(row + "0\tID=c1")
    assert feature.type == "SO:0000316"
    assert feature.phase == 0
    with pytest.raises(InvalidGff3Error):
        parse_gff3_line(row + ".\tID=c1")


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

def test_parse_gff3_file_with_single_feature(tmp_path):

    content = (
        "##gff-version 3\n"
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t."
        "\tID=gene001;Name=TP53\n"
    )

    path = tmp_path / "annotations.gff3"
    path.write_text(content)

    features = parse_gff3(path)

    assert len(features) == 1
    assert isinstance(features[0], Feature)
    assert features[0].id == "gene001"
    assert features[0].name == "TP53"

def test_parse_gff3_file_with_multiple_features(tmp_path):

    content = (
        "##gff-version 3\n"
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t.\tID=gene001;Name=TP53\n"
        "chr1\tEnsembl\tmRNA\t200\t800\t.\t+\t.\tID=transcript001;Parent=gene001\n"
        "chr1\tEnsembl\texon\t300\t400\t.\t+\t.\tID=exon001;Parent=transcript001\n"
    )

    path = tmp_path / "annotations.gff3"
    path.write_text(content)

    features = parse_gff3(path)

    assert len(features) == 3
    assert features[0].id == "gene001"
    assert features[1].id == "transcript001"
    assert features[2].id == "exon001"

def test_parse_gff3_file_without_features(tmp_path):

    content = (
        "##gff-version 3\n"
        "# This is a comment\n"
        "\n"
        "##sequence-region chr1 1 1000\n"
    )

    path = tmp_path / "empty.gff3"
    path.write_text(content)

    features = parse_gff3(path)

    assert isinstance(features, list)
    assert len(features) == 0

def test_parse_gff3_file_with_invalid_feature(tmp_path):

    content = (
        "##gff-version 3\n"
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t.\tID=gene001;Name=TP53\n"
        "chr1\tEnsembl\tgene\tinvalid\t900\t.\t+\t.\tID=gene002;Name=BRCA1\n"
    )

    path = tmp_path / "invalid.gff3"
    path.write_text(content)

    with pytest.raises(InvalidGff3Error):
        parse_gff3(path)

def test_parse_gff3_file_not_found(tmp_path):

    path = tmp_path / "missing.gff3"

    with pytest.raises(FileNotFoundError):
        parse_gff3(path)

def test_parse_gff3_file_with_utf8_attributes(tmp_path):

    content = (
        "##gff-version 3\n"
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t.\tID=gene001;Name=β-globina\n"
    )

    path = tmp_path / "utf8.gff3"
    path.write_text(content, encoding="utf-8")

    features = parse_gff3(path)

    assert len(features) == 1
    assert features[0].name == "β-globina"

def test_parse_gff3_preserves_feature_order(tmp_path):

    content = (
        "##gff-version 3\n"
        "chr2\tEnsembl\tgene\t100\t900\t.\t+\t.\tID=gene002;Name=BRCA1\n"
        "chr1\tEnsembl\tgene\t200\t800\t.\t-\t.\tID=gene001;Name=TP53\n"
        "chr3\tEnsembl\tgene\t300\t700\t.\t+\t.\tID=gene003;Name=EGFR\n"
    )

    path = tmp_path / "order.gff3"
    path.write_text(content, encoding="utf-8")

    features = parse_gff3(path)

    assert [feature.id for feature in features] == [
        "gene002",
        "gene001",
        "gene003"
    ]

def test_parse_gff3_file_without_version_directive(tmp_path):

    content = (
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t.\tID=gene001;Name=TP53\n"
    )

    path = tmp_path / "no_version.gff3"
    path.write_text(content, encoding="utf-8")

    with pytest.raises(InvalidGff3Error):
        parse_gff3(path)

@pytest.mark.parametrize("version", ["3.1", "3.1.26"])
def test_gff3_accepts_optional_version_components(tmp_path: Path, version: str) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text(f"##gff-version {version}\nchr1\ttest\tgene\t1\t6\t.\t+\t.\tID=g1\n")
    feature, = parse_gff3(path)
    assert feature.id == "g1"


@pytest.mark.parametrize("version", ["30", "2.1.26", "3.", "3.1.26.0"])
def test_parse_gff3_file_with_invalid_version(tmp_path: Path, version: str) -> None:

    content = (
        f"##gff-version {version}\n"
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t.\tID=gene001;Name=TP53\n"
    )

    path = tmp_path / "invalid_version.gff3"
    path.write_text(content, encoding="utf-8")

    with pytest.raises(InvalidGff3Error):
        parse_gff3(path)

def test_parse_gff3_file_with_version_directive_not_first(tmp_path):

    content = (
        "# This is a comment\n"
        "##gff-version 3\n"
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t.\tID=gene001;Name=TP53\n"
    )

    path = tmp_path / "wrong_directive_position.gff3"
    path.write_text(content, encoding="utf-8")

    with pytest.raises(InvalidGff3Error):
        parse_gff3(path)

def test_parse_gff3_empty_file(tmp_path):

    path = tmp_path / "empty.gff3"
    path.write_text("", encoding="utf-8")

    with pytest.raises(InvalidGff3Error):
        parse_gff3(path)

def test_parse_gff3_line_without_attributes():

    line = (
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t.\t."
    )

    feature = parse_gff3_line(line)

    assert isinstance(feature, Feature)
    assert feature.attributes == {}


def test_parse_gff3_delegates_fasta_validation(tmp_path):
    content = (
        "##gff-version 3\n"
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t.\tID=gene001\n"
        "##FASTA\n"
        "ATGCGTACGTAGCTAG\n"
    )

    gff_file = tmp_path / "test.gff3"
    gff_file.write_text(content, encoding="utf-8")

    with pytest.raises(InvalidFastaError):
        parse_gff3(gff_file)


def test_parse_gff3_document_retains_embedded_sequences(tmp_path: Path) -> None:
    path = tmp_path / "references.gff3"
    path.write_text("##gff-version 3\n"
                    "chr1\t.\tgene\t1\t4\t.\t+\t.\tID=g1\n"
                    "##FASTA\n>chr2\nGG\n>chr1\naC\ngT\n")

    document = parse_gff3_document(path)
    assert document.features == parse_gff3(path)
    assert [feature.id for feature in document.features] == ["g1"]
    assert [(seq.id, seq.sequence) for seq in document.sequences] == [
        ("chr2", "GG"), ("chr1", "aCgT"),
    ]


def test_parse_gff3_document_without_fasta(tmp_path: Path) -> None:
    path = tmp_path / "annotations.gff3"
    path.write_text("##gff-version 3\nchr1\t.\tgene\t1\t6\t.\t+\t.\tID=g1\n")
    document = parse_gff3_document(path)
    assert document.features[0].id == "g1"
    assert document.sequences == []


def test_parse_gff3_document_retains_sequence_regions(tmp_path: Path) -> None:
    path = tmp_path / "regions.gff3"
    path.write_text("##gff-version 3\n"
                    "##sequence-region chr%201 10 20\n"
                    "##sequence-region\tchr2\t7\t7\n"
                    "chr%201\t.\tgene\t10\t20\t.\t+\t.\tID=g1\n")

    document = parse_gff3_document(path)
    assert document.sequence_regions == {"chr 1": (10, 20), "chr2": (7, 7)}
    assert document.features[0].seqid == "chr 1"


@pytest.mark.parametrize("region", [
    "chr2 1", "chr2 1 5 extra", "chr2 start 5", "chr2 0 5",
    "chr2 6 5", "chr%ZZ 1 5", "chr%FF 1 5", "%63hr1 1 5",
])
def test_parse_gff3_rejects_invalid_sequence_region(tmp_path: Path, region: str) -> None:
    path = tmp_path / "regions.gff3"
    path.write_text(f"##gff-version 3\n##sequence-region chr1 1 5\n##sequence-region {region}\n")

    with pytest.raises(InvalidGff3Error, match="Line 3:"):
        parse_gff3(path)


@pytest.mark.parametrize("start,end", [(9, 10), (20, 21), (21, 21)])
def test_parse_gff3_checks_late_sequence_region(tmp_path: Path, start: int, end: int) -> None:
    path = tmp_path / "bounds.gff3"
    path.write_text("##gff-version 3\n"
                    "# Coordinates are checked against the matching reference.\n"
                    f"chr1\t.\tgene\t{start}\t{end}\t.\t+\t.\t.\n"
                    "##sequence-region chr1 10 20\n")

    with pytest.raises(InvalidGff3Error, match=r"Line 3:.*chr1.*10\.\.20"):
        parse_gff3(path)


def test_parse_gff3_keeps_origin_crossing_coordinates(tmp_path: Path) -> None:
    path = tmp_path / "circular.gff3"
    path.write_text("##gff-version 3\n"
                    "##sequence-region chr1 1 100\n"
                    "chr1\t.\tgene\t95\t105\t.\t+\t.\t.\n"
                    "chr1\t.\tregion\t1\t100\t.\t.\t.\tID=chr1;Is_circular=true\n"
                    "chr2\t.\tgene\t100\t150\t.\t+\t.\t.\n")

    assert [(f.start, f.end) for f in parse_gff3(path)] == [(95, 105), (1, 100), (100, 150)]


@pytest.mark.parametrize("marker,start,end", [
    ("chr1\t.\tregion\t1\t100\t.\t.\t.\tIs_circular=false", 95, 105),
    ("chr1\t.\tregion\t10\t30\t.\t.\t.\tIs_circular=true", 95, 105),
    ("chr2\t.\tregion\t1\t100\t.\t.\t.\tIs_circular=true", 95, 105),
    ("chr1\t.\tregion\t1\t100\t.\t.\t.\tIs_circular=true", 101, 105),
    ("chr1\t.\tregion\t1\t100\t.\t.\t.\tIs_circular=true", 95, 205),
])
def test_parse_gff3_rejects_invalid_wrap(tmp_path: Path, marker: str, start: int, end: int) -> None:
    path = tmp_path / "bounds.gff3"
    path.write_text(f"##gff-version 3\n##sequence-region chr1 1 100\n{marker}\n"
                    f"chr1\t.\tgene\t{start}\t{end}\t.\t+\t.\t.\n")

    with pytest.raises(InvalidGff3Error, match="Line 4:"):
        parse_gff3_document(path)


@pytest.mark.parametrize("attributes", [
    ["ID=a;Parent=a"],
    ["ID=a;Parent=root,b", "ID=b;Parent=c", "ID=c;Parent=a"],
])
def test_parse_gff3_rejects_parent_cycles(tmp_path: Path, attributes):
    path = tmp_path / "cycle.gff3"
    rows = [f"chr1\t.\tregion\t1\t8\t.\t+\t.\t{value}\n" for value in attributes]
    path.write_text("##gff-version 3\n" + "".join(rows))
    with pytest.raises(InvalidGff3Error, match="Parent cycle"):
        parse_gff3(path)


def test_gff3_accepts_final_attribute_separator():
    row = "chr1\t.\tregion\t1\t10\t.\t+\t.\t"
    assert parse_gff3_line(row + "ID=ref;Is_circular=true;").id == "ref"
    for invalid in ("ID=ref;;", "ID=ref;;Name=ref", "ID=ref;Name=;"):
        with pytest.raises(InvalidGff3Error):
            parse_gff3_line(row + invalid)


def test_gff3_reads_implicit_fasta_including_first_header(tmp_path):
    path = tmp_path / "references.gff3"
    path.write_text("##gff-version 3\nchr1\t.\tgene\t1\t4\t.\t+\t.\tID=g1\n"
                    ">chr1\naC\ngT\n>chr2\nTT\n")
    document = parse_gff3_document(path)
    assert [feature.id for feature in document.features] == ["g1"]
    assert [(seq.id, seq.sequence) for seq in document.sequences] == [("chr1", "aCgT"), ("chr2", "TT")]


@pytest.mark.parametrize("kind,letters", [("RNA", "auGC"), ("PROTEIN", "mKWE")])
def test_gff3_embedded_fasta_uses_selected_alphabet(tmp_path, kind, letters):
    path = tmp_path / "references.gff3"
    path.write_text(f"##gff-version 3\n##FASTA\n>ref\n{letters}\n")
    with pytest.raises(ValueError):
        parse_gff3(path)
    record, = parse_gff3_document(path, molecule_type=kind).sequences
    assert record.molecule_type.name == kind
    assert record.sequence == letters


def test_gff3_rejects_repeated_version_directive(tmp_path):
    path = tmp_path / "duplicate_version.gff3"
    path.write_text("##gff-version 3\n#comment\n##gff-version 2\n")
    with pytest.raises(InvalidGff3Error, match="Line 3:"):
        parse_gff3(path)
