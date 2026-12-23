import pytest

from seqforge.models.feature import Feature, children_of, count_features_by_type, features_in_region
from seqforge.parsers.gff3 import parse_gff3_line


def test_count_features_by_type_groups_rows_by_reference() -> None:
    rows = [
        "chr1\ttest\tCDS\t1\t6\t.\t+\t0\tID=cds1",
        "chr2\ttest\tgene\t1\t90\t.\t+\t.\t.",
        "chr1\ttest\tgene\t1\t90\t.\t+\t.\tID=g1",
        "chr1\ttest\tCDS\t20\t25\t.\t+\t0\tID=cds1",
    ]
    features = (parse_gff3_line(row) for row in rows)
    assert count_features_by_type(features) == {
        "chr1": {"CDS": 2, "gene": 1},
        "chr2": {"gene": 1},
    }


def test_count_features_by_type_empty_input() -> None:
    assert count_features_by_type([]) == {}


def test_features_in_region_keeps_overlapping_rows_in_input_order() -> None:
    rows = [
        ("chr1", 200, 220), ("chr2", 150, 160), ("chr1", 80, 120),
        ("chr1", 20, 99), ("chr1", 40, 100), ("chr1", 1, 300),
        ("chr1", 130, 170), ("chr1", 201, 202),
    ]
    features = [
        parse_gff3_line(f"{seqid}\ttest\texon\t{start}\t{end}\t.\t-\t.\t.")
        for seqid, start, end in rows
    ]
    assert features_in_region(iter(features), "chr1", 100, 200) == [
        features[0], features[2], features[4], features[5], features[6],
    ]


def test_features_in_region_single_position_and_missing_reference() -> None:
    feature = parse_gff3_line("chr1\ttest\tgene\t1\t1\t.\t+\t.\tID=g1")
    assert features_in_region([feature], "chr1", 1, 1) == [feature]
    assert features_in_region([feature], "chr2", 1, 1) == []


@pytest.mark.parametrize("start, end", [(0, 5), (1, 0), (10, 5)])
def test_features_in_region_rejects_invalid_interval(start: int, end: int) -> None:
    with pytest.raises(ValueError):
        features_in_region([], "chr1", start, end)



def test_feature_id_property_returns_id_attribute():
    line = (
        "chr1\tEnsembl\tgene\t100\t900\t.\t+\t."
        "\tID=gene001;Name=TP53"
    )

    feature = parse_gff3_line(line)

    assert feature.id == "gene001"

def test_feature_name_property_returns_name_attribute():
    feature = Feature(
        seqid="chr1",
        source="Ensembl",
        type="gene",
        start=100,
        end=900,
        score=None,
        strand="+",
        phase=None,
        attributes={
            "ID": "gene001",
            "Name": "TP53",
        },
    )

    assert feature.name == "TP53"

def test_feature_parent_property_returns_parent_attribute():
    feature = Feature(
        seqid="chr1",
        source="Ensembl",
        type="exon",
        start=100,
        end=200,
        score=None,
        strand="+",
        phase=None,
        attributes={
            "ID": "exon001",
            "Parent": "transcript001",
        },
    )

    assert feature.parent == "transcript001"

def test_feature_parent_property_returns_multiple_parents():
    feature = Feature(
        seqid="chr1",
        source="Ensembl",
        type="exon",
        start=100,
        end=200,
        score=None,
        strand="+",
        phase=None,
        attributes={
            "ID": "exon001",
            "Parent": ["transcript001", "transcript002"],
        },
    )

    assert feature.parent == ["transcript001", "transcript002"]

def test_feature_id_property_returns_none_when_missing():
    feature = Feature(
        seqid="chr1",
        source="Ensembl",
        type="gene",
        start=100,
        end=900,
        score=None,
        strand="+",
        phase=None,
        attributes={"Name": "TP53"},
    )

    assert feature.id is None

def test_feature_name_property_returns_none_when_missing():
    feature = Feature(
        seqid="chr1",
        source="Ensembl",
        type="gene",
        start=100,
        end=900,
        score=None,
        strand="+",
        phase=None,
        attributes={"ID": "gene001"},
    )

    assert feature.name is None

def test_feature_parent_property_returns_none_when_missing():
    feature = Feature(
        seqid="chr1",
        source="Ensembl",
        type="gene",
        start=100,
        end=900,
        score=None,
        strand="+",
        phase=None,
        attributes={"ID": "gene001"},
    )

    assert feature.parent is None


def test_children_of_follows_only_direct_parent_links() -> None:
    rows = [
        "chr1\t.\tCDS\t2\t10\t.\t+\t0\tID=c;Parent=tx1",
        "chr1\t.\texon\t1\t12\t.\t+\t.\tParent=tx1,tx2",
        "chr1\t.\tmRNA\t1\t90\t.\t+\t.\tID=tx1;Parent=g1",
        "chr1\t.\tCDS\t20\t25\t.\t+\t0\tID=c;Parent=tx1",
        "chr1\t.\tgene\t1\t90\t.\t+\t.\tID=g1",
    ]
    features = [parse_gff3_line(row) for row in rows]
    assert children_of(iter(features), "tx1") == [features[0], features[1], features[3]]
    assert children_of(features, "tx2") == [features[1]]
    assert children_of(features, "g1") == [features[2]]
    assert children_of(features, "tx") == []
