from seqforge.models.feature import Feature
from seqforge.parsers.gff3 import parse_gff3_line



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