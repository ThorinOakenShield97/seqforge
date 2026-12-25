import csv
import json
from io import StringIO
from pathlib import Path
from typing import Annotated

import typer

from seqforge.exceptions import InvalidFastaError, InvalidGff3Error
from seqforge.models.feature import Feature, children_of, count_features_by_type, features_by_id, features_in_region, parents_of
from seqforge.models.molecule_type import MoleculeType
from seqforge.parsers.gff3 import parse_gff3, parse_gff3_document


def _output_table(table: StringIO, output: Path | None) -> None:
    report = table.getvalue()
    if output is not None:
        with output.open('x', encoding='utf-8', newline='') as file:
            file.write(report)
    typer.echo(report, nl=False)


def summary(
    path: Annotated[Path, typer.Argument(help="Input GFF3 file.")],
    output: Annotated[Path | None, typer.Option(help="Also save the TSV to a new file.")] = None,
    molecule_type: Annotated[MoleculeType, typer.Option(case_sensitive=False, help="Embedded FASTA alphabet.")] = MoleculeType.DNA,
) -> None:
    """Count annotation rows by reference sequence and feature type."""
    try:
        counts = count_features_by_type(parse_gff3(path, molecule_type))
        table = StringIO()
        writer = csv.writer(table, delimiter='\t', lineterminator='\n')
        writer.writerow(['seqid', 'type', 'rows'])
        for seqid, type_counts in counts.items():
            for feature_type, rows in type_counts.items():
                writer.writerow([seqid, feature_type, rows])
        _output_table(table, output)
    except (OSError, InvalidGff3Error, InvalidFastaError, ValueError) as error:
        typer.echo(f'Error: {error}', err=True)
        raise typer.Exit(code=1)


def _output_features(features: list[Feature], output: Path | None) -> None:
    table = StringIO()
    writer = csv.writer(table, delimiter='\t', lineterminator='\n')
    writer.writerow(['seqid', 'source', 'type', 'start', 'end', 'score', 'strand', 'phase', 'attributes'])
    for feature in features:
        writer.writerow([
            feature.seqid, feature.source, feature.type, feature.start, feature.end,
            feature.score if feature.score is not None else '.', feature.strand,
            feature.phase if feature.phase is not None else '.',
            json.dumps(feature.attributes, ensure_ascii=False),
        ])
    _output_table(table, output)


def region(
    path: Annotated[Path, typer.Argument(help="Input GFF3 file.")],
    seqid: str, start: int, end: int,
    output: Annotated[Path | None, typer.Option(help="Also save the TSV to a new file.")] = None,
    molecule_type: Annotated[MoleculeType, typer.Option(case_sensitive=False, help="Embedded FASTA alphabet.")] = MoleculeType.DNA,
) -> None:
    """Show annotations overlapping a 1-based inclusive region in file order."""
    try:
        document = parse_gff3_document(path, molecule_type)
        matches = features_in_region(document.features, seqid, start, end,
                                     circular_length=document.circular_lengths.get(seqid))
        _output_features(matches, output)
    except (OSError, InvalidGff3Error, InvalidFastaError, ValueError) as error:
        typer.echo(f'Error: {error}', err=True)
        raise typer.Exit(code=1)


def children(
    path: Annotated[Path, typer.Argument(help="Input GFF3 file.")],
    parent_id: Annotated[str, typer.Argument(help="Decoded Parent identifier to match exactly.")],
    output: Annotated[Path | None, typer.Option(help="Also save the TSV to a new file.")] = None,
    molecule_type: Annotated[MoleculeType, typer.Option(case_sensitive=False, help="Embedded FASTA alphabet.")] = MoleculeType.DNA,
) -> None:
    """Show direct child annotations in file order."""
    try:
        matches = children_of(parse_gff3(path, molecule_type), parent_id)
        _output_features(matches, output)
    except (OSError, InvalidGff3Error, InvalidFastaError, ValueError) as error:
        typer.echo(f'Error: {error}', err=True)
        raise typer.Exit(code=1)


def parents(
    path: Annotated[Path, typer.Argument(help="Input GFF3 file.")],
    feature_id: Annotated[str, typer.Argument(help="Decoded feature ID to match exactly.")],
    output: Annotated[Path | None, typer.Option(help="Also save the TSV to a new file.")] = None,
    molecule_type: Annotated[MoleculeType, typer.Option(case_sensitive=False, help="Embedded FASTA alphabet.")] = MoleculeType.DNA,
) -> None:
    """Show direct parent annotations in file order."""
    try:
        matches = parents_of(parse_gff3(path, molecule_type), feature_id)
        _output_features(matches, output)
    except (OSError, InvalidGff3Error, InvalidFastaError, ValueError) as error:
        typer.echo(f'Error: {error}', err=True)
        raise typer.Exit(code=1)


def feature(
    path: Annotated[Path, typer.Argument(help="Input GFF3 file.")],
    feature_id: Annotated[str, typer.Argument(help="Decoded feature ID to match exactly.")],
    output: Annotated[Path | None, typer.Option(help="Also save the TSV to a new file.")] = None,
    molecule_type: Annotated[MoleculeType, typer.Option(case_sensitive=False, help="Embedded FASTA alphabet.")] = MoleculeType.DNA,
) -> None:
    """Show all annotation rows with the given ID in file order."""
    try:
        matches = features_by_id(parse_gff3(path, molecule_type), feature_id)
        _output_features(matches, output)
    except (OSError, InvalidGff3Error, InvalidFastaError, ValueError) as error:
        typer.echo(f'Error: {error}', err=True)
        raise typer.Exit(code=1)
