import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import ZipFile

import pytest
from typer.testing import CliRunner

from seqforge.cli import app
from seqforge.exceptions import InvalidPredictionResultError
from seqforge.models.prediction import PredictionJob, StructureFormat
from seqforge.services.prediction_jobs import prepare_alphafold_sequence
from seqforge.services.prediction_results import import_alphafold_result


MODEL = b"""data_model
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM 1 C CA ALA A 1 1.0 2.0 3.0
ATOM 2 C CA CYS A 2 2.0 3.0 4.0
ATOM 3 C CA ASP A 3 3.0 4.0 5.0
ATOM 4 C CA GLU A 4 4.0 5.0 6.0
"""
SUMMARY = b'{"ranking_score":0.92,"ptm":0.85,"chain_iptm":[null]}'


def write_download(path: Path, job: PredictionJob, model: bytes = MODEL, summary: bytes = SUMMARY) -> None:
    prefix = f"download/fold_{job.job_id}_cli"
    with ZipFile(path, "w") as archive:
        archive.writestr(prefix + "_job_request.json", job.request_path.read_bytes())
        archive.writestr(prefix + "_model_1.cif", "lower ranked")
        archive.writestr(prefix + "_model_0.cif", model)
        archive.writestr(prefix + "_summary_confidences_0.json", summary)


def test_import_command_returns_same_structure_on_repeat(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    jobs = Path("predictions")
    jobs.mkdir()
    job = prepare_alphafold_sequence("ACDE", jobs)
    archive = Path("renamed.zip")
    write_download(archive, job)
    runner = CliRunner()
    first = runner.invoke(app, ["protein", "import", str(archive)])
    assert first.exit_code == 0, first.output
    result = import_alphafold_result(archive, jobs)
    assert result.job_id == job.job_id
    assert result.sequence_id == job.sequence_id
    assert result.format == StructureFormat.MMCIF
    assert result.confidence_metrics["ptm"] == 0.85
    assert str(result.structure_path) in first.stdout
    assert result.structure_path.read_bytes() == MODEL
    metadata = json.loads((job.request_path.parent / "job.json").read_bytes())
    assert metadata["status"] == "completed"
    assert (job.request_path.parent / metadata["result"]["summary_path"]).read_bytes() == SUMMARY
    modified = result.structure_path.stat().st_mtime_ns
    second = runner.invoke(app, ["protein", "import", str(archive)])
    assert second.exit_code == 0
    assert second.stdout == first.stdout
    assert result.structure_path.stat().st_mtime_ns == modified


@pytest.mark.parametrize("model, summary", [
    (b"data_empty", SUMMARY), (MODEL.replace(b"CYS", b"VAL"), SUMMARY),
    (MODEL, b"{}"), (MODEL, b'{"ranking_score":"invalid"}'), (MODEL, b'{"ranking_score":NaN}'),
])
def test_invalid_result_keeps_prepared_job_and_can_retry(tmp_path: Path, model: bytes, summary: bytes) -> None:
    job = prepare_alphafold_sequence("ACDE", tmp_path)
    archive = tmp_path / "download.zip"
    metadata = job.request_path.parent / "job.json"
    before = metadata.read_bytes()
    write_download(archive, job, model, summary)
    result = CliRunner().invoke(app, ["protein", "import", str(archive), "--output", str(tmp_path)])
    assert result.exit_code == 1
    assert "Error" in result.stderr
    assert metadata.read_bytes() == before
    write_download(archive, job)
    assert import_alphafold_result(archive, tmp_path).structure_path.is_file()


def test_concurrent_imports_keep_one_result_and_reject_a_conflict(tmp_path: Path) -> None:
    job = prepare_alphafold_sequence("ACDE", tmp_path)
    archive = tmp_path / "download.zip"
    write_download(archive, job)
    with ThreadPoolExecutor(max_workers=2) as pool:
        imports = [pool.submit(import_alphafold_result, archive, tmp_path) for _ in range(2)]
        first, second = [future.result() for future in imports]
    assert first.structure_path == second.structure_path
    write_download(archive, job, summary=b'{"ranking_score":0.5}')
    with pytest.raises(InvalidPredictionResultError):
        import_alphafold_result(archive, tmp_path)
    assert list(job.request_path.parent.rglob("*.cif")) == [first.structure_path]
    assert first.structure_path.read_bytes() == MODEL


def test_view_imported_structure(tmp_path: Path) -> None:
    job = prepare_alphafold_sequence("ACDE", tmp_path)
    archive = tmp_path / "download.zip"
    write_download(archive, job)
    model = import_alphafold_result(archive, tmp_path).structure_path
    output = tmp_path / "structure.html"
    result = CliRunner().invoke(app, ["protein", "view", str(model), "--output", str(output)])

    assert result.exit_code == 0, result.output
    assert result.stdout.strip() == str(output)
    page = output.read_text()
    assert "<canvas" in page
    assert "[1, 1.0, 2.0, 3.0]" in page
    assert model.read_bytes() == MODEL


def test_view_requires_alpha_carbon_coordinates(tmp_path: Path) -> None:
    model = tmp_path / "model.cif"
    model.write_bytes(MODEL.replace(b" CA ", b" CB "))
    result = CliRunner().invoke(app, ["protein", "view", str(model)])
    assert result.exit_code == 1
    assert "alpha-carbon" in result.stderr
    assert not model.with_suffix(".html").exists()


def test_view_reads_confidence_only_for_plddt_models(tmp_path: Path) -> None:
    model = tmp_path / "model.cif"
    atoms = MODEL.replace(b"_atom_site.Cartn_x", b"_atom_site.B_iso_or_equiv\n_atom_site.Cartn_x")
    for i, score in enumerate([b"47.48", b".", b"98.65", b"?"], start=1):
        field = f" A {i} ".encode()
        atoms = atoms.replace(field, field + score + b" ")
    for metric, expected in [(b"", "null"), (b"_ma_qa_metric.type pLDDT\n", "47.48")]:
        model.write_bytes(atoms.replace(b"loop_", metric + b"loop_", 1))
        output = tmp_path / f"{expected}.html"
        result = CliRunner().invoke(app, ["protein", "view", str(model), "--output", str(output)])
        assert result.exit_code == 0, result.output
        assert f'"1": ["ALA", {expected}]' in output.read_text()
        assert '"2": ["CYS", null]' in output.read_text()


def test_view_superposes_matching_reference_residues(tmp_path: Path) -> None:
    model = tmp_path / "model.cif"
    model.write_bytes(MODEL.replace(b"3.0 4.0 5.0", b"3.0 4.0 6.0"))
    ref = tmp_path / "experimental.pdb"
    ref.write_text("ATOM      1  CA  ALA A   1       6.000   2.000   3.000  1.00 20.00           C\n"
                   "ATOM      2  CA  CYS A   2       7.000   3.000   4.000  1.00 20.00           C\n"
                   "ATOM      3  CA  ASP A   3       8.000   4.000   6.000  1.00 20.00           C\n")
    result = CliRunner().invoke(app, ["protein", "view", str(model), "--reference", str(ref)])
    assert result.exit_code == 0, result.output
    page = model.with_suffix(".html").read_text()
    data = json.loads(page.split("const {residues, reference, secondary} = ")[1].split(";\n")[0])
    assert data["reference"]["matched"] == 3
    assert data["reference"]["rmsd"] < 0.00001
    assert data["reference"]["points"][0] == pytest.approx([1, 1, 2, 3])



def test_view_reads_secondary_structure_by_chain_and_label_position(tmp_path: Path):
    model = tmp_path / "annotated.cif"
    model.write_bytes(MODEL + b"""
loop_
_struct_conf.conf_type_id
_struct_conf.beg_label_asym_id
_struct_conf.beg_label_seq_id
_struct_conf.end_label_asym_id
_struct_conf.end_label_seq_id
HELX_RH_AL_P A 1 A 2
HELX_RH_AL_P B 4 B 4
loop_
_struct_sheet_range.beg_label_asym_id
_struct_sheet_range.beg_label_seq_id
_struct_sheet_range.end_label_asym_id
_struct_sheet_range.end_label_seq_id
A 3 A 3
""")
    result = CliRunner().invoke(app, ["protein", "view", str(model)])
    assert result.exit_code == 0, result.output
    page = model.with_suffix(".html").read_text()
    assert '"secondary": {"1": "Alpha helix", "2": "Alpha helix", "3": "Beta strand"}' in page
