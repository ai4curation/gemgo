"""CLI commands that run without the download cache."""

from pathlib import Path

import pytest
from typer.testing import CliRunner

from gemgo.cli import app
from gemgo.genefunction import write_document

runner = CliRunner()


@pytest.mark.parametrize(
    "command", ["align", "compartments", "build-genefunctions", "fetch"]
)
def test_help(command: str) -> None:
    result = runner.invoke(app, [command, "--help"])
    assert result.exit_code == 0, result.output


@pytest.mark.parametrize("command", ["align", "compartments"])
def test_missing_organism_is_reported_first(
    command: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Before the reference data are loaded and before the first model is written."""
    for name in ("Reference", "GoGraph"):
        monkeypatch.setattr(f"gemgo.cli.{name}", None)  # not reached
    path = tmp_path / "ecoli.json"
    write_document({"taxon": {"id": "NCBITaxon:83333"}, "genes": []}, path)
    models = [x for m in ("iML1515", "iMM904", "Recon3D") for x in ("--model", m)]
    result = runner.invoke(app, [command, *models, "--genefunctions", str(path)])
    assert result.exit_code == 2
    assert "NCBITaxon:559292" in result.output and "NCBITaxon:9606" in result.output


def test_validate_genefunctions(tmp_path: Path) -> None:
    good = tmp_path / "good.json"
    write_document({"taxon": {"id": "NCBITaxon:1"}, "genes": [{"id": "X"}]}, good)
    result = runner.invoke(app, ["validate-genefunctions", str(good)])
    assert result.exit_code == 0 and "1 genes" in result.output
    bad = tmp_path / "bad.yaml"
    write_document({"genes": []}, bad)
    assert runner.invoke(app, ["validate-genefunctions", str(bad)]).exit_code != 0


@pytest.mark.parametrize("command", ["align", "compartments"])
def test_two_files_for_one_organism(
    command: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The second file must not silently replace the first."""
    for name in ("Reference", "GoGraph"):
        monkeypatch.setattr(f"gemgo.cli.{name}", None)  # not reached
    args = [command, "--model", "iML1515"]
    for name in ("first.json", "second.json"):
        path = tmp_path / name
        write_document({"taxon": {"id": "NCBITaxon:83333"}, "genes": []}, path)
        args += ["--genefunctions", str(path)]
    result = runner.invoke(app, args)
    assert result.exit_code == 2 and "NCBITaxon:83333" in result.output


def test_unknown_view_is_rejected() -> None:
    result = runner.invoke(app, ["align", "--source", "nonsense"])
    assert result.exit_code != 0


@pytest.mark.parametrize("source", ["gocam", "aigr", "reconciled"])
def test_sources_that_need_records(
    source: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The UniProt and GOA tables cannot give these views."""
    monkeypatch.setattr("gemgo.cli.Reference", None)  # not reached
    args = ["align", "--source", source, "--cache-dir", str(tmp_path)]
    result = runner.invoke(app, args)
    assert result.exit_code == 2 and "--genefunctions" in result.output


@pytest.mark.parametrize(
    "views,reviews,expected",
    [
        (["go"], False, ["go"]),
        (["go", "uniprot"], True, ["go", "uniprot", "aigr"]),
        (["aigr"], True, ["aigr"]),
    ],
)
def test_tables_give_only_the_requested_sources(
    views: list[str],
    reviews: bool,
    expected: list[str],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from gemgo.cli import model_annotations
    from gemgo.models import MODELS, ModelData

    monkeypatch.setattr("gemgo.cli.annotations_from_tables", lambda *args: {})
    _, sources = model_annotations(
        MODELS["iML1515"],
        ModelData([], {}),
        None,
        None,
        {},
        views,
        tmp_path if reviews else None,
    )
    assert sources == expected


def test_cli_docs_are_current(tmp_path: Path) -> None:
    """docs/cli.md is the typer-generated reference for the current app."""
    import subprocess
    import sys

    out = tmp_path / "cli.md"
    cmd = [sys.executable, "-m", "typer", "gemgo.cli", "utils", "docs"]
    subprocess.run([*cmd, "--name", "gemgo", "--output", str(out)], check=True)
    docs = Path(__file__).parents[1] / "docs" / "cli.md"
    assert docs.read_text() == out.read_text(), "run `just gen-cli-docs`"


@pytest.mark.parametrize(
    "folders,exit_code",
    [
        ([], 2),  # a mistyped path
        (["genes/ECOLI"], 2),  # the repository instead of its genes/ folder
        (["ECOLI"], 1),  # accepted: the run goes on to the reference data
    ],
)
def test_reviews_dir_is_checked(
    folders: list[str], exit_code: int, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("gemgo.cli.Reference", None)
    reviews = tmp_path / "reviews"
    for folder in folders:
        (reviews / folder).mkdir(parents=True)
    args = ["align", "--model", "iML1515", "--reviews-dir", str(reviews)]
    assert runner.invoke(app, args).exit_code == exit_code
