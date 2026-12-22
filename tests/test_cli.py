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


def test_validate_genefunctions(tmp_path: Path) -> None:
    good = tmp_path / "good.json"
    write_document({"taxon": {"id": "NCBITaxon:1"}, "genes": [{"id": "X"}]}, good)
    result = runner.invoke(app, ["validate-genefunctions", str(good)])
    assert result.exit_code == 0 and "1 genes" in result.output
    bad = tmp_path / "bad.yaml"
    write_document({"genes": []}, bad)
    assert runner.invoke(app, ["validate-genefunctions", str(bad)]).exit_code != 0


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
