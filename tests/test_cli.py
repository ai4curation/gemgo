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
