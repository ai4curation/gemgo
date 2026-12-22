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


def test_cli_docs_are_current(tmp_path: Path) -> None:
    """docs/cli.md is the typer-generated reference for the current app."""
    import subprocess
    import sys

    out = tmp_path / "cli.md"
    cmd = [sys.executable, "-m", "typer", "gemgo.cli", "utils", "docs"]
    subprocess.run([*cmd, "--name", "gemgo", "--output", str(out)], check=True)
    docs = Path(__file__).parents[1] / "docs" / "cli.md"
    assert docs.read_text() == out.read_text(), "run `just gen-cli-docs`"
