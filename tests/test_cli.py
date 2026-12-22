"""CLI commands that run without the download cache."""

from pathlib import Path

import pytest
from typer.testing import CliRunner

from gemgo.cli import app
from gemgo.genefunction import write_document

runner = CliRunner()


@pytest.mark.parametrize("command", ["align", "compartments", "fetch"])
def test_unknown_model_is_rejected(
    command: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Before anything is loaded, and with the supported models listed."""
    for name in ("Reference", "GoGraph", "load_gene_function_set"):
        monkeypatch.setattr(f"gemgo.cli.{name}", None)  # not reached
    args = [command, "--model", "iML1515", "--model", "nope"]
    if command == "compartments":
        args += ["--genefunctions", str(tmp_path / "gfs.yaml")]
    result = runner.invoke(app, args)
    assert result.exit_code == 2
    assert "nope" in result.output and "pomGEM" in result.output


@pytest.mark.parametrize("entries,exit_code", [(["P1\tLOC_1\tabc"], 0), ([], 2)])
def test_build_genefunctions_for_any_organism(
    entries: list[str],
    exit_code: int,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Taxon 10090 has no UniProt query of its own."""
    from types import SimpleNamespace

    header = "Entry\tGene Names (ORF)\tGene Names (primary)\tEC number\tRhea ID"
    rows = [header, *(f"{e}\t\t" for e in entries)]
    (tmp_path / "uniprot_10090.tsv").write_text("\n".join(rows) + "\n")
    goa = tmp_path / "goa.tsv"
    goa.write_text("GENE PRODUCT ID\n")
    monkeypatch.setattr("gemgo.fetch.fetch_goa", lambda *args: goa)
    rhea = SimpleNamespace(rhea_ec={}, go2rhea={})
    monkeypatch.setattr("gemgo.cli.RheaIndex", lambda cache: rhea)
    out = tmp_path / "gfs.yaml"
    args = ["build-genefunctions", "--taxon", "10090", "--no-labels", "-o", str(out)]
    result = runner.invoke(app, [*args, "--cache-dir", str(tmp_path)])
    assert result.exit_code == exit_code, result.output
    assert out.exists() == (exit_code == 0)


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
