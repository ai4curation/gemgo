"""Knockout scoring against mutant phenotypes, and the repair files."""

from pathlib import Path

import pytest
import yaml
from typer.testing import CliRunner

from gemgo import phenotypes
from gemgo.cli import app
from gemgo.cobra import toy_model
from gemgo.fetch import Cache
from gemgo.models import gpr_genes, parse_gpr

SCHEMA = Path(__file__).parents[1] / "src/gemgo/schema/repairs.yaml"
REPAIRS = sorted((Path(__file__).parents[1] / "src/gemgo/data/repairs").glob("*.yaml"))


@pytest.mark.parametrize("path", REPAIRS, ids=lambda p: p.stem)
def test_repair_file_validates(path: Path) -> None:
    from linkml.validator import validate

    report = validate(yaml.safe_load(path.read_text()), str(SCHEMA), "RepairSet")
    assert not report.results, [r.message for r in report.results]


@pytest.mark.parametrize("path", REPAIRS, ids=lambda p: p.stem)
def test_repair_genes_appear_in_their_edits(path: Path) -> None:
    """A repair names only genes its new rules mention, and ids are unique."""
    doc = yaml.safe_load(path.read_text())
    ids = [r["id"] for r in doc["repairs"]] + [
        c["id"] for c in doc["medium_corrections"]
    ]
    assert len(ids) == len(set(ids))
    for rep in doc["repairs"]:
        in_rules = set().union(*(gpr_genes(parse_gpr(e["rule"])) for e in rep["edits"]))
        assert set(rep["genes"]) <= in_rules, rep["id"]


def toy_setup(observed: dict[str, str]) -> phenotypes.PhenotypeSetup:
    return phenotypes.PhenotypeSetup(
        load=lambda cache: toy_model(),
        observed=lambda cache: observed,
        gene_id=str,
        observed_id=str,
    )


def test_score_stages_records_each_change(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """g1 is inviable; making R1 need both g1 and g2 fixes it, and g4 is added."""
    observed = {"g1": "inviable", "g2": "viable", "g3": "inviable", "g4": "viable"}
    monkeypatch.setitem(phenotypes.SETUPS, "toy", toy_setup(observed))
    monkeypatch.setattr(
        phenotypes,
        "load_repairs",
        lambda model_id: {
            "medium_corrections": [],
            "repairs": [
                {"id": "r1_g1_only", "edits": [{"reaction": "R1", "rule": "g1"}]},
                {"id": "r2_add_g4", "edits": [{"reaction": "R2", "rule": "g3 or g4"}]},
            ],
        },
    )
    res = phenotypes.score_stages(Cache(tmp_path), "toy")
    by = {s["stage"]: s for s in res["stages"]}
    assert by["original"]["agreement"] == {
        "true_lethal": 1,
        "false_lethal": 0,
        "missed_lethal": 1,
        "true_viable": 1,
    }
    assert by["r1_g1_only"]["changed"] == {
        "g1": {"from": "normal", "to": "lethal", "observed": "inviable"}
    }
    # g4 is new: it shows as a change, but agreement still counts g1-g3 only
    assert by["r2_add_g4"]["changed"]["g4"]["from"] == "absent"
    assert sum(by["r2_add_g4"]["agreement"].values()) == 3
    assert res["genes"]["g4"] == {
        "original": "absent",
        "final": "normal",
        "observed": "viable",
    }


def test_phenotypes_cli_rejects_unknown_model() -> None:
    result = CliRunner().invoke(app, ["phenotypes", "--model", "iML1515"])
    assert result.exit_code == 2
    assert "pomGEM" in result.output


def test_phenotypes_cli_writes_outputs(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setitem(phenotypes.SETUPS, "toy", toy_setup({"g3": "inviable"}))
    monkeypatch.setattr(
        phenotypes,
        "load_repairs",
        lambda model_id: {"medium_corrections": [], "repairs": []},
    )
    out = tmp_path / "out"
    result = CliRunner().invoke(
        app,
        [
            "phenotypes",
            "--model",
            "toy",
            "--out-dir",
            str(out),
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert result.exit_code == 0, result.output
    summary = yaml.safe_load((out / "toy_phenotypes_summary.yaml").read_text())
    assert [s["stage"] for s in summary["stages"]] == ["original", "medium_corrected"]
    genes = yaml.safe_load((out / "toy_phenotypes.yaml").read_text())
    assert genes["g3"]["final"] == "lethal"
