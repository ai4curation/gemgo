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


@pytest.mark.parametrize(
    "args,message",
    [
        (["--model", "iML1515", "--edits", "annotations"], "iMM904"),
        (["--model", "iMM904", "--edits", "nonsense"], "unknown source view"),
        (["--model", "iMM904", "--edits", "annotations"], "--genefunctions"),
    ],
)
def test_phenotypes_edits_cli_checks_arguments(args: list[str], message: str) -> None:
    result = CliRunner().invoke(app, ["phenotypes", *args])
    assert result.exit_code == 2
    assert message in result.output


def test_compare_edits_scores_each_variant(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Published, edited and random variants on the toy model, with the
    compartment map and observed phenotypes stubbed out."""
    from test_edits import ALIGNED, rxn

    import gemgo.compartments
    import gemgo.edits
    import gemgo.go
    from gemgo.models import ModelData

    data = ModelData(
        [rxn("R1", "g1 or g2"), rxn("R2", "g3")],
        {g: [f"OLN:{g}"] for g in ("g1", "g2", "g3")},
        metabolites={"A": ("MA", "c"), "C": ("MC", "c")},
    )
    ref = type("Ref", (), {"master": {}, "rhea_eq": {}, "chem": {}})()
    setups = {
        "models": {"toy": {"load": "toy", "gene_ids": "identity", "observed": "toy"}},
        "observed": {"toy": {"parser": "toy", "key_prefix": "OLN:"}},
    }
    monkeypatch.setattr(phenotypes, "load_setups", lambda: setups)
    monkeypatch.setitem(phenotypes.LOADERS, "toy", lambda cache, m: toy_model())
    monkeypatch.setitem(
        phenotypes.OBSERVED, "toy", lambda cache, spec: {"g3": "inviable"}
    )
    monkeypatch.setattr(gemgo.go.GoGraph, "load", lambda cache: None)
    monkeypatch.setattr(
        gemgo.compartments.ModelCompartments, "for_model", lambda *a: None
    )
    monkeypatch.setattr(
        gemgo.edits,
        "allowed_codes",
        lambda genes, joined, mc, variant: {g: {"c"} for g in genes},
    )
    res = phenotypes.compare_edits(
        Cache(tmp_path), "toy", data, ALIGNED, {}, "annotations", ref, n_random=2
    )
    assert list(res["variants"]) == ["published", "annotations", "random_0", "random_1"]
    assert res["variants"]["published"]["agreement"]["true_lethal"] == 1
    edited = res["variants"]["annotations"]
    assert edited["edits"] == {"attribute": 1, "add": 0, "unattribute": 1}
    # g3's reaction now also runs on g1, so its knockout is no longer lethal
    assert edited["changed"]["g3"] == {
        "from": "lethal",
        "to": "normal",
        "observed": "inviable",
    }
    for i in range(2):
        assert res["variants"][f"random_{i}"]["edits"]["unattribute"] == 1
