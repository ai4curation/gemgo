"""Knockout scoring against mutant phenotypes, and the repair files."""

from pathlib import Path

import pytest
import yaml
from cobra.io import save_json_model
from typer.testing import CliRunner

from gemgo import phenotype_setup, phenotypes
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
        c["id"] for c in doc.get("medium_corrections", [])
    ]
    assert len(ids) == len(set(ids))
    for rep in doc["repairs"]:
        if not all(e.get("action", "set_rule") == "set_rule" for e in rep["edits"]):
            continue  # A change in chemistry can affect downstream genes.
        in_rules = set().union(*(gpr_genes(parse_gpr(e["rule"])) for e in rep["edits"]))
        assert set(rep["genes"]) <= in_rules, rep["id"]


@pytest.mark.parametrize("name", phenotype_setup.setup_ids())
def test_setup_validates(name: str) -> None:
    from linkml.validator import validate

    report = validate(
        phenotype_setup.load_setup(name),
        str(SCHEMA.with_name("phenotypes.yaml")),
        "PhenotypeSetup",
    )
    assert not report.results, [r.message for r in report.results]


def toy_setup(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, observed: dict[str, str]
) -> None:
    save_json_model(toy_model(), str(tmp_path / "toy.json"))
    (tmp_path / "observed.tsv").write_text(
        "".join(f"{g}\t{v}\n" for g, v in observed.items())
    )
    setup = {
        "model": "toy",
        "loader": "bigg_json",
        "gene_id_scheme": {},
        "viability": {"url": "https://example.org/toy", "path": "observed.tsv"},
    }
    monkeypatch.setattr(phenotypes, "load_setup", lambda model_id: setup)
    monkeypatch.setattr(phenotype_setup, "setup_ids", lambda: ["toy"])


def test_score_stages_records_each_change(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """g1 is inviable; making R1 need both g1 and g2 fixes it, and g4 is added."""
    observed = {"g1": "inviable", "g2": "viable", "g3": "inviable", "g4": "viable"}
    toy_setup(monkeypatch, tmp_path, observed)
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
    result = CliRunner().invoke(app, ["phenotypes", "--model", "unknown"])
    assert result.exit_code == 2
    assert "pomGEM" in result.output


def test_phenotypes_cli_writes_outputs(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    toy_setup(monkeypatch, tmp_path, {"g3": "inviable"})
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


def test_targeted_stages_and_rollback() -> None:
    model = toy_model()
    assay = {
        "id": "export",
        "kind": "secretion",
        "repair": "reroute",
        "units": "mmol/gDW/h",
        "observed_source": "toy example",
        "reaction": "EX_C",
        "genotypes": [{"id": "double", "genes": ["g1", "g2"]}],
    }
    edits = {
        "repairs": [
            {
                "id": "reroute",
                "edits": [
                    {"action": "remove", "reaction": "R2"},
                    {"action": "replace", "reaction": "R1", "equation": "A --> C"},
                    {
                        "action": "add",
                        "reaction": "NEW",
                        "equation": "A --> C",
                        "rule": "g4",
                    },
                ],
            }
        ]
    }
    result = phenotypes.experiment_stages(model, {"readouts": [assay]}, edits, str)
    stages = result["readouts"]["export"]
    assert stages["original"]["double"]["value"] == 0
    assert stages["reroute"]["double"]["value"] == 10
    assert "NEW" not in model.reactions and "R2" in model.reactions
    assert model.reactions.R1.reaction == "A --> B"


def test_targeted_cli(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Score a relative growth observation through the CLI on a cached toy network."""
    toy_setup(monkeypatch, tmp_path, {})
    setup = {
        "model": "toy",
        "loader": "bigg_json",
        "gene_id_scheme": {},
        "readouts": [
            {
                "id": "growth",
                "repair": "change",
                "units": "1/h",
                "kind": "growth",
                "observed_source": "toy",
                "genotypes": [
                    {"id": "WT"},
                    {
                        "id": "mutant",
                        "genes": ["g1"],
                        "observed": "reduced",
                        "reduced_from": "WT",
                    },
                ],
            }
        ],
    }
    monkeypatch.setattr(phenotypes, "load_setup", lambda _: setup)
    monkeypatch.setattr(
        phenotypes,
        "load_repairs",
        lambda _: {
            "repairs": [{"id": "change", "edits": [{"reaction": "R1", "rule": "g1"}]}]
        },
    )
    result = CliRunner().invoke(
        app,
        [
            "phenotypes",
            "--model",
            "toy",
            "--cache-dir",
            str(tmp_path),
            "--out-dir",
            str(tmp_path),
        ],
    )
    assert result.exit_code == 0, result.output
    stages = yaml.safe_load((tmp_path / "toy_phenotypes.yaml").read_text())["growth"]
    assert stages["original"]["mutant"]["agrees"] is False
    assert stages["change"]["mutant"]["agrees"] is True
