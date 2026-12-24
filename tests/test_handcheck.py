"""The hand check of compartment disagreements: sampler, verdict files and CLI."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml
from typer.testing import CliRunner

from gemgo.chem import Signature
from gemgo.cli import app
from gemgo.compartments import (
    HANDCHECK_MODELS,
    handcheck_pick,
    handcheck_pool,
    handcheck_sample,
)
from gemgo.go import GoGraph
from gemgo.models import ModelReaction

ROOT = Path(__file__).parents[1]
HANDCHECK = ROOT / "docs/handcheck"
SCHEMA = ROOT / "src/gemgo/schema/handcheck.yaml"
VERDICT_FILES = sorted(HANDCHECK.glob("*_verdicts.yaml"))


def load(path: Path) -> dict:
    return yaml.safe_load(path.read_text())


@pytest.mark.parametrize("path", VERDICT_FILES, ids=lambda p: p.name)
def test_verdicts_validate(path: Path) -> None:
    from linkml.validator import validate

    report = validate(load(path), str(SCHEMA), "HandCheckVerdictSet")
    assert not report.results, [r.message for r in report.results]


def test_every_model_has_verdicts() -> None:
    models = {load(p)["model"] for p in VERDICT_FILES}
    assert models == {*HANDCHECK_MODELS, "iML1515", "iRP911"}


@pytest.mark.parametrize("model", HANDCHECK_MODELS)
def test_sample_is_reproduced_from_its_pool(model: str) -> None:
    """The committed pool (gemgo 939c482) and seed give the committed sample."""
    pool = load(HANDCHECK / "pools.yaml")["pools"][model]
    sample = load(HANDCHECK / f"{model}_sample.yaml")
    assert sample["pool_size"] == len(pool)
    picked = handcheck_pick(pool, 10, sample["seed"])
    assert picked == [g["gene"] for g in sample["genes"]]


@pytest.mark.parametrize("model", HANDCHECK_MODELS)
def test_every_verdict_gene_is_in_the_sample(model: str) -> None:
    sample = {g["gene"] for g in load(HANDCHECK / f"{model}_sample.yaml")["genes"]}
    verdicts = {g["gene"] for g in load(HANDCHECK / f"{model}_verdicts.yaml")["genes"]}
    assert verdicts == sample


def rxn(rid: str, comp: str) -> ModelReaction:
    sig = Signature(frozenset(), frozenset(), frozenset(), True)
    return ModelReaction(
        rid, f"name {rid}", {"g"}, None, "g", set(), set(), None, sig, f"eq {rid}",
        frozenset({comp}),
    )  # fmt: skip


def row(category: str, kind: str | None = None, rxns: list[str] = ()) -> dict:
    res: dict = {"category": category}
    if kind:
        res |= {
            "unsupported_kind": kind,
            "unsupported_compartments": ["m"],
            "unsupported_reactions": list(rxns),
            "evidence": {"GO:1": ["IDA", ""]},
        }
    return {
        "symbol": "S",
        "model_compartments": ["m"],
        "all_evidence": res,
        "experimental": {"category": "NO_INFORMATIVE_LOCATION"},
    }


GENES = {
    f"g{i}": row("MODEL_LOCATION_UNSUPPORTED", "specific", ["R1"]) for i in range(5)
} | {
    "d": row("MODEL_LOCATION_UNSUPPORTED", "default_only", ["R1"]),
    "c": row("CONSISTENT"),
}
GO = GoGraph({"GO:1": "nucleus"}, {})


def test_handcheck_sample() -> None:
    sample = handcheck_sample("M", GENES, [rxn("R1", "m")], GO, {"m": "x"}, n=2)
    assert sample["pool_size"] == 5 and sample["seed"] == "handcheck-M"
    genes = [g["gene"] for g in sample["genes"]]
    assert genes == handcheck_pick(handcheck_pool(GENES), 2, "handcheck-M")
    first = sample["genes"][0]
    assert first["unsupported_reactions"] == [
        {"id": "R1", "name": "name R1", "equation": "eq R1", "rule": "g"}
    ]
    assert first["annotated_all_evidence"] == {
        "GO:1": {"label": "nucleus", "evidence": ["IDA"]}
    }


def test_handcheck_sample_cli(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results = tmp_path / "results"
    results.mkdir()
    (results / "iMM904_compartments.yaml").write_text(yaml.safe_dump(GENES))
    data = SimpleNamespace(reactions=[rxn("R1", "m")])
    model = SimpleNamespace(load=lambda cache, ref: data)
    monkeypatch.setattr("gemgo.cli.MODELS", {"iMM904": model})
    monkeypatch.setattr(
        "gemgo.cli.Reference", lambda cache: SimpleNamespace(start_model=lambda: None)
    )
    monkeypatch.setattr("gemgo.cli.GoGraph", SimpleNamespace(load=lambda cache: GO))
    out = tmp_path / "out"
    args = ["handcheck-sample", "--results-dir", str(results), "--model", "iMM904"]
    args += ["--n", "3", "--seed-prefix", "x", "--out-dir", str(out)]
    result = CliRunner().invoke(app, [*args, "--cache-dir", str(tmp_path)])
    assert result.exit_code == 0, result.output
    sample = load(out / "iMM904_sample.yaml")
    assert sample["seed"] == "x-iMM904" and len(sample["genes"]) == 3


def test_handcheck_sample_cli_needs_results(tmp_path: Path) -> None:
    args = ["handcheck-sample", "--results-dir", str(tmp_path), "--model", "iMM904"]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 2
