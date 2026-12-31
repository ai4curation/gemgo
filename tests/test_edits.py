"""Edits planned from annotated reactions, their random controls, and scoring."""

from __future__ import annotations

import gzip
import random
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

from gemgo import edits, phenotypes
from gemgo.chem import Signature
from gemgo.cobra import toy_model
from gemgo.models import ModelData, ModelReaction, parse_gpr

F = frozenset


def rxn(rid: str, rule: str, codes: str = "c") -> ModelReaction:
    tree = parse_gpr(rule)
    return ModelReaction(
        rid, rid, edits.rule_genes(rule), tree, rule, set(), set(), None,
        Signature(F(), F(), F(), True), "", F(codes),
    )  # fmt: skip


@pytest.fixture
def data() -> ModelData:
    """The toy model as gemgo loads it: R1 (A -> B, g1 or g2), R2 (B -> C, g3)."""
    return ModelData(
        [rxn("R1", "g1 or g2"), rxn("R2", "g3")],
        {g: [f"OLN:{g}"] for g in ("g1", "g2", "g3")},
        metabolites={"A": ("MA", "c"), "B": ("MB", "c"), "C": ("MC", "c")},
        formulas={"A": "C2H4O", "B": "C2H4O", "C": "C2H4O"},
    )


@pytest.fixture
def ref() -> Any:
    """Rhea:1 is A = C in one compartment; Rhea:2 needs a compound the model lacks."""
    return SimpleNamespace(
        master={},
        rhea_eq={
            "1": "1 chebi:1@MNXD1 + 1 chebi:15378@MNXD1 = 1 chebi:3@MNXD1",
            "2": "1 chebi:1@MNXD1 = 1 chebi:9@MNXD1",
        },
        chem={"chebi:1": "MA", "chebi:3": "MC", "chebi:9": "MZ"},
    )


def aligned(**views: dict[str, Any]) -> dict[str, Any]:
    return {g: {"sources": {"annotations": v}} for g, v in views.items()}


ALIGNED = aligned(
    # g1 matches R1, and is annotated with R2's reaction too
    g1={
        "category": "PARTIAL_OVERLAP",
        "matched_reactions": {"R1": "RHEA RHEA:10"},
        "annotated_reactions_on_other_genes": ["RHEA:20"],
        "annotated_reactions_not_in_model": ["RHEA:1", "RHEA:2"],
    },
    # g2 has R1 in the model but is annotated with something else
    g2={
        "category": "DISJOINT",
        "unsupported_model_reactions": [{"id": "R1", "level": "NONE"}],
    },
    g3={"category": "AGREE", "matched_reactions": {"R2": "RHEA RHEA:20"}},
)
ALL_C = {g: {"c"} for g in ("g1", "g2", "g3")}


def test_plan_edits_makes_each_kind(data: ModelData, ref: Any) -> None:
    got, tally = edits.plan_edits(ALIGNED, "annotations", data, ALL_C, ref)
    assert [(e["kind"], e["reaction"], e["gene"]) for e in got] == [
        ("attribute", "R2", "g1"),
        ("add", "RHEA_1_c", "g1"),
        ("unattribute", "R1", "g2"),
    ]
    # the proton is left out, though the model has none to map it to anyway
    assert got[1]["metabolites"] == {"A": -1.0, "C": 1.0}
    assert tally == {"no_compartment_with_every_compound": 1, "written": 1}


def test_no_location_means_no_attribution_or_addition(
    data: ModelData, ref: Any
) -> None:
    allowed = {"g2": {"c"}, "g3": {"c"}}
    got, _ = edits.plan_edits(ALIGNED, "annotations", data, allowed, ref)
    assert [e["kind"] for e in got] == ["unattribute"]


def test_wrong_compartment_blocks_attribution(ref: Any) -> None:
    d = ModelData([rxn("R1", "g1 or g2"), rxn("R2", "g3", "m")], {})
    got, _ = edits.plan_edits(ALIGNED, "annotations", d, ALL_C, ref)
    assert "attribute" not in {e["kind"] for e in got}


def test_generic_reactions_are_not_attributed(data: ModelData, ref: Any) -> None:
    cfg = {**edits.load_config(), "max_genes_per_rhea": 1}
    got, _ = edits.plan_edits(ALIGNED, "annotations", data, ALL_C, ref, cfg)
    assert "attribute" not in {e["kind"] for e in got}


def test_gene_set_restricts_edits(data: ModelData, ref: Any) -> None:
    got, _ = edits.plan_edits(ALIGNED, "annotations", data, ALL_C, ref, genes={"g2"})
    assert [(e["kind"], e["gene"]) for e in got] == [("unattribute", "g2")]


def test_unattribute_needs_another_annotated_gene(data: ModelData, ref: Any) -> None:
    lone = {**ALIGNED, "g1": {"sources": {"annotations": {"category": "AGREE"}}}}
    got, _ = edits.plan_edits(lone, "annotations", data, ALL_C, ref)
    assert got == []


def test_random_edits_match_counts_and_respect_compartments(data: ModelData) -> None:
    pool = [{"kind": "add", "reaction": "X_m", "compartment": "m", "metabolites": {}}]
    wanted = {"attribute": 1, "add": 1, "unattribute": 1}
    got = edits.random_edits(random.Random(0), wanted, data, ALL_C, pool)
    # nobody may act in m, so no addition is drawn
    assert edits.counts(got) == {"attribute": 1, "add": 0, "unattribute": 1}
    again = edits.random_edits(random.Random(0), wanted, data, ALL_C, pool)
    assert got == again


def test_applied_edits_change_knockouts(data: ModelData, ref: Any) -> None:
    got, _ = edits.plan_edits(ALIGNED, "annotations", data, ALL_C, ref)
    m = toy_model()
    before = phenotypes.calls_by_gene(m, str)[1]
    res = phenotypes.score_variant(m, got, str, {"g3": "viable"}, before)
    # g1 now carries R1 alone and the added A -> C reaction; R2 also runs on g1
    assert res["changed"] == {
        "g1": {"from": "normal", "to": "lethal", "observed": "absent"},
        "g3": {"from": "lethal", "to": "normal", "observed": "viable"},
    }
    assert res["agreement"]["true_viable"] == 1
    assert res["edits"] == {"attribute": 1, "add": 1, "unattribute": 1}
    # the original model is left as it was
    assert phenotypes.calls_by_gene(m, str)[1] == before


def test_flybase_lethality(tmp_path: Path) -> None:
    alleles = tmp_path / "fbal.tsv.gz"
    with gzip.open(alleles, "wt") as fh:
        fh.write("#\tAlleleID\tAlleleSymbol\tGeneID\tGeneSymbol\n")
        for a, g in [("FBal1", "FBgn1"), ("FBal2", "FBgn1"), ("FBal3", "FBgn2"),
                     ("FBal4", "FBgn3"), ("FBal5", "FBgn4")]:  # fmt: skip
            fh.write(f"{a}\tx\t{g}\ty\n")
    geno = tmp_path / "geno.tsv.gz"
    with gzip.open(geno, "wt") as fh:
        fh.write("#genotype_symbols\tgenotype_FBids\tphenotype_name\tid\tq\tqid\tref\n")
        rows = [
            ("FBal1/FBal2", "lethal", "recessive"),  # gene 1, own alleles: lethal
            ("FBal1", "viable", ""),
            ("FBal3", "lethal", "maternal effect"),  # excluded qualifier
            ("FBal3", "viable", ""),
            ("FBal4 FBal5", "lethal", ""),  # two genes: not counted
            ("FBal5", "partially lethal - majority die", ""),
        ]
        for ids, ph, q in rows:
            fh.write(f"g\t{ids}\t{ph}\tFBcv:1\t{q}\t\tFBrf1\n")
    got = phenotypes.read_flybase_lethality(geno, alleles, ["maternal effect"])
    assert got == {"FBgn1": "inviable", "FBgn2": "viable"}


def test_every_setup_names_known_parts() -> None:
    setups = phenotypes.load_setups()
    for spec in setups["models"].values():
        assert spec["load"] in phenotypes.LOADERS
        assert spec["gene_ids"] in phenotypes.GENE_IDS
        assert setups["observed"][spec["observed"]]["parser"] in phenotypes.OBSERVED


def test_edit_sets_validate(data: ModelData, ref: Any) -> None:
    from linkml.validator import validate

    got, _ = edits.plan_edits(ALIGNED, "annotations", data, ALL_C, ref)
    doc = {
        "model": "toy",
        "view": "annotations",
        "edit_sets": [{"name": "annotations", "edits": got}],
    }
    schema = Path(__file__).parents[1] / "src/gemgo/schema/edits.yaml"
    report = validate(doc, str(schema), "EditSets")
    assert not report.results, [r.message for r in report.results]


def test_unbalanced_additions_are_not_written(data: ModelData, ref: Any) -> None:
    data.formulas["C"] = "C3H4O"
    got, tally = edits.plan_edits(ALIGNED, "annotations", data, ALL_C, ref)
    assert "add" not in {e["kind"] for e in got}
    assert tally["unbalanced"] == 1


def test_complex_subunits_get_no_attribution_or_addition(ref: Any) -> None:
    d = ModelData(
        [rxn("R1", "g1 or g2"), rxn("R2", "g3"), rxn("R3", "g1 and g4")],
        {},
        metabolites={"A": ("MA", "c"), "C": ("MC", "c")},
        formulas={"A": "C2H4O", "C": "C2H4O"},
    )
    got, _ = edits.plan_edits(ALIGNED, "annotations", d, ALL_C, ref)
    # g1 also acts alone in R1, so it is not only a subunit
    assert {e["kind"] for e in got} == {"attribute", "add", "unattribute"}
    d.reactions[0] = rxn("R1", "(g1 and g4) or g2")
    got, _ = edits.plan_edits(ALIGNED, "annotations", d, ALL_C, ref)
    assert [e["kind"] for e in got] == ["unattribute"]


def test_added_reactions_follow_physiological_direction(
    data: ModelData, ref: Any
) -> None:
    aln = {g: {**v, "accessions": [f"P_{g}"]} for g, v in ALIGNED.items()}
    back = {"P_g1": {"RHEA:1": {"right-to-left"}}}
    got, _ = edits.plan_edits(aln, "annotations", data, ALL_C, ref, directions=back)
    (add,) = [e for e in got if e["kind"] == "add"]
    assert add["bounds"] == [-1000.0, 0.0]
    got, tally = edits.plan_edits(aln, "annotations", data, ALL_C, ref, directions={})
    assert "add" not in {e["kind"] for e in got}
    assert tally["no_physiological_direction"] == 1
