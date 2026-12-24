"""Compartment comparison rules, and the compartment map against GO."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from gemgo.chem import Signature
from gemgo.compartments import (
    VARIANTS,
    ModelCompartments,
    annotated_locations,
    compare_gene,
    load_config,
    supported_before_review,
)
from gemgo.datamodel.gene_function import GeneFunction
from gemgo.go import GoGraph
from gemgo.models import ModelReaction

# A small GO: cytoplasm > cytosol; cytoplasm > mitochondrion > matrix, membrane.
GO = GoGraph(
    {},
    {
        "cytosol": {"cytoplasm"},
        "mito": {"cytoplasm"},
        "matrix": {"mito"},
        "mito_membrane": {"mito"},
        "inner_membrane": {"mito_membrane"},
        "nucleus": set(),
        "complex": set(),
    },
)
MC = ModelCompartments(
    terms={"c": ["cytosol"], "m": ["mito"], "n": ["nucleus"]},
    boundaries={frozenset({"c", "m"}): "mito_membrane"},
    uninformative={"cytoplasm"},
    anchors={"cytosol", "mito", "nucleus", "mito_membrane"},
    go=GO,
)


def rxn(rid: str, *comps: str) -> ModelReaction:
    sig = Signature(frozenset(), frozenset(), frozenset(), True)
    return ModelReaction(
        rid, rid, {"g"}, None, "g", set(), set(), None, sig, "", frozenset(comps)
    )


@pytest.mark.parametrize(
    "rxns,terms,category",
    [
        ([rxn("A", "m")], {"matrix"}, "CONSISTENT"),
        ([rxn("A", "m")], {"cytosol"}, "MODEL_LOCATION_UNSUPPORTED"),
        ([rxn("A", "m")], {"mito", "nucleus"}, "ANNOTATED_LOCATION_ABSENT"),
        ([rxn("A", "c")], {"cytoplasm", "complex"}, "NO_INFORMATIVE_LOCATION"),
        # a transporter counts for both sides and the membrane between them
        ([rxn("T", "c", "m")], {"cytosol", "inner_membrane"}, "CONSISTENT"),
        # a membrane annotation is consistent with either side of its membrane
        ([rxn("A", "c")], {"inner_membrane"}, "CONSISTENT"),
        # but an organelle annotation does not cover the cytosol
        ([rxn("A", "c")], {"mito"}, "MODEL_LOCATION_UNSUPPORTED"),
    ],
)
def test_compare_gene(rxns: list, terms: set, category: str) -> None:
    evidence = {t: ["IDA"] for t in terms}
    assert compare_gene(rxns, evidence, MC)["category"] == category


@pytest.mark.parametrize(
    "terms,cause",
    [
        # the model has a mitochondrion, but not for this gene
        ({"mito": ["IDA", "HDA"]}, "low_throughput"),
        ({"mito": ["HDA", "IEA"]}, "high_throughput_only"),
        ({"mito": ["IEA"]}, "non_experimental"),
        # the model has no nucleus-related compartment... except n
        ({"nucleus": ["IDA"]}, "low_throughput"),
    ],
)
def test_absent_cause(terms: dict, cause: str) -> None:
    res = compare_gene([rxn("A", "c")], {"cytosol": ["IDA"], **terms}, MC)
    assert res["category"] == "ANNOTATED_LOCATION_ABSENT"
    assert set(res["absent_locations"].values()) == {cause}


def test_absent_compartment_not_in_model() -> None:
    no_nucleus = ModelCompartments(
        {k: v for k, v in MC.terms.items() if k != "n"},
        MC.boundaries,
        MC.uninformative,
        MC.anchors,
        GO,
    )
    res = compare_gene(
        [rxn("A", "c")], {"cytosol": ["IDA"], "nucleus": ["IDA"]}, no_nucleus
    )
    assert res["absent_locations"] == {"nucleus": "compartment_not_in_model"}


@pytest.mark.parametrize(
    "comps,kind",
    [(("c",), "default_only"), (("m",), "specific"), (("c", "m"), "specific")],
)
def test_unsupported_kind(comps: tuple, kind: str) -> None:
    res = compare_gene([rxn("A", *comps)], {"nucleus": ["IDA"]}, MC)
    assert res["unsupported_kind"] == kind


@pytest.mark.parametrize("variant", VARIANTS)
@pytest.mark.parametrize("status", ["REMOVED", "OVER_ANNOTATED"])
def test_rejected_statements_are_not_locations(variant: str, status: str) -> None:
    """A location or activity that a review rejects places the gene nowhere."""
    support = [{"source": "GOA", "evidence_code": "IDA"}]
    record = GeneFunction.model_validate(
        {
            "id": "UniProtKB:X",
            "locations": [
                {"term": {"id": "cytosol"}, "status": "ASSERTED", "support": support},
                {"term": {"id": "nucleus"}, "status": status, "support": support},
            ],
            "activities": [
                {
                    "occurs_in": [{"id": "matrix"}],
                    "status": status,
                    "support": support,
                }
            ],
        }
    )
    terms = annotated_locations([record], variant)
    assert set(terms) == {"cytosol"}
    assert compare_gene([rxn("A", "c")], terms, MC)["category"] == "CONSISTENT"


GO_BASIC = (
    Path(os.environ.get("GEMGO_CACHE", "~/.cache/gem-reaction-alignment")).expanduser()
    / "go-basic.obo"
)


@pytest.mark.skipif(not GO_BASIC.exists(), reason="go-basic.obo not cached")
def test_terms_match_go() -> None:
    """Every GO id in compartments.yaml exists with the stated label."""
    go = GoGraph.from_obo(GO_BASIC)
    config = load_config()
    terms = []
    for dom in config["domains"].values():
        terms += dom["uninformative"] + dom["anchors"]
    for m in config["models"].values():
        for v in m["compartments"].values():
            terms += v if isinstance(v, list) else [v]
        terms += m.get("boundaries", [])
    wrong = [(t["id"], t["label"], go.label(t["id"])) for t in terms]
    assert [w for w in wrong if w[1] != w[2]] == []


# The cell-wall part of GO, as go-basic releases/2026-07-26 has it: cell walls
# lie in the extracellular region, not in cell periphery.
WALL_GO = GoGraph(
    {},
    {
        "GO:0009277": {"GO:0005618"},  # fungal-type cell wall
        "GO:0009274": {"GO:0005618"},  # peptidoglycan-based cell wall
        "GO:0005618": {"GO:0030312"},  # cell wall
        "GO:0030312": {"GO:0005576"},  # external encapsulating structure
        "GO:0030288": {"GO:0042597"},  # outer membrane-bounded periplasmic space
        "GO:0042597": {"GO:0005576"},  # periplasmic space
        "GO:0005886": {"GO:0071944"},  # plasma membrane, cell periphery
    },
)


@pytest.mark.parametrize(
    "model,code,term",
    [
        # plb4 (SPAC977.09c) in pomGEM: fungal-type cell wall and cell envelope
        ("pomGEM", "ce", "GO:0009277"),
        ("pomGEM", "ce", "GO:0005886"),
        # murein enzymes (slt, mrcB, mtgA) in the periplasm of Gram-negatives
        ("iML1515", "p", "GO:0009274"),
        ("iRP911", "p", "GO:0009274"),
        ("iML1515", "p", "GO:0030288"),
    ],
)
def test_cell_wall_supports_its_code(model: str, code: str, term: str) -> None:
    mc = ModelCompartments.for_model(model, WALL_GO)
    res = compare_gene([rxn("A", code)], {term: ["ISS"]}, mc)
    assert res["category"] == "CONSISTENT"


@pytest.mark.skipif(not GO_BASIC.exists(), reason="go-basic.obo not cached")
def test_fungal_cell_wall_supports_cell_envelope_in_go() -> None:
    """The same check on go-basic itself."""
    mc = ModelCompartments.for_model("pomGEM", GoGraph.from_obo(GO_BASIC))
    res = compare_gene([rxn("A", "ce")], {"GO:0009277": ["ISS"]}, mc)
    assert res["category"] == "CONSISTENT"


@pytest.mark.parametrize("status", ["REMOVED", "OVER_ANNOTATED"])
def test_supported_before_review(status: str) -> None:
    """A reaction left unsupported by a review's rejection is reported."""
    goa = [{"source": "GOA", "evidence_code": "HDA"}]
    record = GeneFunction.model_validate(
        {
            "id": "UniProtKB:X",
            "locations": [
                {"term": {"id": "cytosol"}, "status": "ASSERTED", "support": goa},
                {"term": {"id": "mito"}, "status": status, "support": goa},
                {
                    "term": {"id": "nucleus"},
                    "status": status,
                    "support": [{"source": "AIGR_REVIEW", "evidence_code": "IDA"}],
                },
            ],
        }
    )
    rxns = [rxn("C", "c"), rxn("M", "m"), rxn("N", "n")]
    res = compare_gene(rxns, annotated_locations([record], "all_evidence"), MC)
    assert res["unsupported_reactions"] == ["M", "N"]
    raw = annotated_locations([record], "all_evidence", raw_goa=True)
    assert set(raw) == {"cytosol", "mito"}
    assert supported_before_review(res, rxns, raw, MC) == ["M"]
