"""Compartment comparison rules, and the compartment map against GO."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from gemgo.chem import Signature
from gemgo.compartments import ModelCompartments, compare_gene, load_config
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
    assert compare_gene(rxns, terms, MC)["category"] == category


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
