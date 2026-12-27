"""Looking up an annotated Rhea reaction among all of a model's reactions."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from gemgo.align import index_model_by_rhea
from gemgo.chem import Reference, Signature
from gemgo.models import ModelReaction


def signature(left: set[str], right: set[str], transported: set[str]) -> Signature:
    return Signature(
        frozenset(left), frozenset(right), frozenset(transported), complete=True
    )


HYDROLYSIS = signature({"ATP"}, {"ADP", "Pi"}, set())
REVERSED = signature({"ADP", "Pi"}, {"ATP"}, set())
AMMONIUM = signature(set(), set(), {"NH4"})
ADENYLATE_KINASE = signature({"ATP", "AMP"}, {"ADP"}, set())
WITH_GLUCOSE = signature({"ATP", "glc"}, {"ADP", "Pi"}, set())
EMPTY = signature(set(), set(), set())


@pytest.mark.parametrize(
    "in_model,annotated,found",
    [
        (HYDROLYSIS, HYDROLYSIS, True),
        (HYDROLYSIS, REVERSED, True),
        (AMMONIUM, AMMONIUM, True),
        (HYDROLYSIS, ADENYLATE_KINASE, False),
        (HYDROLYSIS, WITH_GLUCOSE, False),
        (WITH_GLUCOSE, HYDROLYSIS, False),
        (EMPTY, EMPTY, False),  # only H+ and water
    ],
)
def test_reactions_of_currency_compounds_only(
    in_model: Signature, annotated: Signature, found: bool
) -> None:
    """They have no other key when the model gives no Rhea or MetaNetX id."""
    ref = SimpleNamespace(
        currency={"ATP", "ADP", "AMP", "Pi", "NH4"},
        formula={},
        rhea_mnxr={},
        rhea_related={},
        equivalents=lambda c: set(),
        ancestors=lambda c: set(),
        relation=lambda a, b: "SAME" if a == b else None,
        rhea_signature=lambda r: annotated,
    )
    ref.chem_match = lambda a, b: Reference._chem_match(ref, a, b)
    rxn = ModelReaction("R", "", {"g"}, None, "g", set(), set(), None, in_model, "")
    assert index_model_by_rhea([rxn], ref)["1"] == ([rxn] if found else [])
