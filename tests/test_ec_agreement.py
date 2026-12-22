"""EC_ONLY and DISJOINT: genes with no reaction in common with their annotation."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from gemgo.align import classify_gene
from gemgo.chem import Signature
from gemgo.genefunction import GeneAnnotation
from gemgo.models import ModelReaction, parse_gpr


def signature(left: str, right: str) -> Signature:
    return Signature(frozenset(left), frozenset(right), frozenset(), True)


@pytest.mark.parametrize(
    "right,ecs,level,category",
    [
        ("CX", {"1.1.1.1"}, "CHEMICAL_PARTIAL", "EC_ONLY"),
        ("CX", {"2.2.2.2"}, "CHEMICAL_PARTIAL", "DISJOINT"),
        ("XYZ", {"1.1.1.1"}, "EC", "EC_ONLY"),
        ("XYZ", {"2.2.2.2"}, "NONE", "DISJOINT"),
    ],
)
def test_shared_ec_decides_the_category(
    right: str, ecs: set[str], level: str, category: str
) -> None:
    """The gene is annotated with A + B = C + D, EC 1.1.1.1."""
    ref = SimpleNamespace(
        rhea_ec={"1": {"1.1.1.1"}},
        rhea_related={},
        rhea_mnxr={},
        currency=set(),
        rhea_signature=lambda r: signature("AB", "CD"),
        comparable_rhea=lambda r: True,
        chem_match=lambda a, b: None,
    )
    rxn = ModelReaction(
        id="R",
        name="",
        genes={"g"},
        gpr=parse_gpr("g"),
        rule="g",
        ecs=ecs,
        rheas=set(),
        mnxr=None,
        signature=signature("AB", right),
        equation="",
    )
    ann = {"g": GeneAnnotation(rheas={"uniprot": {"1"}})}
    result = classify_gene("g", [rxn], ann, "uniprot", ref, {})
    assert result["reactions"][0]["level"] == level
    assert result["category"] == category
