"""Compounds that pair only by formula."""

from __future__ import annotations

import pytest

from gemgo.chem import Reference, Signature


def isomerase(a: str, b: str) -> Signature:
    return Signature(frozenset([a]), frozenset([b]), frozenset(), complete=True)


@pytest.mark.parametrize(
    "model_compounds,identified,expected",
    [
        (["G6P", "F6P", "M6P"], True, None),
        # the model may mean Rhea's compound: it has no other compound for it
        (["G6P", "F6P"], True, "CHEMICAL_LOOSE"),
        # or its own compound has no ChEBI id
        (["G6P", "F6P", "M6P"], False, "CHEMICAL_LOOSE"),
    ],
)
def test_isomerases_that_share_a_compound(
    model_compounds: list[str], identified: bool, expected: str | None
) -> None:
    """The model's G6P = F6P against Rhea's M6P = F6P. All have one formula."""
    ref = Reference.__new__(Reference)
    names = ["G6P", "F6P", "M6P"]
    ref._base_chem = {f"bigg.metabolite:{m}": m for m in names}
    ref._base_formula = dict.fromkeys(names, "C6H13O9P")
    ref._base_chebi = {m: {f"CHEBI:{i}"} for i, m in enumerate(names)}
    if not identified:
        del ref._base_chebi["G6P"]
    ref.chebi_parents = ref.chebi_lateral = ref.isom_related = {}
    ref._eq, ref._up = {}, {}
    ref.currency = set()
    for compounds in (names, model_compounds):  # an earlier model must not matter
        ref.start_model()
        for m in compounds:
            ref.resolve_compound([f"bigg.metabolite:{m}"], "", None, m)
        match = ref.chem_match(isomerase("G6P", "F6P"), isomerase("M6P", "F6P"))
    assert match == expected


def test_curated_forms_of_one_compound_are_not_told_apart(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """pomGEM carries both keto and furanose fructose 6-phosphate; its PGI
    (G6P = keto F6P) still matches Rhea's G6P = beta-D-fructofuranose 6-P."""
    names = ["G6P", "F6Pketo", "F6Pring"]
    monkeypatch.setattr(
        "gemgo.chem.same_compound",
        lambda: {"F6Pketo": frozenset(names[1:]), "F6Pring": frozenset(names[1:])},
    )
    ref = Reference.__new__(Reference)
    ref._base_chem = {f"bigg.metabolite:{m}": m for m in names}
    ref._base_formula = dict.fromkeys(names, "C6H13O9P")
    ref._base_chebi = {m: {f"CHEBI:{i}"} for i, m in enumerate(names)}
    ref.chebi_parents = ref.chebi_lateral = ref.isom_related = {}
    ref._eq, ref._up = {}, {}
    ref.currency = set()
    ref.start_model()
    for m in names:
        ref.resolve_compound([f"bigg.metabolite:{m}"], "", None, m)
    match = ref.chem_match(isomerase("G6P", "F6Pketo"), isomerase("G6P", "F6Pring"))
    assert match == "CHEMICAL_LOOSE"
