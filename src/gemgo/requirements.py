"""Check that a model reproduces an organism's known dietary requirements.

A requirement check drops each component of a defined diet in turn and asks
whether the model can still grow, then compares the calls with what the
literature says about dropping that component. The diet, the requirements
with their evidence, and any corrections to the biomass reaction are data, in
``data/requirements/<model>.yaml``. Only iDrosophila1 is set up so far,
against the holidic medium for *Drosophila melanogaster*.

Exchange reactions are written in either direction, so uptake is taken to be
the direction that produces the metabolite. The examples use ``toy_model()``
from ``gemgo.cobra``: uptake of A limited to 10, R1 (A -> B), R2 (B -> C),
and export of C as the objective.
"""

from __future__ import annotations

from dataclasses import dataclass
from importlib import resources
from pathlib import Path
from typing import TYPE_CHECKING, Any

import yaml

from gemgo.fetch import Cache
from gemgo.phenotypes import predict

if TYPE_CHECKING:
    import cobra

BULK_UPTAKE = 1000.0
DIET_UPTAKE = 1.0


def load_requirements(model_id: str) -> dict[str, Any]:
    """The diet, requirements and biomass corrections for a model.

    >>> sorted(load_requirements("iDrosophila1"))
    ['biomass_corrections', 'diet', 'model', 'requirements']
    """
    path = resources.files("gemgo") / "data" / "requirements" / f"{model_id}.yaml"
    return yaml.safe_load(path.read_text())


@dataclass
class DietItem:
    """One diet component and the model metabolite it is matched to."""

    label: str
    metabolite: str
    added: bool  # added by the model's authors, not in the published diet


def read_diet_sheet(path: Path) -> list[DietItem]:
    """The rows of the iDrosophila1 authors' Holidic_diet.xlsx.

    Rows start on the fourth line: column B is the diet component, column C
    the model metabolite name and column E a note ("Additional vitamin" for
    components the authors added).
    """
    import openpyxl

    ws = openpyxl.load_workbook(path, read_only=True, data_only=True).active
    out = []
    for row in ws.iter_rows(min_row=4, values_only=True):
        if row[2] is None:
            continue
        note = row[4] if len(row) > 4 else None
        out.append(DietItem(str(row[1]).strip(), str(row[2]).strip(), bool(note)))
    return out


def uptake_sign(reaction: cobra.Reaction) -> int:
    """+1 if uptake is the forward direction of an exchange, -1 otherwise.

    >>> from gemgo.cobra import toy_model
    >>> m = toy_model()
    >>> uptake_sign(m.reactions.EX_A), uptake_sign(m.reactions.EX_C)
    (1, -1)
    """
    (met,) = reaction.metabolites
    return 1 if reaction.metabolites[met] > 0 else -1


def set_uptake(reaction: cobra.Reaction, limit: float) -> None:
    """Allow uptake up to ``limit`` (0 closes it), keeping export open.

    >>> from gemgo.cobra import toy_model
    >>> m = toy_model()
    >>> set_uptake(m.reactions.EX_A, 0); m.reactions.EX_A.bounds
    (-1000.0, 0)
    >>> set_uptake(m.reactions.EX_C, 5); m.reactions.EX_C.bounds
    (-5, 1000)
    """
    if uptake_sign(reaction) > 0:
        reaction.lower_bound = min(reaction.lower_bound, 0) or -1000.0
        reaction.upper_bound = limit
    else:
        reaction.upper_bound = max(reaction.upper_bound, 0) or 1000.0
        reaction.lower_bound = -limit


def exchanges_by_metabolite(model: cobra.Model) -> dict[str, list[cobra.Reaction]]:
    """Exchange reactions keyed by their metabolite's name."""
    out: dict[str, list[cobra.Reaction]] = {}
    for r in model.exchanges:
        (met,) = r.metabolites
        out.setdefault(met.name, []).append(r)
    return out


def grow_on(
    model: cobra.Model,
    diet: list[DietItem],
    bulk: set[str],
    drop: str | None = None,
) -> float:
    """Growth with only the diet's uptakes open, optionally without one item."""
    with model:
        set_diet(model, diet, bulk, drop)
        return float(model.slim_optimize(error_value=0.0))


def set_diet(
    model: cobra.Model,
    diet: list[DietItem],
    bulk: set[str],
    drop: str | None = None,
) -> None:
    """Close every uptake, then open the diet's, optionally without one item."""
    by_met = exchanges_by_metabolite(model)
    missing = [d.metabolite for d in diet if d.metabolite not in by_met]
    if missing:
        raise ValueError(f"diet metabolites with no exchange: {missing}")
    for r in model.exchanges:
        set_uptake(r, 0)
    for d in diet:
        if d.metabolite == drop:
            continue
        for r in by_met[d.metabolite]:
            set_uptake(r, BULK_UPTAKE if d.metabolite in bulk else DIET_UPTAKE)


def dropout_calls(
    model: cobra.Model, diet: list[DietItem], bulk: set[str]
) -> dict[str, Any]:
    """Growth on the full diet and a call for dropping each component.

    A call is ``lethal`` (the component is required), ``reduced`` or
    ``normal``, with the thresholds of :func:`gemgo.phenotypes.predict`.
    """
    full = grow_on(model, diet, bulk)
    calls = {
        d.metabolite: predict(grow_on(model, diet, bulk, drop=d.metabolite), full)
        if full > 0
        else "no_growth"
        for d in diet
    }
    return {"growth": full, "calls": calls}


def apply_biomass_corrections(
    model: cobra.Model, corrections: list[dict[str, Any]]
) -> None:
    """Remove and add metabolites of a biomass sub-reaction, by name.

    Added metabolites take the reaction's smallest substrate coefficient and
    the compartment of its product.

    >>> from gemgo.cobra import toy_model
    >>> m = toy_model()
    >>> m.metabolites.A.name, m.metabolites.C.name = "A", "C"
    >>> apply_biomass_corrections(m, [{"reaction": "R2", "remove": [], "add": ["A"]}])
    >>> sorted((x.id, c) for x, c in m.reactions.R2.metabolites.items())
    [('A', -1), ('B', -1), ('C', 1)]
    """
    for c in corrections:
        rxn = model.reactions.get_by_id(c["reaction"])
        substrates = {x: v for x, v in rxn.metabolites.items() if v < 0}
        names = {x.name: x for x in substrates}
        absent = [n for n in c["remove"] if n not in names]
        if absent:
            raise ValueError(f"{rxn.id} has no substrate {absent}")
        coef = max(substrates.values())  # smallest in magnitude
        rxn.subtract_metabolites({names[n]: substrates[names[n]] for n in c["remove"]})
        (product,) = [x for x, v in rxn.metabolites.items() if v > 0]
        for n in c["add"]:
            (met,) = [
                x
                for x in model.metabolites
                if x.name == n and x.compartment == product.compartment
            ]
            rxn.add_metabolites({met: coef})


def expected_calls(requirements: list[dict[str, Any]]) -> dict[str, bool]:
    """Whether each scored diet component is required, from the requirements.

    >>> expected_calls([{"components": ["a", "b"], "required": True},
    ...                 {"components": ["c"], "required": False}])
    {'a': True, 'b': True, 'c': False}
    """
    out: dict[str, bool] = {}
    for req in requirements:
        for comp in req["components"]:
            if comp in out:
                raise ValueError(f"{comp} is listed in two requirements")
            out[comp] = req["required"]
    return out


def score(calls: dict[str, str], expected: dict[str, bool]) -> dict[str, Any]:
    """Agreement of drop-out calls with the known requirements.

    Only a ``lethal`` call counts as required.

    >>> score({"a": "lethal", "b": "normal", "c": "lethal"},
    ...       {"a": True, "b": True, "c": False})
    {'agree': 1, 'disagree': 2, 'wrongly_dispensable': ['b'], 'wrongly_required': ['c']}
    """
    wrong_dispensable = sorted(
        c for c, req in expected.items() if req and calls.get(c) != "lethal"
    )
    wrong_required = sorted(
        c for c, req in expected.items() if not req and calls.get(c) == "lethal"
    )
    disagree = len(wrong_dispensable) + len(wrong_required)
    return {
        "agree": len(expected) - disagree,
        "disagree": disagree,
        "wrongly_dispensable": wrong_dispensable,
        "wrongly_required": wrong_required,
    }


def load_idrosophila1_cobra(cache: Cache) -> cobra.Model:
    """iDrosophila1 (JSON) with biomass formation as the objective.

    The published file's objective minimises biomass, so it is reset here.
    """
    import cobra

    from gemgo.models import IDROSO_BASE

    path = cache.fetch(
        f"{IDROSO_BASE}/Model/iDrosophila1.json",
        "fly",
        "idrosophila1_72bcc45",
        "iDrosophila1.json",
    )
    model = cobra.io.load_json_model(str(path))
    model.objective = model.reactions.get_by_id("Biomass_formation")
    model.objective_direction = "max"
    return model


def _agreement(res: dict[str, Any], expected: dict[str, bool]) -> dict[str, Any] | None:
    """Agreement, or None when the model cannot grow on the full diet."""
    return score(res["calls"], expected) if res["growth"] > 0 else None


LOADERS = {"iDrosophila1": load_idrosophila1_cobra}


def published_diet(cache: Cache, model_id: str) -> tuple[list[DietItem], set[str]]:
    """The diet as published (without the components the model's authors
    added) and its bulk components."""
    spec = load_requirements(model_id)
    sheet = cache.fetch(
        spec["diet"]["url"], "fly", "idrosophila1_72bcc45", "Holidic_diet.xlsx"
    )
    return [d for d in read_diet_sheet(sheet) if not d.added], set(spec["diet"]["bulk"])


def corrected_on_diet(cache: Cache, model_id: str) -> cobra.Model:
    """The model with its biomass corrections, on the published diet."""
    model = LOADERS[model_id](cache)
    apply_biomass_corrections(model, load_requirements(model_id)["biomass_corrections"])
    diet, bulk = published_diet(cache, model_id)
    set_diet(model, diet, bulk)
    return model


def check_requirements(cache: Cache, model_id: str) -> dict[str, Any]:
    """Drop-out calls and their agreement with known requirements, by stage.

    Stages: the published model on the diet as its authors set it up (with
    their added vitamins); the published model on the diet without them; and
    the model with its biomass corrections on the diet without them.
    """
    spec = load_requirements(model_id)
    sheet = cache.fetch(
        spec["diet"]["url"], "fly", "idrosophila1_72bcc45", "Holidic_diet.xlsx"
    )
    full_diet = read_diet_sheet(sheet)
    diet = [d for d in full_diet if not d.added]
    bulk = set(spec["diet"]["bulk"])
    expected = expected_calls(spec["requirements"])
    unknown = sorted(set(expected) - {d.metabolite for d in full_diet})
    if unknown:
        raise ValueError(f"requirements name components not in the diet: {unknown}")
    model = LOADERS[model_id](cache)
    stages = []
    for name, use_diet in [("published_with_added", full_diet), ("published", diet)]:
        res = dropout_calls(model, use_diet, bulk)
        stages.append({"stage": name, **res, "agreement": _agreement(res, expected)})
    apply_biomass_corrections(model, spec.get("biomass_corrections", []))
    res = dropout_calls(model, diet, bulk)
    stages.append(
        {"stage": "biomass_corrected", **res, "agreement": _agreement(res, expected)}
    )
    for s in stages:
        s["growth"] = round(s["growth"], 6)
    return {
        "model": model_id,
        "diet": [d.__dict__ for d in full_diet],
        "stages": stages,
    }
