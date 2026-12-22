"""A small COBRApy layer: gene rules evaluated over the parsed rule, knockouts, E-Flux.

Gene rules are evaluated over their Python AST, never by splitting strings,
so nested rules such as ``(A or B) and C`` keep their precedence. The AST may
come from :func:`gemgo.models.parse_gpr` (genes as string constants) or from
COBRApy's ``reaction.gpr.body`` (genes as names); both are accepted.
"""

from __future__ import annotations

import ast
from typing import TYPE_CHECKING, Literal

from gemgo.fetch import BIGG_BASE, Cache
from gemgo.models import parse_gpr

if TYPE_CHECKING:
    import cobra

OrReduce = Literal["sum", "max"]


def _gene(node: ast.AST) -> str | None:
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    return None


def gpr_active(node: ast.AST | None, knocked_out: set[str]) -> bool:
    """Whether a reaction can still run with the given genes knocked out.

    A reaction without a rule is always active.

    >>> rule = parse_gpr("(a or b) and c")
    >>> gpr_active(rule, {"a"}), gpr_active(rule, {"a", "b"}), gpr_active(rule, {"c"})
    (True, False, False)
    >>> gpr_active(None, {"a"})
    True
    """
    if node is None:
        return True
    if isinstance(node, ast.Expression):
        return gpr_active(node.body, knocked_out)
    gene = _gene(node)
    if gene is not None:
        return gene not in knocked_out
    if isinstance(node, ast.BoolOp):
        vals = [gpr_active(v, knocked_out) for v in node.values]
        return all(vals) if isinstance(node.op, ast.And) else any(vals)
    raise ValueError(f"unsupported gene rule node: {ast.dump(node)}")


def eflux_capacity(
    node: ast.AST | None,
    levels: dict[str, float],
    or_reduce: OrReduce = "sum",
    missing: float = 1.0,
) -> float:
    """Reaction capacity from gene levels: ``and`` takes the minimum, ``or`` the
    sum (isozymes add up) or the maximum (``or_reduce="max"``).

    Genes without a level, and reactions without a rule, take ``missing``.

    >>> levels = {"a": 0.2, "b": 0.5, "c": 0.4}
    >>> eflux_capacity(parse_gpr("(a or b) and c"), levels)
    0.4
    >>> eflux_capacity(parse_gpr("(a or b) and c"), levels, or_reduce="max")
    0.4
    >>> eflux_capacity(parse_gpr("a or b"), levels), eflux_capacity(parse_gpr("a or b"), levels, "max")
    (0.7, 0.5)
    >>> eflux_capacity(parse_gpr("a and d"), levels, missing=0.0)
    0.0
    >>> eflux_capacity(parse_gpr("a"), levels, or_reduce="maximum")
    Traceback (most recent call last):
    ...
    ValueError: or_reduce must be 'sum' or 'max', not 'maximum'
    """
    if or_reduce not in ("sum", "max"):
        raise ValueError(f"or_reduce must be 'sum' or 'max', not {or_reduce!r}")
    if node is None:
        return missing
    if isinstance(node, ast.Expression):
        return eflux_capacity(node.body, levels, or_reduce, missing)
    gene = _gene(node)
    if gene is not None:
        return float(levels.get(gene, missing))
    if isinstance(node, ast.BoolOp):
        vals = [eflux_capacity(v, levels, or_reduce, missing) for v in node.values]
        if isinstance(node.op, ast.And):
            return min(vals)
        return sum(vals) if or_reduce == "sum" else max(vals)
    raise ValueError(f"unsupported gene rule node: {ast.dump(node)}")


def load_bigg_model(cache: Cache, model_id: str) -> cobra.Model:
    """A BiGG JSON model from the download cache, as a COBRApy model."""
    import cobra

    path = cache.fetch(f"{BIGG_BASE}/{model_id}.json", f"{model_id}.json")
    return cobra.io.load_json_model(str(path))


def single_gene_knockouts(
    model: cobra.Model, genes: list[str] | None = None
) -> dict[str, float]:
    """Optimal objective value with each gene knocked out in turn.

    ``genes`` defaults to every gene in the model.

    >>> m = toy_model()
    >>> {g: round(v, 3) for g, v in single_gene_knockouts(m).items()}
    {'g1': 10.0, 'g2': 10.0, 'g3': 0.0}
    >>> single_gene_knockouts(m, genes=[])
    {}
    """
    out = {}
    for gid in sorted(g.id for g in model.genes) if genes is None else genes:
        with model:
            model.genes.get_by_id(gid).knock_out()
            out[gid] = float(model.slim_optimize(error_value=0.0))
    return out


def apply_eflux_bounds(
    model: cobra.Model,
    levels: dict[str, float],
    or_reduce: OrReduce = "sum",
    missing: float = 1.0,
) -> dict[str, float]:
    """Constrain reaction bounds by gene levels (E-Flux), in place.

    Each gene-associated reaction's capacity is evaluated from its rule and
    divided by the largest capacity; the bounds are then set to plus or minus
    that fraction of the reaction's own bound magnitude. Reactions without a
    rule keep their bounds. Use within ``with model:`` to undo. Returns the
    normalised capacities.

    >>> m = toy_model()
    >>> with m:
    ...     caps = apply_eflux_bounds(m, {"g1": 1.0, "g2": 1.0, "g3": 0.5})
    ...     round(m.slim_optimize(), 3)
    5.0
    >>> caps
    {'R1': 1.0, 'R2': 0.25}
    """
    caps = {
        r.id: eflux_capacity(
            parse_gpr(r.gene_reaction_rule), levels, or_reduce, missing
        )
        for r in model.reactions
        if r.gene_reaction_rule.strip()
    }
    top = max(caps.values(), default=0.0)
    if top <= 0:
        raise ValueError("every gene-associated reaction has zero capacity")
    caps = {k: v / top for k, v in caps.items()}
    for rid, frac in caps.items():
        rxn = model.reactions.get_by_id(rid)
        lb = -frac * abs(rxn.lower_bound) if rxn.lower_bound < 0 else 0.0
        ub = frac * abs(rxn.upper_bound) if rxn.upper_bound > 0 else 0.0
        rxn.bounds = (lb, ub)
    return caps


def toy_model() -> cobra.Model:
    """A two-reaction model for examples: A -> B (g1 or g2), B -> C (g3).

    The uptake of A is limited to 10, and the export of C is the objective.
    """
    import cobra

    m = cobra.Model("toy")
    a, b, c = (cobra.Metabolite(x, compartment="c") for x in "ABC")
    up = cobra.Reaction("EX_A", lower_bound=0, upper_bound=10)
    up.add_metabolites({a: 1})
    r1 = cobra.Reaction("R1", lower_bound=0, upper_bound=20)
    r1.add_metabolites({a: -1, b: 1})
    r2 = cobra.Reaction("R2", lower_bound=0, upper_bound=20)
    r2.add_metabolites({b: -1, c: 1})
    ex = cobra.Reaction("EX_C", lower_bound=0, upper_bound=1000)
    ex.add_metabolites({c: -1})
    m.add_reactions([up, r1, r2, ex])
    r1.gene_reaction_rule = "g1 or g2"
    r2.gene_reaction_rule = "g3"
    m.objective = "EX_C"
    return m
