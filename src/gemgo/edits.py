"""Edit a model from its genes' annotated reactions.

An edit set is planned from a gemgo alignment (the per-gene results of
:func:`gemgo.align.align_model`) under one source view, normally
``annotations``. Three kinds of edit are made, with the thresholds in
``data/edits.yaml``:

``attribute``
    A gene is annotated with a Rhea reaction that the model gives only to
    other genes, matched at a strict level: the gene is added to the rule
    with ``or``.
``add``
    A gene is annotated with a Rhea reaction the model lacks: the reaction is
    added in the model's own metabolites, gated by the gene, once in each
    compartment the gene may act in where every participant exists.
``unattribute``
    The model gives a gene a reaction its annotation does not support at all,
    while another gene in the rule is annotated with it: the gene is taken
    out of the rule, where the rule stays satisfiable without it.

A gene may act only in the model compartments its annotated locations allow
(:func:`allowed_codes`), and a gene with no informative location gets no
attributions or additions. Phenotype data are never read here.

A random control draws the same number of each kind of edit from the same
genes, under the same compartment rule (:func:`random_edits`).

The examples use a small model: R1 (A -> B) with rule ``g1 or g2``, R2
(B -> C) with rule ``g3``.
"""

from __future__ import annotations

import ast
import random
import re
from collections import Counter, defaultdict
from collections.abc import Callable, Iterable
from importlib import resources
from typing import TYPE_CHECKING, Any

import yaml

from gemgo.models import ModelData, gpr_genes, parse_gpr

if TYPE_CHECKING:
    import cobra

    from gemgo.chem import Reference
    from gemgo.compartments import ModelCompartments
    from gemgo.genefunction import GeneFunction

Edit = dict[str, Any]
KINDS = ("attribute", "add", "unattribute")


def load_config() -> dict[str, Any]:
    """The packaged edit thresholds.

    >>> load_config()["attribute_levels"]
    ['RHEA', 'MNXR', 'CHEMICAL']
    """
    text = resources.files("gemgo").joinpath("data/edits.yaml").read_text()
    return yaml.safe_load(text)


# --- gene rules -------------------------------------------------------------


def _unparse(node: ast.expr) -> str:
    if isinstance(node, ast.Constant):
        return str(node.value)
    assert isinstance(node, ast.BoolOp)
    op = " and " if isinstance(node.op, ast.And) else " or "
    return "(" + op.join(_unparse(v) for v in node.values) + ")"


def _prune(node: ast.expr, drop: Callable[[str], bool]) -> ast.expr | None | str:
    """The rule without the genes ``drop`` selects; None if emptied, "BLOCK" if
    an ``and`` would lose a required gene."""
    if isinstance(node, ast.Constant):
        return None if drop(str(node.value)) else node
    assert isinstance(node, ast.BoolOp)
    kids = [_prune(v, drop) for v in node.values]
    if any(isinstance(k, str) for k in kids):
        return "BLOCK"
    left = [k for k in kids if isinstance(k, ast.expr)]
    if isinstance(node.op, ast.And):
        return (
            "BLOCK" if len(left) < len(kids) else ast.BoolOp(op=ast.And(), values=left)
        )
    if not left:
        return None
    return left[0] if len(left) == 1 else ast.BoolOp(op=ast.Or(), values=left)


def drop_gene(
    rule: str, gene: str, token_gene: Callable[[str], str] = str
) -> str | None:
    """The rule without ``gene`` as an alternative, or None if it cannot go.

    ``token_gene`` maps each token of the rule to its gene, for models whose
    rules name transcripts or reformatted ids.

    >>> drop_gene("g1 or g2", "g2")
    'g1'
    >>> drop_gene("(g1 and g2) or g3", "g3")
    '(g1 and g2)'
    >>> drop_gene("g1 and g2", "g2") is None, drop_gene("g1", "g1") is None
    (True, True)
    >>> drop_gene("g1_AT1 or g1_AT2 or g2", "g1", lambda t: t.split("_")[0])
    'g2'
    """
    tree = parse_gpr(rule)
    if tree is None:
        return None
    out = _prune(tree, lambda t: token_gene(t) == gene)
    if not isinstance(out, ast.expr):
        return None
    new = _unparse(out)
    return new if new.strip("()") != rule.strip("()") else None


def rule_genes(rule: str) -> set[str]:
    """Genes named in a rule.

    >>> sorted(rule_genes("(g1 and g2) or g3"))
    ['g1', 'g2', 'g3']
    """
    return gpr_genes(parse_gpr(rule))


# --- where a gene may act ---------------------------------------------------


def allowed_codes(
    genes: Iterable[str],
    joined: dict[str, list[GeneFunction]],
    mc: ModelCompartments,
    variant: str,
) -> dict[str, set[str]]:
    """Model compartment codes each gene's informative locations allow.

    A code is allowed when an annotated location lies within or contains its
    GO term, or is a membrane bordering it
    (:meth:`ModelCompartments.consistent_with_code`). Genes with no
    informative location are absent.
    """
    from gemgo.compartments import annotated_locations

    out: dict[str, set[str]] = {}
    for g in genes:
        terms = [
            t
            for t in annotated_locations(joined.get(g, []), variant)
            if mc.informative(t)
        ]
        codes = {
            c for c in mc.terms if any(mc.consistent_with_code(t, c) for t in terms)
        }
        if codes:
            out[g] = codes
    return out


# --- reactions to add -------------------------------------------------------

_SIDES = re.compile(r"\s(?:<\?>|-->|<--|<=>|=)\s")


def parse_equation(eq: str) -> list[tuple[float, str, str]] | None:
    """(signed coefficient, compound, compartment) of each participant of a
    MetaNetX-style Rhea equation; None unless every coefficient is a number.

    >>> parse_equation("1 chebi:1@MNXD1 + 2 chebi:2@MNXD1 = 1 chebi:3@MNXD1")
    [(-1.0, 'chebi:1', 'MNXD1'), (-2.0, 'chebi:2', 'MNXD1'), (1.0, 'chebi:3', 'MNXD1')]
    >>> parse_equation("n chebi:1@MNXD1 = 1 chebi:3@MNXD1") is None
    True
    """
    parts = _SIDES.split(f" {eq} ", maxsplit=1)
    if len(parts) != 2:
        return None
    out = []
    for sign, side in ((-1, parts[0]), (1, parts[1])):
        for term in side.split(" + "):
            bits = term.split()
            if not bits:
                continue
            if len(bits) != 2 or not re.fullmatch(r"\d+(\.\d+)?", bits[0]):
                return None
            cpd, _, comp = bits[1].partition("@")
            out.append((sign * float(bits[0]), cpd, comp.split(":")[-1]))
    return out


def metabolite_index(data: ModelData) -> dict[str, dict[str, str]]:
    """MetaNetX compound -> compartment code -> model metabolite id.

    >>> from gemgo.models import ModelData
    >>> metabolite_index(ModelData([], {}, metabolites={"a_c": ("M1", "c")}))
    {'M1': {'c': 'a_c'}}
    """
    out: dict[str, dict[str, str]] = defaultdict(dict)
    for mid, (mnxm, comp) in sorted(data.metabolites.items()):
        out[mnxm].setdefault(comp, mid)
    return dict(out)


def rhea_in_model(
    rhea: str,
    ref: Reference,
    mets: dict[str, dict[str, str]],
    codes: Iterable[str],
    ignored: Iterable[str] = (),
) -> tuple[str, dict[str, dict[str, float]]]:
    """A Rhea reaction written in model metabolites, per compartment code.

    Returns a reason and, by code, the stoichiometry. Transport reactions
    (participants in two Rhea compartments) and reactions whose compounds do
    not all map are not written; ``ignored`` compounds (Rhea ChEBI ids, such
    as ``chebi:15378`` for the proton) are left out.
    """
    rid = rhea.split(":")[-1]
    rid = ref.master.get(rid, rid)
    eq = ref.rhea_eq.get(rid)
    parts = parse_equation(eq) if eq else None
    if not parts:
        return "no_equation", {}
    if len({c for _, _, c in parts}) > 1:
        return "transport", {}
    skip = set(ignored)
    mnx = [(k, ref.chem.get(c)) for k, c, _ in parts if c not in skip]
    if any(x is None for _, x in mnx):
        return "unmapped_compound", {}
    out = {}
    for code in sorted(codes):
        stoich: dict[str, float] = defaultdict(float)
        for k, x in mnx:
            mid = mets.get(str(x), {}).get(code)
            if mid is None:
                break
            stoich[mid] += k
        else:
            kept = {m: c for m, c in sorted(stoich.items()) if c}
            if len(kept) >= 2 and any(c < 0 for c in kept.values()):
                out[code] = kept
    return ("written" if out else "no_compartment_with_every_compound"), out


def addition_id(rhea: str, code: str) -> str:
    """The id of an added reaction.

    >>> addition_id("RHEA:19117", "c")
    'RHEA_19117_c'
    """
    return f"RHEA_{rhea.split(':')[-1]}_{code}"


# --- planning ---------------------------------------------------------------


def _view(gene: dict[str, Any], view: str) -> dict[str, Any]:
    return (gene.get("sources") or {}).get(view) or {}


def plan_edits(
    aligned: dict[str, Any],
    view: str,
    data: ModelData,
    allowed: dict[str, set[str]],
    ref: Reference,
    config: dict[str, Any] | None = None,
    genes: set[str] | None = None,
) -> tuple[list[Edit], dict[str, int]]:
    """The edits a source view supports, and a tally of candidate additions.

    ``aligned`` is the per-gene alignment, keyed by model gene; ``genes``
    restricts edits to a gene set (a pathway), by default every model gene.
    """
    cfg = config or load_config()
    aligned = {str(k): v for k, v in aligned.items()}
    rules = {r.id: r.rule for r in data.reactions}
    where = {r.id: set(r.compartments) for r in data.reactions}
    pool = set(aligned) if genes is None else set(genes) & set(aligned)
    strict = set(cfg["attribute_levels"])

    rhea2rxn: dict[str, set[str]] = defaultdict(set)
    support: dict[str, set[str]] = defaultdict(set)
    annotated: dict[str, set[str]] = defaultdict(set)
    for g, v in aligned.items():
        s = _view(v, view)
        for rid, m in (s.get("matched_reactions") or {}).items():
            level, rhea = m.split()
            support[rid].add(g)
            annotated[rhea].add(g)
            if level in strict:
                rhea2rxn[rhea].add(rid)
        for rhea in s.get("annotated_reactions_on_other_genes") or []:
            annotated[rhea].add(g)
    usable = {
        k: v
        for k, v in rhea2rxn.items()
        if len(v) <= cfg["max_model_reactions_per_rhea"]
        and len(annotated[k]) <= cfg["max_genes_per_rhea"]
    }

    edits: list[Edit] = []
    for g in sorted(pool):
        for rhea in (
            _view(aligned[g], view).get("annotated_reactions_on_other_genes") or []
        ):
            for rid in sorted(usable.get(rhea, ())):
                if g in rule_genes(rules[rid]) or not where[rid] <= allowed.get(
                    g, set()
                ):
                    continue
                edits.append(
                    {"kind": "attribute", "reaction": rid, "gene": g, "rhea": rhea}
                )
                support[rid].add(g)

    mets = metabolite_index(data)
    ignored = cfg["added_reaction_ignored_compounds"]
    tally: Counter[str] = Counter()
    for g in sorted(pool):
        for rhea in (
            _view(aligned[g], view).get("annotated_reactions_not_in_model") or []
        ):
            why, written = rhea_in_model(
                rhea, ref, mets, allowed.get(g, set()), ignored
            )
            tally[why] += 1
            for code, stoich in written.items():
                edits.append(
                    {
                        "kind": "add",
                        "reaction": addition_id(rhea, code),
                        "gene": g,
                        "rhea": rhea,
                        "compartment": code,
                        "metabolites": stoich,
                    }
                )

    removable = set(cfg["removable_categories"])
    for g in sorted(pool):
        s = _view(aligned[g], view)
        if s.get("category") not in removable:
            continue
        for r in s.get("unsupported_model_reactions") or []:
            rid = r["id"]
            if r["level"] != "NONE" or rid not in rules:
                continue
            others = rule_genes(rules[rid]) - {g}
            if others & support[rid] and drop_gene(rules[rid], g):
                edits.append({"kind": "unattribute", "reaction": rid, "gene": g})
    return _dedupe(edits), dict(sorted(tally.items()))


def _dedupe(edits: list[Edit]) -> list[Edit]:
    seen = set()
    out = []
    for e in sorted(
        edits, key=lambda e: (KINDS.index(e["kind"]), e["reaction"], e["gene"])
    ):
        key = (e["kind"], e["reaction"], e["gene"])
        if key not in seen:
            seen.add(key)
            out.append(e)
    return out


def counts(edits: list[Edit]) -> dict[str, int]:
    """Edits of each kind.

    >>> counts([{"kind": "add"}, {"kind": "add"}, {"kind": "unattribute"}])
    {'attribute': 0, 'add': 2, 'unattribute': 1}
    """
    c = Counter(e["kind"] for e in edits)
    return {k: c[k] for k in KINDS}


def addition_pool(
    aligned: dict[str, Any],
    view: str,
    data: ModelData,
    ref: Reference,
    config: dict[str, Any] | None = None,
) -> list[Edit]:
    """Every annotated reaction the model lacks that can be written in it, in
    each compartment where all its compounds exist, without a gene.

    Random additions are drawn from this pool."""
    ignored = (config or load_config())["added_reaction_ignored_compounds"]
    mets = metabolite_index(data)
    codes = {c for _, c in data.metabolites.values()}
    out: dict[str, Edit] = {}
    for v in aligned.values():
        for rhea in _view(v, view).get("annotated_reactions_not_in_model") or []:
            written = rhea_in_model(rhea, ref, mets, codes, ignored)[1]
            for code, stoich in written.items():
                rid = addition_id(rhea, code)
                out[rid] = {
                    "kind": "add",
                    "reaction": rid,
                    "rhea": rhea,
                    "compartment": code,
                    "metabolites": stoich,
                }
    return [out[k] for k in sorted(out)]


def random_edits(
    rng: random.Random,
    wanted: dict[str, int],
    data: ModelData,
    allowed: dict[str, set[str]],
    additions: list[Edit],
    genes: set[str] | None = None,
) -> list[Edit]:
    """Edits of the same kinds and numbers, drawn at random from the same genes.

    Attributions pair a reaction of the gene set with a gene of it, in
    compartments the gene may act in; additions give a reaction from
    ``additions`` to a gene allowed in its compartment; un-attributions take a
    gene out of a rule it can leave.
    """
    pool = sorted(
        {g for r in data.reactions for g in r.genes} if genes is None else genes
    )
    rxns = [r for r in data.reactions if r.genes & set(pool)]
    out: list[Edit] = []
    seen: set[tuple[str, str, str]] = set()

    def take(e: Edit) -> None:
        key = (e["kind"], e["reaction"], e["gene"])
        if key not in seen:
            seen.add(key)
            out.append(e)

    pairs = [
        (r.id, g)
        for r in rxns
        for g in pool
        if g not in r.genes and set(r.compartments) <= allowed.get(g, set())
    ]
    for rid, g in rng.sample(pairs, min(wanted.get("attribute", 0), len(pairs))):
        take({"kind": "attribute", "reaction": rid, "gene": g})
    adds = [
        (a, g)
        for a in additions
        for g in pool
        if a["compartment"] in allowed.get(g, set())
    ]
    for a, g in rng.sample(adds, min(wanted.get("add", 0), len(adds))):
        take({**a, "gene": g})
    drops = [
        (r.id, g)
        for r in rxns
        for g in sorted(r.genes & set(pool))
        if drop_gene(r.rule, g)
    ]
    for rid, g in rng.sample(drops, min(wanted.get("unattribute", 0), len(drops))):
        take({"kind": "unattribute", "reaction": rid, "gene": g})
    return _dedupe(out)


# --- applying ---------------------------------------------------------------


def gene_tokens(
    model: cobra.Model, token_gene: Callable[[str], str]
) -> dict[str, list[str]]:
    """Model gene (as gemgo names it) -> the COBRApy gene ids that stand for it.

    >>> from gemgo.cobra import toy_model
    >>> gene_tokens(toy_model(), str)
    {'g1': ['g1'], 'g2': ['g2'], 'g3': ['g3']}
    """
    out: dict[str, list[str]] = defaultdict(list)
    for g in sorted(x.id for x in model.genes):
        out[token_gene(g)].append(g)
    return dict(out)


def apply_edits(
    model: cobra.Model,
    edits: list[Edit],
    token_gene: Callable[[str], str] = str,
    bounds: tuple[float, float] | None = None,
) -> None:
    """Make the edits on a COBRApy model, in place.

    Added reactions come first, then attributions, then un-attributions, so
    a gene just attributed can make another gene removable.

    >>> from gemgo.cobra import toy_model, single_gene_knockouts
    >>> m = toy_model()
    >>> apply_edits(m, [{"kind": "unattribute", "reaction": "R1", "gene": "g2"},
    ...                 {"kind": "attribute", "reaction": "R2", "gene": "g2"}])
    >>> m.reactions.R1.gene_reaction_rule, m.reactions.R2.gene_reaction_rule
    ('g1', 'g3 or g2')
    >>> apply_edits(m, [{"kind": "add", "reaction": "RHEA_1_c", "gene": "g1",
    ...     "rhea": "RHEA:1", "metabolites": {"A": -1.0, "C": 1.0}}])
    >>> m.reactions.RHEA_1_c.bounds, m.reactions.RHEA_1_c.gene_reaction_rule
    ((0.0, 1000.0), 'g1')
    """
    from cobra import Reaction

    lo, hi = bounds or tuple(load_config()["added_reaction_bounds"])
    tokens = gene_tokens(model, token_gene)

    def tok(g: str) -> str:
        ids = tokens.get(g) or [g]
        return ids[0] if len(ids) == 1 else "(" + " or ".join(ids) + ")"

    gates: dict[str, list[str]] = defaultdict(list)
    specs: dict[str, Edit] = {}
    for e in edits:
        if e["kind"] == "add":
            gates[e["reaction"]].append(e["gene"])
            specs[e["reaction"]] = e
    for rid in sorted(specs):
        e = specs[rid]
        r = Reaction(rid, name=e.get("rhea", rid), lower_bound=lo, upper_bound=hi)
        model.add_reactions([r])
        r.add_metabolites(
            {model.metabolites.get_by_id(m): c for m, c in e["metabolites"].items()}
        )
        r.gene_reaction_rule = " or ".join(tok(g) for g in sorted(set(gates[rid])))
    for e in edits:
        if e["kind"] == "attribute":
            r = model.reactions.get_by_id(e["reaction"])
            r.gene_reaction_rule = f"({r.gene_reaction_rule}) or {tok(e['gene'])}"
    for e in edits:
        if e["kind"] == "unattribute":
            r = model.reactions.get_by_id(e["reaction"])
            new = drop_gene(r.gene_reaction_rule, e["gene"], token_gene)
            if new:
                r.gene_reaction_rule = new
