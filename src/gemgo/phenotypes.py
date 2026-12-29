"""Score configured mutant phenotypes before and after evidence-backed model edits."""

from __future__ import annotations

import csv
import re
from collections import Counter
from collections.abc import Callable
from functools import partial
from importlib import resources
from typing import TYPE_CHECKING, Any

import yaml

from gemgo.cobra import single_gene_knockouts
from gemgo.fetch import Cache
from gemgo.phenotype_setup import load_model, load_setup, mapped_id

if TYPE_CHECKING:
    import cobra

LETHAL_FRACTION = 0.01
REDUCED_FRACTION = 0.95


def load_repairs(model_id: str) -> dict[str, Any]:
    """The medium corrections and repairs for a model.

    >>> sorted(load_repairs("pomGEM"))
    ['gene_id_scheme', 'medium_corrections', 'model', 'notes', 'repairs']
    """
    path = resources.files("gemgo") / "data" / "repairs" / f"{model_id}.yaml"
    return yaml.safe_load(path.read_text())


def predict(growth: float, wild_type: float) -> str:
    """Knockout call from growth relative to wild type.

    >>> predict(0.0, 1.0), predict(0.5, 1.0), predict(0.99, 1.0)
    ('lethal', 'reduced', 'normal')
    """
    if growth < LETHAL_FRACTION * wild_type:
        return "lethal"
    return "reduced" if growth < REDUCED_FRACTION * wild_type else "normal"


def knockout_calls(
    model: cobra.Model, genes: list[str] | None = None
) -> dict[str, Any]:
    """Wild-type growth and the call for each knockout.

    >>> from gemgo.cobra import toy_model
    >>> knockout_calls(toy_model())["calls"]
    {'g1': 'normal', 'g2': 'normal', 'g3': 'lethal'}
    """
    wt = float(model.slim_optimize(error_value=0.0))
    ko = single_gene_knockouts(model, genes)
    return {
        "wild_type": wt,
        "growth": ko,
        "calls": {g: predict(v, wt) for g, v in ko.items()},
    }


def apply_medium_corrections(
    model: cobra.Model, corrections: list[dict[str, Any]], gene_id: Callable[[str], str]
) -> None:
    """Open uptake and add the transport reactions a correction names.

    >>> from gemgo.cobra import toy_model
    >>> m = toy_model()
    >>> apply_medium_corrections(m, [{"id": "c_up", "exchange": "EX_A",
    ...     "lower_bound": -20, "transport": "C <=> A", "transport_rule": "g9"}], str)
    >>> m.reactions.EX_A.lower_bound, m.reactions.c_up_transport.gene_reaction_rule
    (-20, 'g9')
    """
    from cobra import Reaction

    for c in corrections:
        model.reactions.get_by_id(c["exchange"]).lower_bound = c["lower_bound"]
        if c.get("transport"):
            r = Reaction(f"{c['id']}_transport")
            model.add_reactions([r])
            r.build_reaction_from_string(c["transport"])
            if c.get("transport_rule"):
                r.gene_reaction_rule = map_rule(c["transport_rule"], gene_id)


def map_rule(rule: str, gene_id: Callable[[str], str]) -> str:
    """Rewrite each gene in a rule with ``gene_id``.

    >>> map_rule("(SPAC1F7.05 and SPBC25D12.04) or X", lambda g: g.replace(".", "_"))
    '(SPAC1F7_05 and SPBC25D12_04) or X'
    """
    return re.sub(
        r"[^\s()]+",
        lambda m: m.group(0) if m.group(0) in ("and", "or") else gene_id(m.group(0)),
        rule,
    )


def apply_repairs(
    model: cobra.Model, repairs: list[dict[str, Any]], gene_id: Callable[[str], str]
) -> None:
    """Apply rule and reaction edits in declaration order.

    >>> from gemgo.cobra import toy_model
    >>> m = toy_model()
    >>> apply_repairs(m, [{"edits": [{"reaction": "R1", "rule": "g1 and g2"}]}], str)
    >>> knockout_calls(m)["calls"]
    {'g1': 'lethal', 'g2': 'lethal', 'g3': 'lethal'}
    """
    from cobra import Metabolite, Reaction

    for rep in repairs:
        for edit in rep["edits"]:
            kind = edit.get("action", "set_rule")
            rid = edit["reaction"]
            if kind == "remove":
                model.remove_reactions([model.reactions.get_by_id(rid)])
                continue
            if kind == "add":
                if rid in model.reactions:
                    raise ValueError(f"Reaction {rid} already exists")
                reaction = Reaction(rid)
                model.add_reactions([reaction])
                for spec in edit.get("metabolites", []):
                    if spec["id"] in model.metabolites:
                        raise ValueError(f"Metabolite {spec['id']} already exists")
                    model.add_metabolites([Metabolite(**spec)])
            else:
                reaction = model.reactions.get_by_id(rid)
            if kind in ("add", "replace"):
                reaction.build_reaction_from_string(edit["equation"])
            elif kind != "set_rule":
                raise ValueError(f"Unknown edit action {kind}")
            if kind == "set_rule" or "rule" in edit:
                reaction.gene_reaction_rule = map_rule(edit["rule"], gene_id)


def confusion(
    calls: dict[str, str], observed: dict[str, str]
) -> dict[str, dict[str, int]]:
    """Counts of predicted call by observed phenotype.

    >>> confusion({"a": "lethal", "b": "normal", "c": "normal"},
    ...           {"a": "inviable", "b": "inviable"})
    {'lethal': {'inviable': 1}, 'normal': {'inviable': 1, 'absent': 1}}
    """
    out: dict[str, Counter[str]] = {}
    for g, call in calls.items():
        out.setdefault(call, Counter())[observed.get(g, "absent")] += 1
    return {k: dict(v) for k, v in out.items()}


def agreement(calls: dict[str, str], observed: dict[str, str]) -> dict[str, int]:
    """Lethal-versus-inviable agreement over genes with a viable or inviable call.

    >>> agreement({"a": "lethal", "b": "normal", "c": "lethal", "d": "reduced"},
    ...           {"a": "inviable", "b": "inviable", "c": "viable", "d": "viable"})
    {'true_lethal': 1, 'false_lethal': 1, 'missed_lethal': 1, 'true_viable': 1}
    """
    c: Counter[str] = Counter()
    for g, call in calls.items():
        obs = observed.get(g)
        if obs not in ("viable", "inviable"):
            continue
        lethal = call == "lethal"
        c[
            ("true_lethal" if lethal else "missed_lethal")
            if obs == "inviable"
            else ("false_lethal" if lethal else "true_viable")
        ] += 1
    return {
        k: c[k] for k in ("true_lethal", "false_lethal", "missed_lethal", "true_viable")
    }


def run_readout(
    model: cobra.Model,
    assay: dict[str, Any],
    gene_id: Callable[[str], str],
    *,
    original_rules: bool = True,
) -> dict:
    """Measure each genotype on the current medium under the declared objective.

    >>> from gemgo.cobra import toy_model
    >>> assay = {"kind": "production", "reaction": "EX_C",
    ...          "genotypes": [{"id": "double", "genes": ["g1", "g2"], "observed": "absent"}]}
    >>> run_readout(toy_model(), assay, str)["double"]["value"]
    0.0
    """
    from cobra.flux_analysis import pfba

    results = {}
    for genotype in assay["genotypes"]:
        with model:
            for gene in genotype.get("genes", []):
                gid = gene_id(gene)
                if (
                    original_rules
                    and gid not in model.genes
                    and gene in assay.get("absent_in_original", [])
                ):
                    continue
                model.genes.get_by_id(gid).knock_out()
            kind = assay["kind"]
            if kind == "production":
                model.objective = assay["reaction"]
            solution = model.optimize()
            if solution.status == "infeasible" and kind == "growth":
                entry = {"value": None, "status": solution.status, "call": "absent"}
                results[genotype["id"]] = entry
                continue
            if solution.status != "optimal":
                raise ValueError(f"{genotype['id']}: solver status {solution.status}")
            value = solution.objective_value
            entry = {}
            if kind == "secretion":
                entry["growth"] = round(value, 6)
                value = pfba(model).fluxes[assay["reaction"]]
            call = "present" if value > model.tolerance else "absent"
            entry.update(value=round(float(value), 6) or 0.0, call=call)
            results[genotype["id"]] = entry
    for genotype in assay["genotypes"]:
        if observed := genotype.get("observed"):
            entry = results[genotype["id"]]
            agrees = observed == entry["call"]
            if observed == "reduced":
                reference = results[genotype["reduced_from"]]["value"]
                if reference is None or reference <= model.tolerance:
                    raise ValueError(
                        "Reduced growth requires a growing reference genotype"
                    )
                agrees = (entry["value"] or 0.0) < reference - model.tolerance
            entry.update(observed=observed, agrees=agrees)
    return results


def experiment_stages(
    model: cobra.Model, setup: dict, edits: dict, gene_id: Callable[[str], str]
) -> dict:
    """Repeat each experiment independently on its stated medium."""
    repairs = {r["id"]: r for r in edits["repairs"]}
    experiments = {}
    stages = []
    for assay in setup["readouts"]:
        with model:
            for bound in assay.get("medium", []):
                model.reactions.get_by_id(bound["reaction"]).lower_bound = bound[
                    "lower"
                ]
            readings = {"original": run_readout(model, assay, gene_id)}
            if blocked := assay.get("block", []):
                for rid in blocked:
                    model.reactions.get_by_id(rid).knock_out()
                readings["bypasses_closed"] = run_readout(model, assay, gene_id)
            repair = repairs[assay["repair"]]
            apply_repairs(model, [repair], gene_id)
            readings[repair["id"]] = run_readout(
                model, assay, gene_id, original_rules=False
            )
            experiments[assay["id"]] = readings
            stages.append(
                {
                    "experiment": assay["id"],
                    "units": assay["units"],
                    "source": assay["observed_source"],
                    "stages": list(readings),
                }
            )
    return {"stages": stages, "readouts": experiments}


def score_stages(cache: Cache, model_id: str) -> dict[str, Any]:
    """Knockout calls and their agreement with observed phenotypes at each stage.

    Stages are cumulative: the published model on its stated medium, then
    with the medium corrections, then with each repair added in file order.
    """
    setup = load_setup(model_id)
    edits = load_repairs(model_id)
    model = load_model(cache, setup)
    scheme = setup["gene_id_scheme"]
    gene_id = partial(mapped_id, mapping=scheme.get("to_model"))
    if "readouts" in setup:
        return experiment_stages(model, setup, edits, gene_id)
    source = setup["viability"]
    with cache.fetch(source["url"], source["path"]).open() as fh:
        observed_raw = {
            r[0]: r[1] for r in csv.reader(fh, delimiter="\t") if len(r) >= 2
        }
    stages: list[tuple[str, Any]] = [("original", None), ("medium_corrected", "medium")]
    stages += [(rep["id"], rep) for rep in edits.get("repairs", [])]

    out: dict[str, Any] = {"stages": [], "genes": {}}
    previous: dict[str, str] = {}
    first: dict[str, str] = {}
    for name, step in stages:
        if step == "medium":
            apply_medium_corrections(
                model, edits.get("medium_corrections", []), gene_id
            )
        elif step is not None:
            apply_repairs(model, [step], gene_id)
        res = knockout_calls(model)
        calls = {
            mapped_id(g, scheme.get("from_model")): c for g, c in res["calls"].items()
        }
        observed = {g: observed_raw[g] for g in calls if g in observed_raw}
        # Agreement counts only the published model's genes, so that genes a
        # repair adds do not inflate it; their calls are listed under changed.
        scored = {g: c for g, c in calls.items() if not first or g in first}
        changed = {
            g: {"from": previous.get(g, "absent"), "to": c, "observed": observed.get(g)}
            for g, c in calls.items()
            if previous and previous.get(g, "absent") != c
        }
        out["stages"].append(
            {
                "stage": name,
                "wild_type_growth": round(res["wild_type"], 6),
                "agreement": agreement(scored, observed),
                "confusion": confusion(scored, observed),
                "changed": changed,
            }
        )
        first = first or calls
        previous = calls
    out["genes"] = {
        g: {
            "original": first.get(g, "absent"),
            "final": c,
            "observed": observed_raw.get(g, "absent"),
        }
        for g, c in sorted(previous.items())
    }
    return out
