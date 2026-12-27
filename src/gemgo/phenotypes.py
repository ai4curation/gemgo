"""Score single-gene knockouts against mutant viability.

A model's knockout predictions are compared with observed deletion
phenotypes, before and after the edits in ``data/repairs/<model>.yaml``:
medium corrections, which make the simulated medium match the one the mutants
were grown on, and repairs, which change gene rules. Only pomGEM is set up so
far, against PomBase's viability calls for the deletion collection.

The examples use ``toy_model()`` from ``gemgo.cobra``: uptake of A limited to
10, R1 (A -> B) with rule ``g1 or g2``, R2 (B -> C) with rule ``g3``, and
export of C as the objective.
"""

from __future__ import annotations

import csv
import io
import re
import zipfile
from collections import Counter
from collections.abc import Callable
from dataclasses import dataclass
from importlib import resources
from pathlib import Path
from typing import TYPE_CHECKING, Any

import yaml

from gemgo.cobra import single_gene_knockouts
from gemgo.fetch import Cache

if TYPE_CHECKING:
    import cobra

LETHAL_FRACTION = 0.01
REDUCED_FRACTION = 0.95

POMBASE_VIABILITY_URL = (
    "https://www.pombase.org/data/annotations/Phenotype_annotations/FYPOviability.tsv"
)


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
    """Replace the gene rules the repairs name.

    >>> from gemgo.cobra import toy_model
    >>> m = toy_model()
    >>> apply_repairs(m, [{"edits": [{"reaction": "R1", "rule": "g1 and g2"}]}], str)
    >>> knockout_calls(m)["calls"]
    {'g1': 'lethal', 'g2': 'lethal', 'g3': 'lethal'}
    """
    for rep in repairs:
        for e in rep["edits"]:
            model.reactions.get_by_id(e["reaction"]).gene_reaction_rule = map_rule(
                e["rule"], gene_id
            )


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


# --- pomGEM ---------------------------------------------------------------

POMGEM_YES_MEDIUM = "data/Figure1/YES_medium_updated.txt"
# A group member that names a reaction the file does not define; COBRApy
# refuses the whole file because of it.
POMGEM_DANGLING_GROUP_MEMBER = "R_RXN00051"


def pomgem_gene_id(systematic: str) -> str:
    """pomGEM's gene id for a PomBase systematic id.

    >>> pomgem_gene_id("SPAC1F7.05"), pomgem_gene_id("SPBPB21E7.01c")
    ('SPAC1F7_05', 'SPBPB21E7_01c')
    """
    head, _, tail = systematic.rpartition(".")
    return f"{head}_{tail}" if head else systematic


def load_pomgem_cobra(cache: Cache) -> cobra.Model:
    """pomGEM as a COBRApy model on YES medium, as in the authors' knockout scan.

    Every exchange is closed to uptake, then the bounds of the supplement's
    YES medium file are applied.
    """
    import tempfile

    import cobra

    from gemgo.models import POMGEM_RECORD, fetch_pomgem

    sbml = fetch_pomgem(cache)
    text = re.sub(
        rf'<groups:member [^>]*groups:idRef="{POMGEM_DANGLING_GROUP_MEMBER}"[^>]*/>',
        "",
        sbml.read_text(),
    )
    with tempfile.NamedTemporaryFile("w", suffix=".xml") as f:
        f.write(text)
        f.flush()
        model = cobra.io.read_sbml_model(f.name)
    for r in model.reactions:
        if "exchange" in (r.name or ""):
            r.bounds = (0, 1000)
    zpath = cache.path(
        f"pomgem_zenodo_{POMGEM_RECORD}", "pombeModellingSupplements.zip"
    )
    with zipfile.ZipFile(zpath) as zf:
        rows = list(csv.DictReader(io.TextIOWrapper(zf.open(POMGEM_YES_MEDIUM))))
    for row in rows:
        model.reactions.get_by_id(row["rid"].removeprefix("R_")).bounds = (
            float(row["LB"]),
            float(row["UB"]),
        )
    return model


def read_pombase_viability(path: Path) -> dict[str, str]:
    """PomBase's viability call for each gene, keyed by systematic id."""
    with path.open() as fh:
        return {
            row[0]: row[1] for row in csv.reader(fh, delimiter="\t") if len(row) >= 2
        }


def pombase_viability(cache: Cache) -> dict[str, str]:
    """PomBase viability calls from the download cache."""
    path = cache.download(
        POMBASE_VIABILITY_URL, cache.path("pombase", "FYPOviability.tsv")
    )
    return read_pombase_viability(path)


@dataclass
class PhenotypeSetup:
    """How to load a model and the phenotypes its knockouts are scored against."""

    load: Callable[[Cache], cobra.Model]
    observed: Callable[[Cache], dict[str, str]]
    gene_id: Callable[[str], str]
    observed_id: Callable[[str], str]


def _pomgem_observed_id(gene: str) -> str:
    from gemgo.models import systematic_id

    return systematic_id(gene) or gene


SETUPS = {
    "pomGEM": PhenotypeSetup(
        load=load_pomgem_cobra,
        observed=pombase_viability,
        gene_id=pomgem_gene_id,
        observed_id=_pomgem_observed_id,
    )
}


def score_stages(cache: Cache, model_id: str) -> dict[str, Any]:
    """Knockout calls and their agreement with observed phenotypes at each stage.

    Stages are cumulative: the published model on its stated medium, then
    with the medium corrections, then with each repair added in file order.
    """
    setup = SETUPS[model_id]
    edits = load_repairs(model_id)
    observed_raw = setup.observed(cache)
    model = setup.load(cache)
    stages: list[tuple[str, Any]] = [("original", None), ("medium_corrected", "medium")]
    stages += [(rep["id"], rep) for rep in edits.get("repairs", [])]

    out: dict[str, Any] = {"stages": [], "genes": {}}
    previous: dict[str, str] = {}
    first: dict[str, str] = {}
    for name, step in stages:
        if step == "medium":
            apply_medium_corrections(
                model, edits.get("medium_corrections", []), setup.gene_id
            )
        elif step is not None:
            apply_repairs(model, [step], setup.gene_id)
        res = knockout_calls(model)
        calls = {setup.observed_id(g): c for g, c in res["calls"].items()}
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
