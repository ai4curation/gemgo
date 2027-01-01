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
    return _observed_pombase(cache, load_setups()["observed"]["pombase"])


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


# --- configured setups: published model against model + annotation edits ----


def load_setups() -> dict[str, Any]:
    """The packaged phenotype setups.

    >>> sorted(load_setups()["models"])
    ['iDrosophila1', 'iMM904', 'pomGEM']
    """
    text = resources.files("gemgo").joinpath("data/phenotypes.yaml").read_text()
    return yaml.safe_load(text)


def set_uptakes(model: cobra.Model, uptake: dict[str, float]) -> None:
    """Allow uptake through each named exchange up to its limit, keeping export open.

    >>> from gemgo.cobra import toy_model
    >>> m = toy_model()
    >>> set_uptakes(m, {"EX_A": 20, "EX_C": 5})
    >>> m.reactions.EX_A.bounds, m.reactions.EX_C.bounds
    ((-1000.0, 20), (-5, 1000))
    """
    from gemgo.requirements import set_uptake

    for rid, limit in uptake.items():
        set_uptake(model.reactions.get_by_id(rid), limit)


def _load_pomgem_yes(cache: Cache, model_id: str) -> cobra.Model:
    model = load_pomgem_cobra(cache)
    apply_medium_corrections(
        model, load_repairs(model_id).get("medium_corrections", []), pomgem_gene_id
    )
    return model


def _load_bigg(cache: Cache, model_id: str) -> cobra.Model:
    from gemgo.cobra import load_bigg_model

    return load_bigg_model(cache, model_id)


def _load_idrosophila1_holidic(cache: Cache, model_id: str) -> cobra.Model:
    from gemgo.requirements import corrected_on_diet

    return corrected_on_diet(cache, model_id)


LOADERS: dict[str, Callable[[Cache, str], cobra.Model]] = {
    "pomgem_yes": _load_pomgem_yes,
    "bigg": _load_bigg,
    "idrosophila1_holidic": _load_idrosophila1_holidic,
}

GENE_IDS: dict[str, Callable[[str], str]] = {
    "identity": str,
    "pombase_systematic": _pomgem_observed_id,
}


def read_sgd_null_viability(
    path: Path, mutant_type: str, experiment_type_contains: str
) -> dict[str, str]:
    """Viable or inviable calls of SGD's phenotype file, by systematic name.

    Only rows with the mutant type and an experiment type containing the
    given text count; genes with both calls are left out.

    >>> import tempfile
    >>> rows = ["YA1\\tORF\\tA\\tS1\\tR\\tsystematic mutation set\\tnull\\ta\\ts\\tinviable",
    ...         "YB1\\tORF\\tB\\tS2\\tR\\tsystematic mutation set\\tnull\\tb\\ts\\tviable",
    ...         "YB1\\tORF\\tB\\tS2\\tR\\tclassical genetics\\tnull\\tb\\ts\\tinviable",
    ...         "YC1\\tORF\\tC\\tS3\\tR\\tsystematic mutation set\\tnull\\tc\\ts\\tviable",
    ...         "YC1\\tORF\\tC\\tS3\\tR\\tsystematic mutation set\\tnull\\tc\\ts\\tinviable"]
    >>> with tempfile.NamedTemporaryFile("w", suffix=".tab", delete=False) as f:
    ...     _ = f.write("\\n".join(rows))
    >>> read_sgd_null_viability(Path(f.name), "null", "systematic mutation set")
    {'YA1': 'inviable', 'YB1': 'viable'}
    """
    calls: dict[str, set[str]] = {}
    with path.open(encoding="utf-8") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 10 or row[6] != mutant_type:
                continue
            if experiment_type_contains not in row[5]:
                continue
            if row[9] in ("viable", "inviable"):
                calls.setdefault(row[0], set()).add(row[9])
    return {g: next(iter(c)) for g, c in sorted(calls.items()) if len(c) == 1}


def read_flybase_lethality(
    genotypes: Path, allele_genes: Path, excluded_qualifiers: list[str]
) -> dict[str, str]:
    """Viable or inviable calls from FlyBase genotype phenotypes, by FBgn.

    A genotype counts only if all its alleles belong to one gene. The gene is
    inviable if such a genotype is lethal (a phenotype starting ``lethal``)
    with none of the excluded qualifiers, and viable if such genotypes are
    viable and never lethal so.
    """
    import gzip

    gene_of: dict[str, str] = {}
    with gzip.open(allele_genes, "rt", encoding="utf-8") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) >= 4 and row[0].startswith("FBal"):
                gene_of[row[0]] = row[2]
    lethal: set[str] = set()
    viable: set[str] = set()
    with gzip.open(genotypes, "rt", encoding="utf-8") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 5 or row[0].startswith("#"):
                continue
            alleles = re.split(r"[\s/]+", row[1].strip())
            genes = {gene_of.get(a) for a in alleles}
            if len(genes) != 1 or None in genes:
                continue
            (gene,) = genes
            quals = set(filter(None, row[4].split("|")))
            if row[2].startswith("lethal") and not quals & set(excluded_qualifiers):
                lethal.add(str(gene))
            elif row[2] == "viable":
                viable.add(str(gene))
    out = {g: "inviable" for g in lethal}
    out.update({g: "viable" for g in viable - lethal})
    return dict(sorted(out.items()))


def _observed_pombase(cache: Cache, spec: dict[str, Any]) -> dict[str, str]:
    return read_pombase_viability(
        cache.download(spec["url"], cache.path("pombase", "FYPOviability.tsv"))
    )


def _observed_sgd(cache: Cache, spec: dict[str, Any]) -> dict[str, str]:
    path = cache.fetch(spec["url"], "sgd", "phenotype_data.tab")
    return read_sgd_null_viability(
        path, spec["mutant_type"], spec["experiment_type_contains"]
    )


def _observed_flybase(cache: Cache, spec: dict[str, Any]) -> dict[str, str]:
    from gemgo.fetch import fetch_flybase

    return read_flybase_lethality(
        fetch_flybase(cache, "genotype_phenotype_data", folder="alleles"),
        fetch_flybase(cache, "fbal_to_fbgn", folder="alleles"),
        spec["excluded_qualifiers"],
    )


OBSERVED: dict[str, Callable[[Cache, dict[str, Any]], dict[str, str]]] = {
    "pombase_viability": _observed_pombase,
    "sgd_null_viability": _observed_sgd,
    "flybase_lethality": _observed_flybase,
}


def observed_by_gene(
    observed: dict[str, str], prefix: str, gene_keys: dict[str, list[str]]
) -> dict[str, str]:
    """Observed calls re-keyed by model gene, through the model's join keys.

    >>> observed_by_gene({"Y1": "viable"}, "OLN:", {"Y1_x": ["OLN:Y1"], "g": []})
    {'Y1_x': 'viable'}
    """
    out = {}
    for g, keys in gene_keys.items():
        hit = next(
            (
                observed[k[len(prefix) :]]
                for k in keys
                if k.startswith(prefix) and k[len(prefix) :] in observed
            ),
            None,
        )
        if hit:
            out[g] = hit
    return out


def calls_by_gene(
    model: cobra.Model, token_gene: Callable[[str], str]
) -> tuple[float, dict[str, str]]:
    """Wild-type growth and each model gene's knockout call, knocking out every
    COBRApy gene that stands for it.

    >>> from gemgo.cobra import toy_model
    >>> calls_by_gene(toy_model(), str)[1]
    {'g1': 'normal', 'g2': 'normal', 'g3': 'lethal'}
    """
    from gemgo.edits import gene_tokens

    wt = float(model.slim_optimize(error_value=0.0))
    out = {}
    for g, ids in sorted(gene_tokens(model, token_gene).items()):
        with model:
            for i in ids:
                model.genes.get_by_id(i).knock_out()
            out[g] = predict(float(model.slim_optimize(error_value=0.0)), wt)
    return wt, out


def score_variant(
    model: cobra.Model,
    edits: list[dict[str, Any]],
    token_gene: Callable[[str], str],
    observed: dict[str, str],
    published: dict[str, str] | None,
) -> dict[str, Any]:
    """Knockout calls of the model with the edits, scored on the published
    model's genes; with ``published`` given, the genes whose call changed."""
    from gemgo.edits import apply_edits, counts

    m = model.copy()
    apply_edits(m, edits, token_gene)
    wt, calls = calls_by_gene(m, token_gene)
    if published is not None:
        calls = {g: c for g, c in calls.items() if g in published}
    out: dict[str, Any] = {
        "edits": counts(edits),
        "wild_type_growth": round(wt, 6),
        "agreement": agreement(calls, observed),
        "confusion": confusion(calls, observed),
    }
    if published is not None:
        out["changed"] = {
            g: {"from": published[g], "to": c, "observed": observed.get(g, "absent")}
            for g, c in sorted(calls.items())
            if c != published[g]
        }
    out["calls"] = calls
    return out


def compare_edits(
    cache: Cache,
    model_id: str,
    data: Any,
    aligned: dict[str, Any],
    joined: dict[str, Any],
    view: str,
    ref: Any,
    n_random: int = 3,
    seed_prefix: str = "edits",
) -> dict[str, Any]:
    """Knockout agreement of the published model, the model with the edits a
    source view supports, and ``n_random`` random edit sets of the same size.

    ``data`` is the model as gemgo loads it (:class:`gemgo.models.ModelData`),
    ``aligned`` its per-gene alignment under ``view``, and ``joined`` the
    gene-function records of each model gene. Random draw ``i`` is seeded
    with ``<seed_prefix>-<model>-<i>``.
    """
    import random

    from gemgo.compartments import ModelCompartments
    from gemgo.compartments import load_config as compartment_config
    from gemgo.edits import (
        addition_pool,
        allowed_codes,
        counts,
        load_config,
        plan_edits,
        random_edits,
        read_physiological_directions,
    )
    from gemgo.fetch import fetch_uniprot_catalytic
    from gemgo.go import GoGraph
    from gemgo.models import MODELS

    setups = load_setups()
    setup = setups["models"][model_id]
    obs_spec = setups["observed"][setup["observed"]]
    token_gene = GENE_IDS[setup["gene_ids"]]
    cfg = load_config()

    mc = ModelCompartments.for_model(
        model_id, GoGraph.load(cache), compartment_config()
    )
    model_genes = sorted({g for r in data.reactions for g in r.genes})
    allowed = allowed_codes(model_genes, joined, mc, cfg["location_variant"])
    taxon = MODELS[model_id].taxon if model_id in MODELS else None
    directions = (
        read_physiological_directions(fetch_uniprot_catalytic(cache, taxon))
        if taxon is not None
        else None
    )
    edits, tally = plan_edits(
        aligned, view, data, allowed, ref, cfg, directions=directions
    )
    pool = addition_pool(aligned, view, data, ref, cfg, directions)

    model = LOADERS[setup["load"]](cache, model_id)
    set_uptakes(model, setup.get("uptake") or {})
    observed = observed_by_gene(
        OBSERVED[obs_spec["parser"]](cache, obs_spec),
        obs_spec["key_prefix"],
        data.gene_keys,
    )
    wt, published = calls_by_gene(model, token_gene)
    variants: dict[str, Any] = {
        "published": {
            "edits": counts([]),
            "wild_type_growth": round(wt, 6),
            "agreement": agreement(published, observed),
            "confusion": confusion(published, observed),
            "calls": published,
        }
    }
    edit_sets = {view: edits}
    variants[view] = score_variant(model, edits, token_gene, observed, published)
    for i in range(n_random):
        rng = random.Random(f"{seed_prefix}-{model_id}-{i}")
        drawn = random_edits(rng, counts(edits), data, allowed, pool, config=cfg)
        edit_sets[f"random_{i}"] = drawn
        variants[f"random_{i}"] = score_variant(
            model, drawn, token_gene, observed, published
        )
    return {
        "model": model_id,
        "view": view,
        "genes_with_allowed_compartments": len(allowed),
        "model_genes": len(model_genes),
        "observed_genes": len(observed),
        "addition_candidates": tally,
        "variants": variants,
        "edit_sets": edit_sets,
        "observed_calls": observed,
    }
