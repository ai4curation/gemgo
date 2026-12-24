"""Model compartments against annotated cellular components, gene by gene.

GEMs localise reactions through compartment-specific metabolites. Each model's
compartment codes map to GO cellular component terms (``data/compartments.yaml``).
For each gene, the compartments of its model reactions are compared with the
gene's informative locations: its ``locations`` and the ``occurs_in`` of its
activities, read through GO ``is_a`` and ``part_of``.

An annotated term ``A`` is consistent with a compartment code when ``A`` lies
within the code's term or contains it; or when ``A`` is a membrane lying
within a boundary membrane of the code (membrane enzymes face both sides). A
transport reaction counts for every compartment it touches, and also for the
membrane between them.

Generic terms (cytoplasm in a eukaryote, membrane, intracellular, organelle)
and terms outside the domain's anchor compartments (protein complexes,
cytoskeleton) are uninformative and never disagree.

Per gene:

``CONSISTENT``
    every model reaction has a consistent annotated location, and every
    informative annotated location is consistent with some model reaction.
``MODEL_LOCATION_UNSUPPORTED``
    some model reaction is placed where no annotated location is consistent.
``ANNOTATED_LOCATION_ABSENT``
    every model reaction is supported, but an informative annotated location
    has no model reaction.
``NO_INFORMATIVE_LOCATION``
    the gene has no informative annotated location.
"""

from __future__ import annotations

import random
from collections import Counter
from dataclasses import dataclass
from importlib import resources
from itertools import combinations
from typing import Any

import yaml

from gemgo.datamodel.gene_function import GeneFunction, Support
from gemgo.genefunction import (
    EXPERIMENTAL_CODES,
    HIGH_THROUGHPUT_CODES,
    REJECTED_STATUSES,
)
from gemgo.go import GoGraph
from gemgo.models import ModelData, ModelReaction

CATEGORIES = [
    "CONSISTENT",
    "MODEL_LOCATION_UNSUPPORTED",
    "ANNOTATED_LOCATION_ABSENT",
    "NO_INFORMATIVE_LOCATION",
]
VARIANTS = ["all_evidence", "experimental"]


def load_config() -> dict[str, Any]:
    """The packaged compartment map."""
    text = resources.files("gemgo").joinpath("data/compartments.yaml").read_text()
    return yaml.safe_load(text)


def _ids(value: Any) -> list[str]:
    """Term ids from a ``{id, label}`` mapping or a list of them.

    >>> _ids({"id": "GO:1"}), _ids([{"id": "GO:1"}, {"id": "GO:2"}])
    (['GO:1'], ['GO:1', 'GO:2'])
    """
    return [t["id"] for t in (value if isinstance(value, list) else [value])]


@dataclass
class ModelCompartments:
    """One model's compartment codes, boundaries and informative-term rules."""

    terms: dict[str, list[str]]
    boundaries: dict[frozenset[str], str]
    uninformative: set[str]
    anchors: set[str]
    go: GoGraph

    @classmethod
    def for_model(
        cls, model_id: str, go: GoGraph, config: dict[str, Any] | None = None
    ) -> ModelCompartments:
        """The compartment map of one model from ``compartments.yaml``."""
        config = config or load_config()
        m = config["models"][model_id]
        dom = config["domains"][m["domain"]]
        terms = {code: _ids(v) for code, v in m["compartments"].items()}
        boundaries = {frozenset(b["between"]): b["id"] for b in m.get("boundaries", [])}
        anchors = set(_ids(dom["anchors"]))
        anchors |= {t for ts in terms.values() for t in ts} | set(boundaries.values())
        return cls(terms, boundaries, set(_ids(dom["uninformative"])), anchors, go)

    def informative(self, term: str) -> bool:
        """Not a generic term, and within one of the anchor compartments."""
        if term in self.uninformative:
            return False
        return bool(self.go.ancestors(term) & self.anchors)

    def related(self, a: str, b: str) -> bool:
        """One term lies within the other."""
        return self.go.within(a, b) or self.go.within(b, a)

    def consistent_with_code(self, term: str, code: str) -> bool:
        """Whether an annotated term agrees with one compartment code: within or containing its term, or a membrane within one of its boundaries."""
        if any(self.related(term, t) for t in self.terms.get(code, [])):
            return True
        return any(
            code in pair and self.go.within(term, membrane)
            for pair, membrane in self.boundaries.items()
        )

    def consistent_with_reaction(self, term: str, rxn: ModelReaction) -> bool:
        """The term agrees with a compartment the reaction touches or the
        membrane between two of them."""
        if any(self.consistent_with_code(term, c) for c in rxn.compartments):
            return True
        for pair in combinations(sorted(rxn.compartments), 2):
            membrane = self.boundaries.get(frozenset(pair))
            if membrane and self.related(term, membrane):
                return True
        return False


def experimental(supports: list[Support] | None) -> bool:
    """Whether any support has an experimental evidence code (GO code or ECO)."""
    return any(s.evidence_code in EXPERIMENTAL_CODES for s in supports or [])


def evidence_kind(codes: list[str]) -> str:
    """The strongest kind of evidence among a location's evidence codes.

    ``low_throughput`` if any code is experimental but not high-throughput;
    ``high_throughput_only`` if the only experimental codes are
    high-throughput; ``non_experimental`` otherwise.

    >>> evidence_kind(["HDA", "IEA"]), evidence_kind(["IDA", "HDA"]), evidence_kind(["IEA"])
    ('high_throughput_only', 'low_throughput', 'non_experimental')
    >>> evidence_kind(["ECO:0007005"]), evidence_kind(["ECO:0000314"])
    ('high_throughput_only', 'low_throughput')
    """
    exp = [c for c in codes if c in EXPERIMENTAL_CODES]
    if any(c not in HIGH_THROUGHPUT_CODES for c in exp):
        return "low_throughput"
    return "high_throughput_only" if exp else "non_experimental"


def annotated_locations(
    records: list[GeneFunction], variant: str, raw_goa: bool = False
) -> dict[str, list[str]]:
    """Location terms of the records with their evidence codes.

    Under the ``experimental`` variant only locations with an experimental
    support count, and only their experimental codes are kept.
    COLOCALIZES_WITH locations are left out: they do not place the gene
    product in the component. Activities' ``occurs_in`` terms count with the
    activity's supports. Statements that a review rejects, with status REMOVED
    or OVER_ANNOTATED, are left out too.

    With ``raw_goa``, the locations are those of GOA as it stands: only GOA
    supports count, whatever status a review gave the location, and
    activities (GO-CAM) are left out.
    """
    out: dict[str, list[str]] = {}

    def add(term: str, supports: list[Support] | None) -> None:
        if raw_goa:
            supports = [s for s in supports or [] if str(s.source) == "GOA"]
        codes = [s.evidence_code or "" for s in supports or []]
        if variant == "experimental" or raw_goa:
            if variant == "experimental":
                codes = [c for c in codes if c in EXPERIMENTAL_CODES]
            if not codes:
                return
        out.setdefault(term, []).extend(codes)

    for r in records:
        for loc in r.locations or []:
            if str(loc.qualifier) != "COLOCALIZES_WITH" and (
                raw_goa or str(loc.status) not in REJECTED_STATUSES
            ):
                add(loc.term.id, loc.support)
        if raw_goa:
            continue
        for act in r.activities or []:
            if str(act.status) in REJECTED_STATUSES:
                continue
            for t in act.occurs_in or []:
                add(t.id, act.support)
    return out


def supported_before_review(
    res: dict[str, Any],
    rxns: list[ModelReaction],
    raw: dict[str, list[str]],
    mc: ModelCompartments,
) -> list[str]:
    """The unsupported reactions of a gene that raw GOA locations support.

    ``res`` is the gene's :func:`compare_gene` result and ``raw`` its
    :func:`annotated_locations` with ``raw_goa``. A reaction listed here is
    unsupported because a review rejected the GOA location that placed it.
    """
    terms = [t for t in raw if mc.informative(t)]
    wanted = set(res.get("unsupported_reactions", []))
    return sorted(
        r.id
        for r in rxns
        if r.id in wanted and any(mc.consistent_with_reaction(t, r) for t in terms)
    )


# The default compartment: a model puts a reaction there unless it knows better.
DEFAULT_CODE = "c"
ABSENT_CAUSES = [
    "low_throughput",
    "non_experimental",
    "high_throughput_only",
    "compartment_not_in_model",
]


def absent_cause(term: str, codes: list[str], mc: ModelCompartments) -> str:
    """Why an annotated location has no model reaction.

    ``compartment_not_in_model`` when the model has no compartment (or
    boundary) consistent with the term at all. Otherwise the model has the
    compartment but not for this gene, and the cause is the location's
    evidence kind (:func:`evidence_kind`): only a ``low_throughput`` location
    is a strong candidate omission.
    """
    in_model = any(mc.consistent_with_code(term, code) for code in mc.terms) or any(
        mc.related(term, m) for m in mc.boundaries.values()
    )
    return evidence_kind(codes) if in_model else "compartment_not_in_model"


def compare_gene(
    rxns: list[ModelReaction], terms: dict[str, list[str]], mc: ModelCompartments
) -> dict[str, Any]:
    """The compartment category of one gene, with what drives it.

    ``terms`` maps each annotated location to its evidence codes, as
    :func:`annotated_locations` gives them.
    """
    informative = sorted(t for t in terms if mc.informative(t))
    if not informative:
        return {"category": "NO_INFORMATIVE_LOCATION"}
    unsupported = [
        r
        for r in rxns
        if not any(mc.consistent_with_reaction(t, r) for t in informative)
    ]
    absent = [
        t
        for t in informative
        if not any(mc.consistent_with_reaction(t, r) for r in rxns)
    ]
    if unsupported:
        category = "MODEL_LOCATION_UNSUPPORTED"
    elif absent:
        category = "ANNOTATED_LOCATION_ABSENT"
    else:
        category = "CONSISTENT"
    out: dict[str, Any] = {
        "category": category,
        "annotated": informative,
        "evidence": {t: sorted(set(terms[t])) for t in informative},
    }
    if unsupported:
        codes = sorted({c for r in unsupported for c in r.compartments})
        out["unsupported_compartments"] = codes
        out["unsupported_reactions"] = sorted(r.id for r in unsupported)
        out["unsupported_kind"] = (
            "default_only" if set(codes) <= {DEFAULT_CODE} else "specific"
        )
    if absent:
        out["absent_locations"] = {t: absent_cause(t, terms[t], mc) for t in absent}
    return out


def gene_absent_cause(res: dict[str, Any]) -> str | None:
    """The gene-level cause: the strongest cause among its absent locations."""
    causes = set((res.get("absent_locations") or {}).values())
    return next((c for c in ABSENT_CAUSES if c in causes), None)


def strength(res: dict[str, Any]) -> tuple[int, int]:
    """How strongly a gene's informative locations are supported:
    (low-throughput experimental codes, all codes)."""
    codes = [c for cs in res.get("evidence", {}).values() for c in cs]
    lt = [c for c in codes if c in EXPERIMENTAL_CODES - HIGH_THROUGHPUT_CODES]
    return len(lt), len(codes)


def compare_model(
    data: ModelData,
    joined: dict[str, list[GeneFunction]],
    mc: ModelCompartments,
    n_examples: int = 10,
) -> dict[str, Any]:
    """Per-gene compartment comparison and summary counts for one model.

    The summary gives, per variant: category counts; coverage (model genes
    with an informative location); ANNOTATED_LOCATION_ABSENT genes split by
    cause; MODEL_LOCATION_UNSUPPORTED genes split into default-only (``c``)
    and specific compartments, and how many of each kind raw GOA would
    support had a review not rejected the location
    (:func:`supported_before_review`); and the ``n_examples`` specific ones
    with the strongest location evidence.
    """
    by_gene = data.by_gene()
    rxn_by_id = {r.id: r for r in data.reactions}
    genes_out: dict[str, Any] = {}
    counts: dict[str, Counter[str]] = {v: Counter() for v in VARIANTS}
    both_flags: Counter[str] = Counter()
    absent_genes: dict[str, Counter[str]] = {v: Counter() for v in VARIANTS}
    absent_terms: dict[str, Counter[tuple[str, str]]] = {v: Counter() for v in VARIANTS}
    unsupported_kind: dict[str, Counter[str]] = {v: Counter() for v in VARIANTS}
    unsupported_codes: dict[str, Counter[str]] = {v: Counter() for v in VARIANTS}
    rejected_by_review: dict[str, Counter[str]] = {v: Counter() for v in VARIANTS}
    for g in sorted(by_gene):
        recs = joined.get(g, [])
        if not recs:
            continue
        rxns = by_gene[g]
        row: dict[str, Any] = {
            "symbol": ";".join(sorted({r.symbol for r in recs if r.symbol})) or None,
            "model_compartments": sorted({c for r in rxns for c in r.compartments}),
        }
        for v in VARIANTS:
            res = compare_gene(rxns, annotated_locations(recs, v), mc)
            row[v] = res
            counts[v][res["category"]] += 1
            if "absent_locations" in res and "unsupported_reactions" in res:
                both_flags[v] += 1
            if res["category"] == "ANNOTATED_LOCATION_ABSENT":
                absent_genes[v][gene_absent_cause(res) or ""] += 1
                for t, cause in res["absent_locations"].items():
                    absent_terms[v][(t, cause)] += 1
            if "unsupported_kind" in res:
                unsupported_kind[v][res["unsupported_kind"]] += 1
                unsupported_codes[v].update(res["unsupported_compartments"])
                raw = annotated_locations(recs, v, raw_goa=True)
                before = supported_before_review(res, rxns, raw, mc)
                if before:
                    res["supported_before_review"] = before
                    rejected_by_review[v][res["unsupported_kind"]] += 1
        genes_out[g] = row

    def label(t: str) -> str:
        return f"{t} {mc.go.label(t)}"

    def example(g: str, v: str) -> dict[str, Any]:
        res = genes_out[g][v]
        return {
            "gene": g,
            "symbol": genes_out[g]["symbol"],
            "model_compartments": genes_out[g]["model_compartments"],
            "unsupported_reactions": [
                f"{r} [{','.join(sorted(rxn_by_id[r].compartments))}] {rxn_by_id[r].name}"
                for r in res["unsupported_reactions"]
            ],
            "annotated": {label(t): codes for t, codes in res["evidence"].items()},
        }

    summary: dict[str, Any] = {
        "genes": len(by_gene),
        "genes_with_records": len(genes_out),
    }
    for v in VARIANTS:
        informative = len(genes_out) - counts[v]["NO_INFORMATIVE_LOCATION"]
        specific = [
            g
            for g, row in genes_out.items()
            if row[v].get("unsupported_kind") == "specific"
        ]
        specific.sort(key=lambda g: (strength(genes_out[g][v]), g), reverse=True)
        summary[v] = {
            "categories": {c: counts[v][c] for c in CATEGORIES},
            "coverage": {
                "genes_with_informative_location": informative,
                "share_of_model_genes": round(informative / len(by_gene), 3),
            },
            "unsupported_and_absent": both_flags[v],
            "annotated_location_absent_by_cause": {
                c: absent_genes[v][c] for c in ABSENT_CAUSES
            },
            "absent_locations_by_cause": {
                c: {
                    label(t): n
                    for (t, cause), n in absent_terms[v].most_common()
                    if cause == c
                }
                for c in ABSENT_CAUSES
            },
            "model_location_unsupported_by_kind": {
                k: unsupported_kind[v][k] for k in ("default_only", "specific")
            },
            "model_location_unsupported_rejected_by_review": {
                k: rejected_by_review[v][k] for k in ("default_only", "specific")
            },
            "genes_by_unsupported_compartment": dict(
                unsupported_codes[v].most_common()
            ),
            "strongest_specific_unsupported": [
                example(g, v) for g in specific[:n_examples]
            ],
        }
    return {"summary": summary, "genes": genes_out}


# The hand check: a seeded sample of specific MODEL_LOCATION_UNSUPPORTED genes.
HANDCHECK_MODELS = ["iMM904", "Recon3D", "pomGEM", "iDrosophila1"]
HANDCHECK_SEED_PREFIX = "handcheck"


def handcheck_pool(genes: dict[str, Any]) -> list[str]:
    """The genes a hand check samples from, sorted: those whose all-evidence
    category is MODEL_LOCATION_UNSUPPORTED of the ``specific`` kind.

    ``genes`` is a ``<model>_compartments.yaml`` mapping.

    >>> genes = {
    ...     "g2": {"all_evidence": {"category": "MODEL_LOCATION_UNSUPPORTED",
    ...                             "unsupported_kind": "specific"}},
    ...     "g1": {"all_evidence": {"category": "MODEL_LOCATION_UNSUPPORTED",
    ...                             "unsupported_kind": "default_only"}},
    ...     "g0": {"all_evidence": {"category": "CONSISTENT"}},
    ... }
    >>> handcheck_pool(genes)
    ['g2']
    """
    return sorted(
        g
        for g, row in genes.items()
        if (row.get("all_evidence") or {}).get("category")
        == "MODEL_LOCATION_UNSUPPORTED"
        and row["all_evidence"].get("unsupported_kind") == "specific"
    )


def handcheck_pick(pool: list[str], n: int, seed: str) -> list[str]:
    """``n`` genes drawn from ``pool`` with a string seed, sorted.

    The draw is ``random.Random(seed).sample(sorted(pool), n)``, so the same
    pool and seed always give the same genes; a pool smaller than ``n`` is
    taken whole.

    >>> handcheck_pick(["a", "b", "c", "d", "e"], 2, "handcheck-x")
    ['a', 'c']
    >>> handcheck_pick(["a"], 3, "handcheck-x")
    ['a']
    """
    return sorted(random.Random(seed).sample(sorted(pool), min(n, len(pool))))


def handcheck_record(
    gene: str, row: dict[str, Any], rxns: dict[str, ModelReaction], go: GoGraph
) -> dict[str, Any]:
    """What a hand checker needs about one gene: its model reactions where no
    annotation supports them, and its annotated locations (all evidence)."""
    a, e = row["all_evidence"], row["experimental"]
    return {
        "gene": gene,
        "symbol": row.get("symbol"),
        "model_compartments": row["model_compartments"],
        "unsupported_compartments": a["unsupported_compartments"],
        "unsupported_reactions": [
            {
                "id": i,
                "name": rxns[i].name,
                "equation": rxns[i].equation,
                "rule": rxns[i].rule,
            }
            for i in a["unsupported_reactions"]
        ],
        "annotated_all_evidence": {
            t: {"label": go.label(t), "evidence": sorted(x for x in ev if x)}
            for t, ev in a["evidence"].items()
        },
        "experimental_category": e.get("category"),
    }


def handcheck_sample(
    model_id: str,
    genes: dict[str, Any],
    reactions: list[ModelReaction],
    go: GoGraph,
    codes: dict[str, Any],
    n: int = 10,
    seed_prefix: str = HANDCHECK_SEED_PREFIX,
) -> dict[str, Any]:
    """A seeded hand-check sample of one model's compartment results.

    The seed is ``<seed_prefix>-<model_id>``; ``codes`` is the model's
    compartment map, written into the sample for the checker.
    """
    pool = handcheck_pool(genes)
    seed = f"{seed_prefix}-{model_id}"
    rxns = {r.id: r for r in reactions}
    return {
        "model": model_id,
        "pool_size": len(pool),
        "seed": seed,
        "compartment_codes": codes,
        "genes": [
            handcheck_record(g, genes[g], rxns, go)
            for g in handcheck_pick(pool, n, seed)
        ],
    }
