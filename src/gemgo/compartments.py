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

from collections import Counter
from dataclasses import dataclass
from importlib import resources
from itertools import combinations
from typing import Any

import yaml

from gemgo.datamodel.gene_function import GeneFunction, Support
from gemgo.genefunction import EXPERIMENTAL_CODES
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
    """Whether any support has an experimental evidence code (GO code or ECO:0000269)."""
    return any(s.evidence_code in EXPERIMENTAL_CODES for s in supports or [])


def annotated_locations(records: list[GeneFunction], variant: str) -> set[str]:
    """Location terms of the records, restricted to experimental evidence if asked.

    COLOCALIZES_WITH locations are left out: they do not place the gene
    product in the component.

    Activities' ``occurs_in`` count under the experimental variant when the
    activity has an experimental support.
    """
    out: set[str] = set()
    for r in records:
        for loc in r.locations or []:
            if str(loc.qualifier) == "COLOCALIZES_WITH":
                continue
            if variant == "all_evidence" or experimental(loc.support):
                out.add(loc.term.id)
        for act in r.activities or []:
            if variant == "all_evidence" or experimental(act.support):
                out |= {t.id for t in act.occurs_in or []}
    return out


def compare_gene(
    rxns: list[ModelReaction], terms: set[str], mc: ModelCompartments
) -> dict[str, Any]:
    """The compartment category of one gene, with what drives it."""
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
    out: dict[str, Any] = {"category": category, "annotated": informative}
    if unsupported:
        out["unsupported_compartments"] = sorted(
            {c for r in unsupported for c in r.compartments}
        )
        out["unsupported_reactions"] = sorted(r.id for r in unsupported)
    if absent:
        out["absent_locations"] = absent
    return out


def compare_model(
    data: ModelData,
    joined: dict[str, list[GeneFunction]],
    mc: ModelCompartments,
) -> dict[str, Any]:
    """Per-gene compartment comparison and category counts for one model."""
    by_gene = data.by_gene()
    genes_out: dict[str, Any] = {}
    counts: dict[str, Counter[str]] = {v: Counter() for v in VARIANTS}
    both_flags: Counter[str] = Counter()
    absent_terms: dict[str, Counter[str]] = {v: Counter() for v in VARIANTS}
    unsupported_codes: dict[str, Counter[str]] = {v: Counter() for v in VARIANTS}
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
            absent_terms[v].update(res.get("absent_locations", []))
            unsupported_codes[v].update(res.get("unsupported_compartments", []))
        genes_out[g] = row
    summary = {
        "genes": len(by_gene),
        "genes_with_records": len(genes_out),
        **{
            v: {
                "categories": {c: counts[v][c] for c in CATEGORIES},
                "unsupported_and_absent": both_flags[v],
                "genes_by_unsupported_compartment": dict(
                    unsupported_codes[v].most_common()
                ),
                "genes_by_absent_location": {
                    f"{t} {mc.go.label(t)}": n
                    for t, n in absent_terms[v].most_common(10)
                },
            }
            for v in VARIANTS
        },
    }
    return {"summary": summary, "genes": genes_out}
