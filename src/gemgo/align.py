"""Reaction-level alignment of a model's gene rules with annotated reactions.

For every gene in a model's gene rules, the reactions the model assigns to it
are compared with the reactions each annotation source names. Each model
reaction is matched against the source's Rhea reactions at the first of these
levels that succeeds:

``RHEA``
    the model reaction carries a Rhea cross-reference that is the same reaction,
    or a parent or child in Rhea's is_a hierarchy.
``MNXR``
    the model reaction and an annotated reaction map to the same MetaNetX
    reaction.
``CHEMICAL``
    the same compounds on each side, after mapping both to MetaNetX compounds
    and ChEBI, treating protonation states, tautomers and stereo or anomer
    variants as the same compound, and ignoring H+, water, compartments,
    stoichiometric coefficients and direction. For transport reactions the
    transported compounds must also agree.
``CHEMICAL_CLASS`` and ``CHEMICAL_LOOSE``
    as CHEMICAL, but some compounds pair only through a ChEBI class or only
    by formula (see :meth:`gemgo.chem.Reference.chem_match`).
``PARTICIPANTS``
    no annotated Rhea reaction matches, but the model reaction has the
    chemicals that the source states for an activity (GO-CAM has_input and
    has_output; see
    :meth:`gemgo.chem.Reference.participant_match`).
``CHEMICAL_PARTIAL``
    at least half of the non-currency compounds are shared (Jaccard >= 0.5).
``EC``
    no reaction-level match, but a full four-part EC number is shared.
``NONE``
    nothing matches.

The levels down to PARTICIPANTS count as a match.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable
from typing import Any

from gemgo.chem import Participants, Reference, Signature
from gemgo.genefunction import GeneAnnotation
from gemgo.models import ModelConfig, ModelData, ModelReaction, complex_partners

MATCH_LEVELS = [
    "RHEA",
    "MNXR",
    "CHEMICAL",
    "CHEMICAL_CLASS",
    "CHEMICAL_LOOSE",
    "PARTICIPANTS",
    "CHEMICAL_PARTIAL",
    "EC",
    "NONE",
    "UNMAPPED",
]
MATCHED = {
    "RHEA",
    "MNXR",
    "CHEMICAL",
    "CHEMICAL_CLASS",
    "CHEMICAL_LOOSE",
    "PARTICIPANTS",
}
AGREEING = {"AGREE", "AGREE_WHERE_COMPARABLE"}
SOURCES = ["uniprot", "go", "go_independent", "aigr"]


def ec_category(model_ecs: set[str], uniprot_ecs: set[str]) -> str:
    """The EC-string comparison used before this analysis.

    >>> ec_category({"1.1.1.1"}, {"1.1.1.1"})
    'EXACT'
    >>> ec_category({"1.1.1.2"}, {"1.1.1.1"})
    'SAME_CLASS_EC_DIFF'
    >>> ec_category({"5.3.3.1"}, {"1.1.1.170"})
    'CLASS_CHANGE'
    >>> ec_category(set(), {"1.1.1.1"})
    'GEM_MISSING_EC'
    """
    if not model_ecs and not uniprot_ecs:
        return "NO_EC_EITHER"
    if not model_ecs:
        return "GEM_MISSING_EC"
    if not uniprot_ecs:
        return "UNIPROT_MISSING_EC"
    if model_ecs & uniprot_ecs:
        return "EXACT"
    if {e.split(".")[0] for e in model_ecs} & {e.split(".")[0] for e in uniprot_ecs}:
        return "SAME_CLASS_EC_DIFF"
    return "CLASS_CHANGE"


def curie(annotated: str) -> str:
    """An annotated reaction as written in the output: a Rhea CURIE, or stated
    participants as they are.

    >>> curie("10840"), curie("CHEBI:1 -> CHEBI:2")
    ('RHEA:10840', 'CHEBI:1 -> CHEBI:2')
    """
    return annotated if ":" in annotated else f"RHEA:{annotated}"


def match_reaction(
    rxn: ModelReaction,
    rheas: set[str],
    ecs: set[str],
    ref: Reference,
    participants: Iterable[Participants] = (),
) -> tuple[str, str | None]:
    """Best match level of a model reaction against annotated Rhea reactions,
    then against stated participants (usable ones only)."""
    participants = sorted(participants, key=Participants.label)
    if not rheas and not ecs and not participants:
        return "NONE", None
    for r in sorted(rxn.rheas):
        if r in rheas:
            return "RHEA", r
        hit = ref.rhea_related.get(r, set()) & rheas
        if hit:
            return "RHEA", min(hit)
    if rxn.mnxr:
        for r in sorted(rheas):
            if ref.rhea_mnxr.get(r) == rxn.mnxr:
                return "MNXR", r
    best_partial: tuple[float, str | None] = (0.0, None)
    weaker: tuple[str, str] | None = None
    model_main = rxn.signature.compounds() - ref.currency
    for r in sorted(rheas):
        sig = ref.rhea_signature(r)
        if sig is None:
            continue
        level = ref.chem_match(rxn.signature, sig)
        if level == "CHEMICAL":
            return "CHEMICAL", r
        if level and (
            weaker is None or MATCH_LEVELS.index(level) < MATCH_LEVELS.index(weaker[0])
        ):
            weaker = (level, r)
        main = sig.compounds() - ref.currency
        if model_main and main:
            j = len(model_main & main) / len(model_main | main)
            if j > best_partial[0]:
                best_partial = (j, r)
    if weaker is not None:
        return weaker
    for p in participants:
        if ref.participant_match(rxn.signature, p):
            return "PARTICIPANTS", p.label()
    if best_partial[0] >= 0.5:
        return "CHEMICAL_PARTIAL", best_partial[1]
    if rxn.ecs & ecs:
        return "EC", min(rxn.ecs & ecs)
    return "NONE", None


def covers_as_parts(
    rxn: ModelReaction,
    own: Iterable[Signature],
    pooled: Iterable[Signature],
    ref: Reference,
) -> bool:
    """Whether a lumped complex reaction is the sum of its subunits' partial reactions.

    True when every non-currency compound of the model reaction appears in the
    annotated reactions of the gene and its complex partners, and the gene's own
    reactions share at least one non-currency compound with it. This is the
    reaction-level form of complex-subunit EC propagation: pyruvate
    dehydrogenase or 2-oxoglutarate dehydrogenase modelled as one reaction under
    an ``and`` rule, while each subunit is annotated with its own step. Partial
    reactions must be of the same kind as the lumped one (transport or not),
    apart from ATP hydrolysis. ``own`` and ``pooled`` are the signatures of the
    annotated reactions (and stated participants) of the gene and of the gene
    with its partners.
    """
    if not rxn.signature.complete:
        return False
    model_main = rxn.signature.compounds() - ref.currency
    if not model_main:
        return False

    is_transport = bool(rxn.signature.transported)

    def compounds(sigs: Iterable[Signature]) -> set[str]:
        # Only partial reactions of the same kind count: a transporter is the
        # sum of transport and ATP-hydrolysis steps, never of a chemical
        # conversion (rbsD's pyranase inside the ribose ABC transporter rule).
        out: set[str] = set()
        for sig in sigs:
            currency_only = not (sig.compounds() - ref.currency)
            if currency_only or bool(sig.transported) == is_transport:
                out |= sig.compounds()
        return out

    pool = compounds(pooled)
    mine = compounds(own)
    related = ("SAME", "ISOMER", "CLASS")
    if not all(any(ref.relation(c, p) in related for p in pool) for c in model_main):
        return False
    return any(
        ref.relation(c, p) in related for c in model_main for p in mine - ref.currency
    )


def best_level(levels: Iterable[str]) -> str:
    """The strongest match level.

    >>> best_level(["EC", "MNXR"]), best_level([])
    ('MNXR', 'NONE')
    """
    levels = list(levels)
    return min(levels, key=MATCH_LEVELS.index) if levels else "NONE"


def annotated_signatures(
    rheas: Iterable[str], participants: Iterable[Participants], ref: Reference
) -> list[Signature]:
    """Signatures of annotated Rhea reactions (those MetaNetX has an equation
    for) and of stated participants."""
    sigs = [ref.rhea_signature(r) for r in sorted(rheas)]
    sigs += [ref.participant_signature(p) for p in participants]
    return [s for s in sigs if s is not None]


def classify_gene(
    gene: str,
    rxns: list[ModelReaction],
    ann: dict[str, GeneAnnotation],
    source: str,
    ref: Reference,
    model_index: ModelIndex,
) -> dict[str, Any] | None:
    """The gene's category for one source, with per-reaction match levels.

    Stated participants that are usable
    (:meth:`gemgo.chem.Reference.participants_usable`) count as annotated
    reactions, keyed by their label.
    """
    a = ann[gene]
    if source not in a.rheas:
        return None
    rheas = a.rheas[source]
    ecs = set().union(*(ref.rhea_ec.get(r, set()) for r in rheas)) if rheas else set()
    ecs = ecs | a.ecs.get(source, set())

    def usable(g: GeneAnnotation) -> set[Participants]:
        return {p for p in g.participants.get(source, ()) if ref.participants_usable(p)}

    parts = usable(a)
    if not rheas and not parts:
        return {"category": "NO_ANNOTATED_REACTION"}

    reactions = []
    for rxn in rxns:
        level, via = match_reaction(rxn, rheas, ecs, ref, parts)
        explained_by = None
        if level not in MATCHED:
            for partner in sorted(complex_partners(rxn.gpr, gene)):
                pa = ann.get(partner)
                if not pa or source not in pa.rheas:
                    continue
                plevel, _ = match_reaction(
                    rxn, pa.rheas[source], set(), ref, usable(pa)
                )
                if plevel in MATCHED:
                    explained_by = partner
                    break
        complex_sum = False
        if level not in MATCHED and explained_by is None:
            partners = complex_partners(rxn.gpr, gene)
            if partners:
                pooled = set(rheas)
                pooled_parts = set(parts)
                for partner in partners:
                    pa = ann.get(partner)
                    if pa and source in pa.rheas:
                        pooled |= pa.rheas[source]
                        pooled_parts |= usable(pa)
                complex_sum = covers_as_parts(
                    rxn,
                    annotated_signatures(rheas, parts, ref),
                    annotated_signatures(pooled, pooled_parts, ref),
                    ref,
                )
        if (
            level not in MATCHED
            and not rxn.signature.complete
            and not rxn.rheas
            and not rxn.mnxr
        ):
            level = "UNMAPPED" if level in ("NONE", "CHEMICAL_PARTIAL") else level
        reactions.append(
            {
                "id": rxn.id,
                "level": level,
                "via_rhea": via,
                "shares_ec": bool(rxn.ecs & ecs),
                "complex_partner_match": explained_by,
                "complex_partial_reactions": complex_sum,
            }
        )

    covered = {}
    for r in sorted(rheas):
        hit = None
        for rxn in rxns:
            level, _ = match_reaction(rxn, {r}, set(), ref)
            if level in MATCHED:
                hit = rxn.id
                break
        if hit:
            covered[r] = "ON_GENE"
            continue
        elsewhere = [m for m in model_index.get(r, []) if gene not in m.genes]
        covered[r] = "IN_MODEL_OTHER_GENES" if elsewhere else "NOT_IN_MODEL"
    for p in sorted(parts, key=Participants.label):
        if any(ref.participant_match(rxn.signature, p) for rxn in rxns):
            covered[p.label()] = "ON_GENE"
            continue
        elsewhere = [m for m in model_index.participant_hits(p) if gene not in m.genes]
        covered[p.label()] = "IN_MODEL_OTHER_GENES" if elsewhere else "NOT_IN_MODEL"

    unexplained = [
        x
        for x in reactions
        if x["level"] not in MATCHED
        and x["level"] != "UNMAPPED"
        and not x["complex_partner_match"]
        and not x["complex_partial_reactions"]
    ]
    unmapped = [x for x in reactions if x["level"] == "UNMAPPED"]
    # Annotated reactions the model gives to other genes are candidate gene-rule
    # errors; reactions absent from the model are outside its scope and are
    # counted, not used in the category.
    elsewhere_r = [r for r, v in covered.items() if v == "IN_MODEL_OTHER_GENES"]
    explained_any = any(
        x["level"] in MATCHED
        or x["complex_partner_match"]
        or x["complex_partial_reactions"]
        for x in reactions
    )
    # Annotated reactions with neither a MetaNetX reaction nor a parsable
    # equation (respiratory complexes, reactions on proteins) cannot be compared
    # except through a model cross-reference.
    comparable_annotation = bool(parts) or any(ref.comparable_rhea(r) for r in rheas)
    if (unmapped and not unexplained and not explained_any) or (
        not explained_any and not comparable_annotation
    ):
        category = "UNCOMPARABLE"
    elif not explained_any:
        # No reaction in common; EC_ONLY when an EC number still agrees. The
        # level alone does not tell, because CHEMICAL_PARTIAL comes before EC.
        category = "EC_ONLY" if any(x["shares_ec"] for x in reactions) else "DISJOINT"
    elif not unexplained and not elsewhere_r:
        category = "AGREE" if not unmapped else "AGREE_WHERE_COMPARABLE"
    elif unexplained and elsewhere_r:
        category = "PARTIAL_OVERLAP"
    elif unexplained:
        category = "MODEL_EXTRA"
    else:
        category = "ANNOTATION_ON_OTHER_GENES"
    return {"category": category, "reactions": reactions, "annotated": covered}


class ModelIndex(dict):
    """Rhea id -> model reactions that match it, computed on first lookup."""

    def __init__(self, rxns: list[ModelReaction], ref: Reference) -> None:
        super().__init__()
        self.ref = ref
        self.by_compound: dict[str, list[ModelReaction]] = defaultdict(list)
        self.by_class: dict[str, list[ModelReaction]] = defaultdict(list)
        self.by_mnxr: dict[str, list[ModelReaction]] = defaultdict(list)
        self.by_rhea: dict[str, list[ModelReaction]] = defaultdict(list)
        self.by_participants: dict[Participants, list[ModelReaction]] = {}
        # reactions of currency compounds only, which have no key above
        self.by_currency: dict[Any, list[ModelReaction]] = defaultdict(list)
        for rxn in rxns:
            if rxn.signature.complete and self.currency_only(rxn.signature):
                self.by_currency[rxn.signature.key()].append(rxn)
            elif rxn.signature.complete:
                for k in self.own_keys(rxn.signature):
                    self.by_compound[k].append(rxn)
                for k in self.class_keys(rxn.signature):
                    self.by_class[k].append(rxn)
            if rxn.mnxr:
                self.by_mnxr[rxn.mnxr].append(rxn)
            for r in sorted(rxn.rheas):
                self.by_rhea[r].append(rxn)
                for rel in ref.rhea_related.get(r, ()):
                    self.by_rhea[rel].append(rxn)

    def currency_only(self, sig: Signature) -> bool:
        """Whether every compound is a currency compound (ATP hydrolysis)."""
        return bool(sig.compounds()) and sig.compounds() <= self.ref.currency

    def own_keys(self, sig: Signature) -> set[str]:
        """Index keys of a signature: its compounds, their formulas and ChEBI forms."""
        keys: set[str] = set()
        for c in sig.compounds() - self.ref.currency:
            keys.add(c)
            if c in self.ref.formula:
                keys.add(self.ref.formula[c])
            keys |= self.ref.equivalents(c)
        return keys

    def class_keys(self, sig: Signature) -> set[str]:
        """Index keys of a signature: every ChEBI class above its compounds."""
        keys: set[str] = set()
        for c in sig.compounds() - self.ref.currency:
            keys |= self.ref.ancestors(c)
        return keys

    def __missing__(self, r: str) -> list[ModelReaction]:
        ref = self.ref
        hits = list(self.by_rhea.get(r, []))
        m = ref.rhea_mnxr.get(r)
        if m:
            hits += self.by_mnxr.get(m, [])
        sig = ref.rhea_signature(r)
        if sig is not None and sig.complete:
            seen = {id(x) for x in hits}
            for rxn in self.candidates(sig):
                if id(rxn) not in seen and ref.chem_match(rxn.signature, sig):
                    hits.append(rxn)
                    seen.add(id(rxn))
        self[r] = hits
        return hits

    def candidates(self, sig: Signature) -> list[ModelReaction]:
        """Model reactions that share a compound, a formula or a ChEBI class
        with a signature, or that have its currency compounds only."""
        own = self.own_keys(sig)
        found = [x for k in own for x in self.by_compound.get(k, [])]
        found += [x for k in own for x in self.by_class.get(k, [])]
        found += [x for k in self.class_keys(sig) for x in self.by_compound.get(k, [])]
        if self.currency_only(sig):
            found += self.by_currency.get(sig.key(), [])
        return found

    def participant_hits(self, p: Participants) -> list[ModelReaction]:
        """Model reactions that have stated participants
        (:meth:`gemgo.chem.Reference.participant_match`)."""
        if p not in self.by_participants:
            hits: dict[int, ModelReaction] = {}
            for rxn in self.candidates(self.ref.participant_signature(p)):
                if self.ref.participant_match(rxn.signature, p):
                    hits.setdefault(id(rxn), rxn)
            self.by_participants[p] = list(hits.values())
        return self.by_participants[p]

    def get(self, r: str, default: Any = None) -> list[ModelReaction]:  # type: ignore[override]
        return self[r]


def index_model_by_rhea(rxns: list[ModelReaction], ref: Reference) -> ModelIndex:
    """Rhea id -> model reactions that match it (cross-reference, MNXR or chemistry)."""
    return ModelIndex(rxns, ref)


def compact(res: dict[str, Any], rxns: list[ModelReaction]) -> dict[str, Any]:
    """Per-gene output: the category, plus the reactions behind any disagreement."""
    out: dict[str, Any] = {"category": res["category"]}
    if "reactions" not in res:
        return out
    names = {r.id: r for r in rxns}
    levels = Counter(x["level"] for x in res["reactions"])
    out["model_reaction_levels"] = {k: levels[k] for k in MATCH_LEVELS if levels[k]}
    # The annotated reaction each matched model reaction paired with, so that a
    # chemical or class-level pairing can be inspected.
    matched = {
        x["id"]: f"{x['level']} {curie(x['via_rhea'])}"
        for x in res["reactions"]
        if x["level"] in MATCHED
    }
    if matched:
        out["matched_reactions"] = matched
    partners = {
        x["id"]: x["complex_partner_match"]
        for x in res["reactions"]
        if x["complex_partner_match"]
    }
    unsupported = [
        {
            "id": x["id"],
            "name": names[x["id"]].name,
            "rule": names[x["id"]].rule,
            "level": x["level"],
            "nearest_rhea": x["via_rhea"],
        }
        for x in res["reactions"]
        if x["level"] not in MATCHED
        and x["level"] != "UNMAPPED"
        and not x["complex_partner_match"]
        and not x["complex_partial_reactions"]
    ]
    if unsupported:
        out["unsupported_model_reactions"] = unsupported
    if partners:
        out["explained_by_complex_partner"] = partners
    parts = [x["id"] for x in res["reactions"] if x["complex_partial_reactions"]]
    if parts:
        out["explained_as_complex_partial_reactions"] = parts
    annotated = Counter(res["annotated"].values())
    out["annotated_reactions"] = dict(sorted(annotated.items()))
    elsewhere = sorted(
        r for r, v in res["annotated"].items() if v == "IN_MODEL_OTHER_GENES"
    )
    if elsewhere:
        out["annotated_reactions_on_other_genes"] = [curie(r) for r in elsewhere]
    missing = sorted(r for r, v in res["annotated"].items() if v == "NOT_IN_MODEL")
    if missing and res["category"] in ("DISJOINT", "EC_ONLY"):
        out["annotated_reactions_not_in_model"] = [curie(r) for r in missing]
    return out


def reviewed_comparison(
    genes_out: dict[str, Any], sources: list[str]
) -> dict[str, Any]:
    """Compare sources on the genes that have an AI Gene Review.

    For each source, the category counts over the same gene set; and how each
    gene's category moves from GO to the review.
    """
    reviewed = {g: v for g, v in genes_out.items() if "aigr" in v["sources"]}
    counts = {
        src: dict(
            sorted(
                Counter(
                    v["sources"][src]["category"]
                    for v in reviewed.values()
                    if src in v["sources"]
                ).items()
            )
        )
        for src in sources
    }
    moves: Counter[str] = Counter()
    examples: dict[str, list[str]] = defaultdict(list)
    for g, v in sorted(reviewed.items()):
        before = v["sources"].get("go", {}).get("category")
        after = v["sources"]["aigr"]["category"]
        if before is None:
            continue
        a, b = before in AGREEING, after in AGREEING
        key = {
            (True, True): "agree_both",
            (False, False): "disagree_both",
            (True, False): "go_agrees_review_disagrees",
            (False, True): "go_disagrees_review_agrees",
        }[(a, b)]
        moves[key] += 1
        if key in ("go_agrees_review_disagrees", "go_disagrees_review_agrees"):
            examples[key].append(v["symbol"] or g)
    return {
        "genes": len(reviewed),
        "categories_by_source": counts,
        "go_to_review": dict(sorted(moves.items())),
        "go_to_review_genes": {k: v for k, v in sorted(examples.items())},
    }


def align_model(
    cfg: ModelConfig,
    data: ModelData,
    ann: dict[str, GeneAnnotation],
    sources: list[str],
    ref: Reference,
) -> dict[str, Any]:
    """Classify every model gene for every source; return the summary and per-gene results.

    ``data`` must have been loaded after ``ref.start_model()``.
    """
    rxns = data.reactions
    by_gene = data.by_gene()
    genes = set(by_gene)
    model_index = index_model_by_rhea(rxns, ref)

    summary: dict[str, Any] = {
        "model": cfg.model,
        "organism": cfg.organism,
        "gene_associated_reactions": len(rxns),
        "reactions_with_all_compounds_mapped": sum(r.signature.complete for r in rxns),
        "reactions_with_rhea_xref": sum(bool(r.rheas) for r in rxns),
        "reactions_with_mnxr": sum(bool(r.mnxr) for r in rxns),
        "compound_mapping": ref.compound_mapping(),
        **data.extra,
        "genes": len(genes),
        "genes_mapped_to_uniprot": sum(bool(ann[g].accessions) for g in genes),
        "genes_with_review": sum(bool(ann[g].review) for g in genes),
        "sources": {},
    }
    genes_out: dict[str, Any] = {}
    for g in sorted(genes):
        a = ann[g]
        model_ecs = set().union(*(r.ecs for r in by_gene[g]))
        genes_out[g] = {
            "symbol": a.symbol or None,
            "accessions": a.accessions,
            "review": a.review,
            "ec_category": ec_category(model_ecs, a.uniprot_ec)
            if a.accessions
            else None,
            "model_reactions": len(by_gene[g]),
            "sources": {},
        }

    for source in sources:
        cats: Counter[str] = Counter()
        levels: Counter[str] = Counter()
        coverage: Counter[str] = Counter()
        complex_explained = 0
        complex_parts = 0
        crosstab: dict[str, Counter[str]] = defaultdict(Counter)
        for g in sorted(genes):
            if not ann[g].accessions:
                continue
            res = classify_gene(g, by_gene[g], ann, source, ref, model_index)
            if res is None:
                continue
            cats[res["category"]] += 1
            ecc = genes_out[g]["ec_category"]
            crosstab[ecc][res["category"]] += 1
            for x in res.get("reactions", []):
                levels[x["level"]] += 1
                complex_explained += bool(x["complex_partner_match"])
                complex_parts += bool(x["complex_partial_reactions"])
            for v in res.get("annotated", {}).values():
                coverage[v] += 1
            genes_out[g]["sources"][source] = compact(res, by_gene[g])
        summary["sources"][source] = {
            "genes_assessed": sum(cats.values()),
            "gene_categories": dict(sorted(cats.items())),
            "gene_reaction_pair_levels": {
                k: levels[k] for k in MATCH_LEVELS if levels[k]
            },
            "unmatched_pairs_explained_by_complex_partner": complex_explained,
            "unmatched_pairs_explained_as_complex_partial_reactions": complex_parts,
            "annotated_reaction_coverage": dict(sorted(coverage.items())),
            "ec_category_by_reaction_category": {
                k: dict(sorted(v.items()))
                for k, v in sorted(crosstab.items(), key=lambda kv: str(kv[0]))
            },
        }
    summary["reviewed_genes"] = reviewed_comparison(genes_out, sources)
    return {"summary": summary, "genes": genes_out}
