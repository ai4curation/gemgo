"""Gene function input: GeneFunctionSet records, source views and the fallback builder.

Annotations reach the alignment as one :class:`GeneAnnotation` per model gene:
its UniProt accessions, and for each source the Rhea reactions (and EC
numbers) that source names. They are built in one of two ways:

* from a ``GeneFunctionSet`` (:func:`load_gene_function_set`), by joining
  model genes to records through ``gene_ids`` and selecting a source view
  (:data:`VIEWS`);
* from the raw UniProt and GOA tables (:func:`annotations_from_tables`), as
  the original script did.

Either way, AI Gene Review assessments can be added as the ``aigr`` source by
reading review YAMLs from an ai-gene-review ``genes/`` folder
(:func:`add_reviews`).

:func:`build_gene_function_set` writes a minimal ``GeneFunctionSet`` from the
cached UniProt and GOA tables, for organisms without curated records.
"""

from __future__ import annotations

import csv
import gzip
import json
import re
import sys
from collections import defaultdict
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from typing import Any

import yaml
from linkml_runtime.loaders import json_loader, yaml_loader

from gemgo import __version__, fetch
from gemgo.chem import Participants, RheaIndex, ec_full
from gemgo.datamodel.gene_function import Activity, GeneFunction, GeneFunctionSet
from gemgo.fetch import Cache
from gemgo.go import GoGraph

# GO_REF ids for GO annotations derived from UniProt's own annotations
# (EC, keywords, subcellular locations, Rhea).
DERIVED_GO_REFS = {
    "GO_REF:0000003",
    "GO_REF:0000043",
    "GO_REF:0000044",
    "GO_REF:0000116",
}
# Electronic annotations merged from several pipelines, EC2GO and Rhea2GO among
# them. The with/from column names the sources of each row.
MERGED_GO_REF = "GO_REF:0000120"
# With/from prefixes of sources that are UniProt's own annotations. A merged
# row whose sources all carry one of these is derived from UniProt; UniProtKB:
# and ensembl: sources are ortholog projections and stay independent.
UNIPROT_OWN_SOURCES = ("EC:", "RHEA:", "UniProtKB-SubCell:", "UniProtKB-KW:")
# High-throughput experimental evidence: GO codes and their ECO equivalents
# ("... used in manual assertion"; ids and labels checked in OLS).
HIGH_THROUGHPUT_CODES = {
    "HTP",
    "HDA",
    "HMP",
    "HGI",
    "HEP",
    "ECO:0006056",  # high throughput evidence (HTP)
    "ECO:0007005",  # high throughput direct assay evidence (HDA)
    "ECO:0007001",  # high throughput mutant phenotypic evidence (HMP)
    "ECO:0007003",  # high throughput genetic interaction phenotypic evidence (HGI)
    "ECO:0007007",  # high throughput expression pattern evidence (HEP)
}
# Experimental evidence: GO experimental codes, the high-throughput ones, and
# their ECO equivalents. UniProt cites ECO:0000269 for experimentally
# supported statements.
EXPERIMENTAL_CODES = {
    "EXP",
    "IDA",
    "IPI",
    "IMP",
    "IGI",
    "IEP",
    "ECO:0000269",  # experimental evidence (EXP)
    "ECO:0000314",  # direct assay evidence (IDA)
    "ECO:0000353",  # physical interaction evidence (IPI)
    "ECO:0000315",  # mutant phenotype evidence (IMP)
    "ECO:0000316",  # genetic interaction evidence (IGI)
    "ECO:0000270",  # expression pattern evidence (IEP)
} | HIGH_THROUGHPUT_CODES
YAML_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
YAML_DUMPER = getattr(yaml, "CSafeDumper", yaml.SafeDumper)


@dataclass
class GeneAnnotation:
    """What the annotation sources say about one model gene."""

    accessions: list[str] = field(default_factory=list)
    symbol: str = ""
    rheas: dict[str, set[str]] = field(default_factory=dict)
    ecs: dict[str, set[str]] = field(default_factory=dict)
    # Chemicals the source states for its activities (only for the views in
    # PARTICIPANT_VIEWS).
    participants: dict[str, set[Participants]] = field(default_factory=dict)
    review: str | None = None
    # Complete EC numbers from UniProt, for the EC-string comparison. They are
    # read whether or not ``uniprot`` is one of the sources.
    uniprot_ec: set[str] = field(default_factory=set)


# ---------------------------------------------------------------------------
# UniProt and GOA tables


@dataclass
class UniProtEntry:
    """One row of a UniProt table: accession, primary symbol, gene ids, EC numbers and Rhea ids."""

    accession: str
    symbol: str
    gene_ids: list[str]
    ec: set[str]
    rhea: set[str]


def uniprot_gene_ids(row: dict[str, str]) -> list[str]:
    """Gene identifiers in a UniProt TSV row, as prefixed keys.

    Ordered locus names become ``OLN:``, ORF names ``ORF:``, NCBI gene ids
    ``NCBIGene:`` and FlyBase genes ``FlyBase:``.

    >>> uniprot_gene_ids({"Gene Names (ordered locus)": "b4599 JW1527.1",
    ...                   "GeneID": "45138670;5061497;"})
    ['OLN:b4599', 'OLN:JW1527.1', 'NCBIGene:45138670', 'NCBIGene:5061497']
    >>> uniprot_gene_ids({"Gene Names (ordered locus)": "YPR080W; YBR118W"})
    ['OLN:YPR080W', 'OLN:YBR118W']
    >>> uniprot_gene_ids({"Gene Names (ORF)": "SPAC1F5.04c; SPAC1F5.05"})
    ['ORF:SPAC1F5.04c', 'ORF:SPAC1F5.05']
    >>> uniprot_gene_ids({"FlyBase": "FBgn0260987;"})
    ['FlyBase:FBgn0260987']
    """
    out = []
    # an entry for several genes separates their names with "; "
    for column, prefix in (
        ("Gene Names (ordered locus)", "OLN"),
        ("Gene Names (ORF)", "ORF"),
    ):
        names = row.get(column, "").replace(";", " ").split()
        out += [f"{prefix}:{k}" for k in names]
    if "GeneID" in row:
        out += [f"NCBIGene:{g}" for g in row["GeneID"].split(";") if g]
    if "FlyBase" in row:
        out += [f"FlyBase:{f.strip()}" for f in row["FlyBase"].split(";") if f.strip()]
    return out


def read_uniprot(path: Path) -> list[UniProtEntry]:
    """Read a UniProt TSV table into entries."""
    with path.open() as fh:
        return [
            UniProtEntry(
                accession=row["Entry"],
                symbol=row["Gene Names (primary)"],
                gene_ids=uniprot_gene_ids(row),
                ec={e.strip() for e in row["EC number"].split(";") if e.strip()},
                rhea=set(row["Rhea ID"].split()),
            )
            for row in csv.DictReader(fh, delimiter="\t")
        ]


def flybase_uniprot(cache: Cache) -> dict[str, set[str]]:
    """UniProt accession -> FlyBase genes, from FlyBase's own accession table."""
    path = fetch.fetch_flybase(cache, "fbgn_NAseq_Uniprot")
    out: dict[str, set[str]] = defaultdict(set)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(cols) < 6 or cols[1] != "Dmel":
                continue
            if cols[5]:
                out[cols[5]].add(f"FlyBase:{cols[2]}")
    return out


def uniprot_entries(cache: Cache, taxon: int) -> list[UniProtEntry]:
    """The organism's UniProt entries, with every gene identifier models use.

    For the fly, FlyBase's UniProt table adds the genes that UniProt's own
    FlyBase cross-reference lacks.
    """
    entries = read_uniprot(fetch.fetch_uniprot(cache, taxon))
    if taxon == 7227:
        extra = flybase_uniprot(cache)
        for e in entries:
            e.gene_ids += sorted(extra.get(e.accession, set()) - set(e.gene_ids))
    return entries


def derived_from_uniprot(reference: str, with_from: str) -> bool:
    """Whether a GO annotation rests only on UniProt's own annotations.

    A merged row (GO_REF:0000120) does when every source it names carries one
    of the prefixes in :data:`UNIPROT_OWN_SOURCES`.

    >>> derived_from_uniprot("GO_REF:0000003", "EC:4.2.3.1")
    True
    >>> derived_from_uniprot("GO_REF:0000120", "RHEA:24902|EC:3.1.4.52")
    True
    >>> derived_from_uniprot("GO_REF:0000120", "ARBA:ARBA00087628|RHEA:10840|EC:4.2.3.1")
    False
    >>> derived_from_uniprot("GO_REF:0000120", "UniProtKB-SubCell:SL-0086")
    True
    >>> derived_from_uniprot("GO_REF:0000120", "UniProtKB-SubCell:SL-0086|ensembl:ENSP00000354587")
    False
    >>> derived_from_uniprot("GO_REF:0000044", "UniProtKB-SubCell:SL-0086")
    True
    >>> derived_from_uniprot("PMID:6316258", "")
    False
    """
    if reference == MERGED_GO_REF and with_from:
        sources = re.split(r"[|,]", with_from)
        return all(s.startswith(UNIPROT_OWN_SOURCES) for s in sources)
    return reference in DERIVED_GO_REFS


@dataclass
class GoaRow:
    """One positive GOA annotation row."""

    accession: str
    qualifier: str
    term: str
    evidence: str
    reference: str
    with_from: str = ""

    @property
    def derived(self) -> bool:
        """Whether the row rests only on UniProt's own EC or Rhea annotations."""
        return derived_from_uniprot(self.reference, self.with_from)


def read_goa(path: Path) -> list[GoaRow]:
    """Positive GOA rows (NOT rows dropped), isoforms folded to the accession."""
    out = []
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["QUALIFIER"].startswith("NOT"):
                continue
            out.append(
                GoaRow(
                    accession=row["GENE PRODUCT ID"].split(":")[-1].split("-")[0],
                    qualifier=row["QUALIFIER"],
                    term=row["GO TERM"],
                    evidence=row.get("GO EVIDENCE CODE") or row.get("ECO ID") or "",
                    reference=row["REFERENCE"],
                    with_from=row.get("WITH/FROM") or "",
                )
            )
    return out


def goa_terms(rows: Iterable[GoaRow]) -> dict[str, dict[str, set[str]]]:
    """accession -> {"go": terms, "go_independent": terms}."""
    out: dict[str, dict[str, set[str]]] = defaultdict(
        lambda: {"go": set(), "go_independent": set()}
    )
    for r in rows:
        out[r.accession]["go"].add(r.term)
        if not r.derived:
            out[r.accession]["go_independent"].add(r.term)
    return out


def annotations_from_tables(
    gene_keys: dict[str, list[str]], cache: Cache, taxon: int, rhea: RheaIndex
) -> dict[str, GeneAnnotation]:
    """The ``uniprot``, ``go`` and ``go_independent`` sources from the raw tables."""
    by_key: dict[str, list[UniProtEntry]] = defaultdict(list)
    for e in uniprot_entries(cache, taxon):
        for k in e.gene_ids:
            by_key[k].append(e)
    goa = goa_terms(read_goa(fetch.fetch_goa(cache, taxon)))
    out = {}
    for gene, keys in gene_keys.items():
        recs = [e for k in keys for e in by_key.get(k, [])]
        ann = GeneAnnotation()
        ann.accessions = sorted(e.accession for e in recs)
        ann.symbol = ";".join(sorted({e.symbol for e in recs if e.symbol}))
        ann.uniprot_ec = ec_full(x for e in recs for x in e.ec)
        ann.ecs["uniprot"] = ann.uniprot_ec
        ann.rheas["uniprot"] = {rhea.norm_rhea(x) for e in recs for x in e.rhea}
        for src in ("go", "go_independent"):
            terms = {t for a in ann.accessions for t in goa.get(a, {}).get(src, set())}
            ann.rheas[src] = rhea.go_reactions(terms)
        out[gene] = ann
    return out


# ---------------------------------------------------------------------------
# AI Gene Review assessments

# Review actions that keep a term, and statuses that reject a statement.
KEPT_ACTIONS = {"ACCEPT", "KEEP_AS_NON_CORE", "TOO_GENERAL", "NEW"}
REJECTED_STATUSES = {"REMOVED", "OVER_ANNOTATED"}


def review_terms(doc: dict[str, Any]) -> set[str]:
    """GO terms an AI Gene Review asserts for the gene.

    >>> sorted(review_terms({"existing_annotations": [
    ...   {"term": {"id": "GO:1"}, "review": {"action": "ACCEPT"}},
    ...   {"term": {"id": "GO:2"}, "review": {"action": "REMOVE"}},
    ...   {"term": {"id": "GO:3"}, "review": {"action": "MODIFY",
    ...        "proposed_replacement_terms": [{"id": "GO:4"}]}},
    ...   {"term": {"id": "GO:5"}, "negated": True, "review": {"action": "ACCEPT"}}],
    ...  "core_functions": [{"molecular_function": {"id": "GO:6"}},
    ...                     {"contributes_to_molecular_function": {"id": "GO:7"}}]}))
    ['GO:1', 'GO:4', 'GO:6', 'GO:7']

    A subunit that contributes to a complex's activity without enabling it on
    its own (``contributes_to_molecular_function``) is credited with the
    activity, as a model's ``and`` rule credits every subunit with the
    complex's reaction.
    """
    terms: set[str] = set()
    for row in doc.get("existing_annotations") or []:
        if row.get("negated"):
            continue
        rev = row.get("review") or {}
        action = rev.get("action")
        tid = (row.get("term") or {}).get("id")
        if action in KEPT_ACTIONS:
            if tid:
                terms.add(tid)
        elif action == "MODIFY":
            for t in rev.get("proposed_replacement_terms") or []:
                if t.get("id"):
                    terms.add(t["id"])
    for cf in doc.get("core_functions") or []:
        for slot in ("molecular_function", "contributes_to_molecular_function"):
            mf = cf.get(slot) or {}
            if mf.get("id"):
                terms.add(mf["id"])
    return terms


def index_reviews(genes_dir: Path) -> dict[str, Path]:
    """UniProt accession -> review file, read from each review's ``id:`` line."""
    index = {}
    for path in sorted(genes_dir.glob("*/*-ai-review.yaml")):
        with path.open() as fh:
            for line in fh:
                if line.startswith("id:"):
                    index[line.split(":", 1)[1].strip().strip("'\"")] = path
                    break
    return index


def add_reviews(
    ann: dict[str, GeneAnnotation], reviews_dir: Path, rhea: RheaIndex
) -> None:
    """Add the ``aigr`` source to genes that have an AI Gene Review.

    ``reviews_dir`` is the organism folder of an ai-gene-review ``genes/``
    directory (``genes/ECOLI``); review paths are recorded relative to the
    repository root, the parent of ``genes/``.
    """
    reviews = index_reviews(reviews_dir)
    root = reviews_dir.parent.parent
    for a in ann.values():
        paths = [reviews[x] for x in a.accessions if x in reviews]
        if not paths:
            continue
        a.review = str(paths[0].relative_to(root))
        terms: set[str] = set()
        for p in paths:
            with p.open() as fh:
                terms |= review_terms(yaml.load(fh, Loader=YAML_LOADER) or {})
        a.rheas["aigr"] = rhea.go_reactions(terms)


# ---------------------------------------------------------------------------
# GeneFunctionSet records


def load_gene_function_set(path: Path) -> GeneFunctionSet:
    """Read and validate a GeneFunctionSet from YAML or JSON with linkml-runtime.

    YAML is parsed with libyaml first (the generic loader is slow on organism-
    sized files); the parsed document is then validated and instantiated by
    linkml-runtime's loader against the generated data model.
    """
    if path.suffix == ".json":
        return json_loader.load(str(path), GeneFunctionSet)
    with path.open() as fh:
        doc = yaml.load(fh, Loader=YAML_LOADER)
    return yaml_loader.load(doc, GeneFunctionSet)


def _sources(act: Activity) -> set[str]:
    return {str(s.source) for s in act.support or []}


def review_keeps(act: Activity) -> bool:
    """Whether a review asserts the activity.

    This is :func:`review_terms` for a record: an activity with a rejected
    status is out, and so is one whose review action is not a kept one. A
    core function has the action CORE_FUNCTION, or none. MODIFY marks both a
    replaced term and its replacement, which only the status tells apart.
    """
    if str(act.status) in REJECTED_STATUSES:
        return False
    kept = {*KEPT_ACTIONS, "MODIFY", "CORE_FUNCTION", None}
    return any(
        str(s.source) == "AIGR_REVIEW" and s.review_action in kept
        for s in act.support or []
    )


VIEWS: dict[str, Callable[[Activity], bool]] = {
    "uniprot": lambda a: "UNIPROT_CATALYTIC_ACTIVITY" in _sources(a),
    "go": lambda a: "GOA" in _sources(a),
    "go_independent": lambda a: any(
        str(s.source) == "GOA" and not s.derived_from_uniprot for s in a.support or []
    ),
    "go_experimental": lambda a: any(
        str(s.source) == "GOA" and str(s.evidence_code) in EXPERIMENTAL_CODES
        for s in a.support or []
    ),
    "go_electronic": lambda a: any(
        str(s.source) == "GOA" and str(s.evidence_code) == "IEA"
        for s in a.support or []
    ),
    "gocam": lambda a: "GOCAM" in _sources(a),
    "aigr": review_keeps,
    "reconciled": lambda a: str(a.status) in ("ASSERTED", "NON_CORE"),
    # Every source (UniProt, GO, GO-CAM, reviews), less what a review rejected:
    # the best available statement of each gene's function.
    "annotations": lambda a: str(a.status) not in ("REMOVED", "OVER_ANNOTATED"),
}

# Views whose activities' stated participants are compared with model
# reactions. Only GO-CAM states participants (has_input, has_output).
PARTICIPANT_VIEWS = {"gocam"}


def activity_participants(act: Activity) -> list[Participants]:
    """The chemicals an activity states, one set per source activity.

    An exported activity can merge several source activities with the same GO
    term (one GO-CAM activity per reaction a curator modelled); each
    participant's ``record`` names the one it came from, and each record gives
    its own set, so chemicals of different reactions are never pooled.
    Participants without a record form one set.

    They are used whether or not the activity has Rhea reactions: those come
    from its GO term, and may be a reaction that cannot be compared (one with a
    tRNA or a protein) or that differs from the model's in a cofactor, while
    the stated chemicals still can. Participants without a role cannot be
    placed on a side and are left out.

    >>> from gemgo.datamodel.gene_function import Participant
    >>> act = Activity(participants=[
    ...     Participant(chemical="CHEBI:57292", role="INPUT"),
    ...     Participant(chemical="CHEBI:30031", role="OUTPUT"),
    ...     Participant(chemical="CHEBI:1", role="UNSPECIFIED")])
    >>> for p in activity_participants(act):
    ...     print(p.label())
    CHEBI:57292 -> CHEBI:30031
    >>> ndk = Activity(participants=[
    ...     Participant(chemical="CHEBI:UDP", role="INPUT", record="m/a1"),
    ...     Participant(chemical="CHEBI:UTP", role="OUTPUT", record="m/a1"),
    ...     Participant(chemical="CHEBI:CDP", role="INPUT", record="m/a2"),
    ...     Participant(chemical="CHEBI:CTP", role="OUTPUT", record="m/a2")])
    >>> for label in sorted(p.label() for p in activity_participants(ndk)):
    ...     print(label)
    CHEBI:CDP -> CHEBI:CTP
    CHEBI:UDP -> CHEBI:UTP
    >>> activity_participants(Activity(reactions=["RHEA:10096"]))
    []
    """
    groups: dict[str | None, list[Any]] = {}
    for p in act.participants or []:
        groups.setdefault(p.record, []).append(p)

    def role(parts: list[Any], r: str) -> frozenset[str]:
        return frozenset(p.chemical for p in parts if str(p.role) == r)

    return [
        Participants(role(parts, "INPUT"), role(parts, "OUTPUT"))
        for _, parts in sorted(groups.items(), key=lambda kv: kv[0] or "")
    ]


def reviewed(gene: GeneFunction) -> bool:
    """Whether an AI Gene Review contributed to the record.

    The record's ``reviewed`` flag decides when it is set; otherwise a
    ``review`` path or any AIGR_REVIEW support counts.
    """
    if gene.reviewed is not None:
        return gene.reviewed
    supports = [s for a in gene.activities or [] for s in a.support or []]
    supports += [s for loc in gene.locations or [] for s in loc.support or []]
    return bool(gene.review) or any(str(s.source) == "AIGR_REVIEW" for s in supports)


def view_activities(gene: GeneFunction, view: str) -> list[Activity]:
    """The gene's activities that a source view selects."""
    keep = VIEWS[view]
    return [a for a in gene.activities or [] if keep(a)]


def unknown_reactions(gfs: GeneFunctionSet, rhea: RheaIndex) -> set[str]:
    """Activity reaction ids that are not in Rhea's reaction tables.

    A Rhea compound id (``RHEA-COMP:9537``) written as ``RHEA:9537`` shows up here.
    """
    ids = {
        x
        for g in gfs.genes or []
        for a in g.activities or []
        for x in a.reactions or []
    }
    return {x for x in ids if x.replace("RHEA:", "").strip() not in rhea.master}


def join_records(
    gfs: GeneFunctionSet, gene_keys: dict[str, list[str]]
) -> dict[str, list[GeneFunction]]:
    """Model gene -> every record that lists one of the gene's keys in ``gene_ids``."""
    by_key: dict[str, list[GeneFunction]] = defaultdict(list)
    for g in gfs.genes or []:
        for k in dict.fromkeys(g.gene_ids or []):
            by_key[k].append(g)
    return {
        gene: list({id(r): r for k in keys for r in by_key.get(k, [])}.values())
        for gene, keys in gene_keys.items()
    }


def activity_ecs(acts: Iterable[Activity]) -> set[str]:
    """The complete EC numbers of some activities, without the ``EC:`` prefix."""
    return ec_full(e.removeprefix("EC:") for a in acts for e in a.ec_numbers or [])


def annotations_from_set(
    gfs: GeneFunctionSet,
    gene_keys: dict[str, list[str]],
    views: Iterable[str],
    rhea: RheaIndex,
) -> dict[str, GeneAnnotation]:
    """One annotation per model gene, from the records its keys join to.

    A model gene takes every record that lists one of its keys in
    ``gene_ids``. For each view, its reactions are the union of the Rhea
    reactions of the selected activities, and its EC numbers the union of
    their complete EC numbers.
    """
    joined = join_records(gfs, gene_keys)
    views = list(views)
    unknown = unknown_reactions(gfs, rhea)
    if unknown:
        print(
            f"warning: {len(unknown)} reaction ids are not Rhea reactions "
            f"(e.g. {', '.join(sorted(unknown)[:5])})",
            file=sys.stderr,
        )
    out = {}
    for gene, recs in joined.items():
        ann = GeneAnnotation()
        ann.accessions = sorted(r.id.split(":", 1)[-1] for r in recs)
        ann.symbol = ";".join(sorted({r.symbol for r in recs if r.symbol}))
        reviews = sorted(r.review for r in recs if r.review)
        ann.review = reviews[0] if reviews else None
        ann.uniprot_ec = activity_ecs(
            a for r in recs for a in view_activities(r, "uniprot")
        )
        for v in views:
            if v == "aigr" and not any(reviewed(r) for r in recs):
                # as with review files: only reviewed genes carry the source
                continue
            acts = [a for r in recs for a in view_activities(r, v)]
            ann.rheas[v] = {rhea.norm_rhea(x) for a in acts for x in a.reactions or []}
            ann.ecs[v] = activity_ecs(acts)
            if v in PARTICIPANT_VIEWS:
                ann.participants[v] = {
                    p for a in acts for p in activity_participants(a)
                }
        out[gene] = ann
    return out


# ---------------------------------------------------------------------------
# Fallback builder

QUALIFIERS = {"enables": "ENABLES", "contributes_to": "CONTRIBUTES_TO"}
# GOA cellular-component qualifiers as Location qualifiers. Consumers decide
# whether to use COLOCALIZES_WITH (the compartment comparison does not).
LOCATION_QUALIFIERS = {
    "located_in": "LOCATED_IN",
    "part_of": "PART_OF",
    "is_active_in": "IS_ACTIVE_IN",
    "colocalizes_with": "COLOCALIZES_WITH",
}


def _term(term: str, go: GoGraph | None) -> dict[str, str]:
    label = go.label(term) if go else None
    return {"id": term, **({"label": label} if label else {})}


def _goa_support(r: GoaRow) -> dict[str, Any]:
    return {
        "source": "GOA",
        "evidence_code": r.evidence,
        "reference": r.reference,
        "derived_from_uniprot": r.derived,
    }


def build_gene(
    entry: UniProtEntry,
    mf: list[GoaRow],
    cc: list[GoaRow],
    rhea: RheaIndex,
    go: GoGraph | None = None,
) -> dict[str, Any]:
    """One GeneFunction record from a UniProt entry and its GOA rows.

    One activity per UniProt Rhea reaction (with the entry's EC numbers that
    Rhea gives for it), one per remaining UniProt EC number, and one per GOA
    molecular function term and qualifier; GOA cellular component rows
    become locations, one per term and qualifier. EC numbers are written as
    ``EC:`` CURIEs. The record is marked ``reviewed: false``.
    """
    acts: list[dict[str, Any]] = []
    uniprot_support = {
        "source": "UNIPROT_CATALYTIC_ACTIVITY",
        "record": f"UniProtKB:{entry.accession}",
    }
    placed: set[str] = set()
    for rid in sorted({rhea.norm_rhea(x) for x in entry.rhea}, key=int):
        ecs = sorted(entry.ec & rhea.rhea_ec.get(rid, set()))
        placed |= set(ecs)
        acts.append(
            {
                "reactions": [f"RHEA:{rid}"],
                **({"ec_numbers": [f"EC:{e}" for e in ecs]} if ecs else {}),
                "qualifier": "ENABLES",
                "status": "UNREVIEWED",
                "support": [uniprot_support],
            }
        )
    for ec in sorted(entry.ec - placed):
        acts.append(
            {
                "ec_numbers": [f"EC:{ec}"],
                "qualifier": "ENABLES",
                "status": "UNREVIEWED",
                "support": [uniprot_support],
            }
        )
    by_term: dict[tuple[str, str], list[GoaRow]] = defaultdict(list)
    for r in mf:
        by_term[(r.term, QUALIFIERS.get(r.qualifier, "ENABLES"))].append(r)
    for (term, qualifier), rows in sorted(by_term.items()):
        reactions = sorted(rhea.go_reactions([term]), key=int)
        acts.append(
            {
                "molecular_function": _term(term, go),
                **(
                    {"reactions": [f"RHEA:{x}" for x in reactions]} if reactions else {}
                ),
                "qualifier": qualifier,
                "status": "UNREVIEWED",
                "support": [_goa_support(r) for r in rows],
            }
        )
    locs: dict[tuple[str, str], list[GoaRow]] = defaultdict(list)
    for r in cc:
        if r.qualifier in LOCATION_QUALIFIERS:
            locs[(r.term, LOCATION_QUALIFIERS[r.qualifier])].append(r)
    gene: dict[str, Any] = {"id": f"UniProtKB:{entry.accession}", "reviewed": False}
    if entry.symbol:
        gene["symbol"] = entry.symbol
    if entry.gene_ids:
        gene["gene_ids"] = list(dict.fromkeys(entry.gene_ids))
    if acts:
        gene["activities"] = acts
    if locs:
        gene["locations"] = [
            {
                "term": _term(t, go),
                "qualifier": qualifier,
                "status": "UNREVIEWED",
                "support": [_goa_support(r) for r in rows],
            }
            for (t, qualifier), rows in sorted(locs.items())
        ]
    return gene


def source_record(path: Path) -> dict[str, Any]:
    """A SourceRecord for a cached input file, from its provenance sidecar."""
    side = fetch.sidecar(path)
    meta = yaml.safe_load(side.read_text()) if side.exists() else {}
    rec: dict[str, Any] = {"name": path.name}
    if meta.get("url"):
        rec["url"] = meta["url"]
    headers = meta.get("headers") or {}
    version = headers.get("X-UniProt-Release") or headers.get("Last-Modified")
    if version:
        rec["version"] = str(version)
    retrieved = str(meta.get("retrieved", ""))
    if retrieved[:4].isdigit():
        rec["retrieved"] = retrieved[:10]
    if meta.get("sha256"):
        rec["sha256"] = meta["sha256"]
    return rec


def build_gene_function_set(
    cache: Cache, taxon: int, rhea: RheaIndex, go: GoGraph | None = None
) -> dict[str, Any]:
    """A GeneFunctionSet (as a plain document) from cached UniProt and GOA tables."""
    entries = uniprot_entries(cache, taxon)
    mf_path = fetch.fetch_goa(cache, taxon, "molecular_function")
    cc_path = fetch.fetch_goa(cache, taxon, "cellular_component")
    mf: dict[str, list[GoaRow]] = defaultdict(list)
    for r in read_goa(mf_path):
        mf[r.accession].append(r)
    cc: dict[str, list[GoaRow]] = defaultdict(list)
    for r in read_goa(cc_path):
        cc[r.accession].append(r)
    inputs = [fetch.fetch_uniprot(cache, taxon), mf_path, cc_path]
    inputs += [
        cache.path(f"{t}.tsv") for t in ("rhea-directions", "rhea2go", "rhea2ec")
    ]
    if go is not None:
        inputs.append(fetch.fetch_go_basic(cache))
    return {
        "taxon": {"id": f"NCBITaxon:{taxon}"},
        "generated_by": f"gemgo {__version__} build-genefunctions",
        "generated_on": date.today().isoformat(),
        "sources": [source_record(p) for p in inputs],
        "genes": [
            build_gene(e, mf.get(e.accession, []), cc.get(e.accession, []), rhea, go)
            for e in entries
        ],
    }


def write_document(doc: dict[str, Any], path: Path) -> None:
    """Write a document as JSON or YAML, by the file's extension."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        if path.suffix == ".json":
            json.dump(doc, fh, indent=1)
        else:
            yaml.dump(doc, fh, Dumper=YAML_DUMPER, sort_keys=False, width=100)
