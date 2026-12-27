"""Chemistry reference: Rhea, MetaNetX and ChEBI.

:class:`RheaIndex` holds the Rhea tables (master ids, rhea2go, rhea2ec and the
is_a hierarchy). :class:`Reference` adds MetaNetX compounds and reactions and
ChEBI, and decides how two compounds relate (:meth:`Reference.relation`) and
whether two reactions are the same chemistry (:meth:`Reference.chem_match`).

What a model adds for its own compounds (ChEBI ids, formulas, MetaNetX ids)
goes into a per-model layer that :meth:`Reference.start_model` discards, so
results do not depend on the order in which models are aligned.
"""

from __future__ import annotations

import csv
import gzip
import re
from collections import ChainMap, Counter, defaultdict
from collections.abc import Callable, Iterable, MutableMapping, Sequence
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from pathlib import Path
from typing import Any

import yaml

from gemgo import fetch
from gemgo.fetch import Cache

# Compounds ignored altogether (H+, water) and compounds treated as currency
# metabolites when scoring partial chemical overlap. ChEBI ids, mapped to
# MetaNetX at load time.
IGNORED_CHEBI = {"15378", "15377"}
CURRENCY_CHEBI = {
    "30616",  # ATP
    "456216",  # ADP
    "456215",  # AMP
    "33019",  # diphosphate
    "43474",  # phosphate
    "57540",  # NAD+
    "57945",  # NADH
    "58349",  # NADP+
    "57783",  # NADPH
    "16526",  # CO2
    "57287",  # CoA
    "15379",  # O2
    "28938",  # NH4+
    "16240",  # H2O2
    "17544",  # hydrogencarbonate
}

# Compound relations, strongest first.
RELATIONS = ["SAME", "ISOMER", "CLASS", "FORMULA", "UNRESOLVED"]
# ChEBI links treated as "same compound": conjugate acid/base and tautomer.
CHEBI_LATERAL = {"RO:0018033", "RO:0018034", "RO:0018036"}

# How model compounds were resolved (``Reference.resolve_compound``). Every
# route is reported, including those no compound took: a model whose compounds
# all resolve through MetaNetX or carry a formula has no reaction that can be
# UNMAPPED.
RESOLUTIONS = [
    "xref",
    "name",
    "xref_without_structure",
    "xref_without_structure_with_formula",
    "model_only",
    "model_only_with_formula",
]


# ---------------------------------------------------------------------------
# Parsing helpers


def parse_mnx_equation(eq: str) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """Parse a MetaNetX equation into (compound, compartment) pairs per side.

    >>> parse_mnx_equation("1 chebi:30616@rheaC:comp + 2 chebi:15378@rheaC:in <?> 1 chebi:15378@rheaC:out")
    ([('chebi:30616', 'comp'), ('chebi:15378', 'in')], [('chebi:15378', 'out')])
    >>> parse_mnx_equation(" = ")
    ([], [])
    """
    parts = re.split(r"\s(?:<\?>|-->|<--|<=>|=)\s", f" {eq} ", maxsplit=1)
    sides: list[list[tuple[str, str]]] = []
    for side in parts:
        items = []
        for term in side.split(" + "):
            term = term.strip()
            if not term:
                continue
            species = term.split()[-1]
            cpd, _, comp = species.partition("@")
            items.append((cpd, comp.split(":")[-1]))
        sides.append(items)
    while len(sides) < 2:
        sides.append([])
    return sides[0], sides[1]


def ec_full(ecs: Iterable[str]) -> set[str]:
    """Keep complete four-part EC numbers.

    >>> sorted(ec_full(["1.1.1.1", "2.7.1.-", " 3.5.1.9 "]))
    ['1.1.1.1', '3.5.1.9']
    """
    return {e.strip() for e in ecs if re.fullmatch(r"\d+\.\d+\.\d+\.\d+", e.strip())}


def norm_name(name: str) -> str:
    """Normalise a compound name for exact lookup.

    >>> norm_name("D-glyceraldehyde-3-phosphate") == norm_name("D-glyceraldehyde 3-phosphate")
    True
    """
    return re.sub(r"[^a-z0-9]", "", name.lower())


def neutral_formula(formula: str, charge: str) -> str | None:
    """Formula with hydrogens adjusted to charge 0, so protonation states compare equal.

    The elements are written in Hill order, whatever the order in
    ``formula``: C, H, then the rest alphabetically when there is carbon, and
    every element alphabetically, H included, when there is none.

    >>> neutral_formula("C5H9O8P", "-2")
    'C5H11O8P'
    >>> neutral_formula("C5H11O8P", "0")
    'C5H11O8P'
    >>> neutral_formula("C2O4", "-2"), neutral_formula("C2H2O4", "0")
    ('C2H2O4', 'C2H2O4')
    >>> neutral_formula("O4S", "-2"), neutral_formula("HCl", "0")
    ('H2O4S', 'ClH')
    >>> neutral_formula("", "0") is None
    True
    >>> neutral_formula("C2H4O2", "x") is None
    True
    """
    if not formula or not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", formula):
        return None
    if not re.fullmatch(r"\s*[+-]?\d+\s*", charge or "0"):
        return None
    q = int(charge or 0)
    counts: Counter[str] = Counter()
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        counts[el] += int(n) if n else 1
    counts["H"] -= q
    if counts["C"] > 0:
        order = sorted(counts, key=lambda el: (el != "C", el != "H", el))
    else:
        order = sorted(counts)
    return "".join(
        f"{el}{counts[el] if counts[el] != 1 else ''}" for el in order if counts[el] > 0
    )


@lru_cache(maxsize=1)
def same_compound() -> dict[str, frozenset[str]]:
    """Curated forms of one compound that MetaNetX does not link, by compound.

    From ``data/same_compound.yaml``.

    >>> "MNXM1107898" in same_compound()["MNXM89629"]
    True
    """
    text = resources.files("gemgo").joinpath("data/same_compound.yaml").read_text()
    out: dict[str, frozenset[str]] = {}
    for group in yaml.safe_load(text)["groups"]:
        members = frozenset(group["compounds"])
        for m in members:
            out[m] = members
    return out


def closure_both_ways(parents: dict[str, set[str]]) -> dict[str, set[str]]:
    """Every ancestor and every descendant of each node.

    >>> c = closure_both_ways({"a": {"b"}, "b": {"c"}})
    >>> sorted(c["a"]), sorted(c["c"])
    (['b', 'c'], ['a', 'b'])
    """
    related: dict[str, set[str]] = defaultdict(set)
    for child in list(parents):
        stack, seen = list(parents[child]), set()
        while stack:
            p = stack.pop()
            if p in seen:
                continue
            seen.add(p)
            stack.extend(parents.get(p, ()))
        for p in seen:
            related[child].add(p)
            related[p].add(child)
    return related


# ---------------------------------------------------------------------------
# Signatures and side pairing


@dataclass
class Signature:
    """Compounds of a reaction with compartments removed."""

    left: frozenset[str]
    right: frozenset[str]
    transported: frozenset[str]
    complete: bool

    def key(self) -> tuple[frozenset[str], frozenset[str], frozenset[str]]:
        """A key independent of direction: the two sides sorted, then the
        transported compounds, so that A = B and B = A share it.

        >>> f = frozenset
        >>> Signature(f("a"), f("b"), f(), True).key() == Signature(f("b"), f("a"), f(), True).key()
        True
        """
        a, b = sorted([self.left, self.right], key=lambda s: sorted(s))
        return (a, b, self.transported)

    def compounds(self) -> frozenset[str]:
        """Every compound of the reaction."""
        return self.left | self.right | self.transported


@dataclass(frozen=True)
class Participants:
    """The chemicals a source states for an activity, as ChEBI CURIEs.

    GO-CAM states them with has_input and has_output. A chemical that is both
    an input and an output is transported.

    >>> Participants(frozenset({"CHEBI:2", "CHEBI:1"}), frozenset({"CHEBI:3"})).label()
    'CHEBI:1 + CHEBI:2 -> CHEBI:3'
    """

    inputs: frozenset[str]
    outputs: frozenset[str]

    def label(self) -> str:
        """The participants as an equation, inputs first."""
        return " -> ".join(
            " + ".join(sorted(side)) for side in (self.inputs, self.outputs)
        )


def make_signature(
    left: Sequence[tuple[str | None, str]],
    right: Sequence[tuple[str | None, str]],
    ignored: set[str],
) -> Signature:
    """Build a compartment-free signature from mapped (compound, compartment) pairs.

    A compound present on both sides in different compartments is transported.

    >>> s = make_signature([("A", "out"), ("ATP", "in")], [("A", "in"), ("ADP", "in")], set())
    >>> sorted(s.transported), sorted(s.left), sorted(s.right)
    (['A'], ['ATP'], ['ADP'])
    """
    complete = all(c is not None for c, _ in [*left, *right])
    lc = {c: comp for c, comp in left if c and c not in ignored}
    rc = {c: comp for c, comp in right if c and c not in ignored}
    transported = frozenset(c for c in lc if c in rc and lc[c] != rc[c])
    both = set(lc) & set(rc)
    return Signature(
        frozenset(set(lc) - both),
        frozenset(set(rc) - both),
        transported,
        complete,
    )


def pair_sides(
    xs: Iterable[str],
    ys: Iterable[str],
    relation: Callable[[str, str], str | None],
    cover: bool = False,
) -> set[str] | None:
    """Pair the compounds of two reaction sides one to one.

    Compounds on one side that are forms of each other (SAME or ISOMER: anomers,
    protonation states) are grouped first, because coefficients are not kept: a
    trehalase writes "2 glucose" where Rhea writes alpha- plus beta-D-glucose.
    The groups must then pair one to one. Returns the relations used by such a
    pairing, preferring the strongest relations, or None. Two different
    specific compounds can therefore never both pair with one generic compound.

    >>> def rel(a, b):
    ...     if a == b:
    ...         return "SAME"
    ...     if a == "glc" and b in ("a-glc", "b-glc") or b == "glc" and a in ("a-glc", "b-glc"):
    ...         return "ISOMER"
    ...     return "CLASS" if b == "lipid" else None
    >>> sorted(pair_sides({"A", "PA16"}, {"A", "lipid"}, rel))
    ['CLASS', 'SAME']
    >>> pair_sides({"PA16", "PA18"}, {"lipid"}, rel) is None
    True
    >>> pair_sides({"PA16", "PA18"}, {"lipid", "B"}, rel) is None
    True
    >>> sorted(pair_sides({"glc"}, {"a-glc", "b-glc"}, rel))
    ['ISOMER']

    With ``cover``, ``xs`` is a partial list: each of its groups must pair
    with a different group of ``ys``, and ``ys`` may have more.

    >>> sorted(pair_sides({"A"}, {"A", "B"}, rel, cover=True))
    ['SAME']
    >>> pair_sides({"A", "B"}, {"A"}, rel, cover=True) is None
    True
    >>> pair_sides({"PA16", "PA18"}, {"lipid", "B"}, rel, cover=True) is None
    True
    """

    forms = ("SAME", "ISOMER")

    def groups(items: Iterable[str], other: Iterable[str]) -> list[list[str]]:
        # Two compounds are one group if they are forms of each other, or both
        # forms of one compound on the other side (alpha- and beta-glucose
        # against glucose).
        other = list(other)

        def together(a: str, b: str) -> bool:
            return relation(a, b) in forms or any(
                relation(a, o) in forms and relation(b, o) in forms for o in other
            )

        out: list[list[str]] = []
        for x in sorted(items):
            for g in out:
                if any(together(x, y) for y in g):
                    g.append(x)
                    break
            else:
                out.append([x])
        return out

    xs, ys = list(xs), list(ys)
    gx, gy = groups(xs, ys), groups(ys, xs)
    if len(gx) > len(gy) or (len(gx) < len(gy) and not cover):
        return None
    rels: dict[tuple[int, int], list[str]] = {
        (i, j): [r for r in (relation(x, y) for x in a for y in b) if r]
        for i, a in enumerate(gx)
        for j, b in enumerate(gy)
    }
    for limit in range(len(RELATIONS)):
        allowed = set(RELATIONS[: limit + 1])
        partner: dict[int, int] = {}  # group in ys -> group in xs
        if all(
            _augment(i, set(), allowed, partner, rels, len(gy)) for i in range(len(gx))
        ):
            return {
                min((r for r in rels[(i, j)] if r in allowed), key=RELATIONS.index)
                for j, i in partner.items()
            }
    return None


def _augment(
    i: int,
    seen: set[int],
    allowed: set[str],
    partner: dict[int, int],
    rels: dict[tuple[int, int], list[str]],
    n: int,
) -> bool:
    """One augmenting-path step of bipartite matching (Kuhn's algorithm)."""
    for j in range(n):
        if j not in seen and allowed & set(rels[(i, j)]):
            seen.add(j)
            if j not in partner or _augment(
                partner[j], seen, allowed, partner, rels, n
            ):
                partner[j] = i
                return True
    return False


def load_chebi(path: Path) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    """Read is_a parents and lateral (conjugate, tautomer) links from ChEBI OBO."""
    parents: dict[str, set[str]] = defaultdict(set)
    lateral: dict[str, set[str]] = defaultdict(set)
    cur = None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("[Term]"):
                cur = None
            elif line.startswith("id: CHEBI:"):
                cur = line[4:].strip()
            elif cur and line.startswith("is_a: CHEBI:"):
                parents[cur].add(line.split()[1])
            elif cur and line.startswith("relationship: "):
                rel, target = line.split()[1:3]
                if rel in CHEBI_LATERAL and target.startswith("CHEBI:"):
                    lateral[cur].add(target)
                    lateral[target].add(cur)
    return parents, lateral


# ---------------------------------------------------------------------------
# Rhea


class RheaIndex:
    """Rhea master ids, GO and EC mappings, and the is_a hierarchy."""

    def __init__(self, cache: Cache) -> None:
        self.master: dict[str, str] = {}
        with fetch.fetch_rhea(cache, "rhea-directions").open() as fh:
            next(fh)
            for line in fh:
                ids = line.split()
                for i in ids:
                    self.master[i] = ids[0]

        self.go2rhea: dict[str, set[str]] = defaultdict(set)
        with fetch.fetch_rhea(cache, "rhea2go").open() as fh:
            next(fh)
            for row in csv.reader(fh, delimiter="\t"):
                self.go2rhea[row[3]].add(row[2])

        self.rhea_ec: dict[str, set[str]] = defaultdict(set)
        with fetch.fetch_rhea(cache, "rhea2ec").open() as fh:
            next(fh)
            for row in csv.reader(fh, delimiter="\t"):
                self.rhea_ec[row[2]].add(row[3])

        parents: dict[str, set[str]] = defaultdict(set)
        with fetch.fetch_rhea(cache, "rhea-relationships").open() as fh:
            next(fh)
            for row in csv.reader(fh, delimiter="\t"):
                if row[1] == "is_a":
                    parents[self.norm_rhea(row[0])].add(self.norm_rhea(row[2]))
        self.rhea_related = closure_both_ways(parents)

    def norm_rhea(self, rid: str) -> str:
        """The master (undirected) Rhea id, without prefix."""
        rid = rid.replace("RHEA:", "").strip()
        return self.master.get(rid, rid)

    def go_reactions(self, terms: Iterable[str]) -> set[str]:
        """Master Rhea ids that rhea2go maps the GO terms to."""
        return {self.norm_rhea(x) for t in terms for x in self.go2rhea.get(t, ())}


# ---------------------------------------------------------------------------
# Reference


class Reference(RheaIndex):
    """MetaNetX, Rhea and ChEBI lookups shared by all models."""

    def __init__(self, cache: Cache) -> None:
        super().__init__(cache)
        self.cache = cache

        base_chem: dict[str, str] = {}
        with fetch.fetch_chem_xref_slim(cache).open() as fh:
            for line in fh:
                src, mnxm = line.rstrip("\n").split("\t")
                base_chem[src] = mnxm
        base_formula: dict[str, str] = {}
        with fetch.fetch_chem_prop_slim(cache).open() as fh:
            for line in fh:
                mnxm, formula, charge = (line.rstrip("\n").split("\t") + ["", ""])[:3]
                nf = neutral_formula(formula, charge)
                if nf:
                    base_formula[mnxm] = nf
        isom_parents: dict[str, set[str]] = defaultdict(set)
        with fetch.fetch_mnx(cache, "chem_isom").open() as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parent, child = line.split("\t")[:2]
                isom_parents[child].add(parent)
        # compound -> every isomeric ancestor and descendant (stereo/anomer variants)
        self.isom_related = closure_both_ways(isom_parents)
        base_chebi: dict[str, set[str]] = defaultdict(set)
        for src, mnxm in base_chem.items():
            if src.startswith("chebi:"):
                base_chebi[mnxm].add("CHEBI:" + src.split(":", 1)[1])
        # Cross-references, formulas and ChEBI ids from MetaNetX, plus a
        # per-model layer for what a model adds for its own compounds.
        self._base_chem = base_chem
        self._base_formula = base_formula
        self._base_chebi = dict(base_chebi)
        self.chebi_parents, self.chebi_lateral = load_chebi(fetch.fetch_chebi(cache))
        self._names: dict[str, set[str]] | None = None  # normalised name -> ChEBI ids
        self._eq: dict[str, frozenset[str]] = {}
        self._up: dict[str, frozenset[str]] = {}
        self.start_model()
        self.ignored = {self.chem[f"chebi:{c}"] for c in IGNORED_CHEBI}
        self.currency = {self.chem[f"chebi:{c}"] for c in CURRENCY_CHEBI}

        self.bigg_mnxr: dict[str, str] = {}
        self.rhea_mnxr: dict[str, str] = {}
        self.rhea_eq: dict[str, str] = {}
        self.mnxr_ids: set[str] = set()
        self.kegg_mnxr: dict[str, str] = {}
        with fetch.fetch_mnx(cache, "reac_xref").open() as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                src, mnxr = cols[0], cols[1]
                desc = cols[2] if len(cols) > 2 else ""
                if mnxr != "EMPTY":
                    self.mnxr_ids.add(mnxr)
                    if src.startswith("kegg.reaction:"):
                        self.kegg_mnxr[src.split(":", 1)[1]] = mnxr
                if src.startswith("bigg.reaction:") and mnxr != "EMPTY":
                    self.bigg_mnxr[src.split(":", 1)[1]] = mnxr
                elif src.startswith("rhea:"):
                    rid = src.split(":", 1)[1]
                    if rid == self.master.get(rid, rid):
                        if mnxr != "EMPTY":
                            self.rhea_mnxr[rid] = mnxr
                        self.rhea_eq[rid] = desc.split("||")[-1]
        self._rhea_sig: dict[str, Signature] = {}
        self._participant_sig: dict[Participants, Signature] = {}

    def start_model(self) -> None:
        """Discard what the previous model added, so results do not depend on
        the order in which models are aligned.

        Comparisons are remembered until the next call. They depend on the
        formulas and ChEBI ids that a loader adds, so load the whole model
        before comparing anything.
        """
        self.chem: MutableMapping[str, str] = ChainMap({}, self._base_chem)
        self.formula: MutableMapping[str, str] = ChainMap({}, self._base_formula)
        self.mnx_chebi: MutableMapping[str, set[str]] = ChainMap({}, self._base_chebi)
        self._eq.clear()
        self._up.clear()
        self.model_compounds: set[str] = set()
        self._in_model: dict[str, list[str]] = {}
        # the answers of relation and chem_match so far
        self._relations: dict[tuple[str, str], str | None] = {}
        self._matches: dict[tuple[frozenset[str], ...], str | None] = {}
        self.mapping: Counter[str] = Counter()
        self.last_resolution = ""

    def compound_mapping(self) -> dict[str, int]:
        """How the current model's compounds were resolved, every route listed."""
        out = {k: self.mapping[k] for k in RESOLUTIONS}
        out.update({k: v for k, v in sorted(self.mapping.items()) if k not in out})
        return out

    def chebi_by_name(self, name: str) -> set[str]:
        """ChEBI ids whose name or synonym equals ``name``.

        Model-specific qualifiers are tried away too: "Phosphatidylinositol
        4,5-bisphosphate (Homo sapiens)" is looked up with and without the
        parenthesis. More than three hits counts as ambiguous.
        """
        if self._names is None:
            hits: dict[str, set[str]] = defaultdict(set)
            with gzip.open(fetch.fetch_chebi_names(self.cache), "rt") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    hits[norm_name(row["ascii_name"] or row["name"])].add(
                        f"CHEBI:{row['compound_id']}"
                    )
            self._names = hits
        variants = [
            name,
            re.sub(
                r"\s*\((?:homo sapiens|human)[^)]*\)\s*$", "", name, flags=re.IGNORECASE
            ),
        ]
        for v in variants:
            found = self._names.get(norm_name(v), set())
            if 0 < len(found) <= 3:
                return set(found)
        return set()

    def informative(self, mnxm: str | None) -> bool:
        """A MetaNetX compound with a structure-level identity (ChEBI or formula)."""
        return bool(mnxm) and (bool(self.mnx_chebi.get(mnxm)) or mnxm in self.formula)  # type: ignore[arg-type]

    def resolve_compound(
        self,
        xrefs: list[str],
        name: str,
        formula: str | None,
        fallback_id: str,
    ) -> str:
        """Map a model compound to a MetaNetX compound.

        Tries each cross-reference in turn, preferring one that has a ChEBI
        identity or formula over MetaNetX's structure-less model-specific
        entries; then an exact ChEBI name; then keeps the model's own id. The
        model's formula fills in a missing formula. ``last_resolution`` records
        which route was used.

        When a name matches several ChEBI ids in different MetaNetX compounds
        (GM1 as CHEBI:18216 and CHEBI:61048), the compound of the lowest ChEBI
        id in string order is taken. The original script took the first in set
        iteration order, which depends on ``PYTHONHASHSEED``, so its choice
        varied from run to run.
        """
        hits = [self.chem[x] for x in xrefs if x in self.chem]
        mnxm = next((h for h in hits if self.informative(h)), None)
        self.last_resolution = "xref"
        if mnxm is None and name:
            chebis = self.chebi_by_name(name)
            if chebis:
                named = [
                    self.chem[f"chebi:{c.split(':')[1]}"]
                    for c in sorted(chebis)
                    if f"chebi:{c.split(':')[1]}" in self.chem
                ]
                mnxm = named[0] if named else (hits[0] if hits else fallback_id)
                self.add_chebi(mnxm, chebis)
                self.last_resolution = "name"
        if mnxm is None:
            mnxm = hits[0] if hits else fallback_id
            self.last_resolution = "xref_without_structure" if hits else "model_only"
        if formula and mnxm not in self.formula:
            self.formula[mnxm] = formula
            if self.last_resolution in ("xref_without_structure", "model_only"):
                self.last_resolution += "_with_formula"
        self.model_compounds.add(mnxm)
        return mnxm

    def add_chebi(self, mnxm: str, chebis: Iterable[str]) -> None:
        """Add ChEBI ids a model gives for a compound that MetaNetX lacks."""
        new = {"CHEBI:" + c.split(":")[-1] for c in chebis} - self.mnx_chebi.get(
            mnxm, set()
        )
        if new:
            self.mnx_chebi[mnxm] = set(self.mnx_chebi.get(mnxm, set())) | new
            self._eq.pop(mnxm, None)
            self._up.pop(mnxm, None)

    def equivalents(self, m: str) -> frozenset[str]:
        """ChEBI ids of a MetaNetX compound plus its conjugate acids/bases and tautomers."""
        if m not in self._eq:
            stack, seen = list(self.mnx_chebi.get(m, ())), set()
            while stack:
                c = stack.pop()
                if c not in seen:
                    seen.add(c)
                    stack.extend(self.chebi_lateral.get(c, ()))
            self._eq[m] = frozenset(seen)
        return self._eq[m]

    def ancestors(self, m: str) -> frozenset[str]:
        """Every ChEBI class above the compound (is_a, crossing lateral links)."""
        if m not in self._up:
            stack, seen = list(self.equivalents(m)), set()
            while stack:
                c = stack.pop()
                if c in seen:
                    continue
                seen.add(c)
                stack.extend(self.chebi_parents.get(c, ()))
                stack.extend(self.chebi_lateral.get(c, ()))
            self._up[m] = frozenset(seen)
        return self._up[m]

    def form(self, a: str, b: str) -> str | None:
        """SAME or ISOMER if two compounds are forms of one another, else None."""
        if a == b:
            return "SAME"
        if b in self.isom_related.get(a, ()) or (
            self.equivalents(a) & self.equivalents(b)
        ):
            return "ISOMER"
        return None

    def relation(self, a: str, b: str) -> str | None:
        """How two MetaNetX compounds relate.

        SAME (identical id), ISOMER (MetaNetX stereo/anomer variants, or ChEBI
        conjugate acid/base and tautomer forms), CLASS (one is a ChEBI subclass
        of the other: a specific lipid and the generic Rhea compound), FORMULA
        (same neutral formula: ring and open-chain forms, polymer
        representations), UNRESOLVED (neither has a formula or ChEBI link:
        generic proteins and polymers), or None.
        """
        key = (a, b)
        if key not in self._relations:
            self._relations[key] = self._relation(a, b)
        return self._relations[key]

    def _relation(self, a: str, b: str) -> str | None:
        """The comparison that :meth:`relation` remembers."""
        if form := self.form(a, b):
            return form
        if (self.equivalents(b) & self.ancestors(a)) or (
            self.equivalents(a) & self.ancestors(b)
        ):
            return "CLASS"
        fa, fb = self.formula.get(a), self.formula.get(b)
        if fa and fa == fb:
            return "FORMULA"
        if (
            not fa
            and not fb
            and not self.mnx_chebi.get(a)
            and not self.mnx_chebi.get(b)
        ):
            return "UNRESOLVED"
        return None

    def told_apart(self, x: str, y: str) -> bool:
        """Whether the current model has Rhea's compound ``y`` besides its own ``x``.

        A model with both glucose 6-phosphate and mannose 6-phosphate does not
        mean one by the other, although their formulas agree. ``x`` needs a
        ChEBI id: without one it may be ``y`` itself, under an entry that
        MetaNetX could not identify. Curated forms of one compound
        (:func:`same_compound`) are not told apart.
        """
        if not self.mnx_chebi.get(x):
            return False
        if y not in self._in_model:
            self._in_model[y] = [z for z in self.model_compounds if self.form(z, y)]
        same = same_compound().get(x, frozenset())
        return any(not self.form(z, x) and z not in same for z in self._in_model[y])

    def chem_match(self, a: Signature, b: Signature) -> str | None:
        """Compare a model reaction ``a`` with a Rhea reaction ``b``, compound by
        compound and in either direction.

        CHEMICAL if every compound pairs as SAME or ISOMER; CHEMICAL_CLASS if
        some pair only through a ChEBI class; CHEMICAL_LOOSE if some pair only by
        formula or as unresolved generics, provided at least one non-currency
        compound pairs as SAME, ISOMER or CLASS. None otherwise. Compounds do
        not pair by formula if the model tells them apart (:meth:`told_apart`).
        """
        if not (a.complete and b.complete):
            return None
        key = (a.left, a.right, a.transported, b.left, b.right, b.transported)
        if key not in self._matches:
            self._matches[key] = self._chem_match(a, b)
        return self._matches[key]

    def _chem_match(self, a: Signature, b: Signature) -> str | None:
        """The comparison that :meth:`chem_match` remembers."""

        def relation(x: str, y: str) -> str | None:
            rel = self.relation(x, y)
            return None if rel == "FORMULA" and self.told_apart(x, y) else rel

        best = None
        for bl, br in ((b.left, b.right), (b.right, b.left)):
            parts = [
                pair_sides(a.left, bl, relation),
                pair_sides(a.right, br, relation),
                pair_sides(a.transported, b.transported, relation),
            ]
            if any(p is None for p in parts):
                continue
            used: set[str] = set().union(*parts)  # type: ignore[arg-type]
            if used <= {"SAME", "ISOMER"}:
                return "CHEMICAL"
            if used <= {"SAME", "ISOMER", "CLASS"}:
                best = "CHEMICAL_CLASS"
                continue
            anchored = any(
                self.relation(x, y) in ("SAME", "ISOMER", "CLASS")
                for x in a.compounds() - self.currency
                for y in b.compounds() - self.currency
            )
            # Without an identity anchor, accept formula pairings only when the
            # two sides differ in formula, so that the pairing is informative
            # (an isomerase A = B would otherwise match any C = D).
            fl = {self.formula.get(x) for x in a.left - self.currency}
            fr = {self.formula.get(x) for x in a.right - self.currency}
            informative = bool(fl) and bool(fr) and None not in fl | fr and fl != fr
            anchored = anchored or informative
            if anchored and best is None:
                best = "CHEMICAL_LOOSE"
        return best

    def participant_signature(self, p: Participants) -> Signature:
        """The signature of stated participants: inputs on the left, outputs on
        the right, and a chemical on both sides transported.

        Chemicals are mapped to MetaNetX as Rhea's are. The signature is
        incomplete if one of them has no MetaNetX compound.
        """
        if p in self._participant_sig:
            return self._participant_sig[p]

        def side(chebis: frozenset[str], where: str) -> list[tuple[str | None, str]]:
            return [
                (self._base_chem.get(f"chebi:{c.split(':')[-1]}"), where)
                for c in sorted(chebis)
            ]

        sig = make_signature(
            side(p.inputs, "input"), side(p.outputs, "output"), self.ignored
        )
        self._participant_sig[p] = sig
        return sig

    def participants_usable(self, p: Participants) -> bool:
        """Whether stated participants say enough to be compared with a reaction.

        They must all map, and name a non-currency compound on each side of a
        conversion, or a non-currency compound that is transported. A list of
        inputs only, or one that names a currency compound and nothing else on
        a side, is not used: it would match too many reactions.
        """
        sig = self.participant_signature(p)
        if not sig.complete:
            return False
        converted = bool(sig.left - self.currency) and bool(sig.right - self.currency)
        return converted or bool(sig.transported - self.currency)

    def participant_match(self, a: Signature, p: Participants) -> bool:
        """Whether a model reaction ``a`` has the stated participants.

        Each participant must pair one to one with a compound of the model
        reaction, inputs with one side and outputs with the other (in either
        direction), transported compounds with transported ones, as SAME,
        ISOMER or CLASS (:meth:`relation`). The model reaction may have more
        compounds than are stated, but the participants must be usable
        (:meth:`participants_usable`).
        """
        if not a.complete or not self.participants_usable(p):
            return False
        b = self.participant_signature(p)

        def relation(x: str, y: str) -> str | None:
            rel = self.relation(x, y)
            return rel if rel in ("SAME", "ISOMER", "CLASS") else None

        for al, ar in ((a.left, a.right), (a.right, a.left)):
            parts = [
                pair_sides(b.left, al, relation, cover=True),
                pair_sides(b.right, ar, relation, cover=True),
                pair_sides(b.transported, a.transported, relation, cover=True),
            ]
            if all(x is not None for x in parts):
                return True
        return False

    def comparable_rhea(self, rid: str) -> bool:
        """Whether a Rhea reaction can be compared other than by cross-reference:
        it has a MetaNetX reaction or an equation whose compounds all map."""
        sig = self.rhea_signature(rid)
        return bool(self.rhea_mnxr.get(rid)) or (sig is not None and sig.complete)

    def rhea_signature(self, rid: str) -> Signature | None:
        """The compartment-free signature of a Rhea reaction (master id), or None if MetaNetX has no equation for it."""
        if rid in self._rhea_sig:
            return self._rhea_sig[rid]
        eq = self.rhea_eq.get(rid)
        if not eq:
            return None
        left, right = parse_mnx_equation(eq)
        sig = make_signature(
            [(self._base_chem.get(c), comp) for c, comp in left],
            [(self._base_chem.get(c), comp) for c, comp in right],
            self.ignored,
        )
        self._rhea_sig[rid] = sig
        return sig

    def describe(self) -> dict[str, Any]:
        """Versions of the reference data, for output provenance."""
        return {
            "metanetx_version": fetch.MNX_VERSION,
            "rhea_files": f"{fetch.RHEA_BASE}/(rhea-directions|rhea2go|rhea2ec|rhea-relationships).tsv",
        }
