"""Metabolic model loaders, to a common :class:`ModelReaction` form.

Each loader reads one model format and returns a :class:`ModelData`: the
gene-associated, non-boundary reactions, each with its gene rule, EC numbers,
Rhea and MetaNetX cross-references, compartment-free chemical signature and
compartment codes; and, for each model gene, the identifiers
(``OLN:``, ``ORF:``, ``NCBIGene:``, ``FlyBase:``) by which it is joined to
gene function records.

Supported models: BiGG JSON (iML1515, iMM904, Recon3D), the iRP911
supplementary spreadsheets, pomGEM (SBML), iDrosophila1 (JSON plus its
annotation workbook) and Fruitfly3 (RAVEN MATLAB structs).
"""

from __future__ import annotations

import ast
import gzip
import hashlib
import json
import re
import unicodedata
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from gemgo import fetch
from gemgo.chem import Reference, Signature, ec_full, make_signature, neutral_formula
from gemgo.fetch import Cache

# ---------------------------------------------------------------------------
# Gene rules


def parse_gpr(rule: str) -> ast.expr | None:
    """Parse a gene rule into a Python AST with genes as quoted strings.

    Gene ids are not always valid identifiers (Recon3D uses ``2539_AT1``), so
    each one is quoted before parsing.

    >>> tree = parse_gpr("(2539_AT1 or b0001) and b0002")
    >>> sorted(gpr_genes(tree))
    ['2539_AT1', 'b0001', 'b0002']
    >>> parse_gpr("") is None
    True

    Two genes with no operator between them are an error, not one gene.

    >>> parse_gpr("[ AU-0645 ( b0001 and b0002 )")
    Traceback (most recent call last):
    ValueError: not a gene rule: [ AU-0645 ( b0001 and b0002 )
    """
    rule = rule.strip()
    if not rule:
        return None
    tokens = re.findall(r"\(|\)|[^\s()]+", rule)
    out = []
    genes = 0
    for tok in tokens:
        low = tok.lower()
        if tok in "()" or low in ("and", "or"):
            out.append(low if low in ("and", "or") else tok)
        else:
            out.append(repr(tok))
            genes += 1
    tree = ast.parse(" ".join(out), mode="eval").body
    # Python reads 'a' 'b' as one string and 'a' ('b') as a call.
    nodes = Counter(type(n) for n in ast.walk(tree))
    if nodes[ast.Constant] != genes or nodes.keys() - {
        ast.Constant,
        ast.BoolOp,
        ast.And,
        ast.Or,
    }:
        raise ValueError(f"not a gene rule: {rule}")
    return tree


def gpr_genes(node: ast.AST | None) -> set[str]:
    """Every gene named in a parsed rule."""
    if node is None:
        return set()
    return {
        n.value
        for n in ast.walk(node)
        if isinstance(n, ast.Constant) and isinstance(n.value, str)
    }


def complex_partners(node: ast.AST | None, gene: str) -> set[str]:
    """Genes joined to ``gene`` by an ``and`` (subunits of the same complex).

    >>> sorted(complex_partners(parse_gpr("(a and b) or (c and d)"), "a"))
    ['b']
    >>> sorted(complex_partners(parse_gpr("a or b"), "a"))
    []
    """
    partners: set[str] = set()
    if node is None:
        return partners
    for n in ast.walk(node):
        if isinstance(n, ast.BoolOp) and isinstance(n.op, ast.And):
            members = [gpr_genes(v) for v in n.values]
            if any(gene in m for m in members):
                for m in members:
                    if gene not in m:
                        partners |= m
    return partners


# ---------------------------------------------------------------------------
# Common form


@dataclass
class ModelReaction:
    """One gene-associated model reaction in the common form gemgo compares."""

    id: str
    name: str
    genes: set[str]
    gpr: ast.expr | None
    rule: str
    ecs: set[str]
    rheas: set[str]
    mnxr: str | None
    signature: Signature
    equation: str
    compartments: frozenset[str] = frozenset()


@dataclass
class ModelData:
    """A loaded model: its reactions and how its genes are identified."""

    reactions: list[ModelReaction]
    gene_keys: dict[str, list[str]]
    extra: dict[str, Any] = field(default_factory=dict)
    # COBRApy metabolite id -> (MetaNetX compound, compartment code), and its
    # formula as the model writes it, for writing new reactions in the
    # model's own metabolites.
    metabolites: dict[str, tuple[str, str]] = field(default_factory=dict)
    formulas: dict[str, str] = field(default_factory=dict)

    def by_gene(self) -> dict[str, list[ModelReaction]]:
        """Gene -> the model reactions whose rule names it."""
        out: dict[str, list[ModelReaction]] = defaultdict(list)
        for rxn in self.reactions:
            for g in rxn.genes:
                out[g].append(rxn)
        return out


def mark_comparable(sig: Signature, model_id: str, ref: Reference) -> Signature:
    """A model reaction is comparable unless a compound has neither a MetaNetX
    match nor a formula."""
    sig.complete = sig.complete and not any(
        c.startswith(f"{model_id}:") and c not in ref.formula for c in sig.compounds()
    )
    return sig


def is_boundary(rid: str, n_left: int, n_right: int) -> bool:
    """Exchange, demand, sink and biomass reactions.

    >>> is_boundary("EX_glc__D_e", 1, 0), is_boundary("PGI", 1, 1)
    (True, False)
    """
    return (
        n_left == 0
        or n_right == 0
        or rid.upper().startswith(("EX_", "DM_", "SK_", "BIOMASS", "EX-"))
    )


def as_list(v: Any) -> list[str]:
    """A JSON annotation value that may be a string or a list.

    >>> as_list("x"), as_list(["a", "b"]), as_list(None)
    (['x'], ['a', 'b'], [])
    """
    if v is None:
        return []
    return [v] if isinstance(v, str) else list(v)


def gene_keys(
    genes: Iterable[str], key: Callable[[str], str | None]
) -> dict[str, list[str]]:
    """Gene -> its join keys, for a key function that gives at most one."""
    out = {}
    for g in genes:
        k = key(g)
        out[g] = [k] if k else []
    return out


# ---------------------------------------------------------------------------
# BiGG JSON


def recon3d_gene(gene: str) -> str:
    """Recon3D gene id (an Entrez id, possibly with a transcript suffix).

    >>> recon3d_gene("2539_AT1"), recon3d_gene("2539")
    ('2539', '2539')
    """
    return gene.split("_")[0]


def yeast_locus(gene: str) -> str:
    """UniProt ordered locus name of an iMM904 gene. BiGG writes ``-A`` as ``_A``.

    >>> yeast_locus("YBR058C_A"), yeast_locus("YAL038W")
    ('YBR058C-A', 'YAL038W')
    """
    return gene.replace("_", "-")


def load_bigg(cache: Cache, model_id: str, ref: Reference) -> ModelData:
    """Load a BiGG JSON model (iML1515, iMM904, Recon3D).

    Recon3D transcript ids (``2539_AT1``) are collapsed to genes, and its genes
    join through ``NCBIGene:``; the others join through ``OLN:``.
    """
    path = cache.fetch(f"{fetch.BIGG_BASE}/{model_id}.json", f"{model_id}.json")
    data = json.loads(path.read_text())
    mets = {}
    formulas: dict[str, str] = {}
    for m in data["metabolites"]:
        base = m["id"][: -(len(m["compartment"]) + 1)]
        ann = m.get("annotation", {})
        chebis = as_list(ann.get("chebi", []))
        keggs = as_list(ann.get("kegg.compound", []))
        mnxm = ref.resolve_compound(
            [f"bigg.metabolite:{base}"]
            + [f"chebi:{c.split(':')[-1]}" for c in chebis]
            + [f"kegg.compound:{k}" for k in keggs],
            name=m.get("name", ""),
            formula=neutral_formula(m.get("formula", ""), str(m.get("charge", 0))),
            fallback_id=f"{model_id}:{base}",
        )
        ref.add_chebi(mnxm, chebis)
        ref.mapping[ref.last_resolution] += 1
        mets[m["id"]] = (mnxm, m["compartment"])
        formulas[m["id"]] = m.get("formula") or ""
    out = []
    for r in data["reactions"]:
        left = [mets[m] for m, c in r["metabolites"].items() if c < 0]
        right = [mets[m] for m, c in r["metabolites"].items() if c > 0]
        if is_boundary(r["id"], len(left), len(right)) or not r.get(
            "gene_reaction_rule"
        ):
            continue
        ann = r.get("annotation", {})
        rule = r["gene_reaction_rule"]
        if model_id == "Recon3D":
            # Recon3D names transcripts (2539_AT1, 2539_AT2); collapse to the gene.
            rule = re.sub(r"\b(\d+)_AT\d+\b", r"\1", rule)
        tree = parse_gpr(rule)
        eq = " + ".join(m for m, c in r["metabolites"].items() if c < 0)
        eq += " -> " + " + ".join(m for m, c in r["metabolites"].items() if c > 0)
        out.append(
            ModelReaction(
                id=r["id"],
                name=r.get("name", ""),
                genes=gpr_genes(tree),
                gpr=tree,
                rule=rule,
                ecs=ec_full(as_list(ann.get("ec-code", []))),
                rheas={ref.norm_rhea(x) for x in as_list(ann.get("rhea", []))},
                mnxr=ref.bigg_mnxr.get(r["id"]),
                signature=mark_comparable(
                    make_signature(left, right, ref.ignored), model_id, ref
                ),
                equation=eq,
                compartments=frozenset(c for _, c in left + right),
            )
        )
    genes = {g for r in out for g in r.genes}
    if model_id == "Recon3D":
        keys = gene_keys(genes, lambda g: f"NCBIGene:{recon3d_gene(g)}")
    elif model_id == "iMM904":
        keys = gene_keys(genes, lambda g: f"OLN:{yeast_locus(g)}")
    else:
        keys = gene_keys(genes, lambda g: f"OLN:{g}")
    return ModelData(out, keys, metabolites=mets, formulas=formulas)


# ---------------------------------------------------------------------------
# iRP911 (Peyraud et al. 2011, supplementary spreadsheets)

IRP911_ESM = (
    "https://static-content.springer.com/esm/art%3A10.1186%2F1752-0509-5-189/"
    "MediaObjects/12918_2011_782_MOESM{n}_ESM.XLSX"
)


def irp911_gpr(text: str) -> str:
    """Convert iRP911's ``[ P-0080 ( META1_4535 and META1_4538 ) ] or ...`` to a rule.

    A reaction without a gene has ``-`` instead, which gives an empty rule.

    >>> irp911_gpr("-")
    ''
    >>> irp911_gpr("[ P-0080 ( META1_4535 and META1_4538 ) ] or [ P-0802 ( META1-1740 ) ]")
    '( META1_4535 and META1_4538 ) or ( META1_1740 )'
    >>> irp911_gpr("[ AU-0645 ( META1_1654 and META1_3923 ) ]")
    '( META1_1654 and META1_3923 )'
    """
    rule = re.sub(r"\[\s*[A-Z]+-\d+\s*", "", text or "")
    rule = rule.replace("]", "")
    rule = re.sub(r"META(\d)-(\d+)", r"META\1_\2", rule)
    rule = re.sub(r"\s+", " ", rule).strip()
    return "" if rule == "-" else rule


def parse_irp911_equation(
    eq: str,
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """Split an iRP911 equation into (metabolite name, compartment) pairs.

    >>> parse_irp911_equation("2 NADH + O2[e] = NAD")
    ([('NADH', 'c'), ('O2', 'e')], [('NAD', 'c')])
    """
    sides = []
    for side in eq.split(" = ", 1) if " = " in eq else [eq, ""]:
        items = []
        for term in side.split(" + "):
            term = term.strip()
            if not term:
                continue
            term = re.sub(r"^\d+(\.\d+)?\s+", "", term)
            comp = "c"
            m = re.match(r"^(.*)\[(\w+)\]$", term)
            if m:
                term, comp = m.group(1), m.group(2)
            items.append((term.strip(), comp))
        sides.append(items)
    return sides[0], sides[1] if len(sides) > 1 else []


def irp911_locus(gene: str) -> str:
    """UniProt ordered locus name of an iRP911 gene.

    >>> irp911_locus("META1_0898")
    'MexAM1_META1p0898'
    >>> irp911_locus("other")
    'other'
    """
    m = re.fullmatch(r"META(\d)_(\d+)", gene)
    return f"MexAM1_META{m.group(1)}p{m.group(2)}" if m else gene


def load_irp911(cache: Cache, ref: Reference) -> ModelData:
    """Load iRP911 from Additional files 2 (reactions) and 3 (compounds) of
    Peyraud et al. 2011. Genes join through their UniProt ordered locus name.
    """
    import openpyxl

    rxn_path = cache.fetch(IRP911_ESM.format(n=2), "irp911_xlsx", "S2.xlsx")
    met_path = cache.fetch(IRP911_ESM.format(n=3), "irp911_xlsx", "S3.xlsx")
    met_rows = list(
        openpyxl.load_workbook(met_path, read_only=True)
        .worksheets[0]
        .iter_rows(values_only=True)
    )
    met_map: dict[str, str | None] = {}
    for row in met_rows[1:]:
        name = str(row[0]).strip() if row[0] else None
        if not name:
            continue
        kegg = str(row[3] or "").replace("\xa0", "").strip()
        chebi = str(row[5] or "").replace("\xa0", "").strip()
        xrefs = []
        if chebi:
            xrefs.append(f"chebi:{chebi.split('.')[0]}")
        if kegg:
            xrefs.append(f"kegg.compound:{kegg}")
        mnxm = ref.resolve_compound(
            xrefs,
            name=name,
            formula=neutral_formula(str(row[1] or "").strip(), "0"),
            fallback_id=f"iRP911:{name}",
        )
        ref.mapping[ref.last_resolution] += 1
        met_map[name] = mnxm
    rxn_rows = list(
        openpyxl.load_workbook(rxn_path, read_only=True)
        .worksheets[0]
        .iter_rows(values_only=True)
    )
    out = []
    for row in rxn_rows[1:]:
        if not row[0] or not row[2]:
            continue
        rid, name, eq, ec, gpr_text = (
            str(row[0]),
            str(row[1] or ""),
            str(row[2]),
            row[5] or "",
            str(row[8] or ""),
        )
        left, right = parse_irp911_equation(eq)
        rule = irp911_gpr(gpr_text)
        if is_boundary(rid, len(left), len(right)) or not rule:
            continue
        tree = parse_gpr(rule)
        out.append(
            ModelReaction(
                id=rid,
                name=name,
                genes=gpr_genes(tree),
                gpr=tree,
                rule=rule,
                ecs=ec_full(re.split(r"[,;/\s]+", str(ec))),
                rheas=set(),
                mnxr=None,
                signature=mark_comparable(
                    make_signature(
                        [(met_map.get(n), c) for n, c in left],
                        [(met_map.get(n), c) for n, c in right],
                        ref.ignored,
                    ),
                    "iRP911",
                    ref,
                ),
                equation=eq,
                compartments=frozenset(c for _, c in left + right),
            )
        )
    genes = {g for r in out for g in r.genes}
    return ModelData(out, gene_keys(genes, lambda g: f"OLN:{irp911_locus(g)}"))


# ---------------------------------------------------------------------------
# pomGEM (Grigaitis et al. 2022), SBML level 3 with fbc

POMGEM_RECORD = "6513463"
POMGEM_ZIP_URL = (
    f"https://zenodo.org/api/records/{POMGEM_RECORD}/files/"
    "pombeModellingSupplements.zip/content"
)
POMGEM_ZIP_MD5 = "112f78af8fd916890fbf3291255c3371"
POMGEM_MEMBER = "models/pomGEM.xml"

SBML_NS = {
    "s": "http://www.sbml.org/sbml/level3/version1/core",
    "fbc": "http://www.sbml.org/sbml/level3/version1/fbc/version2",
    "rdf": "http://www.w3.org/1999/02/22-rdf-syntax-ns#",
    "bqbiol": "http://biomodels.net/biology-qualifiers/",
}
FBC = "{" + SBML_NS["fbc"] + "}"


def fetch_pomgem(cache: Cache) -> Path:
    """Download the Zenodo supplement once and extract pomGEM's SBML."""
    folder = f"pomgem_zenodo_{POMGEM_RECORD}"
    zpath = cache.fetch(POMGEM_ZIP_URL, folder, "pombeModellingSupplements.zip")
    digest = hashlib.md5(zpath.read_bytes()).hexdigest()
    if digest != POMGEM_ZIP_MD5:
        raise ValueError(f"{zpath}: md5 {digest}, expected {POMGEM_ZIP_MD5}")
    out = cache.path(folder, POMGEM_MEMBER)
    if not out.exists():
        with zipfile.ZipFile(zpath) as zf:
            zf.extract(POMGEM_MEMBER, cache.path(folder))
    return out


def systematic_id(label: str) -> str | None:
    """PomBase systematic id from a pomGEM gene label.

    >>> systematic_id("SPAC10F6_03c")
    'SPAC10F6.03c'
    >>> systematic_id("SPCC1281_") is None
    True
    """
    m = re.fullmatch(r"(SP[A-Z0-9]+)_(\d+c?)", label)
    return f"{m.group(1)}.{m.group(2)}" if m else None


def sbml_resources(elem: ET.Element, qualifier: str = "is") -> list[tuple[str, str]]:
    """(namespace, local id) pairs from an element's identifiers.org annotations."""
    out = []
    for li in elem.iterfind(f".//bqbiol:{qualifier}/rdf:Bag/rdf:li", SBML_NS):
        uri = li.get("{" + SBML_NS["rdf"] + "}resource", "")
        m = re.match(r"https?://identifiers\.org/([^/]+)/(.+)$", uri)
        if m:
            out.append((m.group(1), m.group(2)))
    return out


def gpr_string(node: ET.Element, labels: dict[str, str]) -> str:
    """Render an fbc gene-product association as a rule string."""
    tag = node.tag.replace(FBC, "")
    if tag == "geneProductRef":
        return labels[node.get(f"{FBC}geneProduct", "")]
    parts = [gpr_string(c, labels) for c in node]
    joiner = f" {tag} "
    return "( " + joiner.join(parts) + " )" if len(parts) > 1 else parts[0]


def load_pomgem(cache: Cache, ref: Reference) -> ModelData:
    """Load pomGEM (SBML with fbc) from the Zenodo supplement.

    Gene labels become PomBase systematic ids and join through ``ORF:``.
    Reactions take a MetaNetX id from the model, its KEGG reaction or its BiGG
    id, in that order; the route is reported as ``reaction_mnxr_route``.
    """
    model_id = "pomGEM"
    root = ET.parse(fetch_pomgem(cache)).getroot()
    model = root.find("s:model", SBML_NS)
    assert model is not None
    mnx_chem_ids = set(ref.chem.values()) | set(ref.formula)

    species: dict[str, tuple[str, str]] = {}
    formulas: dict[str, str] = {}
    route: Counter[str] = Counter()
    for sp in model.iterfind("s:listOfSpecies/s:species", SBML_NS):
        sid, comp = sp.get("id", ""), sp.get("compartment", "")
        base = sid.removeprefix("M_")
        base = base[: -(len(comp) + 1)] if base.endswith(f"_{comp}") else base
        res = sbml_resources(sp)
        chebis = [v.split(":")[-1] for ns, v in res if ns == "chebi"]
        xrefs = [f"chebi:{c}" for c in chebis]
        xrefs += [f"kegg.compound:{v}" for ns, v in res if ns == "kegg.compound"]
        for ns, v in res:
            # MetaNetX ids are kept only where MetaNetX 4.5 still has them.
            if ns == "metanetx.chemical" and v in mnx_chem_ids:
                ref.chem[f"metanetx.chemical:{v}"] = v
                xrefs.append(f"metanetx.chemical:{v}")
        xrefs.append(f"bigg.metabolite:{base}")
        name = re.sub(r"\s*\[[^\]]*\]\s*$", "", sp.get("name", ""))
        mnxm = ref.resolve_compound(
            xrefs,
            name=name,
            formula=neutral_formula(
                sp.get(f"{FBC}chemicalFormula", ""), sp.get(f"{FBC}charge", "0")
            ),
            fallback_id=f"{model_id}:{base}",
        )
        ref.add_chebi(mnxm, [f"CHEBI:{c}" for c in chebis])
        ref.mapping[ref.last_resolution] += 1
        if ref.last_resolution == "xref":
            hit = next(x for x in xrefs if ref.chem.get(x) == mnxm)
            route[hit.split(":")[0]] += 1
        else:
            route[ref.last_resolution] += 1
        species[sid] = (mnxm, comp)
        formulas[sid.removeprefix("M_")] = sp.get(f"{FBC}chemicalFormula", "")

    labels: dict[str, str] = {}
    unmapped: list[str] = []
    for gp in model.iterfind("fbc:listOfGeneProducts/fbc:geneProduct", SBML_NS):
        label = gp.get(f"{FBC}label", "")
        sysid = systematic_id(label)
        if sysid is None:
            unmapped.append(label)
        labels[gp.get(f"{FBC}id", "")] = sysid or label

    out: list[ModelReaction] = []
    mnxr_route: Counter[str] = Counter()
    for r in model.iterfind("s:listOfReactions/s:reaction", SBML_NS):
        rid = r.get("id", "")
        rid = rid.removeprefix("R_")
        left = [
            species[x.get("species", "")]
            for x in r.iterfind("s:listOfReactants/s:speciesReference", SBML_NS)
        ]
        right = [
            species[x.get("species", "")]
            for x in r.iterfind("s:listOfProducts/s:speciesReference", SBML_NS)
        ]
        gpa = r.find("fbc:geneProductAssociation", SBML_NS)
        if gpa is None or len(gpa) == 0 or is_boundary(rid, len(left), len(right)):
            continue
        rule = gpr_string(gpa[0], labels)
        tree = parse_gpr(rule)
        res = sbml_resources(r)
        model_mnxr = [
            v for ns, v in res if ns == "metanetx.reaction" and v in ref.mnxr_ids
        ]
        kegg = [
            ref.kegg_mnxr[v]
            for ns, v in res
            if ns == "kegg.reaction" and v in ref.kegg_mnxr
        ]
        mnxr: str | None
        if model_mnxr:
            mnxr, how = model_mnxr[0], "model_metanetx"
        elif kegg:
            mnxr, how = kegg[0], "kegg_reaction"
        elif rid in ref.bigg_mnxr:
            mnxr, how = ref.bigg_mnxr[rid], "bigg_id"
        else:
            mnxr, how = None, "none"
        mnxr_route[how] += 1
        out.append(
            ModelReaction(
                id=rid,
                name=r.get("name", ""),
                genes=gpr_genes(tree),
                gpr=tree,
                rule=rule,
                ecs=ec_full(v for ns, v in res if ns in ("ec-code", "ec")),
                rheas=set(),
                mnxr=mnxr,
                signature=mark_comparable(
                    make_signature(left, right, ref.ignored), model_id, ref
                ),
                equation=" + ".join(f"{m}[{c}]" for m, c in left)
                + " -> "
                + " + ".join(f"{m}[{c}]" for m, c in right),
                compartments=frozenset(c for _, c in left + right),
            )
        )
    genes = {g for r in out for g in r.genes}
    return ModelData(
        out,
        gene_keys(genes, lambda g: f"ORF:{g}"),
        {
            "reaction_mnxr_route": dict(sorted(mnxr_route.items())),
            "compound_mapping_by_xref": dict(sorted(route.items())),
            "gene_labels_not_systematic_ids": unmapped,
        },
        # COBRApy drops the SBML M_ prefix from species ids.
        metabolites={sid.removeprefix("M_"): v for sid, v in species.items()},
        formulas=formulas,
    )


# ---------------------------------------------------------------------------
# iDrosophila1 (JSON and annotation workbook), with FlyBase gene ids

IDROSO_SHA = "72bcc4599b94d430e5940ce50ddb09f6379d5ea0"
IDROSO_BASE = f"https://raw.githubusercontent.com/SysBioGTU/iDrosophila/{IDROSO_SHA}"


class FlyIds:
    """Current FlyBase gene ids and their secondary ids, from one FlyBase release."""

    def __init__(self, cache: Cache) -> None:
        ann = fetch.fetch_flybase(cache, "fbgn_annotation_ID")
        self.current: set[str] = set()
        self.secondary: dict[str, set[str]] = defaultdict(set)
        with gzip.open(ann, "rt") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                if cols[1] != "Dmel":
                    continue
                self.current.add(cols[2])
                for s in filter(None, cols[3].split(",")):
                    self.secondary[s].add(cols[2])

    def resolve(self, fbgn: str) -> tuple[str | None, str]:
        """A model's FBgn as the current primary FBgn, with how it was resolved."""
        if fbgn in self.current:
            return fbgn, "current"
        hits = self.secondary.get(fbgn, set())
        if len(hits) == 1:
            return next(iter(hits)), "secondary"
        return None, "ambiguous_secondary" if hits else "unknown"


def read_xlsx(path: Path, sheet: str) -> list[dict[str, Any]]:
    """Rows of an iDrosophila1 annotation sheet (header on row 2, column B on)."""
    import openpyxl

    ws = openpyxl.load_workbook(path, read_only=True)[sheet]
    rows = list(ws.iter_rows(values_only=True))
    header = list(rows[1][1:])
    out = []
    for row in rows[2:]:
        vals = row[1 : 1 + len(header)]
        if vals[0] is None:
            continue
        out.append({h: v for h, v in zip(header, vals) if h})
    return out


def split_ids(value: Any) -> list[str]:
    """Split a cell holding one or several identifiers.

    >>> split_ids("CHEBI:1;CHEBI:2")
    ['CHEBI:1', 'CHEBI:2']
    >>> split_ids(25291)
    ['25291']
    >>> split_ids(None)
    []
    """
    if value is None:
        return []
    return [v.strip() for v in re.split(r"[;,|]", str(value)) if v.strip()]


def load_idrosophila1(cache: Cache, ref: Reference) -> ModelData:
    """iDrosophila1 1.1.0 (JSON) with its annotation workbook."""
    model_id = "iDrosophila1"
    folder = ("fly", "idrosophila1_72bcc45")
    model = json.loads(
        cache.fetch(
            f"{IDROSO_BASE}/Model/iDrosophila1.json", *folder, "iDrosophila1.json"
        ).read_text()
    )
    xlsx = cache.fetch(
        f"{IDROSO_BASE}/Annotation/iDrosophila1_annotation.xlsx",
        *folder,
        "iDrosophila1_annotation.xlsx",
    )
    met_ann = {r["Metabolite ID"]: r for r in read_xlsx(xlsx, "Metabolites")}
    rxn_ann = {r["Reaction ID"]: r for r in read_xlsx(xlsx, "Reactions")}
    mets: dict[str, tuple[str, str]] = {}
    formulas: dict[str, str] = {}
    for m in model["metabolites"]:
        a = met_ann.get(m["id"], {})
        chebis = [
            "CHEBI:" + c.split(":")[-1]
            for c in split_ids(a.get("ChEBI ID"))
            if c.split(":")[-1].isdigit()
        ]
        formula = neutral_formula(m.get("formula") or "", "0")
        # The model's own MetaNetX id when it is a current, structured
        # MetaNetX compound; otherwise the shared resolver.
        own = next(
            (x for x in split_ids(a.get("MetaNetX ID")) if ref.informative(x)), None
        )
        if own:
            ref.last_resolution = "model_mnx"
            mnxm = own
            ref.model_compounds.add(mnxm)
            if formula and mnxm not in ref.formula:
                ref.formula[mnxm] = formula
        else:
            mnxm = ref.resolve_compound(
                [f"chebi:{c.split(':')[1]}" for c in chebis]
                + [f"kegg.compound:{k}" for k in split_ids(a.get("KEGG ID"))]
                + [f"bigg.metabolite:{b}" for b in split_ids(a.get("BiGG ID"))],
                name=m.get("name", ""),
                formula=formula,
                fallback_id=f"{model_id}:{m['id'].split('[')[0]}",
            )
        ref.add_chebi(mnxm, chebis)
        ref.mapping[ref.last_resolution] += 1
        mets[m["id"]] = (mnxm, m["compartment"])
        formulas[m["id"]] = m.get("formula") or ""
    known_mnxr = set(ref.bigg_mnxr.values()) | set(ref.rhea_mnxr.values())
    out = []
    for r in model["reactions"]:
        a = rxn_ann.get(r["id"], {})
        stoich = r["metabolites"]
        left = [mets[m] for m, c in stoich.items() if c < 0]
        right = [mets[m] for m, c in stoich.items() if c > 0]
        rule = r.get("gene_reaction_rule", "")
        if is_boundary(r["id"], len(left), len(right)) or not rule.strip():
            continue
        tree = parse_gpr(rule)
        mnxr = next(
            (x for x in split_ids(a.get("MetaNetX ID")) if x in known_mnxr), None
        )
        if mnxr is None:
            mnxr = next(
                (
                    ref.bigg_mnxr[b]
                    for b in split_ids(a.get("BiGG ID"))
                    if b in ref.bigg_mnxr
                ),
                None,
            )
        eq = " + ".join(m for m, c in stoich.items() if c < 0)
        eq += " -> " + " + ".join(m for m, c in stoich.items() if c > 0)
        out.append(
            ModelReaction(
                id=r["id"],
                name=str(a.get("Equation Description") or r.get("name", "")).strip(),
                genes=gpr_genes(tree),
                gpr=tree,
                rule=rule,
                ecs=ec_full(split_ids(a.get("EC Number"))),
                rheas={ref.norm_rhea(x) for x in split_ids(a.get("Rhea ID"))},
                mnxr=mnxr,
                signature=mark_comparable(
                    make_signature(left, right, ref.ignored), model_id, ref
                ),
                equation=eq,
                compartments=frozenset(c for _, c in left + right),
            )
        )
    ids = FlyIds(cache)
    genes = sorted({g for r in out for g in r.genes})
    resolution: Counter[str] = Counter()
    keys: dict[str, list[str]] = {}
    for g in genes:
        fb, how = ids.resolve(g)
        resolution[how] += 1
        keys[g] = [f"FlyBase:{fb}"] if fb else []
    return ModelData(
        out,
        keys,
        {"gene_id_resolution": dict(sorted(resolution.items()))},
        metabolites=mets,
        formulas=formulas,
    )


# ---------------------------------------------------------------------------
# Fruitfly3 (Moon et al. 2026, FlyTissueGEMs), RAVEN MATLAB structs

# Tag v1.0.0 of sunjjmoon/FlyTissueGEMs, the release archived as Zenodo
# record 17684286 (DOI 10.5281/zenodo.17684286) and cited by the paper.
FLYTISSUE_SHA = "ec0d34104e0268b7502fe5dad13b778bfd74b082"
FLYTISSUE_BASE = (
    f"https://raw.githubusercontent.com/sunjjmoon/FlyTissueGEMs/{FLYTISSUE_SHA}"
)
FLYTISSUE_FOLDER = ("fly", "flytissuegems_ec0d341")


def greek_to_ascii(symbol: str) -> str:
    """Spell out Greek letters as FlyBase's tables do.

    >>> greek_to_ascii("ATPsynγ"), greek_to_ascii("OstΔ"), greek_to_ascii("Pgk")
    ('ATPsyngamma', 'OstDelta', 'Pgk')
    """
    out = []
    for ch in symbol:
        name = unicodedata.name(ch, "")
        if name.startswith("GREEK SMALL LETTER "):
            out.append(name.removeprefix("GREEK SMALL LETTER ").lower())
        elif name.startswith("GREEK CAPITAL LETTER "):
            out.append(name.removeprefix("GREEK CAPITAL LETTER ").capitalize())
        else:
            out.append(ch)
    return "".join(out)


class FlySymbols:
    """FlyBase genes by symbol, annotation id and symbol synonym, from one
    FlyBase release (*D. melanogaster* genes only)."""

    def __init__(self, cache: Cache) -> None:
        self.symbol: dict[str, set[str]] = defaultdict(set)
        self.annotation_id: dict[str, set[str]] = defaultdict(set)
        self.synonym: dict[str, set[str]] = defaultdict(set)
        with gzip.open(fetch.fetch_flybase(cache, "fbgn_annotation_ID"), "rt") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                if cols[1] != "Dmel":
                    continue
                self.symbol[cols[0]].add(cols[2])
                for a in filter(None, [cols[4], *cols[5].split(",")]):
                    self.annotation_id[a].add(cols[2])
        syn = fetch.fetch_flybase(cache, "fb_synonym", "synonyms")
        with gzip.open(syn, "rt") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                if cols[1] != "Dmel" or not cols[0].startswith("FBgn"):
                    continue
                for s in filter(None, cols[5].split("|")):
                    self.synonym[s].add(cols[0])

    def resolve(self, symbol: str) -> tuple[str | None, str]:
        """A model gene symbol as one current FBgn, with how it was resolved.

        Tried in order: the current symbol, the same with Greek letters spelled
        out, the annotation id (CG number), then a symbol synonym. A name that
        matches several genes at the first level where it matches at all is
        left unresolved as ``ambiguous``.
        """
        ascii_symbol = greek_to_ascii(symbol)
        tries = [
            ("symbol", self.symbol, symbol),
            ("symbol_greek_spelled_out", self.symbol, ascii_symbol),
            ("annotation_id", self.annotation_id, symbol),
            ("synonym", self.synonym, symbol),
            ("synonym", self.synonym, ascii_symbol),
        ]
        for how, table, key in tries:
            hits = table.get(key, set())
            if len(hits) == 1:
                return next(iter(hits)), how
            if hits:
                return None, f"ambiguous_{how}"
        return None, "unknown"


def mat_text(values: Any) -> list[str]:
    """A MATLAB cell array of strings, with empty cells as ``""``.

    ``loadmat`` gives an empty cell as an empty array and a one-element cell
    array as a bare string.

    >>> mat_text(np.array(["a", np.array([]), "b"], dtype=object))
    ['a', '', 'b']
    >>> mat_text("a")
    ['a']
    """
    return [str(v) if isinstance(v, str) else "" for v in np.atleast_1d(values)]


def load_mat_struct(path: Path) -> dict[str, Any]:
    """The one model struct saved in a RAVEN ``.mat`` file."""
    import scipy.io

    data = scipy.io.loadmat(path, simplify_cells=True)
    (name,) = [k for k in data if not k.startswith("__")]
    struct: dict[str, Any] = data[name]
    return struct


def load_fruitfly3(cache: Cache, ref: Reference) -> ModelData:
    """Fruitfly3, the parent model of the FlyTissueGEMs tissue models.

    Fruitfly3 is Fruitfly1 (Fruitfly-GEM, Metabolic Atlas ``MAM``/``MAR``
    ids) with 36 genes and 654 EC numbers added, but it no longer carries
    Fruitfly1's cross-references. They are taken from ``fruitfly1.mat`` in the
    same repository commit, by reaction id and by compound id without its
    compartment code. Gene rules name FlyBase gene symbols, resolved to FBgns
    with :class:`FlySymbols`. Reactions touching the boundary compartment
    ``b`` (RAVEN's exchange metabolites) are boundary reactions.
    """
    model_id = "Fruitfly3"
    f3 = load_mat_struct(
        cache.fetch(
            f"{FLYTISSUE_BASE}/Models/fruitfly3.mat", *FLYTISSUE_FOLDER, "fruitfly3.mat"
        )
    )
    f1 = load_mat_struct(
        cache.fetch(
            f"{FLYTISSUE_BASE}/1_Gene_EC_annotataion_update/models/fruitfly1.mat",
            *FLYTISSUE_FOLDER,
            "fruitfly1.mat",
        )
    )

    def base_ids(struct: dict[str, Any]) -> list[tuple[str, str]]:
        """(compound id without compartment code, compartment code) per metabolite."""
        comps = mat_text(struct["comps"])
        out = []
        for mid, ci in zip(mat_text(struct["mets"]), np.atleast_1d(struct["metComps"])):
            code = comps[int(ci) - 1]
            if not mid.endswith(code):
                raise ValueError(f"{model_id}: {mid} does not end in its code {code}")
            out.append((mid[: -len(code)], code))
        return out

    met_xrefs: dict[str, dict[str, list[str]]] = {}
    fields = {
        "chebi": "metChEBIID",
        "kegg": "metKEGGID",
        "mnx": "metMetaNetXID",
        "bigg": "metBiGGID",
    }
    columns = {k: mat_text(f1[v]) for k, v in fields.items()}
    for i, (base, _) in enumerate(base_ids(f1)):
        met_xrefs.setdefault(base, {k: split_ids(c[i]) for k, c in columns.items()})
    mnx_chem_ids = set(ref.chem.values()) | set(ref.formula)

    names, formulas = mat_text(f3["metNames"]), mat_text(f3["metFormulas"])
    charges = np.atleast_1d(f3["metCharges"])
    species: list[tuple[str, str]] = []
    route: Counter[str] = Counter()
    without_fruitfly1 = 0
    for i, (base, code) in enumerate(base_ids(f3)):
        x = met_xrefs.get(base)
        if x is None:
            without_fruitfly1 += 1
            x = {k: [] for k in fields}
        chebis = [
            "CHEBI:" + c.split(":")[-1]
            for c in x["chebi"]
            if c.split(":")[-1].isdigit()
        ]
        xrefs = [f"chebi:{c.split(':')[1]}" for c in chebis]
        xrefs += [f"kegg.compound:{k}" for k in x["kegg"]]
        for v in x["mnx"]:
            # MetaNetX ids are kept only where MetaNetX 4.5 still has them.
            if v in mnx_chem_ids:
                ref.chem[f"metanetx.chemical:{v}"] = v
                xrefs.append(f"metanetx.chemical:{v}")
        xrefs += [f"bigg.metabolite:{b}" for b in x["bigg"]]
        mnxm = ref.resolve_compound(
            xrefs,
            name=names[i],
            formula=neutral_formula(formulas[i], str(int(charges[i]))),
            fallback_id=f"{model_id}:{base}",
        )
        ref.add_chebi(mnxm, chebis)
        ref.mapping[ref.last_resolution] += 1
        if ref.last_resolution == "xref":
            hit = next(x for x in xrefs if ref.chem.get(x) == mnxm)
            route[hit.split(":")[0]] += 1
        else:
            route[ref.last_resolution] += 1
        species.append((mnxm, code))

    rxn_ids = mat_text(f3["rxns"])
    f1_index = {rid: j for j, rid in enumerate(mat_text(f1["rxns"]))}
    f1_names = mat_text(f1["rxnNames"])
    f1_mnx, f1_kegg = mat_text(f1["rxnMetaNetXID"]), mat_text(f1["rxnKEGGID"])
    f1_bigg, f1_rhea = mat_text(f1["rxnBiGGID"]), mat_text(f1["rxnRheaID"])
    rules, ecs = mat_text(f3["grRules"]), mat_text(f3["eccodes"])
    met_ids = mat_text(f3["mets"])
    stoich = f3["S"].tocsc()
    out: list[ModelReaction] = []
    mnxr_route: Counter[str] = Counter()
    boundary_compartment = 0
    for j, rid in enumerate(rxn_ids):
        lo, hi = stoich.indptr[j], stoich.indptr[j + 1]
        terms = list(zip(stoich.indices[lo:hi], stoich.data[lo:hi]))
        left = [species[i] for i, c in terms if c < 0]
        right = [species[i] for i, c in terms if c > 0]
        rule = rules[j].strip()
        if any(code == "b" for _, code in left + right):
            boundary_compartment += 1
            continue
        if is_boundary(rid, len(left), len(right)) or not rule:
            continue
        tree = parse_gpr(rule)
        k = f1_index.get(rid)
        model_mnxr = [
            v
            for v in split_ids(f1_mnx[k] if k is not None else "")
            if v in ref.mnxr_ids
        ]
        kegg = [
            ref.kegg_mnxr[v]
            for v in split_ids(f1_kegg[k] if k is not None else "")
            if v in ref.kegg_mnxr
        ]
        bigg = [
            ref.bigg_mnxr[v]
            for v in split_ids(f1_bigg[k] if k is not None else "")
            if v in ref.bigg_mnxr
        ]
        mnxr: str | None
        if model_mnxr:
            mnxr, how = model_mnxr[0], "model_metanetx"
        elif kegg:
            mnxr, how = kegg[0], "kegg_reaction"
        elif bigg:
            mnxr, how = bigg[0], "bigg_id"
        else:
            mnxr, how = None, "none"
        mnxr_route[how] += 1
        eq = " + ".join(met_ids[i] for i, c in terms if c < 0)
        eq += " -> " + " + ".join(met_ids[i] for i, c in terms if c > 0)
        out.append(
            ModelReaction(
                id=rid,
                name=f1_names[k] if k is not None else "",
                genes=gpr_genes(tree),
                gpr=tree,
                rule=rule,
                ecs=ec_full(split_ids(ecs[j])),
                rheas={
                    ref.norm_rhea(x)
                    for x in split_ids(f1_rhea[k] if k is not None else "")
                },
                mnxr=mnxr,
                signature=mark_comparable(
                    make_signature(left, right, ref.ignored), model_id, ref
                ),
                equation=eq,
                compartments=frozenset(c for _, c in left + right),
            )
        )

    fly = FlySymbols(cache)
    resolution: Counter[str] = Counter()
    unresolved: dict[str, str] = {}
    keys: dict[str, list[str]] = {}
    by_fbgn: dict[str, list[str]] = defaultdict(list)
    for g in sorted({g for r in out for g in r.genes}):
        fb, how = fly.resolve(g)
        resolution[how] += 1
        keys[g] = [f"FlyBase:{fb}"] if fb else []
        if fb:
            by_fbgn[fb].append(g)
        else:
            unresolved[g] = how
    return ModelData(
        out,
        keys,
        {
            "gene_id_resolution": dict(sorted(resolution.items())),
            "gene_symbols_unresolved": unresolved,
            "gene_symbols_sharing_an_fbgn": {
                fb: gs for fb, gs in sorted(by_fbgn.items()) if len(gs) > 1
            },
            "boundary_compartment_reactions": boundary_compartment,
            "compounds_without_fruitfly1_entry": without_fruitfly1,
            "compound_mapping_by_xref": dict(sorted(route.items())),
            "reaction_mnxr_route": dict(sorted(mnxr_route.items())),
        },
    )


# ---------------------------------------------------------------------------
# Registry


@dataclass(frozen=True)
class ModelConfig:
    """A supported model: its organism, loader and gene review folder."""

    model: str
    organism: str
    taxon: int
    genes_dir: str
    load: Callable[[Cache, Reference], ModelData]


def _bigg(model_id: str) -> Callable[[Cache, Reference], ModelData]:
    return lambda cache, ref: load_bigg(cache, model_id, ref)


MODELS = {
    "iML1515": ModelConfig(
        "iML1515", "Escherichia coli K-12 MG1655", 83333, "ECOLI", _bigg("iML1515")
    ),
    "iMM904": ModelConfig(
        "iMM904", "Saccharomyces cerevisiae S288C", 559292, "yeast", _bigg("iMM904")
    ),
    "Recon3D": ModelConfig("Recon3D", "Homo sapiens", 9606, "human", _bigg("Recon3D")),
    "iRP911": ModelConfig(
        "iRP911", "Methylorubrum extorquens AM1", 272630, "METEA", load_irp911
    ),
    "pomGEM": ModelConfig(
        "pomGEM", "Schizosaccharomyces pombe 972h-", 284812, "SCHPO", load_pomgem
    ),
    "iDrosophila1": ModelConfig(
        "iDrosophila1", "Drosophila melanogaster", 7227, "DROME", load_idrosophila1
    ),
    "Fruitfly3": ModelConfig(
        "Fruitfly3", "Drosophila melanogaster", 7227, "DROME", load_fruitfly3
    ),
}
# The four models of the original alignment, in its order.
DEFAULT_MODELS = ["iML1515", "iMM904", "Recon3D", "iRP911"]
