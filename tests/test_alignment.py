"""``gemgo align`` and ``gemgo compartments`` from end to end, on made-up data."""

from __future__ import annotations

import json
from collections import Counter
from collections.abc import Iterator
from pathlib import Path
from typing import NamedTuple

import pytest
import yaml
from mini_cache import (
    go_term,
    number_compounds,
    sides,
    write_chebi,
    write_metanetx,
    write_rhea,
    write_table,
)
from typer.testing import CliRunner

from gemgo.chem import Participants, Reference, Signature, make_signature
from gemgo.cli import app
from gemgo.fetch import Cache

# One line for each gene of the model: its reactions there, the reactions it is
# annotated with, the match level of each model reaction, and the category. A
# mark gives a model reaction a cross-reference: "rhea", "mnxr" and "ec" to the
# gene's first annotated reaction, "child" to a more specific Rhea reaction,
# "other" to an unrelated one with a different EC number.
CASES = """
# each match level in turn
rhea        | rhea: a1 = x1               | a1 = b1               | RHEA             | AGREE
child       | child: a2 = x2              | a2 = b2               | RHEA             | AGREE
mnxr        | mnxr: a3 = x3               | a3 = b3               | MNXR             | AGREE
chemical    | alpha + salt + h2o = b4 + h | b4 = sugar + acid     | CHEMICAL         | AGREE
named       | a5 = named                  | a5 = named            | CHEMICAL         | AGREE
transport   | a6 = a6[p]                  | a6[p] = a6            | CHEMICAL         | AGREE
periplasm   | a26[p] = b26[p]             | a26 = b26             | CHEMICAL         | AGREE
flippase    | lipid16 = lipid16[p]        | lipid = lipid[p]      | CHEMICAL_CLASS   | AGREE
loose       | ring = closed               | chain = open          | CHEMICAL_LOOSE   | AGREE
half        | a7 + b7 = c7                | a7 + b7 = d7          | CHEMICAL_PARTIAL | DISJOINT
less        | other: a8 + b8 = c8         | a8 + b8 = d8 + e8     | NONE             | DISJOINT
currency    | a9 + atp = b9 + adp         | c9 + atp = d9 + adp   | NONE             | DISJOINT
ec          | ec: a10 = b10               | c10 = d10             | EC               | EC_ONLY
# more than one reaction
extra       | a11 = b11; c11 = d11        | a11 = b11             | CHEMICAL NONE    | MODEL_EXTRA
outside     | a12 = b12                   | a12 = b12; a20 = c12  | CHEMICAL         | AGREE
elsewhere   | a13 = b13                   | a13 = b13; a20 = b20; chain = open; lipid = lipid[p] | CHEMICAL | ANNOTATION_ON_OTHER_GENES
both        | a14 = b14; c14 = d14        | a14 = b14; a20 = b20  | CHEMICAL NONE    | PARTIAL_OVERLAP
# what cannot be compared
unmapped    | a15 + b15 = unknown         | a15 + b15 = c15       | UNMAPPED         | UNCOMPARABLE
partly      | a16 = b16; a16 = unknown    | a16 = b16             | CHEMICAL UNMAPPED | AGREE_WHERE_COMPARABLE
protein     | a17 = b17                   | a protein is modified | NONE             | UNCOMPARABLE
unannotated | a18 = b18                   |                       |                  | NO_ANNOTATED_REACTION
# more than one gene (RULES)
isozyme1    | a20 = b20                   | a20 = b20             | CHEMICAL         | AGREE
isozyme2    | a20 = b20                   | c20 = d20             | NONE             | DISJOINT
subunit1    | a21 = b21                   | a21 = b21             | CHEMICAL         | AGREE
subunit2    | a21 = b21                   | c21 = d21             | NONE             | AGREE
# a complex whose reaction is the sum of the reactions of its first two subunits
step1       | a22 + b22 = salt + lipid18  | a22 = acid + e22      | NONE             | AGREE
step2       | a22 + b22 = salt + lipid18  | e22 + b22 = lipid     | NONE             | AGREE
no_step     | a22 + b22 = salt + lipid18  | c22 = d22             | NONE             | DISJOINT
# a pump: only the carrier's reaction is a part of it
carrier     | a23[p] + atp = a23 + adp + pi | a23[p] = a23        | CHEMICAL_PARTIAL | AGREE
atpase      | a23[p] + atp = a23 + adp + pi | atp + h2o = adp + pi | NONE            | DISJOINT
mutarotase  | a23[p] + atp = a23 + adp + pi | a23 = b23; a protein is modified | CHEMICAL_PARTIAL | DISJOINT
# a complex whose reaction its subunits' reactions do not add up to
missing1    | a24 + b24 = c24 + d24       | a24 = e24             | NONE             | DISJOINT
missing2    | a24 + b24 = c24 + d24       | f24 = c24             | NONE             | DISJOINT
# annotated only from UniProt's own data, so not in go_independent
derived     | a25 = b25                   | a25 = b25             | CHEMICAL         | AGREE
"""
RULES = {
    "a18 = b18": "unannotated or not_in_uniprot",
    "a20 = b20": "isozyme1 or isozyme2",
    "a21 = b21": "subunit1 and subunit2",
    "a22 + b22 = salt + lipid18": "step1 and step2 and no_step",
    "a23[p] + atp = a23 + adp + pi": "carrier and atpase and mutarotase",
    "a24 + b24 = c24 + d24": "missing1 and missing2",
}
# One line for each gene with annotated locations: the locations with their
# evidence, and the category from all evidence and from experiments only. Every
# reaction above is in the cytosol, unless it names the periplasm.
LOCATIONS = """
rhea      | cytosol IDA                        | CONSISTENT                 | CONSISTENT
transport | plasma membrane IDA                | CONSISTENT                 | CONSISTENT
periplasm | cytosol IDA                        | MODEL_LOCATION_UNSUPPORTED | MODEL_LOCATION_UNSUPPORTED
half      | periplasmic space IDA              | MODEL_LOCATION_UNSUPPORTED | MODEL_LOCATION_UNSUPPORTED
less      | periplasmic space IEA              | MODEL_LOCATION_UNSUPPORTED | NO_INFORMATIVE_LOCATION
named     | cytosol IDA; periplasmic space HDA | ANNOTATED_LOCATION_ABSENT  | ANNOTATED_LOCATION_ABSENT
"""
# The reaction that a gene's review keeps, and what changes from GO to the review.
REVIEWS = {
    "rhea": ("a1 = b1", "agree_both"),
    "half": ("a7 + b7 = d7", "disagree_both"),
    "isozyme1": ("c20 = d20", "go_agrees_review_disagrees"),
    "isozyme2": ("a20 = b20", "go_disagrees_review_agrees"),
}
GO_BASIC = """
[Term]
id: GO:0005829
name: cytosol
relationship: part_of GO:0005737 ! cytoplasm

[Term]
id: GO:0005737
name: cytoplasm

[Term]
id: GO:0042597
name: periplasmic space

[Term]
id: GO:0005886
name: plasma membrane
"""
GO_ID = {
    "cytosol": "GO:0005829",
    "periplasmic space": "GO:0042597",
    "plasma membrane": "GO:0005886",
}


class Case(NamedTuple):
    model: list[str]
    annotated: list[str]
    levels: list[str]
    category: str


def table(text: str) -> dict[str, list[str]]:
    """First column -> the other columns, comments left out."""
    lines = [x for x in text.splitlines() if x and not x.startswith("#")]
    rows = [[cell.strip() for cell in line.split("|")] for line in lines]
    return {first: rest for first, *rest in rows}


def items(cell: str) -> list[str]:
    return cell.split("; ") if cell else []


GENES = {
    gene: Case(items(model), items(annotated), levels.split(), category)
    for gene, (model, annotated, levels, category) in table(CASES).items()
}
RHEA = {
    eq: 10000 + 4 * i
    for i, eq in enumerate(sorted({eq for c in GENES.values() for eq in c.annotated}))
}
ACCESSION = {gene: f"P{i:05}" for i, gene in enumerate(GENES, 1)}
CHILD_OF_FIRST = 40000  # added to a Rhea id for a more specific reaction
EC = "1.1.1.1"


def model_reactions() -> dict[str, dict]:
    """The model's reactions in BiGG's JSON form, by their id, the equation."""
    out: dict[str, dict] = {}
    for gene, case in GENES.items():
        for marked in case.model:
            mark, _, eq = marked.rpartition(": ")
            first = RHEA[case.annotated[0]] if case.annotated else 0
            annotation = {
                "rhea": {"rhea": [str(first + 1)]},  # its left to right id
                "child": {"rhea": [str(first + CHILD_OF_FIRST)]},
                "ec": {"ec-code": [EC]},
                "other": {"rhea": [str(RHEA["a1 = b1"])], "ec-code": ["2.2.2.2"]},
            }
            left, right = sides(eq)
            out[eq] = {
                "id": eq,
                "name": f"reaction {eq}",
                "metabolites": {f"{n}_{c}": -1.0 for n, c in left}
                | {f"{n}_{c}": 1.0 for n, c in right},
                "gene_reaction_rule": RULES.get(eq, gene),
                "annotation": annotation.get(mark, {}),
            }
    return out


@pytest.fixture(scope="module")
def number() -> dict[str, int]:
    return number_compounds([*model_reactions(), *RHEA])


@pytest.fixture(scope="module")
def cache_dir(
    number: dict[str, int], tmp_path_factory: pytest.TempPathFactory
) -> Iterator[Path]:
    root = tmp_path_factory.mktemp("cache")
    parent = RHEA["a2 = b2"]
    write_rhea(
        root,
        RHEA.values(),
        ec={RHEA["c10 = d10"]: EC, RHEA["a8 + b8 = d8 + e8"]: EC},
        is_a={parent + CHILD_OF_FIRST: parent},
    )
    write_metanetx(root, number, RHEA, {"a3 = x3": RHEA["a3 = b3"]})
    write_chebi(root, number)
    (root / "go-basic.obo").write_text(GO_BASIC)

    reactions = model_reactions()
    species = {s for r in reactions.values() for s in r["metabolites"]}
    model = {
        "metabolites": [
            {"id": s, "name": f"compound {s[:-2]}", "compartment": s[-1]}
            for s in sorted(species)
        ],
        "reactions": list(reactions.values()),
    }
    (root / "iML1515.json").write_text(json.dumps(model))

    uniprot, activities, locations = [], [], []
    for gene, case in GENES.items():
        ids = [RHEA[eq] for eq in case.annotated]
        ec = f"{EC}; 1.1.1.-" if gene == "ec" else ""
        rhea = " ".join(f"RHEA:{r + 1}" for r in ids)
        uniprot.append([ACCESSION[gene], gene, gene.upper(), "", ec, rhea])
        row = ["UniProtKB", ACCESSION[gene], gene]
        reference = "GO_REF:0000003" if gene == "derived" else "PMID:1"
        activities += [
            [*row, "enables", go_term(r), "ECO:0000314", reference, ""] for r in ids
        ]
        for location in items(table(LOCATIONS).get(gene, [""])[0]):
            name, _, evidence = location.rpartition(" ")
            locations.append(
                [*row, "located_in", GO_ID[name], evidence, "PMID:1", "UniProt"]
            )
        if gene == "unannotated":
            term = go_term(RHEA["a1 = b1"])
            activities.append([*row, "NOT|enables", term, "ECO:0000314", "PMID:1", ""])
    names = ["Gene Names (ordered locus)", "Gene Names (primary)"]
    write_table(
        root / "uniprot_83333.tsv",
        ["Entry", *names, "GeneID", "EC number", "Rhea ID"],
        *uniprot,
    )
    goa = ["GENE PRODUCT DB", "GENE PRODUCT ID", "SYMBOL", "QUALIFIER", "GO TERM"]
    write_table(
        root / "molecular_function.tsv",
        [*goa, "ECO ID", "REFERENCE", "WITH/FROM"],
        *activities,
    )
    write_table(
        root / "cellular_component.tsv",
        [*goa, "GO EVIDENCE CODE", "REFERENCE", "ASSIGNED BY"],
        *locations,
    )

    def fetch_goa(cache: Cache, taxon: int, aspect: str = "molecular_function") -> Path:
        return root / f"{aspect}.tsv"

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr("gemgo.fetch.fetch_goa", fetch_goa)
        mp.setattr("urllib.request.urlopen", None)  # a missing file is an error
        yield root


def run(cache_dir: Path, command: str, *args: object) -> None:
    result = CliRunner().invoke(
        app,
        [command, "--cache-dir", str(cache_dir), *map(str, args)],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output


@pytest.fixture(scope="module")
def genefunctions(cache_dir: Path, tmp_path_factory: pytest.TempPathFactory) -> Path:
    path = tmp_path_factory.mktemp("genefunctions") / "ecoli.yaml"
    run(cache_dir, "build-genefunctions", "--taxon", 83333, "-o", path)
    return path


@pytest.fixture(scope="module", params=["tables", "genefunctions"])
def aligned(
    request: pytest.FixtureRequest,
    cache_dir: Path,
    genefunctions: Path,
    tmp_path_factory: pytest.TempPathFactory,
) -> tuple[dict, dict]:
    """The summary and genes, from the raw tables and from a GeneFunctionSet."""
    out = tmp_path_factory.mktemp("out")
    extra = ["--genefunctions", genefunctions] if request.param != "tables" else []
    run(cache_dir, "align", "--model", "iML1515", "--out-dir", out, *extra)
    summary = yaml.safe_load((out / "summary.yaml").read_text())
    genes = yaml.safe_load((out / "iML1515_genes.yaml").read_text())
    return summary["models"][0], genes


@pytest.mark.parametrize("gene", GENES)
def test_gene(gene: str, aligned: tuple[dict, dict]) -> None:
    case, sources = GENES[gene], dict(aligned[1][gene]["sources"])
    if gene == "derived":
        assert sources.pop("go_independent") == {"category": "NO_ANNOTATED_REACTION"}
    for source, result in sources.items():
        assert result["category"] == case.category, source
        assert result.get("model_reaction_levels", {}) == Counter(case.levels), source


def test_summary(aligned: tuple[dict, dict]) -> None:
    summary, genes = aligned
    assert set(genes) == {*GENES, "not_in_uniprot"}
    assert genes["not_in_uniprot"]["sources"] == {}
    assert genes["ec"]["symbol"] == "EC"
    routes = {k: n for k, n in summary["compound_mapping"].items() if n}
    assert routes.pop("xref") and routes == {"name": 1, "model_only": 1}
    go = summary["sources"]["go"]
    assert go["gene_categories"] == Counter(case.category for case in GENES.values())
    ec_categories = go["ec_category_by_reaction_category"]
    assert ec_categories.pop("NO_EC_EITHER")
    assert ec_categories == {
        "EXACT": {"EC_ONLY": 1},
        "UNIPROT_MISSING_EC": {"DISJOINT": 1},
    }


def test_details(aligned: tuple[dict, dict]) -> None:
    """Everything that is written about a gene."""

    def rhea(eq: str) -> str:
        return f"RHEA:{RHEA[eq]}"

    genes = {gene: aligned[1][gene]["sources"]["go"] for gene in GENES}
    assert genes["both"] == {
        "category": "PARTIAL_OVERLAP",
        "model_reaction_levels": {"CHEMICAL": 1, "NONE": 1},
        "matched_reactions": {"a14 = b14": f"CHEMICAL {rhea('a14 = b14')}"},
        "unsupported_model_reactions": [
            {
                "id": "c14 = d14",
                "name": "reaction c14 = d14",
                "rule": "both",
                "level": "NONE",
                "nearest_rhea": None,
            }
        ],
        "annotated_reactions": {"IN_MODEL_OTHER_GENES": 1, "ON_GENE": 1},
        "annotated_reactions_on_other_genes": [rhea("a20 = b20")],
    }
    assert genes["subunit2"] == {
        "category": "AGREE",
        "model_reaction_levels": {"NONE": 1},
        "explained_by_complex_partner": {"a21 = b21": "subunit1"},
        "annotated_reactions": {"NOT_IN_MODEL": 1},
        "annotated_reactions_not_in_model": [rhea("c21 = d21")],
    }
    assert genes["step1"] == {
        "category": "AGREE",
        "model_reaction_levels": {"NONE": 1},
        "explained_as_complex_partial_reactions": ["a22 + b22 = salt + lipid18"],
        "annotated_reactions": {"NOT_IN_MODEL": 1},
        "annotated_reactions_not_in_model": [rhea("a22 = acid + e22")],
    }
    assert genes["partly"] == {
        "category": "AGREE_WHERE_COMPARABLE",
        "model_reaction_levels": {"CHEMICAL": 1, "UNMAPPED": 1},
        "matched_reactions": {"a16 = b16": f"CHEMICAL {rhea('a16 = b16')}"},
        "annotated_reactions": {"ON_GENE": 1},
    }
    assert genes["half"]["unsupported_model_reactions"][0]["nearest_rhea"] == str(
        RHEA["a7 + b7 = d7"]
    )
    assert genes["half"]["annotated_reactions_not_in_model"] == [rhea("a7 + b7 = d7")]
    on_others = ["a20 = b20", "chain = open", "lipid = lipid[p]"]
    assert genes["elsewhere"]["annotated_reactions_on_other_genes"] == sorted(
        map(rhea, on_others)
    )


def test_reviews(cache_dir: Path, tmp_path: Path) -> None:
    for gene, (equation, _) in REVIEWS.items():
        path = tmp_path / "genes" / "ECOLI" / gene / f"{gene}-ai-review.yaml"
        path.parent.mkdir(parents=True)
        function = {"molecular_function": {"id": go_term(RHEA[equation])}}
        doc = {"id": ACCESSION[gene], "core_functions": [function]}
        path.write_text(yaml.safe_dump(doc))
    args = ["--model", "iML1515", "--reviews-dir", tmp_path / "genes"]
    run(cache_dir, "align", *args, "--out-dir", tmp_path)
    summary = yaml.safe_load((tmp_path / "summary.yaml").read_text())["models"][0]
    reviewed = summary["reviewed_genes"]
    assert reviewed["genes"] == summary["genes_with_review"] == len(REVIEWS)
    assert reviewed["categories_by_source"]["go"] == {"AGREE": 2, "DISJOINT": 2}
    assert reviewed["go_to_review"] == {move: 1 for _, move in REVIEWS.values()}
    assert reviewed["go_to_review_genes"] == {
        "go_agrees_review_disagrees": ["ISOZYME1"],
        "go_disagrees_review_agrees": ["ISOZYME2"],
    }


def test_compartments(cache_dir: Path, genefunctions: Path, tmp_path: Path) -> None:
    args = ["--model", "iML1515", "--genefunctions", genefunctions]
    run(cache_dir, "compartments", *args, "--out-dir", tmp_path)
    genes = yaml.safe_load((tmp_path / "iML1515_compartments.yaml").read_text())
    expected = table(LOCATIONS)
    for gene, row in genes.items():
        none = "NO_INFORMATIVE_LOCATION"
        _, everything, experiments = expected.get(gene, ["", none, none])
        assert row["all_evidence"]["category"] == everything, gene
        assert row["experimental"]["category"] == experiments, gene
    absent = genes["named"]["all_evidence"]["absent_locations"]
    assert absent == {GO_ID["periplasmic space"]: "high_throughput_only"}

    summary = yaml.safe_load((tmp_path / "compartments_summary.yaml").read_text())
    counts = summary["models"]["iML1515"]["all_evidence"]
    assert counts["coverage"]["genes_with_informative_location"] == len(expected)
    unsupported = counts["model_location_unsupported_by_kind"]
    assert unsupported == {"default_only": 2, "specific": 1}
    (specific,) = counts["strongest_specific_unsupported"]
    assert specific["gene"] == "periplasm"
    assert counts["absent_locations_by_cause"]["high_throughput_only"] == {
        "GO:0042597 periplasmic space": 1
    }


@pytest.mark.parametrize(
    "model,rhea,level",
    [
        ("a1 = b1", "a1 = b1 + c7", None),
        ("a1 + b1 = c7", "a1 = b1 + c7", None),
        # transported compounds must agree
        ("a1 = a1[p]", "b1 = b1[p]", None),
        ("a1 = a1[p]", "a1 = b1", None),
        # two specific compounds do not both pair with one generic compound
        ("lipid16 = lipid18", "lipid = a1", None),
        ("lipid16 + lipid18 = a1", "lipid = a1", None),
        # formulas alone are enough only if the two sides differ
        ("ring = closed", "chain = open", "CHEMICAL_LOOSE"),
        ("ring = chain", "ring2 = chain2", None),
        # compounds of which nothing is known
        ("a1 + protein1 = b1", "a1 + protein2 = b1", "CHEMICAL_LOOSE"),
        ("protein1 = protein2", "protein3 = protein4", None),
    ],
)
def test_chem_match(
    model: str, rhea: str, level: str | None, cache_dir: Path, number: dict[str, int]
) -> None:
    ref = Reference(Cache(cache_dir))

    def signature(equation: str) -> Signature:
        left, right = (
            [(f"MNXM{number.get(name, name)}", comp) for name, comp in side]
            for side in sides(equation)
        )
        return make_signature(left, right, ref.ignored)

    assert ref.chem_match(signature(model), signature(rhea)) == level


def participants(text: str, number: dict[str, int]) -> Participants:
    """Stated participants written as "a1 + b1 -> c1" (an empty side allowed)."""
    inputs, outputs = (
        frozenset(f"CHEBI:{number[n.strip()]}" for n in side.split("+") if n.strip())
        for side in text.split("->")
    )
    return Participants(inputs, outputs)


@pytest.mark.parametrize(
    "model,stated,found",
    [
        ("a8 + b8 = c8", "a8 -> c8", True),
        ("a8 + b8 = c8", "c8 -> b8", True),  # either direction
        ("a8 + b8 = c8", "a8 + c8 -> b8", False),  # wrong sides
        ("a8 + b8 = c8", "a8 -> d8", False),
        # partial lists: inputs only, or a currency compound alone on a side
        ("a8 + b8 = c8", "a8 + b8 -> ", False),
        ("a9 + atp = b9 + adp", "atp -> adp", False),
        ("a9 + atp = b9 + adp", "a9 + atp -> adp", False),
        ("a9 + atp = b9 + adp", "a9 + atp -> b9", True),
        # a chemical that is input and output is transported
        ("a6 = a6[p]", "a6 -> a6", True),
        ("a7 + b7 = c7", "a7 -> a7", False),
        # classes and conjugates pair, formulas do not
        ("lipid16 = lipid16[p]", "lipid -> lipid", True),
        ("lipid16 + lipid18 = a1", "lipid -> a1", True),
        ("a22 + b22 = salt + lipid18", "a22 -> acid", True),
        ("ring = closed", "chain -> open", False),
    ],
)
def test_participant_match(
    model: str, stated: str, found: bool, cache_dir: Path, number: dict[str, int]
) -> None:
    ref = Reference(Cache(cache_dir))
    left, right = (
        [(f"MNXM{number[name]}", comp) for name, comp in side] for side in sides(model)
    )
    signature = make_signature(left, right, ref.ignored)
    assert ref.participant_match(signature, participants(stated, number)) is found


# GO-CAM activities for some genes of CASES: the chemicals stated (has_input ->
# has_output), the Rhea reaction of the activity if it has one, then the match
# level of each model reaction and the category for the gocam source. A Rhea
# match comes first; the stated chemicals are compared when it fails.
GOCAM = """
less        | a8 -> c8                  |           | PARTICIPANTS   | AGREE
transport   | a6 -> a6                  |           | PARTICIPANTS   | AGREE
flippase    | lipid -> lipid            |           | PARTICIPANTS   | AGREE
step1       | a22 -> acid               |           | PARTICIPANTS   | AGREE
half        | a7 -> d7                  |           | NONE           | DISJOINT
both        | a14 -> b14; a12 -> b12    |           | PARTICIPANTS NONE | PARTIAL_OVERLAP
rhea        | a1 ->                     |           |                | NO_ANNOTATED_REACTION
currency    | a9 + atp -> adp           |           |                | NO_ANNOTATED_REACTION
isozyme2    | a20 -> b20                | c20 = d20 | PARTICIPANTS   | AGREE
isozyme1    | c20 -> d20                | a20 = b20 | CHEMICAL       | AGREE
"""


def test_gocam_participants(
    cache_dir: Path, genefunctions: Path, number: dict[str, int], tmp_path: Path
) -> None:
    """GO-CAM's stated chemicals are compared only for the gocam source: the
    go source selects the same activities and is unchanged."""
    doc = yaml.safe_load(genefunctions.read_text())
    records = {g["symbol"].lower(): g for g in doc["genes"]}
    for gene, (stated, reaction, _, _) in table(GOCAM).items():
        for text in items(stated):
            p = participants(text, number)
            act: dict = {
                "participants": [
                    {"chemical": c, "role": role}
                    for role, side in (("INPUT", p.inputs), ("OUTPUT", p.outputs))
                    for c in sorted(side)
                ],
                # also in GOA, so that the go source selects it too
                "support": [
                    {"source": "GOCAM", "record": "gomodel:1/1"},
                    {"source": "GOA", "evidence_code": "IDA", "reference": "PMID:1"},
                ],
            }
            if reaction:
                act["reactions"] = [f"RHEA:{RHEA[reaction]}"]
            records[gene].setdefault("activities", []).append(act)
    path = tmp_path / "gocam.yaml"
    path.write_text(yaml.safe_dump(doc))
    args = ["--model", "iML1515", "--genefunctions", path, "--out-dir", tmp_path]
    run(cache_dir, "align", *args, "--source", "go", "--source", "gocam")
    genes = yaml.safe_load((tmp_path / "iML1515_genes.yaml").read_text())
    for gene, case in GENES.items():
        go = genes[gene]["sources"]["go"]
        assert go["category"] == case.category, gene
    expected = table(GOCAM)
    for gene, result in genes.items():
        _, _, levels, category = expected.get(gene, ["", "", "", ""])
        gocam = result["sources"].get("gocam", {"category": ""})
        if gene not in expected:
            assert gocam["category"] in ("NO_ANNOTATED_REACTION", ""), gene
            continue
        assert gocam["category"] == category, gene
        assert gocam.get("model_reaction_levels", {}) == Counter(levels.split()), gene
    label = participants("a12 -> b12", number).label()
    assert genes["both"]["sources"]["gocam"]["annotated_reactions_on_other_genes"] == [
        label
    ]
    matched = genes["less"]["sources"]["gocam"]["matched_reactions"]
    assert matched == {
        "a8 + b8 = c8": "PARTICIPANTS " + participants("a8 -> c8", number).label()
    }
