"""Made-up reference data in the real file formats, small enough to read.

Reactions are written as ``"a + atp = b[p]"``: compound names, with a
compartment unless it is the cytosol. Every compound has a number, which is
its ChEBI id and its MetaNetX id (``MNXM<number>``), a BiGG id (its name) and a
formula that no other compound has. The tables below list the exceptions and
the links between compounds.
"""

from __future__ import annotations

import gzip
import re
from collections.abc import Iterable
from pathlib import Path

from gemgo.chem import CURRENCY_CHEBI, IGNORED_CHEBI

CURRENCY = {"h": 15378, "h2o": 15377, "atp": 30616, "adp": 456216, "pi": 43474}

STEREO_VARIANT_OF = {"alpha": "sugar"}  # MetaNetX chem_isom
CONJUGATE_BASE_OF = {"salt": "acid"}  # ChEBI relationship
SUBCLASS_OF = {"lipid16": "lipid", "lipid18": "lipid"}  # ChEBI is_a
SAME_FORMULA_AS = {"chain": "ring", "ring2": "ring", "chain2": "ring", "open": "closed"}
ONLY_BY_NAME = {"named"}  # no BiGG id; ChEBI has its name
IN_NO_DATABASE = {"unknown"}


def sides(equation: str) -> list[list[tuple[str, str]]]:
    """The (compound, compartment) pairs of each side."""
    out = []
    for side in equation.split(" = "):
        terms = [re.fullmatch(r"(\w+)(?:\[(\w)\])?", t) for t in side.split(" + ")]
        out.append([(m[1], m[2] or "c") for m in terms if m])
    return out


def number_compounds(equations: Iterable[str]) -> dict[str, int]:
    """Compound name -> number, for every compound in the equations or tables."""
    equations = [eq for eq in equations if " = " in eq]
    names = {name for eq in equations for side in sides(eq) for name, _ in side}
    for links in (STEREO_VARIANT_OF, CONJUGATE_BASE_OF, SUBCLASS_OF, SAME_FORMULA_AS):
        names |= set(links) | set(links.values())
    names -= set(CURRENCY) | IN_NO_DATABASE
    return CURRENCY | {n: i for i, n in enumerate(sorted(names), 1)}


def go_term(rhea_id: int) -> str:
    """The GO activity that rhea2go maps to a Rhea reaction."""
    return f"GO:{rhea_id:07}"


def write_table(path: Path, *rows: Iterable[object]) -> None:
    """Tab-separated rows, gzipped if the file name says so."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "".join("\t".join(map(str, row)) + "\n" for row in rows).encode()
    path.write_bytes(gzip.compress(text) if path.suffix == ".gz" else text)


def write_rhea(
    root: Path, ids: Iterable[int], ec: dict[int, str], is_a: dict[int, int]
) -> None:
    """The Rhea tables for master ids; the next three ids are the directions."""
    ids = list(ids)
    write_table(
        root / "rhea-directions.tsv",
        ["RHEA_ID_MASTER", "RHEA_ID_LR", "RHEA_ID_RL", "RHEA_ID_BI"],
        *([r, r + 1, r + 2, r + 3] for r in ids),
    )
    header = ["RHEA_ID", "DIRECTION", "MASTER_ID", "ID"]
    write_table(root / "rhea2go.tsv", header, *([r, "UN", r, go_term(r)] for r in ids))
    write_table(root / "rhea2ec.tsv", header, *([r, "UN", r, e] for r, e in ec.items()))
    write_table(
        root / "rhea-relationships.tsv",
        ["FROM_REACTION_ID", "TYPE", "TO_REACTION_ID"],
        *([child, "is_a", parent] for child, parent in is_a.items()),
    )


def write_metanetx(
    root: Path, number: dict[str, int], rhea: dict[str, int], bigg: dict[str, int]
) -> None:
    """The MetaNetX tables.

    ``rhea`` gives each equation's Rhea id, and ``bigg`` the Rhea reaction that
    is the same MetaNetX reaction as a BiGG one. MetaNetX has no entry for a
    Rhea reaction that is described in words.
    """
    ids = {*number.values(), *map(int, IGNORED_CHEBI | CURRENCY_CHEBI)}
    write_table(
        root / "mnx45_chem_xref_slim.tsv",
        *([f"chebi:{i}", f"MNXM{i}"] for i in sorted(ids)),
        *(
            [f"bigg.metabolite:{n}", f"MNXM{i}"]
            for n, i in number.items()
            if n not in ONLY_BY_NAME
        ),
    )
    formula = {n: f"C{i}H{2 * i}" for n, i in number.items()}
    formula |= {a: formula[b] for a, b in SAME_FORMULA_AS.items()}
    write_table(
        root / "mnx45_chem_prop_slim.tsv",
        *([f"MNXM{i}", formula[n], 0] for n, i in number.items()),
    )
    write_table(
        root / "mnx45_chem_isom.tsv",
        ["#parent", "child", "description"],
        *(
            [f"MNXM{number[b]}", f"MNXM{number[a]}", f"{b} -> {a}"]
            for a, b in STEREO_VARIANT_OF.items()
        ),
    )

    def rhea_side(side: list[tuple[str, str]]) -> str:
        return " + ".join(
            f"1 chebi:{number[n]}@rheaC:{'in' if c == 'c' else 'out'}" for n, c in side
        )

    write_table(
        root / "mnx45_reac_xref.tsv",
        ["#source", "ID", "description"],
        ["EMPTY", "EMPTY", "Empty equation"],
        *([f"bigg.reaction:{b}", f"MNXR{r}", f"{b}|| = "] for b, r in bigg.items()),
        *(
            [f"rhea:{r}", f"MNXR{r}", " <?> ".join(map(rhea_side, sides(eq)))]
            for eq, r in rhea.items()
            if " = " in eq
        ),
    )


def write_chebi(root: Path, number: dict[str, int]) -> None:
    """The ChEBI ontology and names."""
    text = "format-version: 1.2\n"
    for n, i in number.items():
        text += f"\n[Term]\nid: CHEBI:{i}\nname: compound {n}\n"
        if b := SUBCLASS_OF.get(n):
            text += f"is_a: CHEBI:{number[b]} ! compound {b}\n"
        if b := CONJUGATE_BASE_OF.get(n):
            text += f"relationship: RO:0018033 CHEBI:{number[b]} ! compound {b}\n"
    (root / "chebi_core.obo.gz").write_bytes(gzip.compress(text.encode()))
    write_table(
        root / "chebi_names.tsv.gz",
        ["id", "compound_id", "name", "ascii_name"],
        *([k, i, f"compound {n}", ""] for k, (n, i) in enumerate(number.items())),
    )
