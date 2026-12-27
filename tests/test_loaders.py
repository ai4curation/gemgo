"""One loader per file format, each on a model of three made-up reactions.

R1 is kept. Exchange and biomass reactions and those without genes are left out.
"""

from __future__ import annotations

import hashlib
import json
import zipfile
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import pytest
import scipy.io
import scipy.sparse
from mini_cache import (
    number_compounds,
    sides,
    write_chebi,
    write_metanetx,
    write_rhea,
    write_table,
)

from gemgo.chem import Reference
from gemgo.fetch import Cache
from gemgo.models import MODELS, SBML_NS

R1 = "a[p] + atp = b + adp"
RHEA_ID, EC = 10000, "2.7.1.1"
NUMBER = number_compounds([R1])
SPECIES = [species for side in sides(R1) for species in side]


def write_xlsx(path: Path, sheets: dict[str, list[list[Any]]]) -> None:
    book = openpyxl.Workbook()
    book.remove(book["Sheet"])
    for name, rows in sheets.items():
        sheet = book.create_sheet(name)
        for row in rows:
            sheet.append(row)
    path.parent.mkdir(parents=True, exist_ok=True)
    book.save(path)


def json_model(species_id: str, rule: str, annotation: dict[str, Any]) -> str:
    """BiGG's JSON; ``species_id`` is a format such as ``"{0}_{1}"``."""

    def reaction(rid: str, stoichiometry: dict[str, int], rule: str) -> dict:
        return {
            "id": rid,
            "metabolites": stoichiometry,
            "gene_reaction_rule": rule,
            "annotation": annotation,
        }

    left, right = ([species_id.format(*s) for s in side] for side in sides(R1))
    return json.dumps(
        {
            "metabolites": [
                {"id": species_id.format(n, c), "name": n, "compartment": c}
                for n, c in SPECIES
            ],
            "reactions": [
                reaction("R1", dict.fromkeys(left, -1) | dict.fromkeys(right, 1), rule),
                reaction("EX_a", {left[0]: -1}, rule),
                reaction("BIOMASS", {left[0]: -1, right[0]: 1}, rule),
                reaction("R3", {left[0]: -1, right[0]: 1}, ""),
            ],
        }
    )


def recon3d(root: Path, mp: pytest.MonkeyPatch) -> None:
    annotation = {"rhea": [str(RHEA_ID + 1)], "ec-code": EC}
    text = json_model("{0}_{1}", "2539_AT1 or 2539_AT2", annotation)
    (root / "Recon3D.json").write_text(text)


def irp911(root: Path, mp: pytest.MonkeyPatch) -> None:
    compounds = [[n, None, None, None, None, f"{NUMBER[n]}.0"] for n, _ in SPECIES]
    rule = "[ P-0080 ( META1_0001 and META1_0002 ) ] or [ P-0802 ( META2-0003 ) ]"
    reactions = [
        ["R1", "kinase", "a[p] + 2 atp = b + adp", None, None, f"{EC}, 2.7.1.-"],
        ["R2", "exchange", "a[p] = ", None, None, None],
        ["R3", "no gene", "a = b", None, None, None],
    ]
    folder = root / "irp911_xlsx"
    write_xlsx(folder / "S3.xlsx", {"compounds": [["name"], *compounds]})
    rows = [[*row, None, None, rule] for row in reactions[:2]] + reactions[2:]
    write_xlsx(
        folder / "S2.xlsx", {"reactions": [["id"], *(r + [None] * 9 for r in rows)]}
    )


def pomgem(root: Path, mp: pytest.MonkeyPatch) -> None:
    def annotation(*resources: str) -> str:
        items = "".join(
            f'<rdf:li rdf:resource="http://identifiers.org/{r}"/>' for r in resources
        )
        bag = f"<bqbiol:is><rdf:Bag>{items}</rdf:Bag></bqbiol:is>"
        return f"<annotation><rdf:RDF><rdf:Description>{bag}</rdf:Description></rdf:RDF></annotation>"

    def reaction(rid: str, left: list, right: list, rest: str) -> str:
        reactants, products = (
            "".join(f'<speciesReference species="M_{n}_{c}"/>' for n, c in side)
            for side in (left, right)
        )
        return (
            f'<reaction id="R_{rid}"><listOfReactants>{reactants}</listOfReactants>'
            f"<listOfProducts>{products}</listOfProducts>{rest}</reaction>"
        )

    def genes(*ids: str) -> str:
        return "".join(f'<fbc:geneProductRef fbc:geneProduct="{i}"/>' for i in ids)

    rule = (
        "<fbc:geneProductAssociation><fbc:or>"
        f"<fbc:and>{genes('G1', 'G2')}</fbc:and>{genes('G3')}"
        "</fbc:or></fbc:geneProductAssociation>"
    )
    left, right = sides(R1)
    ids = annotation(f"ec-code/{EC}", f"metanetx.reaction/MNXR{RHEA_ID}")
    species = "".join(
        f'<species id="M_{n}_{c}" compartment="{c}"/>' for n, c in SPECIES[1:]
    )
    chebi = annotation(f"chebi/CHEBI:{NUMBER['a']}")
    labels = {"G1": "SPAC1_01c", "G2": "SPAC1_02", "G3": "other"}
    products = "".join(
        f'<fbc:geneProduct fbc:id="{i}" fbc:label="{label}"/>'
        for i, label in labels.items()
    )
    spaces = " ".join(f'xmlns:{k}="{v}"' for k, v in SBML_NS.items() if k != "s")
    xml = (
        f'<sbml xmlns="{SBML_NS["s"]}" {spaces}><model><listOfSpecies>'
        f'<species id="M_a_p" compartment="p">{chebi}</species>{species}'
        f"</listOfSpecies><fbc:listOfGeneProducts>{products}</fbc:listOfGeneProducts>"
        f"<listOfReactions>{reaction('R1', left, right, ids + rule)}"
        f"{reaction('EX_a', left[:1], [], rule)}{reaction('R3', left, right, '')}"
        "</listOfReactions></model></sbml>"
    )
    path = root / "pomgem_zenodo_6513463" / "pombeModellingSupplements.zip"
    path.parent.mkdir()
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("models/pomGEM.xml", xml)
    digest = hashlib.md5(path.read_bytes()).hexdigest()
    mp.setattr("gemgo.models.POMGEM_ZIP_MD5", digest)


def idrosophila1(root: Path, mp: pytest.MonkeyPatch) -> None:
    folder = root / "fly" / "idrosophila1_72bcc45"
    metabolites = [
        ["a[p]", f"MNXM{NUMBER['a']}", None, None],
        ["b[c]", None, f"CHEBI:{NUMBER['b']}", None],
        ["atp[c]", None, None, "atp"],
        ["adp[c]", None, None, "adp"],
    ]
    write_xlsx(
        folder / "iDrosophila1_annotation.xlsx",
        {
            "Metabolites": [
                ["title"],
                [None, "Metabolite ID", "MetaNetX ID", "ChEBI ID", "BiGG ID"],
                *([None, *row] for row in metabolites),
            ],
            "Reactions": [
                ["title"],
                [None, "Reaction ID", "EC Number", "Rhea ID", "MetaNetX ID"],
                [None, "R1", EC, RHEA_ID + 1, f"MNXR{RHEA_ID}"],
            ],
        },
    )
    rule = "FBgn0000001 and FBgn0000009 or FBgn0000005"
    (folder / "iDrosophila1.json").write_text(json_model("{0}[{1}]", rule, {}))
    write_table(
        root / "fly/flybase_2026_04/fbgn_annotation_ID_fb_2026_04.tsv.gz",
        ["##gene_symbol", "organism", "primary_FBgn#", "secondary_FBgn#(s)"],
        ["g1", "Dmel", "FBgn0000001", ""],
        ["g2", "Dmel", "FBgn0000002", "FBgn0000008,FBgn0000009"],
        ["g5", "Dsim", "FBgn0000005", ""],
    )


def fruitfly3(root: Path, mp: pytest.MonkeyPatch) -> None:
    """Fruitfly3 and the Fruitfly1 it takes its cross-references from.

    Each model compound is ``MAM<number><code>``; Fruitfly1 has them in other
    compartments, so they are joined without the code. The exchange reaction
    touches the boundary code ``b`` and is dropped although it has genes.
    """
    folder = root / "fly" / "flytissuegems_ec0d341"
    folder.mkdir(parents=True)

    def cells(values: list[str]) -> np.ndarray:
        return np.array(values, dtype=object)

    comps = ["c", "p", "b"]
    mets = [*SPECIES, ("a", "b")]
    ids = [f"MAM{NUMBER[n]:05}{c}" for n, c in mets]
    left, right = sides(R1)
    columns = [
        {ids[mets.index(s)]: -1 for s in left} | {ids[mets.index(s)]: 1 for s in right},
        {ids[0]: -1, ids[-1]: 1},  # exchange through the boundary
        {ids[0]: -1, ids[1]: 1},  # no gene
    ]
    matrix = scipy.sparse.csc_array(
        np.array([[col.get(m, 0) for col in columns] for m in ids], dtype=float)
    )
    rule = "Pgk and ATPsynγ or CG0001 or E or Sudx"
    fruitfly3 = {
        "id": "Fruitfly3",
        "rxns": cells(["R1", "EX_a", "R3"]),
        "mets": cells(ids),
        "S": matrix,
        "comps": cells(comps),
        "metComps": np.array([comps.index(c) + 1 for _, c in mets], dtype=float),
        "metNames": cells([n for n, _ in mets]),
        "metFormulas": cells(["" for _ in mets]),
        "metCharges": np.zeros(len(mets)),
        "grRules": cells([rule, rule, ""]),
        "eccodes": cells([f"{EC};2.7.1.-", "", ""]),
    }
    # Fruitfly1: one compartment per compound, and the reaction cross-references.
    f1_mets = ["a", "b", "atp", "adp"]
    fruitfly1 = {
        "rxns": cells(["R1", "EX_a", "R3"]),
        "rxnNames": cells(["kinase", "", ""]),
        "mets": cells([f"MAM{NUMBER[n]:05}c" for n in f1_mets]),
        "comps": cells(["c"]),
        "metComps": np.ones(len(f1_mets)),
        "metChEBIID": cells([f"CHEBI:{NUMBER['a']}", "", "", ""]),
        "metKEGGID": cells(["", "", "", ""]),
        "metMetaNetXID": cells(["", f"MNXM{NUMBER['b']}", "", ""]),
        "metBiGGID": cells(["", "", "atp", "adp"]),
        "rxnMetaNetXID": cells([f"MNXR{RHEA_ID}", "", ""]),
        "rxnKEGGID": cells(["", "", ""]),
        "rxnBiGGID": cells(["", "", ""]),
        "rxnRheaID": cells([str(RHEA_ID + 1), "", ""]),
    }
    scipy.io.savemat(folder / "fruitfly3.mat", {"fruitfly3": fruitfly3})
    scipy.io.savemat(folder / "fruitfly1.mat", {"fruitflyGEM": fruitfly1})
    flybase = root / "fly/flybase_2026_04"
    write_table(
        flybase / "fbgn_annotation_ID_fb_2026_04.tsv.gz",
        ["##gene_symbol", "organism", "primary_FBgn#", "secondary_FBgn#(s)"]
        + ["annotation_ID", "secondary_annotation_ID(s)"],
        ["Pgk", "Dmel", "FBgn0000001", "", "CG3127", ""],
        ["ATPsyngamma", "Dmel", "FBgn0000002", "", "CG7610", ""],
        ["Named", "Dmel", "FBgn0000003", "", "CG0002", "CG0001"],
        ["Pgk", "Dsim", "FBgn0000009", "", "GD1", ""],
    )
    write_table(
        flybase / "fb_synonym_fb_2026_04.tsv.gz",
        ["##primary_FBid", "organism_abbreviation", "current_symbol"]
        + ["current_fullname", "fullname_synonym(s)", "symbol_synonym(s)"],
        ["FBgn0000004", "Dmel", "E(z)", "", "", "E|Enhancer"],
        ["FBgn0000005", "Dmel", "E(spl)", "", "", "E"],
    )


# model: (writes its files, the join keys of its genes)
FORMATS: dict[
    str, tuple[Callable[[Path, pytest.MonkeyPatch], None], dict[str, list[str]]]
] = {
    "Recon3D": (recon3d, {"2539": ["NCBIGene:2539"]}),
    "iRP911": (
        irp911,
        {
            "META1_0001": ["OLN:MexAM1_META1p0001"],
            "META1_0002": ["OLN:MexAM1_META1p0002"],
            "META2_0003": ["OLN:MexAM1_META2p0003"],
        },
    ),
    "pomGEM": (
        pomgem,
        {
            "SPAC1.01c": ["ORF:SPAC1.01c"],
            "SPAC1.02": ["ORF:SPAC1.02"],
            "other": ["ORF:other"],
        },
    ),
    "iDrosophila1": (
        idrosophila1,
        {
            "FBgn0000001": ["FlyBase:FBgn0000001"],
            "FBgn0000009": ["FlyBase:FBgn0000002"],  # a secondary id
            "FBgn0000005": [],  # another species
        },
    ),
    "Fruitfly3": (
        fruitfly3,
        {
            "Pgk": ["FlyBase:FBgn0000001"],  # the D. melanogaster gene
            "ATPsynγ": ["FlyBase:FBgn0000002"],  # Greek letter spelled out
            "CG0001": ["FlyBase:FBgn0000003"],  # a secondary annotation id
            "E": [],  # a synonym of two genes
            "Sudx": [],  # not a FlyBase name
        },
    ),
}


@pytest.mark.parametrize("model", FORMATS)
def test_loader(model: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    write, gene_keys = FORMATS[model]
    write_rhea(tmp_path, [RHEA_ID], {}, {})
    write_metanetx(tmp_path, NUMBER, {R1: RHEA_ID}, {})
    write_chebi(tmp_path, NUMBER)
    write(tmp_path, monkeypatch)
    monkeypatch.setattr("urllib.request.urlopen", None)  # a missing file is an error
    cache = Cache(tmp_path)
    ref = Reference(cache)
    data = MODELS[model].load(cache, ref)
    (rxn,) = data.reactions
    assert rxn.id == "R1"
    assert rxn.signature == ref.rhea_signature(str(RHEA_ID))
    assert rxn.compartments == {"c", "p"}
    assert rxn.ecs == {EC}
    assert rxn.genes == set(gene_keys)
    assert data.gene_keys == gene_keys
    assert rxn.rheas == (
        {str(RHEA_ID)} if model in ("Recon3D", "iDrosophila1", "Fruitfly3") else set()
    )
    assert rxn.mnxr == (
        f"MNXR{RHEA_ID}" if model in ("pomGEM", "iDrosophila1", "Fruitfly3") else None
    )


def test_fruitfly3_reports(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """How each gene symbol resolved, and the boundary reaction left out."""
    write_rhea(tmp_path, [RHEA_ID], {}, {})
    write_metanetx(tmp_path, NUMBER, {R1: RHEA_ID}, {})
    write_chebi(tmp_path, NUMBER)
    fruitfly3(tmp_path, monkeypatch)
    monkeypatch.setattr("urllib.request.urlopen", None)
    cache = Cache(tmp_path)
    extra = MODELS["Fruitfly3"].load(cache, Reference(cache)).extra
    assert extra["gene_id_resolution"] == {
        "ambiguous_synonym": 1,
        "annotation_id": 1,
        "symbol": 1,
        "symbol_greek_spelled_out": 1,
        "unknown": 1,
    }
    assert extra["gene_symbols_unresolved"] == {
        "E": "ambiguous_synonym",
        "Sudx": "unknown",
    }
    assert extra["boundary_compartment_reactions"] == 1
    assert extra["compounds_without_fruitfly1_entry"] == 0
    assert extra["reaction_mnxr_route"] == {"model_metanetx": 1}
