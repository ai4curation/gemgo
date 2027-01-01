"""GeneFunctionSet building, validation and source views on a small example."""

from __future__ import annotations

from pathlib import Path

import pytest

from gemgo.chem import RheaIndex
from gemgo.fetch import EVIDENCE_FIELDS, GOA_MF, MF_FIELDS
from gemgo.genefunction import (
    GoaRow,
    UniProtEntry,
    annotations_from_set,
    build_gene,
    goa_terms,
    load_gene_function_set,
    read_goa,
    review_terms,
    write_document,
)


@pytest.fixture
def rhea() -> RheaIndex:
    """A Rhea index with two reactions and their GO and EC mappings."""
    idx = RheaIndex.__new__(RheaIndex)
    idx.master = {"10840": "10840", "10841": "10840", "20000": "20000"}
    idx.go2rhea = {"GO:0004795": {"10840"}, "GO:0000001": {"20000"}}
    idx.rhea_ec = {"10840": {"4.2.3.1"}}
    idx.rhea_related = {}
    return idx


def goa(term: str, ref: str, qualifier: str = "enables", ev: str = "IDA") -> GoaRow:
    return GoaRow("P00934", qualifier, term, ev, ref)


@pytest.fixture
def gene(rhea: RheaIndex) -> dict:
    entry = UniProtEntry(
        "P00934", "thrC", ["OLN:b0004"], {"4.2.3.1", "1.1.1.-"}, {"RHEA:10841"}
    )
    mf = [
        goa("GO:0004795", "GO_REF:0000003"),
        goa("GO:0000001", "PMID:1"),
        goa("GO:0000001", "PMID:2", qualifier="contributes_to"),
    ]
    cc = [
        goa("GO:0005829", "PMID:3", qualifier="located_in"),
        goa("GO:0005737", "PMID:4", qualifier="colocalizes_with"),
    ]
    return build_gene(entry, mf, cc, rhea)


def test_build_gene(gene: dict) -> None:
    acts = gene["activities"]
    assert acts[0]["reactions"] == ["RHEA:10840"]
    assert acts[0]["ec_numbers"] == ["EC:4.2.3.1"]
    assert acts[1]["ec_numbers"] == ["EC:1.1.1.-"]
    qualifiers = {(a["molecular_function"]["id"], a["qualifier"]) for a in acts[2:]}
    assert qualifiers == {
        ("GO:0000001", "ENABLES"),
        ("GO:0000001", "CONTRIBUTES_TO"),
        ("GO:0004795", "ENABLES"),
    }
    assert [(loc["term"]["id"], loc["qualifier"]) for loc in gene["locations"]] == [
        ("GO:0005737", "COLOCALIZES_WITH"),
        ("GO:0005829", "LOCATED_IN"),
    ]
    assert gene["reviewed"] is False


@pytest.mark.parametrize("suffix", [".yaml", ".json"])
def test_round_trip_and_views(
    tmp_path: Path, gene: dict, rhea: RheaIndex, suffix: str
) -> None:
    path = tmp_path / f"gfs{suffix}"
    write_document({"taxon": {"id": "NCBITaxon:83333"}, "genes": [gene]}, path)
    gfs = load_gene_function_set(path)
    views = ["uniprot", "go", "go_independent", "reconciled", "annotations"]
    ann = annotations_from_set(gfs, {"b0004": ["OLN:b0004"], "x": []}, views, rhea)
    a = ann["b0004"]
    assert a.accessions == ["P00934"]
    assert a.rheas["uniprot"] == {"10840"}
    assert a.uniprot_ec == {"4.2.3.1"}
    # UniProt's EC numbers are read whichever views are selected
    go_only = annotations_from_set(gfs, {"b0004": ["OLN:b0004"]}, ["go"], rhea)
    assert go_only["b0004"].uniprot_ec == {"4.2.3.1"}
    assert set(go_only["b0004"].rheas) == {"go"}
    assert a.rheas["go"] == {"10840", "20000"}
    # GO:0004795 rests only on GO_REF:0000003 (EC2GO), derived from UniProt.
    assert a.rheas["go_independent"] == {"20000"}
    assert a.rheas["reconciled"] == set()
    # Unreviewed statements count, from every source.
    assert a.rheas["annotations"] == {"10840", "20000"}
    assert ann["x"].accessions == []


def aigr_view(
    tmp_path: Path,
    rhea: RheaIndex,
    status: str,
    action: str | None,
    view: str = "aigr",
    source: str = "AIGR_REVIEW",
) -> set:
    """The reactions in ``view`` of a gene with one activity."""
    support = {"source": source, **({"review_action": action} if action else {})}
    activity = {"reactions": ["RHEA:10840"], "status": status, "support": [support]}
    gene = {"id": "UniProtKB:X", "gene_ids": ["OLN:x"], "activities": [activity]}
    path = tmp_path / "gfs.json"
    write_document({"taxon": {"id": "NCBITaxon:1"}, "genes": [gene]}, path)
    gfs = load_gene_function_set(path)
    return annotations_from_set(gfs, {"x": ["OLN:x"]}, [view], rhea)["x"].rheas[view]


@pytest.mark.parametrize(
    "status,kept",
    [
        ("ASSERTED", True),
        ("NON_CORE", True),
        ("UNREVIEWED", True),
        ("OVER_ANNOTATED", False),
        ("REMOVED", False),
    ],
)
def test_annotations_view_drops_rejected(
    tmp_path: Path, rhea: RheaIndex, status: str, kept: bool
) -> None:
    """``annotations`` keeps a GOA statement unless a review rejected it."""
    got = aigr_view(tmp_path, rhea, status, None, view="annotations", source="GOA")
    assert got == ({"10840"} if kept else set())


@pytest.mark.parametrize(
    "action,status",
    [
        ("ACCEPT", "ASSERTED"),
        ("KEEP_AS_NON_CORE", "NON_CORE"),
        ("NEW", "ASSERTED"),
        ("MARK_AS_OVER_ANNOTATED", "OVER_ANNOTATED"),
        ("REMOVE", "REMOVED"),
        ("REMOVE", "UNREVIEWED"),
        ("PENDING", "UNREVIEWED"),
    ],
)
def test_aigr_view_agrees_with_review_files(
    tmp_path: Path, rhea: RheaIndex, action: str, status: str
) -> None:
    """A record and a review file with the same judgement give the same reactions."""
    row = {"term": {"id": "GO:0004795"}, "review": {"action": action}}
    from_file = rhea.go_reactions(review_terms({"existing_annotations": [row]}))
    assert aigr_view(tmp_path, rhea, status, action) == from_file


@pytest.mark.parametrize(
    "action,status,kept",
    [
        ("CORE_FUNCTION", "ASSERTED", True),
        ("CORE_FUNCTION", "OVER_ANNOTATED", False),
        (None, "ASSERTED", True),  # a core function without the action
        ("MODIFY", "ASSERTED", True),  # the replacement
        ("MODIFY", "OVER_ANNOTATED", False),  # the term it replaces
    ],
)
def test_aigr_view_reads_the_status(
    tmp_path: Path, rhea: RheaIndex, action: str | None, status: str, kept: bool
) -> None:
    assert bool(aigr_view(tmp_path, rhea, status, action)) == kept


def test_reviewed_flag_and_colocalization(
    tmp_path: Path, gene: dict, rhea: RheaIndex
) -> None:
    from gemgo.compartments import annotated_locations
    from gemgo.genefunction import reviewed

    path = tmp_path / "gfs.json"
    flagged = {**gene, "id": "UniProtKB:P1", "review": "genes/x.yaml"}
    unflagged = {k: v for k, v in flagged.items() if k != "reviewed"}
    write_document(
        {"taxon": {"id": "NCBITaxon:83333"}, "genes": [gene, flagged, unflagged]},
        path,
    )
    g0, g1, g2 = load_gene_function_set(path).genes
    # the flag wins over the review path; without it the path counts
    assert (reviewed(g0), reviewed(g1), reviewed(g2)) == (False, False, True)
    # colocalizes_with is kept in the record but not used as a location
    assert set(annotated_locations([g0], "all_evidence")) == {"GO:0005829"}


def test_merged_electronic_annotations(tmp_path: Path, rhea: RheaIndex) -> None:
    """A merged row (GO_REF:0000120) counts as derived from UniProt when its only
    sources are EC numbers and Rhea reactions."""
    path = tmp_path / "goa.tsv"
    columns = ["GENE PRODUCT ID", "QUALIFIER", "GO TERM", "ECO ID", "REFERENCE"]
    lines = ["\t".join([*columns, "WITH/FROM"])]
    for term, sources in [
        ("GO:0000001", "RHEA:24902|EC:3.1.4.52"),
        ("GO:0004795", "ARBA:ARBA00087628|RHEA:10840|EC:4.2.3.1"),
    ]:
        lines.append(f"P1\tenables\t{term}\tECO:0000501\tGO_REF:0000120\t{sources}")
    path.write_text("\n".join(lines) + "\n")
    rows = read_goa(path)
    assert goa_terms(rows)["P1"]["go_independent"] == {"GO:0004795"}
    record = build_gene(UniProtEntry("P1", "", [], set(), set()), rows, [], rhea)
    flags = {
        a["molecular_function"]["id"]: a["support"][0]["derived_from_uniprot"]
        for a in record["activities"]
    }
    assert flags == {"GO:0000001": True, "GO:0004795": False}


def test_goa_tables_are_fetched_with_their_sources() -> None:
    fields = [MF_FIELDS, EVIDENCE_FIELDS, *(f for _, f in GOA_MF.values())]
    assert all("withFrom" in f for f in fields)


@pytest.mark.parametrize(
    "field,value",
    [("reactions", ["RHEA-COMP:9537"]), ("ec_numbers", ["4.2.3.1"])],
)
def test_malformed_ids_are_rejected(tmp_path: Path, field: str, value: list) -> None:
    path = tmp_path / "bad.yaml"
    gene = {"id": "UniProtKB:X", "activities": [{field: value}]}
    write_document({"taxon": {"id": "NCBITaxon:1"}, "genes": [gene]}, path)
    with pytest.raises(ValueError):
        load_gene_function_set(path)


def test_invalid_record_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "bad.yaml"
    write_document(
        {"taxon": {"id": "NCBITaxon:1"}, "genes": [{"id": "X", "bogus": 1}]}, path
    )
    with pytest.raises(ValueError):
        load_gene_function_set(path)


@pytest.mark.parametrize(
    ("codes", "experimental", "electronic"),
    [
        (["IDA"], True, False),
        (["ECO:0000314"], True, False),  # ECO form of IDA
        (["HDA"], True, False),  # high throughput counts as experimental
        (["IEA"], False, True),
        (["IBA", "ISS"], False, False),
        (["IEA", "IMP"], True, True),
    ],
)
def test_evidence_views(codes: list[str], experimental: bool, electronic: bool) -> None:
    """go_experimental and go_electronic select GOA supports by evidence code."""
    from gemgo.datamodel.gene_function import Activity, Support
    from gemgo.genefunction import VIEWS

    act = Activity(
        reactions=["RHEA:14729"],
        support=[Support(source="GOA", evidence_code=c) for c in codes]
        + [Support(source="GOCAM", evidence_code="IDA")],
    )
    assert VIEWS["go_experimental"](act) is experimental
    assert VIEWS["go_electronic"](act) is electronic
