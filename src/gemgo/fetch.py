"""Downloads with atomic writes and provenance sidecars.

Every file gemgo reads from the network goes through a :class:`Cache`. A file
is downloaded once, under a temporary name that is renamed only when the
download completes with the size the server declared, and a ``.source.yaml``
sidecar records its URL, retrieval time, size, SHA-256 and the server's release
headers. Existing cached files are reused as they are; ``refresh`` re-downloads
them.
"""

from __future__ import annotations

import hashlib
import sys
import urllib.parse
import urllib.request
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import yaml

DEFAULT_CACHE = Path("~/.cache/gem-reaction-alignment")

MNX_VERSION = "4.5"
MNX_BASE = f"https://www.metanetx.org/ftp/{MNX_VERSION}"
RHEA_BASE = "https://ftp.expasy.org/databases/rhea/tsv"
BIGG_BASE = "http://bigg.ucsd.edu/static/models"
CHEBI_URL = "https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/chebi_core.obo.gz"
CHEBI_NAMES_URL = "https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/names.tsv.gz"
GO_BASIC_URL = "https://purl.obolibrary.org/obo/go/go-basic.obo"
QUICKGO_DOWNLOAD = "https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch"

RECORDED_HEADERS = (
    "Last-Modified",
    "ETag",
    "X-UniProt-Release",
    "X-UniProt-Release-Date",
)


def sidecar(dest: Path) -> Path:
    """Where the provenance of a downloaded file is kept.

    >>> sidecar(Path("/c/rhea2go.tsv")).name
    'rhea2go.tsv.source.yaml'
    """
    return dest.with_name(dest.name + ".source.yaml")


def split_lines(chunks: Iterable[bytes]) -> Iterator[bytes]:
    """The lines of a file read in chunks, with their line ends.

    >>> list(split_lines([b"a\\nb", b"c\\nd"]))
    [b'a\\n', b'bc\\n', b'd']
    """
    rest = b""
    for chunk in chunks:
        *lines, rest = (rest + chunk).split(b"\n")
        yield from (line + b"\n" for line in lines)
    if rest:
        yield rest


@dataclass
class Cache:
    """A download cache directory and the files used from it in this run."""

    root: Path
    refresh: bool = False
    fetched: dict[Path, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.root = Path(self.root).expanduser()

    def path(self, *parts: str) -> Path:
        """A path inside the cache.

        >>> Cache(Path("/c")).path("fly", "x.tsv")
        PosixPath('/c/fly/x.tsv')
        """
        return self.root.joinpath(*parts)

    def download(
        self,
        url: str,
        dest: Path,
        keep_line: Callable[[str], str | None] | None = None,
        headers: dict[str, str] | None = None,
    ) -> Path:
        """Download ``url`` to ``dest`` unless a cached copy exists.

        ``keep_line`` optionally filters and rewrites text lines (used to slim
        the MetaNetX tables). A download that ends early raises an error and
        leaves the cache as it was.
        """
        self.fetched[dest] = url
        if dest.exists() and dest.stat().st_size > 0 and not self.refresh:
            return dest
        dest.parent.mkdir(parents=True, exist_ok=True)
        print(f"downloading {url}", file=sys.stderr)
        req = urllib.request.Request(
            url, headers={"User-Agent": "gemgo", **(headers or {})}
        )
        part = dest.with_name(dest.name + ".part")
        digest = hashlib.sha256()
        received = 0
        with urllib.request.urlopen(req) as resp, part.open("wb") as out:
            meta = {h: resp.headers[h] for h in RECORDED_HEADERS if resp.headers.get(h)}
            declared = resp.headers.get("Content-Length")

            def chunks() -> Iterator[bytes]:
                nonlocal received
                while chunk := resp.read(1 << 20):
                    received += len(chunk)
                    yield chunk

            data: Iterable[bytes] = chunks()
            if keep_line is not None:
                kept = (keep_line(raw.decode("utf-8")) for raw in split_lines(data))
                data = (line.encode("utf-8") for line in kept if line is not None)
            for block in data:
                digest.update(block)
                out.write(block)
        # read() raises when a chunked response is cut off, but not when one
        # with a declared length is.
        if declared is not None and received != int(declared):
            raise OSError(
                f"incomplete download of {url}: {received} of {declared} bytes"
            )
        part.replace(dest)
        record = {
            "url": url,
            "retrieved": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "bytes": dest.stat().st_size,
            "sha256": digest.hexdigest(),
            **({"filtered": True} if keep_line is not None else {}),
            **({"headers": meta} if meta else {}),
        }
        sidecar(dest).write_text(yaml.safe_dump(record, sort_keys=False))
        return dest

    def fetch(self, url: str, *parts: str, **kwargs: Any) -> Path:
        """Download ``url`` to ``parts`` under the cache once; later calls reuse it."""
        return self.download(url, self.path(*parts), **kwargs)

    def provenance(self, skip: Callable[[Path], bool] | None = None) -> list[dict]:
        """Provenance records of every file used in this run, by file name."""
        return [
            file_provenance(path, url)
            for path, url in sorted(self.fetched.items(), key=lambda kv: kv[0].name)
            if skip is None or not skip(path)
        ]


def file_provenance(path: Path, url: str) -> dict[str, Any]:
    """The sidecar record of a cached file, or what can be read from the file.

    A file cached before sidecars were kept gets a new sidecar beside it; the
    file itself is not touched.
    """
    side = sidecar(path)
    if side.exists():
        return {"file": path.name, **yaml.safe_load(side.read_text())}
    mtime = datetime.fromtimestamp(path.stat().st_mtime, UTC)
    record = {
        "url": url,
        "retrieved": "unrecorded; cached before provenance was kept "
        f"(file modified {mtime.strftime('%Y-%m-%dT%H:%M:%SZ')})",
        "bytes": path.stat().st_size,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    }
    side.write_text(yaml.safe_dump(record, sort_keys=False))
    return {"file": path.name, **record}


# ---------------------------------------------------------------------------
# Reference data


def fetch_chem_xref_slim(cache: Cache) -> Path:
    """Keep only the ChEBI, KEGG compound, BiGG and Rhea rows of MetaNetX chem_xref."""
    keep = ("chebi:", "kegg.compound:", "bigg.metabolite:", "rheaG:", "rheaP:")

    def slim(line: str) -> str | None:
        if not line.startswith(keep):
            return None
        cols = line.split("\t")
        return f"{cols[0]}\t{cols[1]}\n"

    return cache.fetch(
        f"{MNX_BASE}/chem_xref.tsv", "mnx45_chem_xref_slim.tsv", keep_line=slim
    )


def fetch_chem_prop_slim(cache: Cache) -> Path:
    """Keep id, formula and charge from MetaNetX chem_prop."""

    def slim(line: str) -> str | None:
        if line.startswith("#"):
            return None
        cols = line.split("\t")
        return f"{cols[0]}\t{cols[3]}\t{cols[4]}\n"

    return cache.fetch(
        f"{MNX_BASE}/chem_prop.tsv", "mnx45_chem_prop_slim.tsv", keep_line=slim
    )


def fetch_mnx(cache: Cache, table: str) -> Path:
    """An unfiltered MetaNetX table (``reac_xref``, ``chem_isom``)."""
    return cache.fetch(f"{MNX_BASE}/{table}.tsv", f"mnx45_{table}.tsv")


def fetch_rhea(cache: Cache, table: str) -> Path:
    """A Rhea TSV table, such as ``rhea2go`` or ``rhea-directions``."""
    return cache.fetch(f"{RHEA_BASE}/{table}.tsv", f"{table}.tsv")


def fetch_chebi(cache: Cache) -> Path:
    """The ChEBI core ontology (OBO, gzipped)."""
    return cache.fetch(CHEBI_URL, "chebi_core.obo.gz")


def fetch_chebi_names(cache: Cache) -> Path:
    """ChEBI names and synonyms (TSV, gzipped), for name-based compound lookup."""
    return cache.fetch(CHEBI_NAMES_URL, "chebi_names.tsv.gz")


def fetch_go_basic(cache: Cache) -> Path:
    """GO basic edition (is_a and part_of only within GO), as OBO."""
    return cache.fetch(GO_BASIC_URL, "go-basic.obo")


# ---------------------------------------------------------------------------
# UniProt and GOA, per organism


@dataclass(frozen=True)
class UniProtQuery:
    """How one organism's UniProt table is (or was) downloaded."""

    taxon: int
    fields: str
    filename: str
    reviewed_only: bool = False

    def url(self) -> str:
        """The UniProt REST stream URL.

        >>> UNIPROT[9606].url().split("?")[1].split("&")[0]
        'query=organism_id%3A9606+AND+reviewed%3Atrue'
        """
        query = f"organism_id:{self.taxon}"
        if self.reviewed_only:
            query += " AND reviewed:true"
        params = urllib.parse.urlencode(
            {"query": query, "fields": self.fields, "format": "tsv"}
        )
        return f"https://rest.uniprot.org/uniprotkb/stream?{params}"


_STANDARD = "accession,gene_oln,gene_primary,xref_geneid,ec,rhea"
# For an organism that is not listed in UNIPROT.
_DEFAULT = "accession,gene_oln,gene_orf,gene_primary,xref_geneid,ec,rhea"

# The UniProt tables in the shared cache. Field lists differ by organism
# because each was first fetched for one model's gene identifiers.
UNIPROT = {
    83333: UniProtQuery(83333, _STANDARD, "uniprot_83333.tsv"),
    559292: UniProtQuery(559292, _STANDARD, "uniprot_559292.tsv"),
    9606: UniProtQuery(9606, _STANDARD, "uniprot_9606.tsv", reviewed_only=True),
    272630: UniProtQuery(272630, _STANDARD, "uniprot_272630.tsv"),
    284812: UniProtQuery(
        284812, "accession,gene_orf,gene_primary,ec,rhea", "uniprot_284812_orf.tsv"
    ),
    7227: UniProtQuery(
        7227,
        "accession,reviewed,gene_primary,xref_flybase,ec,rhea",
        "uniprot_7227_flybase.tsv",
    ),
}


def fetch_uniprot(cache: Cache, taxon: int) -> Path:
    """One organism's UniProt table.

    The fields are those listed in :data:`UNIPROT`. Any other organism gets
    ordered locus names, ORF names and NCBI gene ids.
    """
    q = UNIPROT.get(taxon) or UniProtQuery(taxon, _DEFAULT, f"uniprot_{taxon}.tsv")
    return cache.fetch(q.url(), q.filename)


def fetch_uniprot_catalytic(cache: Cache, taxon: int) -> Path:
    """One organism's UniProt catalytic-activity comments, which record the
    physiological direction of each reaction where it is known.

    Reviewed entries only: unreviewed entries carry no curated direction.

    >>> UniProtQuery(9606, CATALYTIC_FIELDS, "x", True).url().split("fields=")[1]
    'accession%2Ccc_catalytic_activity&format=tsv'
    """
    q = UniProtQuery(
        taxon, CATALYTIC_FIELDS, f"uniprot_{taxon}_catalytic.tsv", reviewed_only=True
    )
    return cache.fetch(q.url(), q.filename)


CATALYTIC_FIELDS = "accession,cc_catalytic_activity"


# The with/from column tells which merged electronic annotations rest on
# UniProt's own annotations (EC, Rhea, subcellular locations, keywords).
# Tables cached before gemgo read it (``goa_<taxon>_mf.tsv``,
# ``goa_<taxon>_cc.tsv``) lack it, hence the ``_with`` names below.
MF_FIELDS = "geneProductId,symbol,qualifier,goId,evidenceCode,reference,withFrom"
EVIDENCE_FIELDS = (
    "geneProductId,symbol,qualifier,goId,goEvidence,reference,assignedBy,withFrom"
)

# Molecular-function GOA tables that differ from ``goa_<taxon>_mf_with.tsv``
# with MF_FIELDS.
GOA_MF = {7227: ("goa_7227_mf_evidence_with.tsv", EVIDENCE_FIELDS)}


def quickgo_url(taxon: int, aspect: str, fields: str) -> str:
    """A QuickGO download for one taxon (exact) and aspect.

    >>> "aspect=cellular_component" in quickgo_url(83333, "cellular_component", "goId")
    True
    """
    params = urllib.parse.urlencode(
        {
            "taxonId": taxon,
            "taxonUsage": "exact",
            "aspect": aspect,
            "geneProductType": "protein",
            "selectedFields": fields,
            "downloadLimit": 2000000,
        }
    )
    return f"{QUICKGO_DOWNLOAD}?{params}"


def fetch_goa(cache: Cache, taxon: int, aspect: str = "molecular_function") -> Path:
    """GOA annotations of one aspect from QuickGO.

    Both aspects are fetched with the with/from column, so that rows derived
    from UniProt can be told apart; cellular component also with the GO
    evidence code column, so that locations can be restricted to experimental
    evidence.
    """
    if aspect == "molecular_function":
        name, fields = GOA_MF.get(taxon, (f"goa_{taxon}_mf_with.tsv", MF_FIELDS))
    elif aspect == "cellular_component":
        name, fields = f"goa_{taxon}_cc_with.tsv", EVIDENCE_FIELDS
    else:
        raise ValueError(f"unsupported aspect {aspect}")
    return cache.fetch(
        quickgo_url(taxon, aspect, fields), name, headers={"Accept": "text/tsv"}
    )


# ---------------------------------------------------------------------------
# FlyBase

# FlyBase tables come from one release's own folder, because the names of the
# files in ``releases/current`` change with every release.
FLYBASE_RELEASE = "2026_04"
FLYBASE_BASE = (
    f"https://s3ftp.flybase.org/releases/FB{FLYBASE_RELEASE}/precomputed_files"
)


def fetch_flybase(cache: Cache, table: str, folder: str = "genes") -> Path:
    """A table of the pinned FlyBase release, such as ``fbgn_annotation_ID`` (in
    ``genes``) or ``fb_synonym`` (in ``synonyms``)."""
    name = f"{table}_fb_{FLYBASE_RELEASE}.tsv.gz"
    return cache.fetch(
        f"{FLYBASE_BASE}/{folder}/{name}", "fly", f"flybase_{FLYBASE_RELEASE}", name
    )
