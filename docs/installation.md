# Installation

gemgo is a Python package on PyPI and needs Python 3.12 or later.

## Install the command-line tool

With [uv](https://docs.astral.sh/uv/):

```console
$ uv tool install gemgo
$ gemgo --help
```

or with pip, in a virtual environment:

```console
$ pip install gemgo
$ gemgo --help
```

To run a single command without installing anything, use `uvx gemgo ...`.

## Use it as a library

Add gemgo to a project's dependencies:

```console
$ uv add gemgo
```

The package brings COBRApy, linkml-runtime, openpyxl, PyYAML and typer with
it. The [Python API](api.md) page documents the modules.

## Develop gemgo

To work on gemgo itself, clone the repository and let uv create the
environment:

```console
$ git clone https://github.com/ai4curation/gemgo
$ cd gemgo
$ uv sync
$ uv run gemgo --help
```

To use the checkout's `gemgo` from any directory, install it as a uv tool:

```console
$ just install-local
$ gemgo --help
```

This runs `uv tool install --editable --force .`, so the command follows
edits to the source without reinstalling; rerun it after changing
dependencies or entry points. `uv tool uninstall gemgo` removes it.

`uv sync` installs the runtime dependencies and the development group
(pytest, ruff, mypy, linkml, mkdocs-material, mkdocstrings). The `just`
targets wrap the common tasks:

| target | what it does |
|---|---|
| `just install-local` | install the checkout's `gemgo` command, editable, for use from any directory |
| `just test` | pytest, doctests, ruff and mypy |
| `just test-slow` | the regression tests against the ai-gene-review summary (see [Reproducibility](reproducibility.md)) |
| `just docs-build` | regenerate the schema and CLI reference pages, then `mkdocs build --strict` |
| `just docs-serve` | serve the documentation locally |
| `just gen-python` | regenerate the pydantic data model from the LinkML schema |
| `just figures` | redraw the documentation figures |
| `just build` | build the sdist and wheel into `dist/` |

## Release to PyPI

Releases are published by the `Publish to PyPI` workflow
(`.github/workflows/publish.yml`) through PyPI trusted publishing; no token is
stored in the repository.

1. Set the new version: `uv version --bump minor` (or `patch`, `major`), and
   merge that change to `main`.
2. Check the package locally: `just build` writes the sdist and wheel to
   `dist/`.
3. Create a GitHub release whose tag is `v` followed by the version, for
   example `v0.2.0`. Publishing the release runs the workflow, which checks
   that the tag matches the version, runs `just test`, builds and uploads.

## The download cache

Every input gemgo reads from the network goes into one cache directory,
`~/.cache/gem-reaction-alignment` by default (`--cache-dir` on every
command). A file is downloaded once and reused afterwards; `--refresh` on
`gemgo align` and `gemgo fetch` downloads it again.

What goes into the cache:

| input | files |
|---|---|
| MetaNetX 4.5 | `mnx45_reac_xref.tsv`, `mnx45_chem_isom.tsv`, and slimmed `chem_xref` and `chem_prop` tables (`mnx45_chem_xref_slim.tsv`, `mnx45_chem_prop_slim.tsv`) |
| Rhea | `rhea-directions.tsv`, `rhea2go.tsv`, `rhea2ec.tsv`, `rhea-relationships.tsv` |
| ChEBI | `chebi_core.obo.gz`, `chebi_names.tsv.gz` |
| GO | `go-basic.obo` |
| models | `iML1515.json`, `iMM904.json`, `Recon3D.json` (BiGG), `irp911_xlsx/S2.xlsx` and `S3.xlsx` (Peyraud et al. 2011 supplements), `pomgem_zenodo_6513463/` (pomGEM SBML from Zenodo, checked by MD5), `fly/idrosophila1_72bcc45/` (iDrosophila1 at a pinned commit), `fly/flytissuegems_ec0d341/` (Fruitfly3 and Fruitfly1 at the FlyTissueGEMs v1.0.0 commit) |
| annotations | `uniprot_<taxon>*.tsv` from the UniProt REST stream; `goa_<taxon>_mf_with.tsv` and `goa_<taxon>_cc_with.tsv` from QuickGO |
| FlyBase | `fly/flybase_2026_04/` (gene ids, symbol synonyms and FlyBase's UniProt table) |

The whole cache for the seven models is about 1 GB on disk.

`gemgo fetch` downloads (or confirms) everything a set of models needs and
prints each file with its source URL:

```console
$ gemgo fetch --model iML1515
chebi_core.obo.gz	https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/chebi_core.obo.gz
chebi_names.tsv.gz	https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/names.tsv.gz
go-basic.obo	https://purl.obolibrary.org/obo/go/go-basic.obo
goa_83333_cc_with.tsv	https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?taxonId=83333&taxonUsage=exact&aspect=cellular_component&geneProductType=protein&selectedFields=geneProductId%2Csymbol%2Cqualifier%2CgoId%2CgoEvidence%2Creference%2CassignedBy%2CwithFrom&downloadLimit=2000000
goa_83333_mf_with.tsv	https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?taxonId=83333&taxonUsage=exact&aspect=molecular_function&geneProductType=protein&selectedFields=geneProductId%2Csymbol%2Cqualifier%2CgoId%2CevidenceCode%2Creference%2CwithFrom&downloadLimit=2000000
iML1515.json	http://bigg.ucsd.edu/static/models/iML1515.json
mnx45_chem_isom.tsv	https://www.metanetx.org/ftp/4.5/chem_isom.tsv
mnx45_chem_prop_slim.tsv	https://www.metanetx.org/ftp/4.5/chem_prop.tsv
mnx45_chem_xref_slim.tsv	https://www.metanetx.org/ftp/4.5/chem_xref.tsv
mnx45_reac_xref.tsv	https://www.metanetx.org/ftp/4.5/reac_xref.tsv
...
```

## Provenance sidecars

Each download is written under a temporary name (`<file>.part`) and renamed
only when it is complete: its size is checked against the one the server
declares, so an interrupted download is never mistaken for a cached file.
Beside it, a `<file>.source.yaml` sidecar records the URL, the retrieval time,
the size, the SHA-256 and the server's release headers:

```console
$ cat ~/.cache/gem-reaction-alignment/go-basic.obo.source.yaml
url: https://purl.obolibrary.org/obo/go/go-basic.obo
retrieved: '2026-12-21T20:10:27Z'
bytes: 32227785
sha256: b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc
headers:
  Last-Modified: Sat, 08 Aug 2026 22:27:06 GMT
  ETag: '"8c4b8a3bec875862945bb5e31d58e4d6-4"'
```

Files cached before sidecars were kept get one the first time they are used,
recording what can still be known: the modification time and the checksum.

```console
$ cat ~/.cache/gem-reaction-alignment/rhea2go.tsv.source.yaml
url: https://ftp.expasy.org/databases/rhea/tsv/rhea2go.tsv
retrieved: unrecorded; cached before provenance was kept (file modified 2026-12-10T03:14:43Z)
bytes: 201401
sha256: a6695b6938942615d4529dea0125277b03bd025c42e0f314557091a08a489b07
```

`gemgo align` and `gemgo compartments` copy the sidecar of every file they
used into the `provenance` block of their summary, and `gemgo
build-genefunctions` copies them into the `sources` of the GeneFunctionSet it
writes. Cached files are treated as immutable: gemgo adds files beside them
but never rewrites one unless asked to refresh.
