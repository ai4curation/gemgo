# Data model

gemgo's annotation input is a `GeneFunctionSet`: all gene function records
for one organism. The schema is written in LinkML
(`src/gemgo/schema/gene_function.yaml`); the generated
[schema reference](schema/index.md) has a page for every class, slot and
enum. gemgo validates files with linkml-runtime against pydantic classes
generated from the schema (`gemgo validate-genefunctions`).

## The record

A `GeneFunctionSet` has a taxon, the pipeline that produced it, the upstream
files it was built from (`sources`, each with URL, version, retrieval date
and SHA-256) and a list of `GeneFunction` records, one per gene product.

A `GeneFunction` is:

- an `id` (UniProtKB accession) and `symbol`;
- `gene_ids`: the identifiers that models use for the gene, as CURIEs with
  one of the prefixes `OLN` (UniProt ordered locus name, such as `b0004` or
  `YGR240C`), `ORF` (UniProt ORF name: PomBase systematic ids, fly CG
  numbers), `NCBIGene`, `FlyBase`, `ENSEMBL`, `SGD`, `PomBase` and `symbol`;
- `review` (path or URL of a gene review) and `reviewed`;
- `activities`: what the gene product does;
- `locations`: where it is.

An **activity** carries Rhea reactions (master ids, `RHEA:<n>`), EC numbers
(`EC:<n>`), a GO molecular function term, a qualifier, chemical participants
(stated by GO-CAM), the cellular components it `occurs_in`, a curation
`status`, and its `support`. A **location** carries a GO cellular component
term, a qualifier, a status and its support. A **support** is one source
statement: `source`, `evidence_code` (a GO code such as `IDA` or an ECO
CURIE), `reference`, `record`, `derived_from_uniprot` and `review_action`.

Here is thrC (threonine synthase) as `gemgo build-genefunctions --taxon 83333`
writes it (see the [tutorial](tutorial.md)):

```yaml
- id: UniProtKB:P00934
  reviewed: false
  symbol: thrC
  gene_ids:
  - OLN:b0004
  - OLN:JW0003
  - NCBIGene:945198
  activities:
  - reactions:
    - RHEA:10840
    ec_numbers:
    - EC:4.2.3.1
    qualifier: ENABLES
    status: UNREVIEWED
    support:
    - source: UNIPROT_CATALYTIC_ACTIVITY
      record: UniProtKB:P00934
  - molecular_function:
      id: GO:0004795
      label: threonine synthase activity
    reactions:
    - RHEA:10840
    qualifier: ENABLES
    status: UNREVIEWED
    support:
    - source: GOA
      evidence_code: ECO:0000501
      reference: GO_REF:0000120
      derived_from_uniprot: false
    - source: GOA
      evidence_code: ECO:0000314
      reference: PMID:6316258
      derived_from_uniprot: false
  - molecular_function:
      id: GO:0030170
      label: pyridoxal phosphate binding
    qualifier: ENABLES
    status: UNREVIEWED
    support:
    - source: GOA
      evidence_code: ECO:0000256
      reference: GO_REF:0000002
      derived_from_uniprot: false
  locations:
  - term:
      id: GO:0005829
      label: cytosol
    qualifier: LOCATED_IN
    status: UNREVIEWED
    support:
    - source: GOA
      evidence_code: IDA
      reference: PMID:15911532
      derived_from_uniprot: false
    - source: GOA
      evidence_code: IDA
      reference: PMID:18304323
      derived_from_uniprot: false
```

The same reaction, RHEA:10840, appears twice: once from UniProt's catalytic
activity and once from GOA's threonine synthase annotation (through rhea2go).
The two are kept apart because they are different sources, and a source view
selects between them. The pyridoxal phosphate binding activity has no
reaction; it is kept, but no reaction-level comparison can use it.

## Source views

Every statement keeps its supports, so the comparison can select one source
by filtering activities on their supports. A view's reactions are the union
of the selected activities' Rhea reactions; its EC numbers the union of their
complete EC numbers.

| view | activities used |
|---|---|
| `uniprot` | supports from `UNIPROT_CATALYTIC_ACTIVITY` |
| `go` | supports from `GOA` |
| `go_independent` | `GOA` supports with `derived_from_uniprot: false`: drops rows derived from UniProt's own annotations (GO_REF:0000003 EC2GO, GO_REF:0000116 Rhea2GO, GO_REF:0000043 keywords, GO_REF:0000044 subcellular locations, and GO_REF:0000120 merged rows whose with/from sources are all EC numbers, Rhea reactions, UniProt subcellular locations or keywords) |
| `go_experimental` | `GOA` supports with an experimental evidence code (EXP, IDA, IPI, IMP, IGI, IEP and the high-throughput codes) |
| `go_electronic` | `GOA` supports with evidence code IEA |
| `gocam` | supports from `GOCAM`; their stated chemical participants are compared too (see [stated participants](matching.md#stated-participants-go-cam)) |
| `aigr` | supports from `AIGR_REVIEW`, without the statements the review rejects (status `REMOVED` or `OVER_ANNOTATED`, or a `review_action` such as `REMOVE`); only genes a review contributed to |
| `reconciled` | status `ASSERTED` or `NON_CORE` (all sources, after review) |
| `annotations` | every status but `REMOVED` and `OVER_ANNOTATED` (all sources, reviewed or not) |

For thrC the `uniprot`, `go` and `go_independent` views all give
{RHEA:10840}: none of its GOA rows is derived from UniProt alone. The merged
row (GO_REF:0000120) also names an ARBA rule as a source, and the other
threonine synthase row cites an experiment. The `uniprot` view's EC numbers
({4.2.3.1}) are also the UniProt side of the older EC-string comparison that
`gemgo align` reports as `ec_category`.

## Enums

**ActivityQualifierEnum**

- `ENABLES`: the gene product carries out the activity.
- `CONTRIBUTES_TO`: the gene product is part of a complex that has the
  activity (GOA `contributes_to`; GO-CAM complex members).

**LocationQualifierEnum** (from the GOA qualifier)

- `LOCATED_IN`, `PART_OF`, `IS_ACTIVE_IN`: the gene product is in the
  component.
- `COLOCALIZES_WITH`: it is seen with the component, transiently or at a
  boundary. The compartment comparison leaves these out.

**CurationStatusEnum** (the reconciled judgement of a statement)

- `ASSERTED`: supported and kept as a core function or location.
- `NON_CORE`: supported but peripheral.
- `OVER_ANNOTATED`: real in some sense, but judged an over-annotation, or
  replaced by a better term.
- `REMOVED`: judged wrong by a review; kept for transparency. The `aigr` view
  and the compartment comparison leave out both this and `OVER_ANNOTATED`.
- `UNREVIEWED`: no review has judged it. Everything in a fallback file is
  `UNREVIEWED`, so its `reconciled` view is empty.

**SourceEnum**

- `UNIPROT_CATALYTIC_ACTIVITY`: a UniProt catalytic activity comment (Rhea
  reaction, EC number).
- `UNIPROT_SUBCELLULAR_LOCATION`: a UniProt subcellular location, mapped to
  GO.
- `GOA`: a GO annotation from GOA.
- `GOCAM`: a GO-CAM activity (`record` is `<model>|<activity>`).
- `AIGR_REVIEW`: an AI Gene Review assessment.

**ParticipantRoleEnum**: `INPUT`, `OUTPUT` or `UNSPECIFIED`, for chemicals a
source states for an activity.

## Joining model genes to records

Each model loader gives every model gene one or more join keys, and a model
gene takes every record whose `gene_ids` contains one of them (see
[Models](models.md)). thrC is `b0004` in iML1515, so it joins through
`OLN:b0004`.

## Fallback records

`gemgo build-genefunctions --taxon N` writes one record per UniProt entry in
the cached table:

- one activity per UniProt Rhea reaction, with the entry's EC numbers that
  rhea2ec gives for that reaction;
- one activity per remaining UniProt EC number;
- one activity per GOA molecular function term and qualifier, with
  `reactions` from rhea2go; NOT rows are dropped;
- one location per GOA cellular component term and qualifier.

Every record is `reviewed: false` and every statement `UNREVIEWED`. The
ai-gene-review exporter writes the same schema with more in it: UniProt
subcellular locations, GO-CAM activities and review supports.
