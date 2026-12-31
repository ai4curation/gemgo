# gemgo design

gemgo compares genome-scale metabolic models (GEMs) with curated gene
function. It replaces the single script
`projects/METABOLIC_MODEL_ANALYSIS/reaction_alignment/gem_reaction_alignment.py`
in ai-gene-review (aigr) and the per-organism scripts derived from it.

## Division of labour

- **aigr curates.** It reconciles UniProt catalytic activities and subcellular
  locations, GOA annotations, GO-CAM activities and its own gene reviews into
  one record per gene, and writes a `GeneFunctionSet` per organism.
- **gemgo defines and consumes.** It owns the `GeneFunctionSet` schema
  (`src/gemgo/schema/gene_function.yaml`, LinkML), the model loaders, the
  chemistry reference (Rhea, MetaNetX, ChEBI), the comparison logic, and a
  small COBRApy layer. It has no knowledge of how aigr builds its records.

gemgo can also build a minimal `GeneFunctionSet` directly from UniProt and GOA
for organisms without aigr coverage, so the comparison does not depend on
aigr being present.

## The record

A `GeneFunction` is a gene product with:

- **activities**, each with Rhea reactions (master ids), EC numbers, a GO
  molecular function term, a qualifier (`ENABLES` or `CONTRIBUTES_TO`),
  stated chemical participants (from GO-CAM), the cellular components it
  occurs in, a reconciled status, and the supports behind it;
- **locations**, GO cellular component terms with status and supports.

Every statement keeps its supports (`source`, evidence code, reference,
`derived_from_uniprot`, review action). The comparison selects a source view
by filtering supports:

| view | activities used |
|---|---|
| `uniprot` | supports from `UNIPROT_CATALYTIC_ACTIVITY` |
| `go` | supports from `GOA` |
| `go_independent` | `GOA` supports with `derived_from_uniprot: false` |
| `go_experimental` | `GOA` supports with an experimental evidence code (EXP, IDA, IPI, IMP, IGI, IEP and the high-throughput codes) |
| `go_electronic` | `GOA` supports with evidence code IEA |
| `gocam` | supports from `GOCAM` |
| `aigr` | supports from `AIGR_REVIEW` (the review's kept terms and core functions) |
| `reconciled` | status `ASSERTED` or `NON_CORE` (all sources, after review) |
| `annotations` | every status but `REMOVED` and `OVER_ANNOTATED` (all sources, reviewed or not) |

## Modules

| module | role |
|---|---|
| `gemgo.fetch` | downloads with atomic writes and provenance sidecars |
| `gemgo.chem` | Rhea, MetaNetX and ChEBI reference; compound relations; one-to-one side pairing |
| `gemgo.models` | loaders to a common `ModelReaction` form: BiGG JSON, SBML, iRP911 spreadsheets, iDrosophila1 JSON, Fruitfly3 RAVEN `.mat` |
| `gemgo.genefunction` | read and validate `GeneFunctionSet`; source views; the UniProt/GOA fallback builder |
| `gemgo.align` | reaction matching ladder, complex handling, gene categories |
| `gemgo.compartments` | model compartment codes to GO cellular component; per-gene compartment comparison; the hand-check sampler |
| `gemgo.cobra` | GPR evaluation over the parsed rule, knockouts, expression-constrained bounds |
| `gemgo.edits` | edits planned from annotated reactions (attribute, add, unattribute), their random controls, and applying them to a COBRApy model |
| `gemgo.phenotypes` | knockout calls scored against observed viability: hand repairs (pomGEM), and the published model against the model with annotation edits |
| `gemgo.requirements` | single-nutrient drop-outs against known dietary requirements |
| `gemgo.cli` | `gemgo align`, `gemgo compartments`, `gemgo handcheck-sample`, `gemgo fetch` |

## Compartments

GEMs localise reactions through compartment-specific metabolites. Each model
declares its compartment codes; gemgo maps each code to a GO cellular
component term per model (`compartments.yaml`). For each gene, the
compartments of its model reactions are compared with its locations and with
the `occurs_in` of its activities, reading GO cellular component through
`is_a` and `part_of`. Transport reactions and membrane enzymes count as
consistent with every compartment they touch. Generic locations (cytoplasm in
a eukaryote, membrane) are uninformative rather than disagreeing.

## Edits from annotations

`gemgo phenotypes --edits annotations` asks whether a model's knockout
predictions get better when its gene rules follow the genes' annotations.
The edits come from the alignment alone (`gemgo.edits`, thresholds in
`data/edits.yaml`): a gene is added to a reaction it is annotated with and
the model gives only to other genes (strict match levels; generic Rhea
reactions excluded); a Rhea reaction the model lacks is added under the gene,
in the physiological direction its reviewed UniProt entries record, balanced
for hydrogen in the model's own formulas, in each compartment the gene may
act in where every participant exists; and a gene is taken off
a reaction its annotation does not support where another gene in the rule is
annotated with it. Where a gene may act comes from the compartment map
above: the codes its informative annotated locations are consistent with. A
gene the model has only as a complex subunit gets no attributions or added
reactions, which would let it act alone.
Phenotype data are never read when planning edits. The control draws the
same number of each kind of edit at random from the same genes under the same
compartment rule. How each model is loaded and grown, how its COBRApy gene
ids relate to gemgo's, and which observed phenotypes it is scored against are
in `data/phenotypes.yaml`.

## Acceptance

The port is correct when `gemgo align` reproduces the four-model results of
ai-gene-review PR #8081 (`out/summary.yaml`) exactly from the same cached
inputs, and the same numbers again when the UniProt and GOA views are read
from a `GeneFunctionSet` instead of the raw files.

## Joining model genes to records

Each loader gives every model gene one or more join keys, and a model gene
takes every `GeneFunction` whose `gene_ids` contains one of them:

| model | key |
|---|---|
| iML1515 | `OLN:<gene id>` (UniProt ordered locus name) |
| iMM904 | `OLN:<gene id>`, with `_A` written `-A` |
| iRP911 | `OLN:MexAM1_META<n>p<nnnn>` from `META<n>_<nnnn>` |
| Recon3D | `NCBIGene:<entrez id>` (transcript suffix dropped) |
| pomGEM | `ORF:<PomBase systematic id>` (UniProt ORF name) |
| iDrosophila1 | `FlyBase:<current FBgn>` (secondary FBgns resolved with FlyBase) |
| Fruitfly3 | `FlyBase:<FBgn>` (gene symbols resolved with FlyBase) |

Records may carry other prefixes too (`ENSEMBL:`, `SGD:`, `PomBase:`,
`symbol:`); the models above do not join on them.

A view's reactions are the union of the selected activities' Rhea reactions
(normalised to master ids); its EC numbers the union of their complete EC
numbers (`EC:` prefix optional). The `uniprot` view's EC numbers are also the
UniProt side of the EC-string comparison (`ec_category`).

## Fallback records

`gemgo build-genefunctions --taxon N` writes one `GeneFunction` per UniProt
entry in the cached table: one activity per UniProt Rhea reaction (with the
entry's EC numbers that rhea2ec gives for it), one per remaining UniProt EC
number, and one per GOA molecular function term and qualifier (`enables`,
`contributes_to`), with `reactions` from rhea2go. NOT rows are dropped. GOA
cellular component rows become locations, one per term and qualifier, with
`Location.qualifier` set from the GOA qualifier (`colocalizes_with` rows are
kept as COLOCALIZES_WITH; the compartment comparison leaves them out). EC
numbers are written as `EC:` CURIEs. Every record has `reviewed: false` and
every statement is `UNREVIEWED`, so the `reconciled` view of a fallback file
is empty.
