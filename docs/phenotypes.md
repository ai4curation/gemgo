# Knockout phenotypes

Run a packaged phenotype experiment with `gemgo phenotypes --model MODEL`.
The command writes two YAML files to `--out-dir` (default
`out/phenotypes`). It downloads the model and observed data through the
gemgo cache and records file provenance in the summary.

| Model | Experiments |
| --- | --- |
| pomGEM (default) | Single-gene viability on YES medium against the PomBase deletion collection |
| iMM904 | Anaerobic glycerol secretion, growth on allantoin as sole nitrogen source, aerobic and anaerobic de novo NAD⁺ precursor flux |
| iML1515 | Growth on ribose as sole carbon source |

## Viability screen

The pomGEM setup closes exchange reactions to uptake and applies YES bounds
from the model authors' supplement. The original model reproduces their calls
for all 724 genes. Each single knockout is called lethal below 1% of
wild-type growth, reduced below 95%, or normal. The screen repeats after
medium correction and after each successive repair.

`<model>_phenotypes_summary.yaml` records wild-type growth, agreement,
confusion counts and changed predictions at each stage. Agreement counts
published-model genes with viable or inviable observations.
`<model>_phenotypes.yaml` gives original, final and observed calls by gene.
PomBase updates its unversioned viability file. Reuse the archived cache to
repeat a run with the same observations.

## Targeted experiments

Each readout starts from the published model's medium and applies its listed
uptake bounds. The runner measures every declared genotype on that medium,
then with any listed bypasses closed, then with the named repair applied.
Each experiment is independent. The summary lists sources, units and stages.
The phenotype file gives values and qualitative agreement by experiment,
stage and genotype.

- **Secretion** reports exchange flux from parsimonious FBA at optimal growth
  and the corresponding growth rate in h⁻¹. The glycerol setup includes the
  sterol and fatty-acid supplements and six reaction closures from the yeast
  audit. The published model's baseline is recorded before closure.
- **Growth** uses the model's biomass objective. A feasible zero optimum is
  recorded as zero. An infeasible mutant has an absent growth call, a null
  value and the solver status. The rbsD observation is impaired ribose use,
  scored as a reduction relative to wild type.
- **Production** maximizes the configured reaction flux. For de novo NAD⁺
  synthesis the readout is NNDPR, the precursor step used in the yeast audit.
  BNA7 has no reaction in published iMM904, so its original knockout equals
  wild type.

The rbsD setup reconstructs the experiment from the review and iML1515.
The transporter supplies a distinct cytosolic pyranose pool, and RbsD
connects that pool to the ribose used by ribokinase. This makes the assumed
dependence on enzymatic interconversion explicit.

## Adding a model

Add `src/gemgo/data/phenotypes/<model>.yaml` with the loader, gene-ID
mapping and either a viability table or targeted readouts. An empty
`gene_id_scheme` uses native model IDs. Each targeted readout declares its
medium changes, repair, measured quantity, genotypes and observation source.
The LinkML schema is `src/gemgo/schema/phenotypes.yaml`.

Define the edits in `src/gemgo/data/repairs/<model>.yaml`. An edit with
`reaction` and `rule` updates the gene rule. An `add` or `replace` action
uses a COBRA reaction equation whose arrow sets the bounds. Replacing an
equation retains the existing gene rule unless a rule is supplied. An added
reaction can declare new metabolites. A `remove` action removes the named
reaction. Each repair records its biological rationale, affected genes and
evidence. Run `just test` to validate all packaged setups and repair sets
and exercise the runner on the toy model.
