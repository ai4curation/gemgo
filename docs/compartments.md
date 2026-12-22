# Compartments

GEMs place reactions in compartments through compartment-specific
metabolites: a reaction on `akg_m` and `nad_m` runs in the mitochondrion.
`gemgo compartments` compares, gene by gene, the compartments of a gene's
model reactions with where the gene product is annotated to be.

## Compartment codes and GO

Each model declares its own compartment codes. `src/gemgo/data/compartments.yaml`
maps every code of every supported model to a GO cellular component term,
and lists the membrane between pairs of codes (its "boundaries"). Every GO id
and label in the file is checked against go-basic by a test
(`tests/test_compartments.py::test_terms_match_go`). For iMM904:

| code | GO term |
|---|---|
| `c` | GO:0005829 cytosol |
| `e` | GO:0005576 extracellular region |
| `g` | GO:0005794 Golgi apparatus |
| `m` | GO:0005739 mitochondrion |
| `n` | GO:0005634 nucleus |
| `r` | GO:0005783 endoplasmic reticulum |
| `v` | GO:0005773 vacuole |
| `x` | GO:0005777 peroxisome |

with boundaries such as `c`|`m` = GO:0031966 mitochondrial membrane and
`c`|`e` = GO:0005886 plasma membrane. The [models page](models.md) lists the
codes of every model.

Two mapping choices are worth knowing:

- In the bacteria (iML1515, iRP911) the cytosolic code maps to
  GO:0005737 cytoplasm, which contains the cytosol and the soluble enzyme
  complexes that GOA annotates.
- Extracellular codes map to GO:0005576 extracellular region. Extracellular
  space (GO:0005615) is obsolete in the go-basic release used
  (2026-07-26).

## The comparison

For each gene, the annotated locations are its `locations` (GOA, and in
ai-gene-review exports also UniProt and reviews) and the `occurs_in` of its
activities (GO-CAM). Statements that a review rejects (status `REMOVED` or
`OVER_ANNOTATED`) are left out. GO is read through `is_a` and `part_of`.

An annotated term is **consistent** with a model compartment code when:

- it lies within the code's term, or contains it (mitochondrial matrix and
  `m`; cytoplasm and `c` in a bacterium); or
- it is a membrane lying within a boundary membrane of the code: membrane
  enzymes face both sides, so an ER membrane enzyme is consistent with `c`
  and `r`.

A transport reaction touches several codes, and counts for every one of them
and for the membrane between them.

An annotated term is **informative** only if it is not generic and lies
within one of the domain's anchor compartments (nucleus, mitochondrion, ER,
plasma membrane and so on) or a term the model's map uses. Generic terms are
cellular_component, cellular anatomical structure, intracellular anatomical
structure, membrane and organelle, and in a eukaryote also cytoplasm. Terms
outside the anchors, such as protein complexes and the cytoskeleton, never
disagree.

## Per-gene categories

| category | meaning |
|---|---|
| `CONSISTENT` | every model reaction has a consistent annotated location, and every informative annotated location is consistent with some model reaction |
| `MODEL_LOCATION_UNSUPPORTED` | some model reaction is placed where no annotated location is consistent |
| `ANNOTATED_LOCATION_ABSENT` | every model reaction is supported, but an informative annotated location has no model reaction |
| `NO_INFORMATIVE_LOCATION` | the gene has no informative annotated location |

A gene with both an unsupported reaction and an absent location is reported
as MODEL_LOCATION_UNSUPPORTED; the summary counts these genes separately as
`unsupported_and_absent`.

## The experimental variant

Every result is given twice. `all_evidence` uses every location.
`experimental` keeps only locations with an experimental support: GO codes
EXP, IDA, IPI, IMP, IGI, IEP and the high-throughput HTP, HDA, HMP, HGI, HEP,
plus their ECO equivalents (`gemgo.genefunction.EXPERIMENTAL_CODES` and
`HIGH_THROUGHPUT_CODES`). An activity's `occurs_in` counts with the
activity's supports. COLOCALIZES_WITH locations are never used.

## What the summary breaks down

For each variant the summary also gives:

- **coverage**: model genes with at least one informative location, and
  their share of all model genes;
- **ANNOTATED_LOCATION_ABSENT by cause**: whether the model lacks the
  compartment altogether (`compartment_not_in_model`), or has it but not for
  this gene. In the second case the location's evidence decides the cause:
  `low_throughput`, `non_experimental` or `high_throughput_only`. Only
  `low_throughput` is a strong candidate omission;
- **MODEL_LOCATION_UNSUPPORTED by kind**: `default_only`, when the gene's
  only unsupported reactions are in the cytosolic code `c`, or `specific`,
  when one is in another compartment;
- **the strongest specific cases**: the ten specific-kind genes with the
  most low-throughput experimental location evidence, with their unsupported
  reactions and annotated locations.

## Caveats

- **Transporters.** A transport reaction is consistent with every
  compartment it touches, so a transporter annotated only to the plasma
  membrane agrees with a `c`/`e` transport. A transporter's
  location therefore rarely disagrees, and agreement says little.
- **Generic terms.** Cytoplasm says little in a eukaryote and is ignored
  there; a gene annotated only to cytoplasm and membrane is
  NO_INFORMATIVE_LOCATION, not CONSISTENT.
- **Granularity.** Models have a handful of compartments; GO has hundreds.
  Annotations to places a model lacks (lipid droplet in iMM904, endosome in
  Recon3D) show up as ANNOTATED_LOCATION_ABSENT, with the cause
  `compartment_not_in_model`. The category mostly measures how much more
  widely a protein is seen than the model places it. In iMM904, 105 of the
  nucleus rows behind its most common absent term are HDA (high-throughput
  localisation) against 38 IDA.
- **Missing experimental cytosol.** Cytosolic locations often rest on IEA or
  ISS rows only, so the experimental variant can leave a cytosolic model
  reaction unsupported without any evidence against the cytosol. Read that
  variant for its organelle disagreements.

## Results for six models

From fallback records (`gemgo build-genefunctions`, run of 2026-12-21) for
the six models, all evidence:

| model | CONSISTENT | MODEL_LOCATION_UNSUPPORTED | ANNOTATED_LOCATION_ABSENT | NO_INFORMATIVE_LOCATION |
|---|---|---|---|---|
| iML1515 | 1256 | 4 | 17 | 238 |
| iMM904 | 359 | 62 | 434 | 39 |
| Recon3D | 832 | 303 | 700 | 25 |
| iRP911 | 442 | 11 | 3 | 451 |
| pomGEM | 378 | 65 | 274 | 6 |
| iDrosophila1 | 1057 | 719 | 216 | 395 |

[Compartment results](RESULTS_compartments.md) has both variants, the
results from the ai-gene-review exports, and what drives the numbers.

## Known cases

These genes have well-known compartment issues and are listed by name with
`--cases src/gemgo/data/compartment_cases.yaml`:

```yaml
iMM904: [GPD2, POS5]
pomGEM: [arg3, arg4, arg5]
iDrosophila1: ['.*RS-m']
```

From the fallback records:

| model | gene | modelled in | all evidence | experimental |
|---|---|---|---|---|
| iMM904 | GPD2 (YOL059W) | m | ANNOTATED_LOCATION_ABSENT | CONSISTENT |
| iMM904 | POS5 (YPL188W) | c, m | MODEL_LOCATION_UNSUPPORTED (`c`, reaction NADK) | MODEL_LOCATION_UNSUPPORTED |
| pomGEM | arg3 (SPAC4G9.10) | c | MODEL_LOCATION_UNSUPPORTED | MODEL_LOCATION_UNSUPPORTED |
| pomGEM | arg4 (SPBC215.08c) | c | MODEL_LOCATION_UNSUPPORTED | MODEL_LOCATION_UNSUPPORTED |
| pomGEM | arg5 (SPBC56F2.09c) | c | MODEL_LOCATION_UNSUPPORTED | MODEL_LOCATION_UNSUPPORTED |
| iDrosophila1 | 14 mitochondrial aaRS | c | MODEL_LOCATION_UNSUPPORTED (all 14) | NO_INFORMATIVE_LOCATION (13), MODEL_LOCATION_UNSUPPORTED (ArgRS-m) |

GPD2 is modelled only in the mitochondrion but is also annotated to the
cytosol and nucleus. POS5, the mitochondrial NADH kinase, is also given the
cytosolic NAD kinase reaction NADK. arg3, arg4 and arg5 are annotated to the
mitochondrion and modelled in the cytosol. All 14 mitochondrial
aminoacyl-tRNA synthetases in iDrosophila1 are modelled in the cytosol.

POS5 in iMM904, as written to `out/iMM904_compartments.yaml`:

```yaml
YPL188W:
  symbol: POS5
  model_compartments:
  - c
  - m
  all_evidence:
    category: MODEL_LOCATION_UNSUPPORTED
    annotated:
    - GO:0005739
    - GO:0005759
    evidence:
      GO:0005739:
      - HDA
      GO:0005759:
      - EXP
      - IBA
      - IDA
      - IEA
    unsupported_compartments:
    - c
    unsupported_reactions:
    - NADK
    unsupported_kind: default_only
  experimental:
    category: MODEL_LOCATION_UNSUPPORTED
    ...
```
