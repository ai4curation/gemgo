# Tutorial: *E. coli* iML1515

This walkthrough runs gemgo end to end on the *E. coli* K-12 MG1655 model
iML1515 (NCBI taxon 83333). Every command below was run on the shared
download cache, and the output shown is what it printed; long output is cut
with `...`.

## 1. Fetch the inputs

```console
$ gemgo fetch --model iML1515
chebi_core.obo.gz	https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/chebi_core.obo.gz
chebi_names.tsv.gz	https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/names.tsv.gz
go-basic.obo	https://purl.obolibrary.org/obo/go/go-basic.obo
goa_83333_cc_with.tsv	https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?taxonId=83333&taxonUsage=exact&aspect=cellular_component&geneProductType=protein&selectedFields=geneProductId%2Csymbol%2Cqualifier%2CgoId%2CgoEvidence%2Creference%2CassignedBy%2CwithFrom&downloadLimit=2000000
goa_83333_mf_with.tsv	https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?taxonId=83333&taxonUsage=exact&aspect=molecular_function&geneProductType=protein&selectedFields=geneProductId%2Csymbol%2Cqualifier%2CgoId%2CevidenceCode%2Creference%2CwithFrom&downloadLimit=2000000
iML1515.json	http://bigg.ucsd.edu/static/models/iML1515.json
mnx45_chem_isom.tsv	https://www.metanetx.org/ftp/4.5/chem_isom.tsv
...
```

This downloads whatever is missing (MetaNetX, Rhea, ChEBI, GO, the model,
UniProt and GOA for taxon 83333) and lists each file with its source. With a
warm cache it downloads nothing. See [Installation](installation.md) for the
cache layout and provenance sidecars.

## 2. Build gene function records

iML1515 needs a `GeneFunctionSet` for *E. coli*. Without one from
ai-gene-review, build a fallback set from the cached UniProt and GOA tables:

```console
$ gemgo build-genefunctions --taxon 83333 -o ecoli.yaml
wrote 4567 genes to ecoli.yaml
```

One record per UniProt entry. The file starts with its provenance:

```yaml
taxon:
  id: NCBITaxon:83333
generated_by: gemgo 0.1.0 build-genefunctions
generated_on: '2026-12-21'
sources:
- name: uniprot_83333.tsv
  url: https://rest.uniprot.org/uniprotkb/stream?query=organism_id%3A83333&fields=accession%2Cgene_oln%2Cgene_primary%2Cxref_geneid%2Cec%2Crhea&format=tsv
  sha256: a70c1d26e6820aee4ab0ff1635723fd1a39fdb82ab9ae79ce673cf957c69d70c
...
genes:
- id: UniProtKB:A5A616
...
```

The [data model page](data-model.md) shows the thrC record in full.

## 3. Validate them

```console
$ gemgo validate-genefunctions ecoli.yaml
ecoli.yaml: valid, 4567 genes
```

Validation checks the file against the LinkML schema, including the id
patterns (`RHEA:<n>` reactions, `EC:` numbers, gene id prefixes).

## 4. Align the model

```console
$ gemgo align --model iML1515 --genefunctions ecoli.yaml --out-dir out
aligning iML1515
```

This writes `out/summary.yaml` and `out/iML1515_genes.yaml`. The default
sources are the `uniprot`, `go` and `go_independent` views of the records
(see [source views](data-model.md#source-views)); `--reviews-dir` adds the
ai-gene-review assessments as an `aigr` source.

### The summary

The summary starts with how the model was read:

```yaml
models:
- model: iML1515
  organism: Escherichia coli K-12 MG1655
  gene_associated_reactions: 2266
  reactions_with_all_compounds_mapped: 2266
  reactions_with_rhea_xref: 1053
  reactions_with_mnxr: 2227
  compound_mapping:
    xref: 1719
    name: 34
    xref_without_structure: 0
    xref_without_structure_with_formula: 124
    model_only: 0
    model_only_with_formula: 0
  genes: 1516
  genes_mapped_to_uniprot: 1515
  genes_with_review: 0
```

All 2,266 reactions with a gene rule (exchange, demand, sink and biomass
reactions excluded) have every compound mapped: 1,719 model compounds
resolved through a cross-reference, 34 by exact ChEBI name, and 124 through
a structure-less cross-reference plus the model's own formula. 1,515 of the
1,516 model genes join to a UniProt record.

Then, for each source, the gene categories and match levels:

```yaml
  sources:
    uniprot:
      genes_assessed: 1515
      gene_categories:
        AGREE: 650
        ANNOTATION_ON_OTHER_GENES: 29
        DISJOINT: 115
        EC_ONLY: 48
        MODEL_EXTRA: 134
        NO_ANNOTATED_REACTION: 456
        PARTIAL_OVERLAP: 8
        UNCOMPARABLE: 75
      gene_reaction_pair_levels:
        RHEA: 884
        MNXR: 87
        CHEMICAL: 59
        CHEMICAL_CLASS: 58
        CHEMICAL_LOOSE: 66
        CHEMICAL_PARTIAL: 44
        EC: 259
        NONE: 787
      unmatched_pairs_explained_by_complex_partner: 8
      unmatched_pairs_explained_as_complex_partial_reactions: 12
      annotated_reaction_coverage:
        IN_MODEL_OTHER_GENES: 80
        NOT_IN_MODEL: 533
        ON_GENE: 1062
      ec_category_by_reaction_category:
      ...
    go:
      genes_assessed: 1515
      gene_categories:
        AGREE: 541
        ANNOTATION_ON_OTHER_GENES: 104
        DISJOINT: 191
        EC_ONLY: 42
        MODEL_EXTRA: 122
        NO_ANNOTATED_REACTION: 442
        PARTIAL_OVERLAP: 29
        UNCOMPARABLE: 44
      ...
```

Against UniProt, 650 genes agree: every model reaction of the gene is
supported, and nothing UniProt gives the gene sits on other genes in the
model. 456 genes have no UniProt Rhea reaction at all, so they cannot be
judged. `gene_reaction_pair_levels` counts model reactions (one per gene and
reaction) by the level at which they matched; `annotated_reaction_coverage`
counts the annotated reactions by where the model has them. These UniProt
numbers are the same as in the ai-gene-review analysis this code was ported
from (see [Reproducibility](reproducibility.md)).

`ec_category_by_reaction_category` crosses these categories with the older
EC-string comparison (model EC numbers against UniProt EC numbers), which
shows how many EC disagreements the reaction-level match resolves.

### One gene that agrees: thrC

Genes are keyed by the model's gene id; thrC is `b0004`:

```yaml
b0004:
  symbol: thrC
  accessions:
  - P00934
  review: null
  ec_category: EXACT
  model_reactions: 1
  sources:
    uniprot:
      category: AGREE
      model_reaction_levels:
        RHEA: 1
      matched_reactions:
        THRS: RHEA RHEA:10840
      annotated_reactions:
        ON_GENE: 1
    go:
      category: AGREE
      ...
    go_independent:
      category: AGREE
      ...
```

The model gives thrC one reaction, THRS. Its Rhea cross-reference is
RHEA:10840, which is the reaction UniProt and GO give thrC, so it matches at
the first level of the [ladder](matching.md#the-ladder), and the one
annotated reaction is on the gene.

### One gene that does not: yqhD

```yaml
b3011:
  symbol: yqhD
  accessions:
  - Q46856
  review: null
  ec_category: SAME_CLASS_EC_DIFF
  model_reactions: 3
  sources:
    uniprot:
      category: DISJOINT
      model_reaction_levels:
        NONE: 3
      unsupported_model_reactions:
      - id: ALDD2y
        name: Aldehyde dehydrogenase (acetaldehyde, NADP)
        rule: b3588 or b3011 or b3003 or b0493 or b4269
        level: NONE
        nearest_rhea: null
      - id: ALDD3y
        name: Aldehyde dehydrogenase (propanal, NADP)
        rule: b3588 or b4269 or b3011
        level: NONE
        nearest_rhea: null
      - id: 13PPDH2
        name: 1,3-propanediol dehydrogenase
        rule: b3011
        level: NONE
        nearest_rhea: null
      annotated_reactions:
        IN_MODEL_OTHER_GENES: 1
        NOT_IN_MODEL: 3
      annotated_reactions_on_other_genes:
      - RHEA:15937
      annotated_reactions_not_in_model:
      - RHEA:12168
      - RHEA:64708
      - RHEA:64712
    go:
      category: DISJOINT
      ...
```

The model gives yqhD (an NADPH-dependent aldehyde reductase) three
reactions: two aldehyde dehydrogenase reactions and 1,3-propanediol
dehydrogenase. UniProt gives it four reactions in which an alcohol and
NADP+ give an aldehyde and NADPH. None of the three model reactions matches any of them at any
level, so the gene is DISJOINT. One of UniProt's reactions, RHEA:15937, is in
the model under other genes; the other three are not in the model at all.
`unsupported_model_reactions` lists what a curator would look at: each
reaction, its gene rule, and its best level. A DISJOINT gene is worth
checking, not necessarily an error (see
[gene categories](matching.md#gene-categories)).

## 5. Compare compartments

```console
$ gemgo compartments --model iML1515 --genefunctions ecoli.yaml --out-dir out
compartments for iML1515
```

This writes `out/compartments_summary.yaml` and
`out/iML1515_compartments.yaml`:

```yaml
models:
  iML1515:
    genes: 1516
    genes_with_records: 1515
    all_evidence:
      categories:
        CONSISTENT: 1256
        MODEL_LOCATION_UNSUPPORTED: 4
        ANNOTATED_LOCATION_ABSENT: 17
        NO_INFORMATIVE_LOCATION: 238
      coverage:
        genes_with_informative_location: 1277
        share_of_model_genes: 0.842
      unsupported_and_absent: 4
      annotated_location_absent_by_cause:
        low_throughput: 5
        non_experimental: 12
        high_throughput_only: 0
        compartment_not_in_model: 0
      absent_locations_by_cause:
        low_throughput:
          GO:0030288 outer membrane-bounded periplasmic space: 1
          ...
        non_experimental:
          GO:0009276 Gram-negative-bacterium-type cell wall: 6
          GO:0030288 outer membrane-bounded periplasmic space: 3
          ...
        high_throughput_only: {}
        compartment_not_in_model: {}
      model_location_unsupported_by_kind:
        default_only: 2
        specific: 2
      genes_by_unsupported_compartment:
        p: 2
        c: 2
      strongest_specific_unsupported:
      - gene: b3336
        symbol: bfr
        ...
    experimental:
      categories:
        CONSISTENT: 972
        MODEL_LOCATION_UNSUPPORTED: 3
        ANNOTATED_LOCATION_ABSENT: 5
        NO_INFORMATIVE_LOCATION: 535
      ...
```

thrC and yqhD are both modelled in the cytosol (`c`) and annotated to the
cytosol, so both are CONSISTENT:

```yaml
b0004:
  symbol: thrC
  model_compartments:
  - c
  all_evidence:
    category: CONSISTENT
    annotated:
    - GO:0005829
    evidence:
      GO:0005829:
      - IDA
  experimental:
    category: CONSISTENT
    annotated:
    - GO:0005829
    evidence:
      GO:0005829:
      - IDA
```

Only four genes disagree. One is galM, whose model reaction GALM2pp is in the
periplasm while GOA places galM in the cytoplasm:

```yaml
b0756:
  symbol: galM
  model_compartments:
  - p
  all_evidence:
    category: MODEL_LOCATION_UNSUPPORTED
    annotated:
    - GO:0005737
    evidence:
      GO:0005737:
      - IBA
      - IDA
      - IEA
    unsupported_compartments:
    - p
    unsupported_reactions:
    - GALM2pp
    unsupported_kind: specific
    absent_locations:
      GO:0005737: low_throughput
  ...
```

`evidence` lists the codes behind each annotated location. galM is annotated
to the cytoplasm with IDA, a low-throughput experimental code, so the cause
under `absent_locations` is `low_throughput`, the strongest of the four.

The [compartments page](compartments.md) explains the categories, the causes
and kinds, and the results for all six models.
