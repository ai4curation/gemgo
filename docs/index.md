# gemgo

gemgo compares genome-scale metabolic models (GEMs) with curated gene
function. For each gene in a model's gene rules, it asks whether the
reactions the model gives that gene are the reactions the gene is annotated
to catalyse, and whether the compartments the model puts those reactions in
are the places the gene product is annotated to be.

The answers are per gene and per annotation source. A gene can AGREE (every
model reaction is supported, and no annotated reaction sits on other genes),
have MODEL_EXTRA reactions, be DISJOINT from its annotation, and so on.
Every judgement keeps the reaction pairs and match levels behind it, so a
curator can check it.

![How a model and an annotation each describe a gene](figures/fig_reactions.svg)

*How a metabolic model and an annotation each say what a gene does, for
three E. coli enzymes. Blue, the model; green, annotation. **a**, The
model's threonine synthase reaction for thrC and the Rhea reaction in its
UniProt annotation describe the same chemistry; the GO term maps to the same
Rhea reaction. **b**, Acetolactate synthase has two isozymes (`or`), each a
complex of a catalytic and a regulatory subunit (`and`). UniProt gives all
four subunits the reaction; GO and the gene reviews record that the
catalytic subunits enable the activity and the regulatory subunits
contribute to it. **c**, The model has one reaction for acetyl-CoA
carboxylase; UniProt annotates each subunit with its own partial reaction,
and the gene reviews record that all four contribute to the overall
activity.*

## Who does what

gemgo is one half of a pair.

- **ai-gene-review (aigr) curates.** It reconciles UniProt catalytic
  activities and subcellular locations, GOA annotations, GO-CAM activities and
  its own gene reviews into one record per gene, and writes a
  `GeneFunctionSet` file per organism.
- **gemgo defines and consumes.** It owns the `GeneFunctionSet` schema
  ([data model](data-model.md)), the model loaders ([models](models.md)), the
  chemistry reference (Rhea, MetaNetX, ChEBI), the comparison logic
  ([reaction matching](matching.md), [compartments](compartments.md)) and a
  small [COBRApy layer](cobra.md). It knows nothing about how aigr builds its
  records.

gemgo can also build a minimal `GeneFunctionSet` straight from UniProt and
GOA, so it works for organisms that aigr does not cover.

## Quick start

```console
$ uv tool install gemgo
$ gemgo fetch --model iML1515
$ gemgo build-genefunctions --taxon 83333 -o ecoli.yaml
$ gemgo validate-genefunctions ecoli.yaml
$ gemgo align --model iML1515 --genefunctions ecoli.yaml --out-dir out
$ gemgo compartments --model iML1515 --genefunctions ecoli.yaml --out-dir out
```

The [tutorial](tutorial.md) runs the five gemgo commands on *E. coli* iML1515 and
reads their output.

## Where to go next

- [Installation](installation.md): installing from PyPI, development setup, the download cache and provenance.
- [Tutorial](tutorial.md): an end-to-end run on iML1515.
- [Data model](data-model.md): the `GeneFunctionSet` record and source views.
- [Reaction matching](matching.md): how a model reaction is matched to an
  annotated one, and how genes are categorised.
- [Compartments](compartments.md): model compartments against annotated
  locations.
- [Models](models.md): the seven supported models and how to add one.
- [Command line](cli.md) and [Python API](api.md) reference.
- [Reproducibility](reproducibility.md): regression fixtures and determinism.
