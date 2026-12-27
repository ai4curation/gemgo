# Knockout phenotypes

`gemgo phenotypes` scores a model's single-gene knockouts against observed
deletion phenotypes, before and after a set of edits recorded as data. Only
pomGEM is set up so far, scored against PomBase's viability calls for the
fission yeast deletion collection.

```bash
gemgo phenotypes --model pomGEM --out-dir out/phenotypes
```

## What it does

1. Loads the model on the medium its knockouts should be simulated on. For
   pomGEM this is YES, from the authors' Zenodo supplement, with every other
   exchange closed to uptake, as in their own knockout script. Our calls on
   this setup reproduce the supplement's lethal and viable calls for all 724
   genes.
2. Knocks out each gene in turn and calls it `lethal` (growth below 1% of
   wild type), `reduced` (below 95%) or `normal`.
3. Compares the calls with the observed phenotypes. Agreement counts only
   genes with a `viable` or `inviable` call, and only the published model's
   genes, so that genes a repair adds do not inflate it.
4. Repeats this after the medium corrections, then after each repair in turn,
   and lists the genes whose call each step changes.

## Repairs as data

Edits live in `src/gemgo/data/repairs/<model>.yaml` and are validated against
the LinkML schema `src/gemgo/schema/repairs.yaml`. There are two kinds:

- **Medium corrections** make the simulated medium match the one the mutants
  were grown on: open an exchange, and add a transport reaction when the model
  has none. YES is supplemented with adenine and uracil, but the supplement's
  medium file closes both and pomGEM has no transporter for either, so every
  purine and pyrimidine auxotroph was predicted lethal.
- **Repairs** replace gene rules. Each names its kind (`MISSING_PARALOG`,
  `WRONG_ALTERNATIVE`, `COMPLEX_AS_ALTERNATIVES`), whether it rests on a gene
  review or on curated annotation alone, the genes whose knockout it should
  change, and verbatim evidence.

A repair is accepted on its evidence, not on whether it improves the score;
the score shows what each one changes.

## Outputs

- `<model>_phenotypes_summary.yaml`: provenance (including the PomBase file's
  checksum, since PomBase updates it daily), and for each stage the wild-type
  growth, agreement counts, the call-by-phenotype table and the changed genes.
- `<model>_phenotypes.yaml`: for each gene, its original and final call and its
  observed phenotype.

PomBase publishes `FYPOviability.tsv` without versions. The cache keeps the
copy used, and the summary records its retrieval time and checksum; to
reproduce a published result, use the copy archived with it.

## Adding a model

Add a `PhenotypeSetup` to `gemgo.phenotypes.SETUPS`: how to load the model on
the right medium, where the observed phenotypes come from, and how gene ids in
the repair file and in the phenotype data map to the model's.
