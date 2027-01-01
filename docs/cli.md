# `gemgo`

Compare genome-scale metabolic models with curated gene function.

Commands: ``align``, ``compartments``, ``handcheck-sample``, ``phenotypes``,
``requirements``, ``build-genefunctions``, ``validate-genefunctions`` and ``fetch``.

**Usage**:

```console
$ gemgo [OPTIONS] COMMAND [ARGS]...
```

**Options**:

* `--help`: Show this message and exit.

**Commands**:

* `align`: Align model reactions with annotated...
* `build-genefunctions`: Write a minimal GeneFunctionSet from the...
* `validate-genefunctions`: Validate GeneFunctionSet files against the...
* `fetch`: Download the reference data, models and...
* `compartments`: Compare model reaction compartments with...
* `phenotypes`: Score single-gene knockouts against mutant...
* `requirements`: Check a model against known dietary...
* `handcheck-sample`: Draw a seeded sample of specific...

## `gemgo align`

Align model reactions with annotated reactions, gene by gene.

**Usage**:

```console
$ gemgo align [OPTIONS]
```

**Options**:

* `--model <list[str]>`: Models to align.  [default: iML1515, iMM904, Recon3D, iRP911]
* `--cache-dir <path>`: Download cache.  [default: ~/.cache/gem-reaction-alignment]
* `--out-dir <path>`: Output directory.  [default: out]
* `--genefunctions <list[Path]>`: GeneFunctionSet files (YAML or JSON), one per organism. Without them, UniProt and GOA are read from the cached tables.
* `--source <list[str]>`: Sources to compare with: uniprot, go, go_independent, go_experimental, go_electronic, gocam, aigr, reconciled, annotations. All but uniprot, go, go_independent need --genefunctions; aigr can come from --reviews-dir instead. gocam also compares the chemicals each GO-CAM activity states (has_input, has_output) with model reactions.  [default: uniprot, go, go_independent]
* `--reviews-dir <path>`: An ai-gene-review genes/ folder; adds the aigr source from its reviews.
* `--refresh / --no-refresh`: Re-download every source instead of reusing cached copies.  [default: no-refresh]
* `--help`: Show this message and exit.

## `gemgo build-genefunctions`

Write a minimal GeneFunctionSet from the cached UniProt and GOA tables.

**Usage**:

```console
$ gemgo build-genefunctions [OPTIONS]
```

**Options**:

* `--taxon <int>`: NCBI taxon id, e.g. 83333.  [required]
* `-o, --output <path>`: YAML or JSON file.  [required]
* `--cache-dir <path>`: Download cache.  [default: ~/.cache/gem-reaction-alignment]
* `--labels / --no-labels`: Add GO term labels from go-basic.  [default: labels]
* `--help`: Show this message and exit.

## `gemgo validate-genefunctions`

Validate GeneFunctionSet files against the schema.

**Usage**:

```console
$ gemgo validate-genefunctions [OPTIONS] {paths}...
```

**Arguments**:

* `paths... <list[Path]>`: GeneFunctionSet files (YAML or JSON).  [required]

**Options**:

* `--help`: Show this message and exit.

## `gemgo fetch`

Download the reference data, models and annotation tables into the cache.

**Usage**:

```console
$ gemgo fetch [OPTIONS]
```

**Options**:

* `--model <list[str]>`: Models.  [default: iML1515, iMM904, Recon3D, iRP911, pomGEM, iDrosophila1, Fruitfly3]
* `--cache-dir <path>`: Download cache.  [default: ~/.cache/gem-reaction-alignment]
* `--refresh / --no-refresh`: Re-download cached files.  [default: no-refresh]
* `--help`: Show this message and exit.

## `gemgo compartments`

Compare model reaction compartments with annotated cellular components.

**Usage**:

```console
$ gemgo compartments [OPTIONS]
```

**Options**:

* `--model <list[str]>`: Models.  [default: iML1515, iMM904, Recon3D, iRP911, pomGEM, iDrosophila1, Fruitfly3]
* `--genefunctions <list[Path]>`: GeneFunctionSet files, one per organism.  [required]
* `--cache-dir <path>`: Download cache.  [default: ~/.cache/gem-reaction-alignment]
* `--out-dir <path>`: Output directory.  [default: out]
* `--cases <path>`: YAML mapping each model to a list of gene symbol regexes; matching genes are listed under cases in the summary.
* `--help`: Show this message and exit.

## `gemgo phenotypes`

Score single-gene knockouts against mutant viability.

Without --edits: before and after the hand repairs of
gemgo/data/repairs/&lt;model&gt;.yaml. Writes &lt;out-dir&gt;/&lt;model&gt;_phenotypes_summary.yaml
(agreement at each stage and the genes each stage changes) and
&lt;out-dir&gt;/&lt;model&gt;_phenotypes.yaml (the original and final call for each
gene, and its observed phenotype).

With --edits VIEW: the published model, the model with the edits the
VIEW annotations support (gemgo/data/edits.yaml), and --random edit sets
of the same size. Writes &lt;out-dir&gt;/&lt;model&gt;_edits_summary.yaml (agreement
of each, and the genes whose call changed), &lt;out-dir&gt;/&lt;model&gt;_edits.yaml
(each edit set) and &lt;out-dir&gt;/&lt;model&gt;_edit_calls.yaml (each gene&#x27;s call
under each, and its observed phenotype).

**Usage**:

```console
$ gemgo phenotypes [OPTIONS]
```

**Options**:

* `--model <str>`: Model. Without --edits only pomGEM is set up; with it, the models of gemgo/data/phenotypes.yaml.  [default: pomGEM]
* `--genefunctions <list[Path]>`: GeneFunctionSet file for the model&#x27;s organism.
* `--edits <str>`: Compare the published model with the model edited from this source view (normally annotations), instead of scoring the hand repairs.
* `--random <int>`: Random edit sets of the same size, with --edits.  [default: 3]
* `--seed-prefix <str>`: Random draw i is seeded with &lt;seed-prefix&gt;-&lt;model&gt;-&lt;i&gt;.  [default: edits]
* `--cache-dir <path>`: Download cache.  [default: ~/.cache/gem-reaction-alignment]
* `--out-dir <path>`: Output directory.  [default: out/phenotypes]
* `--help`: Show this message and exit.

## `gemgo requirements`

Check a model against known dietary requirements, by single-nutrient drop-outs.

Writes &lt;out-dir&gt;/&lt;model&gt;_requirements.yaml: for each stage (the published
model with and without the nutrients its authors added to the diet, then
with the biomass corrections), growth on the full diet, a call for
dropping each component, and agreement with the requirements in
gemgo/data/requirements/&lt;model&gt;.yaml.

**Usage**:

```console
$ gemgo requirements [OPTIONS]
```

**Options**:

* `--model <str>`: Model (only iDrosophila1 is set up).  [default: iDrosophila1]
* `--cache-dir <path>`: Download cache.  [default: ~/.cache/gem-reaction-alignment]
* `--out-dir <path>`: Output directory.  [default: out/requirements]
* `--help`: Show this message and exit.

## `gemgo handcheck-sample`

Draw a seeded sample of specific MODEL_LOCATION_UNSUPPORTED genes per model.

The pool is every gene whose all-evidence category is
MODEL_LOCATION_UNSUPPORTED of the specific kind; each sample is written to
&lt;out-dir&gt;/&lt;model&gt;_sample.yaml.

**Usage**:

```console
$ gemgo handcheck-sample [OPTIONS]
```

**Options**:

* `--results-dir <path>`: Output directory of gemgo compartments (&lt;model&gt;_compartments.yaml).  [required]
* `--model <list[str]>`: Models.  [default: iMM904, Recon3D, pomGEM, iDrosophila1]
* `--n <int>`: Genes per model.  [default: 10]
* `--seed-prefix <str>`: The seed of each model is &lt;seed-prefix&gt;-&lt;model&gt;.  [default: handcheck]
* `--out-dir <path>`: Output directory.  [default: out/handcheck]
* `--cache-dir <path>`: Download cache.  [default: ~/.cache/gem-reaction-alignment]
* `--help`: Show this message and exit.
