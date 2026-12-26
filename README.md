# gemgo

Compare genome-scale metabolic models with curated gene function.

For each gene in a model's gene rules, gemgo asks whether the reactions the
model gives the gene are the reactions it is annotated to catalyse (Rhea,
through MetaNetX and ChEBI chemistry), and whether the model's compartments
for those reactions are where the gene product is annotated to be (GO
cellular component). Annotations come in as `GeneFunctionSet` records, a
LinkML schema owned by gemgo and written by ai-gene-review, or built by gemgo
from UniProt and GOA.

```console
$ uv tool install gemgo        # or: pip install gemgo
$ gemgo build-genefunctions --taxon 83333 -o ecoli.yaml
$ gemgo align --model iML1515 --genefunctions ecoli.yaml --out-dir out
```

Documentation: the `docs/` folder, built with mkdocs (`just docs-serve`). Start
with `docs/index.md` and the iML1515 tutorial in `docs/tutorial.md`.

Development: clone the repository, `uv sync`, then `just test` (pytest, doctests, ruff, mypy), `just test-slow`
(regression against the ai-gene-review results), `just docs-build`.
