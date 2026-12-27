# Reproducibility

gemgo began as a port of the script
`projects/METABOLIC_MODEL_ANALYSIS/reaction_alignment/gem_reaction_alignment.py`
in ai-gene-review (branch `cmungall/gem-reaction-alignment`, PR #8081). gemgo
first reproduced that script's committed results exactly. It has since fixed
errors the script shares, so gemgo is now the reference implementation and
the script is frozen at commit `0d9b680559c75a75143f16faf3d0fc7203f23f84`.

## Regression fixtures

`tests/fixtures/summary.yaml` is gemgo's own `summary.yaml` for the four
default models (iML1515, iMM904, Recon3D, iRP911) on the cached inputs. A
`.source.yaml` note beside it records the gemgo commit, the ai-gene-review
`genes/` commit it used for the `aigr` source, and the input files.

`tests/test_regression.py` (marked `slow`, run with `just test-slow`) runs
`gemgo align` on the four models and compares every model summary: the gene
categories per source, the match-level counts, the EC crosstab and the
reviewed-gene comparison. It runs twice:

- with UniProt and GOA read from the raw cached tables (`--reviews-dir` adds
  the reviews);
- with the same sources read from fallback `GeneFunctionSet` files built by
  `gemgo build-genefunctions`.

Both must match exactly. A change that moves results must re-pin the fixture
in the same pull request and say what moved.

The gene-category figure on [reaction matching](matching.md#gene-categories)
is drawn from this fixture. `just figures` redraws it, and the three diagrams
from their TikZ sources in `figures/tikz/` (needs pdflatex and pdftocairo);
re-run it whenever the fixture is re-pinned, and commit the SVGs in
`docs/figures/`.

### History of the fixture

1. **Port check.** The first fixture was the unedited `out/summary.yaml` of
   ai-gene-review commit `0d9b680559c75a75143f16faf3d0fc7203f23f84`, produced
   after the determinism fixes below. gemgo matched it exactly on all four
   models, from the raw tables and from fallback files.
2. **gemgo's own results.** The fixture was then re-pinned to gemgo's output
   after eight fixes that change results (issues #3, #4, #5, #9, #10, #11,
   #21, #23): loader fixes for iRP911 and iMM904, a stricter formula rule,
   currency-only reactions, EC agreement at `CHEMICAL_PARTIAL`, Hill-order
   formulas, and merged GO annotations derived from UniProt. The same pull
   request lists what moved, model by model.

## Reproducing the results

You need the shared download cache, and an ai-gene-review checkout whose
`genes/` folder is at the commit in `summary.source.yaml` (the reviews feed
the `aigr` source):

```console
$ export GEMGO_AIGR_GENES=/path/to/ai-gene-review/genes
$ just test-slow
```

or by hand, with the raw tables:

```console
$ gemgo align --reviews-dir $GEMGO_AIGR_GENES --out-dir out
```

or from fallback files:

```console
$ gemgo build-genefunctions --taxon 83333 -o gfs_83333.yaml
$ gemgo build-genefunctions --taxon 559292 -o gfs_559292.yaml
$ gemgo align --model iML1515 --model iMM904 \
    --genefunctions gfs_83333.yaml --genefunctions gfs_559292.yaml \
    --reviews-dir $GEMGO_AIGR_GENES --out-dir out
```

The whole four-model alignment takes about three CPU minutes, most of it Recon3D.

## Determinism fixes

Two places in the original script depended on Python's set iteration order,
which for strings changes with `PYTHONHASHSEED` from one run to the next.

**Compound names.** When a model compound has no structured cross-reference,
it is resolved by an exact ChEBI name. A name can match several ChEBI ids in
different MetaNetX compounds. GM1, for example, matches CHEBI:18216 and
CHEBI:61048. The script took the first id in set iteration order:

```console
$ for seed in 0 1 2 3 4 5; do PYTHONHASHSEED=$seed python3 -c 'print(next(iter({"CHEBI:18216", "CHEBI:61048"})))'; done
CHEBI:61048
CHEBI:18216
CHEBI:18216
CHEBI:18216
CHEBI:18216
CHEBI:61048
```

The choice touches 84 Recon3D compounds (gangliosides, globosides and other
glycolipids), 5 iML1515 compounds and none in iMM904. Before the fix, running
the original script on Recon3D with `PYTHONHASHSEED=1` and `=2` gave two
summaries that differed from each other and from the then committed one (437,
436 and 435 genes agreeing with UniProt). Both implementations now take the
compound of the lowest ChEBI id in string order
(`Reference.resolve_compound`), and Recon3D's UniProt agreement is 437.
iML1515's output did not change.

**Rhea cross-references.** `match_reaction` returned the first of a model
reaction's Rhea cross-references that matched, again in set order. The level
is RHEA whichever one wins, but the `via_rhea` reported in the per-gene output
could change. gemgo now iterates them in sorted order.

Both fixes were made in gemgo and in the ai-gene-review script (commit
`0d9b680`), whose output is now byte-identical across `PYTHONHASHSEED`
values and model order. The re-pinned fixture changes only Recon3D:
UniProt agreement 435 to 437, GO 396 to 398, independent GO 395 to 397, and
reviewed genes where GO disagrees but the review agrees 16 to 14.

## Fast tests

`just test` runs the unit tests, the doctests, ruff and mypy without the
cache-heavy regression. It includes:

- `gemgo align`, `gemgo compartments` and each model loader, run from end to
  end on made-up reference data in the real file formats
  (`tests/mini_cache.py`). `tests/test_alignment.py` has a gene for every match
  level and every gene category;
- a check that every GO id and label in `compartments.yaml` matches go-basic,
  when go-basic is cached. GitHub Actions downloads it once a month, so a term
  that GO renames shows up there as a failed check;
- a check that `docs/cli.md` is the reference typer generates for the current
  command line.

GitHub Actions runs `just test` and `just docs-build` on every push.
