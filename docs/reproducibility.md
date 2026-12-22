# Reproducibility

gemgo began as a port of the script
`projects/METABOLIC_MODEL_ANALYSIS/reaction_alignment/gem_reaction_alignment.py`
in ai-gene-review (branch `cmungall/gem-reaction-alignment`, PR #8081). The
port is checked against that script's committed results.

## Regression fixtures

| fixture | source |
|---|---|
| `tests/fixtures/aigr_summary.yaml` | `out/summary.yaml` of ai-gene-review commit `75a58182e1e2dad20ce5b3433bd5d3756e5ac45a` (last changed in `6a467ed4f3bd98ecae86e73d2836cc60679ae377`), unedited |
| `tests/fixtures/gemgo_recon3d_summary.yaml` | gemgo's own Recon3D summary on the same inputs (see below) |

Each fixture has a `.source.yaml` note beside it recording where it came
from.

`tests/test_regression.py` (marked `slow`, run with `just test-slow`) runs
`gemgo align` on the four models and compares every model summary: the gene
categories per source, the match-level counts, the EC crosstab and the
reviewed-gene comparison. It runs twice:

- with UniProt and GOA read from the raw cached tables (`--reviews-dir` adds
  the reviews);
- with the same sources read from fallback `GeneFunctionSet` files built by
  `gemgo build-genefunctions`.

Both must match exactly.

## Reproducing the ai-gene-review numbers

You need the shared download cache, and an ai-gene-review checkout whose
`genes/` folder is at the fixture's commit (the reviews feed the `aigr`
source):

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

Each of these was run on the cached inputs. The model summaries for
iML1515, iMM904 and iRP911 are identical to `aigr_summary.yaml` in both
routes. With the human set built from `--taxon 9606`, Recon3D is identical
to `gemgo_recon3d_summary.yaml` in both routes.

The whole four-model alignment takes about 20 CPU minutes, most of it Recon3D.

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
glycolipids) and 5 iML1515 compounds, and none in iMM904. Running the original
script on Recon3D with `PYTHONHASHSEED=1` and `=2` gave two summaries that
differ from each other and from the committed one: 437, 436 and 435 genes
agree with UniProt. gemgo instead takes the compound of the lowest ChEBI id in
string order (`Reference.resolve_compound`). With that rule, iML1515's output
is byte for byte the committed `iML1515_genes.yaml`. Recon3D's summary is the
seed-independent result pinned in `gemgo_recon3d_summary.yaml`.

**Rhea cross-references.** `match_reaction` returned the first of a model
reaction's Rhea cross-references that matched, again in set order. The level
is RHEA whichever one wins, but the `via_rhea` reported in the per-gene output
could change. gemgo now iterates them in sorted order.

The same two fixes are being applied to the ai-gene-review script. Once its
results are regenerated, Recon3D should match the aigr fixture again, and the
separate Recon3D fixture can go.

## Fast tests

`just test` runs the unit tests, the doctests, ruff and mypy without the
cache-heavy regression. It includes:

- a check that every GO id and label in `compartments.yaml` matches go-basic,
  when go-basic is cached;
- a check that `docs/cli.md` is the reference typer generates for the current
  command line.

GitHub Actions runs `just test` and `just docs-build` on every push.
