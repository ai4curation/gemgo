# COBRApy layer

`gemgo.cobra` is a small layer over [COBRApy](https://opencobra.github.io/cobrapy/)
for using gene rules quantitatively. It evaluates rules over their parsed
Python AST, never by splitting strings, so a nested rule such as
`(A or B) and C` keeps its precedence. The AST can come from
`gemgo.models.parse_gpr` (genes as string constants) or from COBRApy's
`reaction.gpr.body` (genes as names).

The examples below are the module's doctests; `just doctest` runs them. They
use `toy_model()`, a two-reaction model in which the uptake of A is limited
to 10, R1 (A → B) has the rule `g1 or g2`, R2 (B → C) has the rule `g3`, and
the export of C is the objective.

![What flux balance analysis computes](figures/fig_fba.svg)

*What flux balance analysis computes. A flux model is a network of reactions
with fixed stoichiometry; FBA finds reaction rates that keep every internal
metabolite at steady state, respect bounds (here, uptake of A ≤ 10) and
maximise an objective, usually a biomass reaction. When several flux
patterns reach the same optimum, as with the two routes from B to C, the
solver may report any of them.*

## Is a reaction still possible?

`gpr_active(node, knocked_out)` evaluates a rule as a boolean: `and` needs
every operand, `or` needs one. A reaction without a rule is always active.

```python
>>> rule = parse_gpr("(a or b) and c")
>>> gpr_active(rule, {"a"}), gpr_active(rule, {"a", "b"}), gpr_active(rule, {"c"})
(True, False, False)
>>> gpr_active(None, {"a"})
True
```

## Single-gene knockouts

`single_gene_knockouts(model, genes=None)` knocks out each gene in turn,
inside a model context so that nothing persists, and returns the optimal
objective value.

```python
>>> m = toy_model()
>>> {g: round(v, 3) for g, v in single_gene_knockouts(m).items()}
{'g1': 10.0, 'g2': 10.0, 'g3': 0.0}
```

g1 and g2 are isozymes for R1, so neither knockout changes the flux; g3 is
the only gene for R2, so its knockout stops growth.

## E-Flux capacities

`eflux_capacity(node, levels, or_reduce="sum", missing=1.0)` turns gene
levels (for example expression) into a reaction capacity: `and` takes the
minimum of its operands (a complex is limited by its scarcest subunit) and
`or` takes their sum (isozymes add up) or, with `or_reduce="max"`, their
maximum. Genes without a level, and reactions without a rule, take
`missing`.

```python
>>> levels = {"a": 0.2, "b": 0.5, "c": 0.4}
>>> eflux_capacity(parse_gpr("(a or b) and c"), levels)
0.4
>>> eflux_capacity(parse_gpr("(a or b) and c"), levels, or_reduce="max")
0.4
>>> eflux_capacity(parse_gpr("a or b"), levels), eflux_capacity(parse_gpr("a or b"), levels, "max")
(0.7, 0.5)
>>> eflux_capacity(parse_gpr("a and d"), levels, missing=0.0)
0.0
>>> eflux_capacity(parse_gpr("a"), levels, or_reduce="maximum")
Traceback (most recent call last):
...
ValueError: or_reduce must be 'sum' or 'max', not 'maximum'
```

`or_reduce` is typed as `Literal["sum", "max"]` and checked at run time.
Summing is the usual E-Flux convention; taking the maximum treats isozymes as
alternatives rather than as additive capacity.

## E-Flux bounds

`apply_eflux_bounds(model, levels, or_reduce="sum", missing=1.0)` evaluates
every gene-associated reaction's capacity, divides by the largest capacity,
and multiplies both of the reaction's bounds by that fraction, in place. A
required minimum flux (a positive lower bound) is scaled in the same way.
Reactions without a rule keep their bounds. Use it inside `with model:` to
undo the change.

```python
>>> m = toy_model()
>>> with m:
...     caps = apply_eflux_bounds(m, {"g1": 1.0, "g2": 1.0, "g3": 0.5})
...     round(m.slim_optimize(), 3)
5.0
>>> caps
{'R1': 1.0, 'R2': 0.25}
```

R1's capacity is 1.0 + 1.0 = 2.0 and R2's is 0.5. Divided by 2.0, R2 keeps a
quarter of its upper bound of 20, which limits the export of C to 5.

## Loading a model

`load_bigg_model(cache, model_id)` loads a BiGG JSON model from the download
cache (downloading it once) as a COBRApy model.

See the [API reference](api.md#gemgo.cobra) for the full signatures.
