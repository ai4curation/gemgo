# Dietary requirements

`gemgo requirements` checks whether a model needs the nutrients the organism
is known to need, and only those. It drops each component of a defined diet
in turn, asks whether the model can still grow, and compares the calls with
the literature. Only iDrosophila1 is set up so far, on the holidic medium for
*Drosophila melanogaster*.

```bash
gemgo requirements --model iDrosophila1 --out-dir out/requirements
```

This is a consistency check of the model, not phenotype validation: fly
mutant phenotypes are mostly developmental and a whole-body flux model
cannot predict them.

## What it does

1. Loads iDrosophila1 and sets biomass formation as the objective. The
   published file's objective minimises biomass.
2. Reads the diet sheet the iDrosophila1 authors published with the model
   (`Holidic_diet.xlsx`, after Schönborn et al. 2019), which matches each
   diet component to a model metabolite. All other uptakes are closed.
   Water, oxygen and ions are taken up without limit, every other component
   up to 1. Uptake is the direction of an exchange that produces its
   metabolite, because this model writes exchanges as `<=> metabolite`.
3. Drops each component in turn and calls it `lethal` (growth below 1% of
   the full diet), `reduced` (below 95%) or `normal`.
4. Scores the calls against `src/gemgo/data/requirements/<model>.yaml`,
   which says, with quoted evidence, whether each component is required.
   Only components with evidence are scored.
5. Does this in three stages: the published model on the diet as its
   authors set it up; the published model on the diet without the four
   vitamins they added; and the model after its biomass corrections, on the
   diet without those vitamins.

## Result for iDrosophila1

| Stage | Growth | Agree | Disagree |
|---|---|---|---|
| Published, with the authors' added vitamins | 2.46 | 20 | 4 |
| Published, holidic medium only | 0 | | |
| Cofactor pool corrected, holidic medium only | 2.46 | 24 | 0 |

The model requires exactly the ten essential amino acids, and cholesterol.
The four disagreements are vitamins A and E (two forms) and B12. The
biomass reaction's cofactor pool, carried over from the human model,
requires them, so the model cannot grow on the holidic medium. That medium
contains none of them, yet flies have been reared on it for eleven
generations (Piper et al. 2014). The authors added them to the diet instead.
The same pool omits thiamine diphosphate and pyridoxal phosphate, so
thiamine and pyridoxine are not required either. The correction
`fly_cofactor_pool` removes the three vitamins from the pool and adds the
two cofactors. The corrected model then grows on the medium as published,
and requires thiamine and pyridoxine as well. Those two are not scored,
because the evidence on hand covers the vitamin mixture as a whole, not each
vitamin.

## Requirements as data

The file names the diet sheet and the requirements, each a group of diet
components with `required: true` or `false` and quoted evidence. It also
lists `biomass_corrections`, each removing and adding metabolites of a
biomass sub-reaction, with its rationale and evidence. Files are validated
against the LinkML schema `src/gemgo/schema/requirements.yaml`.
