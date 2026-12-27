# Reaction matching

For every gene in a model's gene rules, `gemgo align` compares the reactions
the model gives the gene with the Rhea reactions an annotation source names
for it. This page explains how one model reaction is matched against those
Rhea reactions, how complexes are handled, and how the results add up to a
gene category. The examples are from *E. coli* iML1515 against UniProt (the
`uniprot` source), as in the [tutorial](tutorial.md).

![Matching model reactions with annotations](figures/fig_matching.svg)

*Matching model reactions with annotations. **a**, Annotation sources become
a set of Rhea reactions for the gene (green); the model's reactions become
compound signatures (blue). Each model reaction is matched at the first
level that succeeds, and the gene's category follows from which of its
reactions matched ([gene categories](#gene-categories)). **b**, Step 3 for
E. coli cdsA. The model's reaction has the specific 16:0 lipids, the Rhea
reaction the generic phosphatidate and CDP-diacylglycerol. CTP and
diphosphate are the same compounds, and each lipid reaches the Rhea compound
through ChEBI is_a, so the reactions match at the class level.*

## The ladder

Each model reaction is matched at the first of these levels that succeeds.
The first six count as a match.

| level | meaning |
|---|---|
| `RHEA` | the model reaction's Rhea cross-reference is the annotated reaction, or its parent or child in Rhea's is_a hierarchy |
| `MNXR` | the model reaction and the annotated reaction map to the same MetaNetX reaction |
| `CHEMICAL` | the same compounds on each side, up to protonation state, tautomer and stereo or anomer variant, ignoring H+, water, compartments, stoichiometric coefficients and direction; transported compounds must agree too |
| `CHEMICAL_CLASS` | as CHEMICAL, but some compounds pair only through a ChEBI class |
| `CHEMICAL_LOOSE` | some compounds pair only by neutral formula (ring and open-chain sugars) or as unresolved generics on both sides, provided the match is anchored |
| `PARTICIPANTS` | no annotated Rhea reaction matches, but the model reaction has every chemical the source states for one of the gene's activities (the `gocam` source only; see [stated participants](#stated-participants-go-cam)) |
| `CHEMICAL_PARTIAL` | at least half of the non-currency compounds shared (Jaccard index of 0.5 or more) |
| `EC` | no reaction-level match, but a full four-part EC number is shared |
| `NONE` | nothing matches |

A ninth value, `UNMAPPED`, replaces `NONE` or `CHEMICAL_PARTIAL` when the
model reaction cannot be compared at all: one of its compounds has neither a
MetaNetX match nor a formula, and it has no Rhea or MetaNetX cross-reference.

**RHEA.** thrC's only model reaction, THRS (threonine synthase), carries the
cross-reference RHEA:10840, which is also UniProt's reaction for thrC:

```yaml
b0004:
  symbol: thrC
  ...
  sources:
    uniprot:
      category: AGREE
      model_reaction_levels:
        RHEA: 1
      matched_reactions:
        THRS: RHEA RHEA:10840
      annotated_reactions:
        ON_GENE: 1
```

**CHEMICAL_CLASS.** cdsA (CDP-diacylglycerol synthase) has seven reactions in
iML1515, one per acyl chain: DASYN160 for palmitoyl (16:0), DASYN180 for
stearoyl (18:0), and so on. UniProt gives cdsA the single generic reaction
RHEA:16229, written with "a 1,2-diacyl-sn-glycero-3-phosphate". The model's
phosphatidate 16:0 is a ChEBI subclass of that generic compound, so DASYN160
pairs with RHEA:16229 through the class:

```yaml
b0175:
  symbol: cdsA
  ...
  sources:
    uniprot:
      category: MODEL_EXTRA
      model_reaction_levels:
        CHEMICAL_CLASS: 3
        EC: 4
      matched_reactions:
        DASYN160: CHEMICAL_CLASS RHEA:16229
        DASYN140: CHEMICAL_CLASS RHEA:16229
        DASYN180: CHEMICAL_CLASS RHEA:16229
      unsupported_model_reactions:
      - id: DASYN161
        name: CDP-diacylglycerol synthetase (n-C16:1)
        rule: b0175
        level: EC
        nearest_rhea: 2.7.7.41
      ...
```

The unsaturated variants (16:1, 18:1, 14:1) and the 12:0 variant do not
pair with the generic compound, but share EC 2.7.7.41, so they stop at
`EC`. Four unsupported reactions make cdsA MODEL_EXTRA.

## Compound relations

Chemistry-level matching compares compounds after mapping both sides to
MetaNetX 4.5 compounds and ChEBI. Two compounds relate as the strongest of:

| relation | meaning |
|---|---|
| `SAME` | the same MetaNetX compound |
| `ISOMER` | MetaNetX stereo or anomer variants (`chem_isom`), or ChEBI conjugate acid/base or tautomer forms |
| `CLASS` | one is a ChEBI subclass of the other (a specific lipid and the generic Rhea compound) |
| `FORMULA` | the same formula after adjusting hydrogens to charge zero (ring and open-chain forms, polymer representations) |
| `UNRESOLVED` | neither compound has a formula or a ChEBI link (generic proteins and polymers) |

H+ and water are ignored. ATP, ADP, AMP, diphosphate, phosphate, NAD(P)(H),
CO2, CoA, O2, NH4+, H2O2 and hydrogencarbonate are currency compounds: they
take part in pairing but do not count towards the partial-overlap score or
as an anchor for a loose match.

A match is `CHEMICAL` when every pairing is SAME or ISOMER,
`CHEMICAL_CLASS` when some need CLASS, and `CHEMICAL_LOOSE` when some need
FORMULA or UNRESOLVED and the match is anchored: at least one non-currency
compound pairs as SAME, ISOMER or CLASS, or the two sides of the model
reaction differ in formula (so that an isomerase A = B cannot match any
C = D).

FORMULA is meant for two forms of one compound. It is therefore not used when
the model has Rhea's compound as well, as another compound. iML1515 has
glucose 6-phosphate and mannose 6-phosphate, so its phosphoglucose isomerase
does not match mannose 6-phosphate isomerase, although the two reactions share
fructose 6-phosphate and all three formulas are the same. This needs a ChEBI
id for the model's own compound.

Some models carry two forms of one compound that MetaNetX does not link:
pomGEM has both the open-chain (keto) and the furanose form of fructose
6-phosphate, and iDrosophila1 has the open-chain and a ring form of L-sorbose.
Those forms are listed in `data/same_compound.yaml` and are not told apart, so
pomGEM's glucose-6-phosphate isomerase, transaldolase and transketolase keep
their Rhea match, and so does iDrosophila1's L-iditol 2-dehydrogenase. Add a
group there only with evidence that the ids are one compound.

## Stated participants (GO-CAM)

A GO-CAM activity often carries a broad molecular function term, such as a
transferase or a transporter of some class, while its has_input and
has_output name the actual chemicals. GeneFunctionSet records keep them as
the activity's `participants`, and the `gocam` source compares them with
model reactions as well as the Rhea reactions of the activity's GO term.
No other source uses them, so the other sources' results do not change.

The participants become a reaction signature like a Rhea reaction's
(`Reference.participant_signature`): each ChEBI id is mapped to a MetaNetX
compound as Rhea's are, inputs go on one side and outputs on the other, a
chemical that is both an input and an output is transported, and H+ and
water are dropped. A model reaction has the participants
(`Reference.participant_match`) when:

- every participant pairs one to one with a compound on the matching side of
  the model reaction, in either direction, transported ones with transported
  ones ([one-to-one pairing](#one-to-one-side-pairing), with the model side
  allowed to have more compounds than are stated);
- every pairing is `SAME`, `ISOMER` or `CLASS`: formula and unresolved
  pairings are too weak for a partial list;
- the participants are usable: all of them map to MetaNetX, and they name a
  non-currency compound on each side, or a non-currency compound that is
  transported. Inputs only, outputs only, or a side with only currency
  compounds ("ATP -> ADP") are not used, so a single shared currency
  compound can never make a match. A transporter of a currency compound
  (CoA, phosphate) is not used either.

The level comes after the Rhea levels: a model reaction that matches one of
the activity's Rhea reactions keeps that level, and `PARTICIPANTS` only
records matches that the Rhea reactions miss, typically because the Rhea
reaction cannot be compared (aminoacyl-tRNA synthetases, whose Rhea reactions
have a tRNA) or differs from the model's in a cofactor. Each usable set of
participants also counts as an annotated reaction, written as an equation of
ChEBI ids, and is `ON_GENE`, `IN_MODEL_OTHER_GENES` or `NOT_IN_MODEL` like a
Rhea reaction. An activity with both a Rhea reaction and participants
therefore counts twice among the annotated reactions.

pomGEM's methylenetetrahydrofolate reductase met11 (SPAC343.10) is an
example. Its GO-CAM activity has the term GO:0004489
(methylenetetrahydrofolate reductase [NAD(P)H] activity) and no Rhea
reaction, and states 5,10-methylenetetrahydrofolate as input and
5-methyltetrahydrofolate as output. pomGEM's MTHFR3 has both, so met11 agrees:

```yaml
SPAC343.10:
  symbol: met11
  ...
  sources:
    gocam:
      category: AGREE
      model_reaction_levels:
        PARTICIPANTS: 1
      matched_reactions:
        MTHFR3: PARTICIPANTS CHEBI:15636 -> CHEBI:18608
      annotated_reactions:
        ON_GENE: 1
```

## One-to-one side pairing

The two sides of a reaction must pair compound for compound
(`gemgo.chem.pair_sides`). Stoichiometric coefficients are not kept, so
compounds on one side that are forms of each other, or both forms of one
compound on the other side, are first grouped. The groups must then pair one
to one, preferring the strongest relations. Two different specific compounds
can therefore never both pair with one generic compound.

The trehalase case shows why the grouping is needed. iML1515 writes TREH as
"trehalose + H2O → 2 D-glucose". Rhea writes RHEA:32675 as alpha,alpha-trehalose
+ H2O = alpha-D-glucose + beta-D-glucose. Grouping the two glucose anomers
against the model's one glucose makes the sides pair, and treF matches at
the `CHEMICAL` level:

```yaml
b3519:
  symbol: treF
  ...
  sources:
    uniprot:
      category: AGREE
      model_reaction_levels:
        CHEMICAL: 1
      matched_reactions:
        TREH: CHEMICAL RHEA:32675
```

The doctests of `pair_sides` show the rules on toy compounds:

```python
>>> def rel(a, b):
...     if a == b:
...         return "SAME"
...     if a == "glc" and b in ("a-glc", "b-glc") or b == "glc" and a in ("a-glc", "b-glc"):
...         return "ISOMER"
...     return "CLASS" if b == "lipid" else None
>>> sorted(pair_sides({"A", "PA16"}, {"A", "lipid"}, rel))
['CLASS', 'SAME']
>>> pair_sides({"PA16", "PA18"}, {"lipid"}, rel) is None
True
>>> sorted(pair_sides({"glc"}, {"a-glc", "b-glc"}, rel))
['ISOMER']
```

## Complexes

Under an `and` rule a model gives every subunit the complex's reaction, while
annotation sources often describe each subunit's own step. An unmatched model
reaction under an `and` rule is explained by the complex in one of two ways:

- **partner match**: a partner subunit's annotation matches the reaction
  (`explained_by_complex_partner` in the per-gene output);
- **partial reactions**: the gene's and its partners' annotated reactions
  together contain every non-currency compound of the lumped reaction, and
  the gene's own reactions share at least one of them. Partial reactions
  must be of the same kind as the lumped one (transport or not, apart from
  ATP hydrolysis), so that rbsD's pyranase cannot explain the ribose ABC
  transporter (`explained_as_complex_partial_reactions`).

The 2-oxoglutarate dehydrogenase complex is the textbook case. iML1515 models
it as one reaction, AKGDH (2-oxoglutarate + CoA + NAD+ → succinyl-CoA + CO2 +
NADH), under the rule `b0727 and b0116 and b0726` (sucB, lpdA, sucA).
UniProt describes the steps: sucA (E1) has RHEA:12188, the decarboxylation
of 2-oxoglutarate onto the lipoyl arm; sucB (E2) has RHEA:15213, the
transfer of the succinyl group to CoA; lpdA (E3) has RHEA:15045, the
NAD+-dependent reoxidation of the arm. Together the subunits' reactions
contain every compound of AKGDH, and sucA's own reaction shares
2-oxoglutarate with it, so sucA agrees although its own reaction is not
AKGDH:

```yaml
b0726:
  symbol: sucA
  ...
  sources:
    uniprot:
      category: AGREE
      model_reaction_levels:
        EC: 1
      explained_as_complex_partial_reactions:
      - AKGDH
      annotated_reactions:
        NOT_IN_MODEL: 1
```

## Gene categories

For each source, a gene with at least one annotated reaction gets one
category. An annotated reaction is `ON_GENE` if one of the gene's model
reactions matches it, `IN_MODEL_OTHER_GENES` if the model has it under other
genes only, and `NOT_IN_MODEL` otherwise.

| category | meaning |
|---|---|
| `AGREE` | every model reaction is supported, and no annotated reaction is in the model under other genes only |
| `AGREE_WHERE_COMPARABLE` | as AGREE, but some model reactions are UNMAPPED |
| `MODEL_EXTRA` | some model reactions are unsupported |
| `ANNOTATION_ON_OTHER_GENES` | an annotated reaction is in the model under other genes only (a candidate gene-rule error) |
| `PARTIAL_OVERLAP` | both of the above |
| `EC_ONLY` | no reaction in common, but an EC number agrees (also when the reaction's level is `CHEMICAL_PARTIAL`, which comes before `EC` in the ladder) |
| `DISJOINT` | nothing in common |
| `UNCOMPARABLE` | nothing in common, and nothing can be compared |
| `NO_ANNOTATED_REACTION` | the source names no Rhea reaction for the gene |

A model reaction is supported if it matches, or is explained by a complex
partner or as partial reactions. Annotated reactions absent from the model
are counted but do not set the category: they are outside the model's scope
rather than contradicting it.

![Gene categories in the four default models](figures/fig_alignment.svg)

*Reaction-level agreement between model gene assignments and UniProt
catalytic activities, from the regression fixture
(`tests/fixtures/summary.yaml`; see [reproducibility](reproducibility.md)).
**a**, Genes in each model with at least one Rhea reaction in their UniProt
annotation, by category; `AGREE_WHERE_COMPARABLE` is counted with `AGREE`.
Numbers in segments are gene counts. **b**, Genes classified by EC number
alone, and the share of each class that agrees when reactions are compared,
among genes that can be compared. Grey, genes whose EC numbers agree; blue,
the EC disagreement classes.*

yqhD shows a DISJOINT gene. iML1515 gives it three NADP-dependent aldehyde
reactions; UniProt gives it four NADP+-dependent alcohol to aldehyde
reactions, none of which matches, and one of which (RHEA:15937) the model has under other genes:

```yaml
b3011:
  symbol: yqhD
  ...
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
      ...
      annotated_reactions:
        IN_MODEL_OTHER_GENES: 1
        NOT_IN_MODEL: 3
      annotated_reactions_on_other_genes:
      - RHEA:15937
      annotated_reactions_not_in_model:
      - RHEA:12168
      - RHEA:64708
      - RHEA:64712
```

DISJOINT is a review queue, not a list of errors: in a hand check of 42
DISJOINT genes in ai-gene-review, about a quarter were real discrepancies and
the rest representation differences (lumped reactions, protein carriers,
electron donors, revised chemistry) or compounds that could not be matched.

### UNCOMPARABLE and its two routes

A gene with nothing in common with its annotation is UNCOMPARABLE, not
DISJOINT, when the comparison could not have succeeded:

- **from the annotation side**: none of the gene's annotated Rhea reactions
  has a MetaNetX reaction or an equation whose compounds all map. These are
  Rhea reactions with protein participants or without a MetaNetX equation:
  respiratory complexes, ATP synthase, ABC transporters, the PTS. In
  iML1515, 75 genes are UNCOMPARABLE against UniProt, among them
  atpA (b3734), whose annotated reaction is the ATP synthase reaction
  RHEA:57720:

    ```yaml
    b3734:
      category: UNCOMPARABLE
      model_reaction_levels:
        NONE: 1
      unsupported_model_reactions:
      - id: ATPS4rpp
        name: ATP synthase (four protons for one ATP) (periplasm)
        ...
      annotated_reactions:
        NOT_IN_MODEL: 1
    ```

- **from the model side**: every unmatched model reaction is UNMAPPED. This
  cannot happen in iML1515, whose 2,266 gene-associated reactions all have
  every compound mapped; iRP911 has 20 reactions that do not, and 3 genes
  that are UNCOMPARABLE this way, for example thiG (META1_0428):

    ```yaml
    META1_0428:
      symbol: thiG
      uniprot:
        category: UNCOMPARABLE
        model_reaction_levels:
          UNMAPPED: 1
        annotated_reactions:
          NOT_IN_MODEL: 1
    ```
