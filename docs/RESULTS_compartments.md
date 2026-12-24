# Compartment comparison: six models

Run on 2026-12-23 with `gemgo compartments` on the `handcheck-compartments`
branch (gemgo 939c482 plus the cell-wall mapping fix described below), for
iML1515, iMM904, Recon3D, iRP911, pomGEM and iDrosophila1, against two kinds
of gene function records:

- **ai-gene-review exports**, written on 2026-12-22 by `export-gene-functions`
  from ai-gene-review PR 9237 at cf33d611d37:
  `~/.cache/gem-reaction-alignment/aigr-export/genefunctions/<taxon>.yaml`.
  Locations come from GOA cellular component, UniProt subcellular location and
  the reviews.
- **fallback records** rebuilt on 2026-12-23 by `gemgo build-genefunctions`
  from the same download cache. Locations come from GOA cellular component
  only. The rebuilt records give the same results as those of 2026-12-22 for
  every gene the mapping fix does not touch.

Locations that a review rejects (status `REMOVED` or `OVER_ANNOTATED`) are
left out; see [Compartments](compartments.md).

GO is go-basic `releases/2026-07-26`. The `--cases` file is
`src/gemgo/data/compartment_cases.yaml`. The command, for each kind of
record:

```
$ gemgo compartments --genefunctions <dir>/83333.yaml --genefunctions <dir>/559292.yaml \
    --genefunctions <dir>/9606.yaml --genefunctions <dir>/272630.yaml \
    --genefunctions <dir>/284812.yaml --genefunctions <dir>/7227.yaml \
    --out-dir out/aigr_export --cases src/gemgo/data/compartment_cases.yaml
```

with `--out-dir out/fallback` for the fallback records. Output is in `out/aigr_export/` and
`out/fallback/` (git-ignored): `compartments_summary.yaml` and one
`<model>_compartments.yaml` per model. Every number below is copied from
those summaries. Exports come first in each cell; the fallback number is in
brackets.

**Evidence.** The experimental variant keeps only locations with an
experimental support: GO codes EXP, IDA, IPI, IMP, IGI, IEP and the
high-throughput HTP, HDA, HMP, HGI, HEP, plus their ECO equivalents (the
"... used in manual assertion" classes: ECO:0000269, 0000314, 0000353,
0000315, 0000316, 0000270, 0006056, 0007005, 0007001, 0007003, 0007007,
checked in OLS). UniProt cites ECO:0000269 for its experimentally supported
statements. COLOCALIZES_WITH locations are never used. See
[Compartments](compartments.md) for the rules.

## Changes since 2026-12-22

The hand check (below) found that pomGEM's plb4 (SPAC977.09c), annotated to
fungal-type cell wall, was unsupported in its cell envelope code `ce`. In GO,
cell wall is_a external encapsulating structure, part_of extracellular
region; it is not part of GO:0071944 cell periphery, the term `ce` mapped to.
`ce` now maps to cell periphery and GO:0005618 cell wall. The same gap was in
the bacterial periplasm code `p`: peptidoglycan-based cell wall (and its child
Gram-negative-bacterium-type cell wall) lies in the extracellular region, not
in periplasmic space, so murein enzymes modelled in the periplasm had an
absent cell-wall location. `p` now maps to periplasmic space and GO:0009274
peptidoglycan-based cell wall. No other model has a cell-wall code; their
extracellular codes already contain cell wall. What moved, all evidence,
exports (fallback in brackets):

| model | CONSISTENT | MODEL_LOC_UNSUPPORTED | ANNOT_LOC_ABSENT | NO_INFORMATIVE |
|---|---|---|---|---|
| iML1515 | 1257 → 1264 (1256 → 1263) | 4 (4) | 15 → 8 (17 → 10) | 239 (238) |
| pomGEM | 385 (378) | 62 → 61 (65 → 64) | 269 → 270 (274 → 275) | 7 (6) |

- **pomGEM**: plb4 moves from MODEL_LOCATION_UNSUPPORTED (specific, `ce`) to
  ANNOTATED_LOCATION_ABSENT: its cell-wall and extracellular locations now
  support the `ce` reactions, and its high-throughput nucleus, ER and cytosol
  locations have no model reaction. Specific MODEL_LOCATION_UNSUPPORTED genes
  go from 36 to 35. bgs4 (SPCC1840.02c) stays ANNOTATED_LOCATION_ABSENT, but
  its spore-wall location now agrees with `ce`, leaving only Golgi absent.
- **iML1515**: seven genes move from ANNOTATED_LOCATION_ABSENT to CONSISTENT
  with all evidence (mrcB, amiD, torC, lpp, torY, mtgA, slt), and lpp and slt
  also with experimental evidence. In the fallback records metN moves instead
  of lpp, and only slt with experimental evidence. No iRP911 gene moves:
  its one cell-wall gene, mgtA, is modelled only in the cytosol.
- Every other model's results are unchanged, and so are the strongest
  examples of every model.
- Each MODEL_LOCATION_UNSUPPORTED gene now also says which of its reactions
  raw GOA would have supported had a review not rejected the location
  (`supported_before_review`); see [the hand check](#hand-check).

## Changes between 2026-12-21 and 2026-12-22

The run of 2026-12-21 used exports written before ai-gene-review PR 9237's review
fixes and gemgo before #26, #27 and #52. What moved, exports, all evidence:

| model | CONSISTENT | MODEL_LOC_UNSUPPORTED | ANNOT_LOC_ABSENT | NO_INFORMATIVE |
|---|---|---|---|---|
| iML1515 | 1258 → 1257 | 4 → 4 | 18 → 15 | 235 → 239 |
| iMM904 | 354 → 394 | 62 → 67 | 439 → 402 | 39 → 41 |
| Recon3D | 831 → 896 | 303 → 325 | 704 → 614 | 22 → 25 |
| iRP911 | 444 → 445 | 11 → 11 | 3 → 2 | 449 → 449 |
| pomGEM | 379 → 385 | 61 → 62 | 277 → 269 | 6 → 7 |
| iDrosophila1 | 1055 → 1063 | 714 → 718 | 215 → 217 | 401 → 389 |

- **Rejected statements are left out** (#26, #27). A location a review marks
  `REMOVED` or `OVER_ANNOTATED` no longer counts; the exporter now gives the
  original term of a `MODIFY` the status `OVER_ANNOTATED`. Most of the moves
  from ANNOTATED_LOCATION_ABSENT to CONSISTENT (35 genes in iMM904, 71 in
  Recon3D) lose an annotated location, every one of them, so the location
  that was absent from the model is the one left out. In every case the
  dropped location has status OVER_ANNOTATED or REMOVED in the export
  (iMM904: 20 OVER_ANNOTATED, 13 REMOVED, 2 both; Recon3D: 61, 7 and 3), so
  most of the effect comes from MODIFY originals now marked OVER_ANNOTATED. Fewer genes (4 in
  iMM904, 19 in Recon3D) move from ANNOTATED_LOCATION_ABSENT to
  MODEL_LOCATION_UNSUPPORTED, when the location left out was the one that
  supported a model compartment.
- **Re-exported records.** Statuses are now keyed on term and qualifier, so a
  `colocalizes_with` row no longer inherits a `located_in` judgement; GO-CAM
  isoform activities are folded to their entry; and GO_REF:0000120 rows whose
  sources are all UniProt's own data are flagged as derived (#52 here, the
  same rule in the exporter).
- **iMM904 joins** (#31). Ten more iMM904 genes, such as YBR058C-A, now join
  their records; one gene, `UNKNOWN`, does not.
- **Fly FlyBase ids.** Exported fly records now carry FlyBase ids from
  FlyBase's own UniProt table, so entries without a UniProt FlyBase
  cross-reference join iDrosophila1. Only two more genes join this way
  (2,385 → 2,387 with records), ArgRS-m among them (below). The larger
  change in iDrosophila1 comes from 16 genes that gain an informative GOA
  location in the re-exported records and leave NO_INFORMATIVE_LOCATION;
  which exporter change adds those rows was not traced.
- **iRP911** has 910 genes, not 912, after #30 and #33 stopped reading the
  `-` placeholder and enzyme labels such as `[AU-0645` as genes.
- Fallback results change only for iMM904 (the #31 joins: CONSISTENT 359 →
  367) and iRP911 (the gene count).
- In the strongest examples, TRX1 moves down the iMM904 list and loses its
  Golgi membrane location, and pomGEM's SPAC1805.16c leaves the top ten,
  replaced by pmp20 (SPCC330.06c), given the peroxisomal hydrogen peroxide
  reductase reaction THIORDXp; with all evidence pmp20 was
  ANNOTATED_LOCATION_ABSENT before. GPD2 and the fly
  mitochondrial aminoacyl-tRNA synthetases change as described under Known
  cases.

## Categories and coverage

Coverage is the share of all model genes that have at least one informative
annotated location.

### All evidence

| model | genes | CONSISTENT | MODEL_LOC_UNSUPPORTED | ANNOT_LOC_ABSENT | NO_INFORMATIVE | coverage |
|---|---|---|---|---|---|---|
| iML1515 | 1516 | 1264 (1263) | 4 (4) | 8 (10) | 239 (238) | 84.2% (84.2%) |
| iMM904 | 905 | 394 (367) | 67 (62) | 402 (436) | 41 (39) | 95.4% (95.6%) |
| Recon3D | 1884 | 896 (832) | 325 (303) | 614 (700) | 25 (25) | 97.4% (97.4%) |
| iRP911 | 910 | 445 (442) | 11 (11) | 2 (3) | 449 (451) | 50.3% (50.1%) |
| pomGEM | 724 | 385 (378) | 61 (64) | 270 (275) | 7 (6) | 98.9% (99.0%) |
| iDrosophila1 | 2388 | 1063 (1057) | 718 (719) | 217 (216) | 389 (395) | 83.7% (83.4%) |

### Experimental evidence only

| model | genes | CONSISTENT | MODEL_LOC_UNSUPPORTED | ANNOT_LOC_ABSENT | NO_INFORMATIVE | coverage |
|---|---|---|---|---|---|---|
| iML1515 | 1516 | 1003 (973) | 3 (3) | 4 (4) | 505 (535) | 66.6% (64.6%) |
| iMM904 | 905 | 367 (308) | 107 (210) | 341 (192) | 89 (194) | 90.1% (78.5%) |
| Recon3D | 1884 | 682 (626) | 446 (459) | 333 (351) | 399 (424) | 77.5% (76.2%) |
| iRP911 | 910 | 1 (0) | 0 (0) | 0 (0) | 906 (907) | 0.1% (0.0%) |
| pomGEM | 724 | 322 (310) | 97 (103) | 191 (169) | 113 (141) | 84.3% (80.4%) |
| iDrosophila1 | 2388 | 356 (298) | 347 (321) | 46 (41) | 1638 (1727) | 31.4% (27.6%) |

All-evidence results barely differ between the exports and the fallback
records, except in iMM904 and Recon3D, where the exports have more
CONSISTENT and fewer ANNOTATED_LOCATION_ABSENT genes (see the changes below).
With experimental evidence only, the exports cover more genes, because they
add UniProt's experimentally supported locations. The change is largest for
iMM904 (coverage 90.1% against 78.5%; MODEL_LOCATION_UNSUPPORTED 107 against
210). No iRP911 gene has an experimental informative location in the fallback
records, and only one does in the exports. Only 31.4% of iDrosophila1 genes
have one.

## ANNOTATED_LOCATION_ABSENT, split by cause

Each absent annotated location gets one cause:

- **(a) compartment not in model**: nothing in the model's compartment map
  or its boundary membranes is consistent with the location (for example an
  endosome in a model without one).
- **(b) the model has the compartment, but not for this gene**, split by the
  location's evidence:
    - **low-throughput experimental**: at least one experimental code that
      is not high-throughput;
    - **non-experimental only**: computational or curator codes only (IEA,
      IBA, ISS, TAS and the like).
- **(c) high-throughput only**: the model has the compartment, and the
  location's only experimental evidence is high-throughput (HDA, HTP, HMP,
  HGI, HEP or their ECO codes).

A gene with several absent locations is counted once, under the strongest
cause in the order: (b) low-throughput, (b) non-experimental, (c), (a). Only
(b) low-throughput is a strong candidate omission.

### All evidence

| model | (a) compartment not in model | (b) in model, low-throughput experimental | (b) in model, non-experimental only | (c) in model, high-throughput only |
|---|---|---|---|---|
| iML1515 | 0 (0) | 4 (4) | 4 (6) | 0 (0) |
| iMM904 | 5 (3) | 234 (128) | 31 (123) | 132 (182) |
| Recon3D | 45 (40) | 271 (298) | 162 (215) | 136 (147) |
| iRP911 | 0 (0) | 0 (0) | 2 (3) | 0 (0) |
| pomGEM | 3 (3) | 120 (39) | 44 (74) | 103 (159) |
| iDrosophila1 | 40 (39) | 51 (50) | 121 (122) | 5 (5) |

### Experimental evidence only

| model | (a) compartment not in model | (b) in model, low-throughput experimental | (b) in model, non-experimental only | (c) in model, high-throughput only |
|---|---|---|---|---|
| iML1515 | 0 (0) | 4 (4) | 0 (0) | 0 (0) |
| iMM904 | 6 (5) | 219 (87) | 0 (0) | 116 (100) |
| Recon3D | 30 (27) | 210 (214) | 0 (0) | 93 (110) |
| iRP911 | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| pomGEM | 0 (0) | 101 (30) | 0 (0) | 90 (139) |
| iDrosophila1 | 8 (7) | 35 (31) | 0 (0) | 3 (3) |

The most frequent absent locations, all evidence, in the exports:

- **iMM904**:
    - (b) low-throughput: cytosol 70, nucleus 52, mitochondrion 43, ER 33.
    - (c) high-throughput only: ER 55, nucleus 49, fungal-type vacuole 42,
      mitochondrion 41.
    - (a) not in model: lipid droplet 21, endosome membrane 6.
- **Recon3D**:
    - (b) low-throughput: nucleus 80, ER 68, Golgi 33, nucleoplasm 32.
    - (c) high-throughput only: extracellular exosome 187, nucleus 29.
    - (a) not in model: endosome membrane 31, endosome 28.
- **pomGEM**:
    - (b) low-throughput: nucleus 79.
    - (c) high-throughput only: nucleus 70.
- **iDrosophila1**:
    - (b) low-throughput: nucleus 17, ER 11.
    - (a) not in model: V-type ATPase V0 domain 13 and V1 domain 10. These
      are complexes whose GO ancestry reaches a compartment the model lacks.

**Caveat on (b) low-throughput.** UniProt cites ECO:0000269 also for
localisations taken from large-scale studies, and ECO does not mark them as
high-throughput. Among genes in (b) low-throughput (exports, all evidence),
the only low-throughput code is UniProt's ECO:0000269 for 76 of 120 pomGEM
genes, 37 of 234 iMM904 genes, 7 of 271 Recon3D genes, 1 of 51 iDrosophila1
genes and none of 4 iML1515 genes. This is why pomGEM's (b) low-throughput rises
from 39 to 120 between the fallback records and the exports. Treat those
genes as high-throughput candidates until the cited papers are checked.

## MODEL_LOCATION_UNSUPPORTED, split by kind

- **default only**: the gene's only unsupported reactions are in the
  cytosolic code `c`, the compartment a model uses when it knows nothing
  better.
- **specific**: at least one unsupported reaction is in another compartment
  (an organelle, the periplasm, the extracellular space), a placement the
  annotation does not support.

### All evidence

| model | default only (`c`) | specific compartment | genes by unsupported compartment (exports) |
|---|---|---|---|
| iML1515 | 2 (2) | 2 (2) | p 2, c 2 |
| iMM904 | 45 (43) | 22 (19) | c 50, m 9, x 4, e 4, n 2, r 2, v 1 |
| Recon3D | 121 (115) | 204 (188) | c 137, m 77, r 74, x 34, e 14, l 9, n 7, g 6, i 2 |
| iRP911 | 9 (9) | 2 (2) | c 9, p 2 |
| pomGEM | 26 (29) | 35 (35) | c 30, m 13, n 4, lp 4, x 3, e 3, ce 2, mm 2, v 2, gm 1, vm 1, r 1 |
| iDrosophila1 | 429 (431) | 289 (288) | c 520, m 86, r 73, n 69, s 40, p 39, g 33, l 28 |

### Experimental evidence only

| model | default only (`c`) | specific compartment | genes by unsupported compartment (exports) |
|---|---|---|---|
| iML1515 | 1 (1) | 2 (2) | p 2, c 1 |
| iMM904 | 70 (172) | 37 (38) | c 87, e 15, m 9, x 4, g 4, n 2, r 2, v 1 |
| Recon3D | 244 (258) | 202 (201) | c 299, m 77, r 66, x 39, g 18, l 13, e 13, n 5, i 2 |
| iRP911 | 0 (0) | 0 (0) |  |
| pomGEM | 30 (32) | 67 (71) | c 42, m 22, n 8, e 7, v 7, x 5, lp 5, vm 4, ce 4, gm 3, g 3, mm 3, r 1 |
| iDrosophila1 | 182 (172) | 165 (149) | c 246, m 49, n 44, r 40, s 30, p 19, g 18, l 14, i 1 |

iMM904's default-only count drops from 172 (fallback) to 70 (exports) under
experimental evidence. Of the 104 genes that leave the default-only group,
98 have an experimentally supported cytosol location in the exports, most
often IDA or IMP (alone or with UniProt's ECO:0000269). Their fallback records
do not have one. The exports' experimental cytosol rows come from a newer GOA
download, UniProt or the reviews; which one was not broken down.

## Strongest examples: specific placements without support

For each model, the specific-kind MODEL_LOCATION_UNSUPPORTED genes from the
exports (all evidence), ranked by the number of low-throughput experimental
codes across the gene's informative locations, then all codes. The ranking
favours well-studied genes; it measures how much location evidence there
is, not how strongly it contradicts the model. iML1515 and iRP911 have only
two such genes each. The tables give each gene's unsupported model reactions
(compartment in brackets) and its informative annotated locations with
their evidence codes.

### iML1515

| gene | modelled in | unsupported model reactions | annotated locations (evidence) |
|---|---|---|---|
| galM (b0756) | p | GALM2pp [p] Aldose-1-epimerase | cytoplasm (ECO:0000305, IBA, IDA, IEA) |
| bfr (b3336) | p | FEROpp [p] Ferroxidase | cytoplasm (IEA); cytosol (HDA, IBA, IDA) |

### iMM904

| gene | modelled in | unsupported model reactions | annotated locations (evidence) |
|---|---|---|---|
| PSD2 (YGR170W) | g, v | PSERDv_SC [v] Phosphatidylserine decarboxylase  yeast specific  vacuolar | Golgi membrane (ECO:0000255, ECO:0000269, EXP, IEA); endosome (IDA, IEA); cytosol (ECO:0000255, ECO:0000269, EXP, IEA, IGI, RCA); endosome membrane (ECO:0000255, ECO:0000269, IDA, IEA) |
| PNC1 (YGL037C) | c, m | NNAMrm [m] Nicotinamidase  reversible  mitochondrial | nucleus (ECO:0000269, IBA, IDA, IEA); peroxisome (ECO:0000269, EXP, IDA, IEA); cytosol (ECO:0000269, EXP, IBA, IEA, IMP, RCA) |
| TRX1 (YLR043C) | c, n, x | THIORDXp [x] Hydrogen peroxide reductase  thioredoxin   peroxisomal | fungal-type vacuole (NAS); nucleus (ECO:0000269, EXP, HDA, IEA); mitochondrion (HDA); mitochondrial intermembrane space (ECO:0000269, IDA, IEA); cytosol (HDA, IBA, IDA, IPI) |
| ERG10 (YPL028W) | c, m | ACACT1m [m] Acetyl CoA C acetyltransferase  mitochondrial | nucleus (HDA); vacuole (ECO:0000255, ECO:0000269, IBA, IDA, IEA, RCA); cytosol (ECO:0000255, ECO:0000269, IBA, IDA, IEA, RCA) |
| NMA1 (YLR328W) | c, m | NMNATm [m] Nicotinamide nucleotide adenylyltransferase  mitochondrial; NNATm [m] Nicotinate nucleotide adenylyltransferase  mitochondrial | nucleus (ECO:0000269, HDA, IEA); cytosol (ECO:0000269, ECO:0000305, EXP, IBA, IDA, IEA, RCA) |
| MCR1 (YKL150W) | c, r | SQLErx [r] Squalene epoxidase  endoplasmic reticular  NAD  | mitochondrion (HDA, IBA); mitochondrial outer membrane (HDA, IDA, IEA); mitochondrial intermembrane space (ECO:0000269, EXP, IDA, IEA) |
| NPT1 (YOR209C) | c, m | NAPRTm [m] NAPRTase  mitochondrial | nucleus (ECO:0000269, IDA, IEA); cytosol (ECO:0000269, IBA, IDA, IEA, RCA) |
| TRX2 (YGR209C) | c, n, x | THIORDXp [x] Hydrogen peroxide reductase  thioredoxin   peroxisomal | Golgi membrane (ECO:0000269, IEA); fungal-type vacuole (NAS); nucleus (ECO:0000269, IEA); cytosol (IBA, IDA) |
| BNA6 (YFR047C) | c, m | NNDPRm [m] Nicotinate nucleotide diphosphorylase  carboxylating   mitochondrial | nucleus (ECO:0000269, HDA, IEA); cytosol (ECO:0000269, IBA, IEA, IMP, RCA) |
| ACS1 (YAL054C) | m, x | ACSp [x] Acetyl CoA synthetase | nucleus (IEA); mitochondrion (HDA, IEA); cytosol (ECO:0000269, IBA, IDA, IEA, RCA) |

### Recon3D

| gene | modelled in | unsupported model reactions | annotated locations (evidence) |
|---|---|---|---|
| PPT1 (5538) | x | r0308 [x] Palmitoyl-CoA hydrolase Fatty acid elongation in mitochondria EC:3.1.2.22 EC:3.1.2.2 | extracellular region (ECO:0000269, EXP, IBA, IDA, IEA, ISS); nucleus (IDA); lysosome (ECO:0000269, EXP, IBA, IDA, IEA, ISS); lysosomal membrane (ECO:0000269, EXP, IBA, IDA, IEA, IMP, ISS, TAS); endoplasmic reticulum (ECO:0000269, EXP, IEA); Golgi apparatus (ECO:0000269, EXP, IDA, IEA); cytosol (ISS); lysosomal lumen (TAS); extracellular exosome (HDA) |
| ALOX5 (240) | c, r | HMR_1077 [r] Arachidonate 5-Lipoxygenase | extracellular region (HDA, TAS); nucleus (IEA); nuclear envelope (ECO:0000269, EXP, IBA, IDA, IEA, TAS); nuclear envelope lumen (ECO:0000269, IDA, IEA); nucleoplasm (IDA); cytosol (ECO:0000269, IDA, IEA, TAS); nuclear matrix (ECO:0000269, IDA, IEA); nuclear membrane (ECO:0000269, EXP, IDA, IEA) |
| PTEN (5728) | c, g, n | HMR_6584 [g] Phosphatidylinositol-3, 4, 5-Trisphosphate 3-Phosphatase | extracellular region (ECO:0000269, EXP, IEA); nucleus (ECO:0000269, EXP, IBA, IDA, IEA); nucleoplasm (IDA, TAS); cytosol (IBA, IDA, TAS); plasma membrane (ECO:0000269, IBA, IDA, IEA); cytoplasmic side of plasma membrane (IDA); apical plasma membrane (IMP); PML body (ECO:0000269, IEA) |
| HADHB (3032) | m, x | r0698 [x] Propanoyl Coenzyme A:Acetyl Coenzyme A C-Acyltransferase Bile Acid Biosynthesis | mitochondrion (ECO:0000269, EXP, HTP, IDA, IEA, NAS); mitochondrial envelope (TAS); mitochondrial outer membrane (ECO:0000269, IDA, IEA); mitochondrial inner membrane (ECO:0000269, IDA, IEA, TAS); endoplasmic reticulum (ECO:0000269, IDA, IEA); mitochondrial fatty acid beta-oxidation multienzyme complex (IBA, IEA, IPI); mitochondrial nucleoid (IDA) |
| OGT (8473) | r | HMR_0765 [r] HMR 0765 | nucleus (ECO:0000269, ECO:0000303, EXP, IDA, IEA, NAS, TAS); nucleoplasm (IDA, TAS); mitochondrion (ECO:0000269, EXP, IEA); cytosol (EXP, IBA, IDA, IEA, IMP, ISS, TAS); plasma membrane (ECO:0000250, IDA, IEA, ISS); mitochondrial membrane (ECO:0000250, IEA, ISS); Sin3-type complex (NAS) |
| PIP5K1A (8394) | c, g | HMR_6580 [g] 1-Phosphatidylinositol-4-Phosphate 5-Kinase | nucleus (ECO:0000269, IDA, IEA); nucleoplasm (IDA); cytosol (IDA, IEA, TAS); plasma membrane (ECO:0000269, EXP, IBA, IDA, IEA, ISS, TAS); nuclear speck (ECO:0000269, IDA, IEA, TAS); ruffle membrane (IDA, IEA) |
| PDE9A (5152) | c, n | GCPNn [n] Guanosine 3',5'-cyclic phosphate 5'-nucleotidohydrolase, nucleus | endoplasmic reticulum (ECO:0000269, EXP, IEA); Golgi apparatus (ECO:0000269, EXP, IEA); cytosol (HDA, IDA, TAS); plasma membrane (IDA); ruffle membrane (ECO:0000269, IEA); sarcolemma (ECO:0000269, IDA, IEA) |
| B4GALT1 (2683) | c, g, r | HMR_0765 [r] HMR 0765 | Golgi trans cisterna (IDA); Golgi membrane (IEA, TAS); extracellular region (ECO:0000303, HDA, IEA, NAS); Golgi apparatus (IBA, IDA, IEA); plasma membrane (ECO:0000269, EXP, IEA, TAS); external side of plasma membrane (IDA); basolateral plasma membrane (IDA); brush border membrane (IDA); Golgi cisterna membrane (ECO:0000269, IEA); azurophil granule membrane (TAS); extracellular exosome (HDA) |
| ACSL5 (51703) | c, m, r, x | RE3074X [x] Long-Chain-Fatty-Acid- Coenzyme A Ligase | mitochondrion (ECO:0000269, EXP, IBA, IDA, IEA); mitochondrial outer membrane (ECO:0000250, IEA); endoplasmic reticulum (ECO:0000269, EXP, IBA, IDA, IEA); endoplasmic reticulum membrane (ECO:0000250, IEA, TAS); plasma membrane (ECO:0000269, IDA, IEA) |
| ACSL4 (2182) | c, m, r, x | RE3074X [x] Long-Chain-Fatty-Acid- Coenzyme A Ligase | mitochondrion (HTP, IEA); mitochondrial outer membrane (ECO:0000269, IDA, IEA, TAS); endoplasmic reticulum (IBA); endoplasmic reticulum membrane (ECO:0000269, EXP, IEA, TAS); lipid droplet (IBA, IDA, IEA); plasma membrane (ECO:0000269, EXP, IBA, IEA) |

### iRP911

| gene | modelled in | unsupported model reactions | annotated locations (evidence) |
|---|---|---|---|
| galM (META1_3078) | p | R-0146 [p] galactose mutarotase | cytoplasm (IEA) |
| amn (META1_0535) | p | R-0582 [p] AMP nucleosidase | cytosol (IEA) |

### pomGEM

| gene | modelled in | unsupported model reactions | annotated locations (evidence) |
|---|---|---|---|
| css1 (SPBC32F12.01c) | m, r | r_0616 [m] IPS phospholipase C; r_0617 [m] IPS phospholipase C; and 28 more | fungal-type vacuole (IDA); endoplasmic reticulum (HDA, IBA, IDA); endoplasmic reticulum membrane (ECO:0000269, EXP, IEA); plasma membrane (ECO:0000269, EXP, IEA); cell periphery (IBA, IDA) |
| its3 (SPAC19G12.14) | ce, n | r_2860 [n] PI 4-P 5-kinase (1-16:0, 2-16:1), nucleus; r_2861 [n] PI 4-P 5-kinase (1-16:1, 2-16:1), nucleus; and 6 more | plasma membrane (ECO:0000269, EXP, IBA, IDA, IEA, IMP); lateral plasma membrane (EXP, IBA, IEA, IGI, IMP) |
| lys4 (SPBC1105.02c) | m, n | r_0543 [n] homocitrate synthase | mitochondrion (ECO:0000305, IEA); mitochondrial matrix (ECO:0000269, IBA, IC, IDA, IEA, IMP) |
| SPBC13A2.03 (SPBC13A2.03) | erm, mm | r_2440 [mm] CDP-diacylglycerol synthase (1-16:0, 2-16:1), mitochondrial membrane; r_2441 [mm] CDP-diacylglycerol synthase (1-16:1, 2-16:1), mitochondrial membrane; and 4 more | endoplasmic reticulum (HDA); endoplasmic reticulum membrane (ECO:0000269, EXP, IBA, IDA, IEA) |
| SPCC417.10 (SPCC417.10) | c, e | ALLTTti [c,e] allantoate uniport | endoplasmic reticulum (ECO:0000269, HDA, IEA); Golgi apparatus (ECO:0000269, HDA, IEA) |
| ncs1 (SPAC18B11.04) | gm | r_2836 [gm] phosphatidylinositol 4-kinase (1-16:0, 2-16:1), Golgi membrane; r_2837 [gm] phosphatidylinositol 4-kinase (1-16:1, 2-16:1), Golgi membrane; and 6 more | nucleus (HDA); cytosol (HDA); plasma membrane (IDA); trans-Golgi network membrane (EXP) |
| hcs1 (SPAC4F8.14c) | c, m | HMGCOASm [m] hydroxymethylglutaryl CoA synthase | nucleus (HDA); cytosol (ECO:0000255, ECO:0000305, HDA, IBA, IEA, IMP) |
| SPAC1851.02 (SPAC1851.02) | erm, lp | r_2340 [lp] 1-acyl-sn-glycerol-3-phosphate acyltransferase (1-16:0, 2-18:1), lipid particle; r_2341 [lp] 1-acyl-sn-glycerol-3-phosphate acyltransferase (1-16:1, 2-18:1), lipid particle; and 2 more | endoplasmic reticulum (HDA, IBA); endoplasmic reticulum membrane (ECO:0000269, IBA, IC, IEA) |
| pmp20 (SPCC330.06c) | x | THIORDXp [x] hydrogen peroxide reductase (thioredoxin) | nucleus (ECO:0000269, HDA, IEA); cytosol (HDA) |
| SPBC1718.04 (SPBC1718.04) | erm, lp | r_2316 [lp] glycerol-3-phosphate acyltransferase (16:0), lipid particle; r_2317 [lp] glycerol-3-phosphate acyltransferase (16:1), lipid particle; and 6 more | endoplasmic reticulum (HDA, IBA); endoplasmic reticulum membrane (ECO:0000269, IEA) |

### iDrosophila1

| gene | modelled in | unsupported model reactions | annotated locations (evidence) |
|---|---|---|---|
| dlg1 (FBgn0001624) | c, m | HMR_4135 [m] ADP + GDP  <=> ATP + GMP | plasma membrane (ECO:0000256, ECO:0000269, EXP, HDA, IEA, IMP); basolateral plasma membrane (ECO:0000269, EXP, IEA, TAS); apicolateral plasma membrane (IDA); lateral plasma membrane (HDA, IDA); leading edge membrane (IDA); postsynaptic membrane (IDA) |
| Nmnat (FBgn0039254) | c, m, n | HMR_4267 [m] nicotinamide D-ribonucleotide + H+ + ATP  -> NAD+ + PPi | nucleus (ECO:0000269, EXP, IEA); cytosol (ECO:0000255, ECO:0000269, EXP, IBA, IDA, IEA, ISS) |
| app (FBgn0260941) | c, n | HMR_1091 [n] N-acetyl-LTE4 + CoA  <=> leukotriene E4 + acetyl-CoA | endoplasmic reticulum (IBA, IDA); endoplasmic reticulum membrane (ECO:0000269, EXP, IEA); Golgi apparatus (IBA); apical plasma membrane (ECO:0000269, EXP, IEA) |
| Hip14 (FBgn0259824) | c, n | HMR_1091 [n] N-acetyl-LTE4 + CoA  <=> leukotriene E4 + acetyl-CoA | Golgi membrane (ECO:0000269, EXP, IBA, IEA); Golgi apparatus (IDA); presynaptic membrane (ECO:0000269, EXP, IEA) |
| Uggt (FBgn0014075) | c, g, r | HMR_0925 [g] D-galactosyl-N-acylsphingosine + UDP-galactose  -> digalactosylceramide + UDP | nuclear envelope (IDA); endoplasmic reticulum (IBA, IDA); endoplasmic reticulum lumen (ECO:0000269, EXP, IEA); rough endoplasmic reticulum (IDA) |
| AP-1gamma (FBgn0030089) | c, s | HMR_0190 [c,s] lauric acid + H2O + ATP  -> lauric acid + ADP + Pi | Golgi apparatus (ECO:0000256, IEA); trans-Golgi network (IDA); AP-1 adaptor complex (IBA, IEA, IMP, IPI, NAS); recycling endosome (IDA) |
| Nurf-38 (FBgn0016687) | c, m, p, r | HMR_3975 [r] H2O + PPi  -> 2 Pi; HMR_3977 [c] H2O + PPi  -> 2 Pi; and 1 more | nucleus (ECO:0000269, IDA, IEA); mitochondrion (IBA, ISS); NURF complex (IDA, IPI, NAS, TAS) |
| GABPI (FBgn0031495) | c, n | HMR_1091 [n] N-acetyl-LTE4 + CoA  <=> leukotriene E4 + acetyl-CoA | Golgi membrane (ECO:0000256, ECO:0000269, IDA, IEA, IMP); Golgi apparatus (IBA, IDA) |
| Pis (FBgn0030670) | c, r | HMR_0613 [r] CDP-diacylglycerol-LD-PI pool + inositol  -> PI pool + CMP | Golgi apparatus (IBA); apical plasma membrane (ECO:0000269, EXP, IEA); lateral plasma membrane (ECO:0000269, EXP, IEA) |
| beta4GalNAcTA (FBgn0027538) | c, g, r | HMR_0765 [r] glucosylceramide pool + UDP-galactose  -> LacCer pool + UDP | Golgi membrane (ECO:0000269, IDA, IEA); extracellular region (ECO:0000269, EXP, IEA); Golgi apparatus (IBA) |

Reading these:

- Several look like compartment choices in the models worth checking.
  Examples are iMM904's vacuolar phosphatidylserine decarboxylase on PSD2 (annotated to
  Golgi and endosome membranes), and the mitochondrial NAD salvage copies
  (NMA1, NPT1, BNA6, PNC1) of enzymes annotated to the nucleus and cytosol.
  pomGEM puts glycerolipid acyltransferases on lipid particles while they are
  annotated to the ER membrane.
- Some are gene-rule artefacts rather than location claims:
    - iDrosophila1 gives dlg1 (a MAGUK scaffold) a mitochondrial guanylate
      kinase reaction.
    - iDrosophila1 gives a nuclear leukotriene reaction (HMR_1091) to app,
      Hip14 and GABPI.
    - Recon3D gives the generic HMR_0765 to OGT and B4GALT1.

  These should be raised as gene-rule problems, not compartment problems.

## Hand check

Forty eukaryotic genes were checked by hand: ten per eukaryotic model, a
seeded sample of the specific MODEL_LOCATION_UNSUPPORTED genes (all
evidence). Every bacterial MODEL_LOCATION_UNSUPPORTED gene was checked too,
of both kinds: 4 in iML1515 and 11 in iRP911. Each verdict rests on UniProt's
subcellular location, then the literature (PubMed records retrieved and their
titles checked) or EcoCyc, and quotes its evidence verbatim.

The sample was drawn from the run at gemgo 939c482 (exports, 2026-12-22),
before the cell-wall fix, with

```
$ gemgo handcheck-sample --results-dir out/aigr_export --out-dir docs/handcheck
```

which draws `random.Random("handcheck-<model>").sample(pool, 10)` from the
sorted pool and sorts it. The samples, and the pool of each model at 939c482
([pools.yaml](handcheck/pools.yaml)), are committed in `docs/handcheck/`;
`tests/test_handcheck.py` checks that the pools give the committed samples,
and running the command on the 939c482 output reproduces the four sample
files byte for byte. The fix takes plb4 out of pomGEM's pool (36 → 35 genes),
so a new draw from the current output would differ; the verdicts stay on the
939c482 sample.

Verdict files: [iMM904](handcheck/iMM904_verdicts.yaml),
[Recon3D](handcheck/Recon3D_verdicts.yaml),
[pomGEM](handcheck/pomGEM_verdicts.yaml),
[iDrosophila1](handcheck/iDrosophila1_verdicts.yaml),
[iML1515](handcheck/iML1515_verdicts.yaml),
[iRP911](handcheck/iRP911_verdicts.yaml). Their format is the LinkML class
`HandCheckVerdictSet` (`src/gemgo/schema/handcheck.yaml`).

### Verdicts

| verdict | meaning |
|---|---|
| `GPR_OVERASSIGNMENT` | the reaction belongs in that compartment, but another gene carries it there (often a paralog in the same rule); the rule wrongly attaches this gene to that compartmental copy |
| `MODEL_ERROR` | nothing supports the reaction in that compartment for this gene or any gene listed with it: a compartmental copy no enzyme is known to make, a catch-all rule, a wrong reaction for the gene, or a bug in the model file |
| `MODEL_ASSUMPTION` | the placement rests on an assumption the model inherited (from another organism, a template model, or an older or contested claim) that nothing in this organism confirms or refutes |
| `ANNOTATION_GAP` | the model's placement is probably right; GO lacks the location, or the comparison cannot see it |
| `UNRESOLVED` | the evidence does not settle where the reaction happens |

| model | genes checked | GPR_OVERASSIGNMENT | MODEL_ERROR | MODEL_ASSUMPTION | ANNOTATION_GAP | UNRESOLVED |
|---|---|---|---|---|---|---|
| iMM904 | 10 of 22 (sample) | 2 | 2 | 4 | 2 | 0 |
| Recon3D | 10 of 204 (sample) | 6 | 3 | 1 | 0 | 0 |
| pomGEM | 10 of 36 (sample) | 4 | 2 | 3 | 0 | 1 |
| iDrosophila1 | 10 of 289 (sample) | 4 | 4 | 1 | 0 | 1 |
| **eukaryotes** | **40** | **16** | **11** | **9** | **2** | **2** |
| iML1515 | 4 of 4 (census) | 1 | 1 | 0 | 2 | 0 |
| iRP911 | 11 of 11 (census) | 3 | 7 | 0 | 1 | 0 |
| **bacteria** | **15** | **4** | **8** | **0** | **3** | **0** |

In 36 of the 40 eukaryotic genes and 12 of the 15 bacterial ones the
disagreement comes from the model (its rules, its placements or what it
assumes), not from the annotation. pomGEM's plb4 (SPAC977.09c), one of the
two UNRESOLVED, was resolved by the cell-wall fix: its cell-wall annotation
now supports the `ce` reactions (see the changes above). Its verdict stays
UNRESOLVED as written, since where plb4 really is (secreted by similarity,
intracellular in the ORFeome) is still open.

### Patterns

- **Family-wide OR rules attach one gene to every compartmental copy.** The
  localised paralog is often in the same rule: LIPA for CEL's lysosomal
  copy, H6PD for G6PD's ER copy, GPX3 for GPX1's extracellular copy
  (Recon3D). In pomGEM, cytoplasmic vas2 carries the mitochondrial
  valyl-tRNA synthetase reaction that belongs to vas1, and the ER CDP-DAG
  synthase carries the mitochondrial copy that belongs to tam41. In iML1515,
  bacterioferritin carries the periplasmic ferroxidase of CueO.
- **Catch-all rules.** The fly N-acetyl-leukotriene E4 deacetylation
  reactions HMR_1088 and HMR_1091 are on about 40 acyltransferases and
  account for 27 of the 289 genes in iDrosophila1's pool. Recon3D's OGT is on
  a 53-gene rule (HMR_0765, lactosylceramide synthesis) and RDH14 on a
  27-gene one (HMR_9804). iRP911's intracellular PHB depolymerase R-0026
  lists three extracellular-type esterases beside the two PhaZ-family
  intracellular depolymerases.
- **Localisations inherited from another organism or an older claim.**
  pomGEM's peroxisomal transaminases, nuclear homocitrate synthase and
  lipid-particle sterol ester hydrolase come from S. cerevisiae, and
  iDrosophila1's rules and compartments from Human-GEM. iMM904's peroxisomal
  AHP1 and TRX1 rest on PMID:9988687, and Recon3D's mitochondrial CAT on
  PMID:1657986.
- **Periplasm and cytoplasm swapped in bacteria.** Both bacterial models put
  galactose mutarotase (galM) in the periplasm, and iRP911 AMP nucleosidase,
  all soluble cytoplasmic enzymes; iRP911 puts the AmpD step of
  peptidoglycan recycling on a periplasmic AmiC-type amidase. iRP911 writes
  its electron carriers (cytochrome c, amicyanin) without a compartment, so
  the periplasmic amicyanin oxidation R-1025 reads as cytosolic, which makes
  four mau genes unsupported in `c`.
- **Bacterial annotation gaps are thin annotations.** No iRP911 gene has an
  experimental location. The three ANNOTATION_GAP genes have a single weak
  or wrong GO location: btuE a 1986 osmotic-shock periplasm, bisC an IBA
  periplasm, and cls an ARBA-predicted "Secreted" for a membrane cardiolipin
  synthase.
- **"Unsupported" can mean "rejected by an ai-gene-review review".** ARO3,
  RNR1 and AHP1 in iMM904, and CAT in Recon3D, have the model's compartment
  in raw GOA, but a review removed it or marked it over-annotated; all four
  are MODEL_ASSUMPTION. Across the whole MODEL_LOCATION_UNSUPPORTED set
  (exports, all evidence), the genes with an unsupported reaction that raw
  GOA supports (GOA supports only, whatever a review said; the summary's
  `model_location_unsupported_rejected_by_review`):

| model | MODEL_LOC_UNSUPPORTED | rejected by review: default only | specific | total | in the hand-check sample |
|---|---|---|---|---|---|
| iML1515 | 4 | 0 | 0 | 0 | 0 of 4 |
| iMM904 | 67 | 2 | 3 | 5 | 3 of 10 |
| Recon3D | 325 | 7 | 18 | 25 | 1 of 10 |
| iRP911 | 11 | 0 | 0 | 0 | 0 of 11 |
| pomGEM | 61 | 1 | 1 | 2 | 0 of 10 |
| iDrosophila1 | 718 | 2 | 5 | 7 | 0 of 10 |

  With experimental evidence only the counts are 2 (iMM904), 6 (Recon3D) and
  0 elsewhere. The fallback records have no review statuses, so their counts
  are 0. Rejection by review explains few disagreements overall (39 of
  1,186), but a third of the iMM904 sample.

## Known cases

| model | gene | modelled in | exports, all / experimental | fallback, all / experimental |
|---|---|---|---|---|
| iMM904 | GPD2 | m | ANNOTATED_LOCATION_ABSENT / CONSISTENT | same |
| iMM904 | POS5 | c, m | MODEL_LOCATION_UNSUPPORTED (NADK) / MODEL_LOCATION_UNSUPPORTED | same |
| pomGEM | arg3 | c | MODEL_LOCATION_UNSUPPORTED (OCBT) / same | same |
| pomGEM | arg4 | c | MODEL_LOCATION_UNSUPPORTED (CBPS) / same | same |
| pomGEM | arg5 | c | MODEL_LOCATION_UNSUPPORTED (CBPS) / same | same |
| iDrosophila1 | 14 mitochondrial aaRS (`*RS-m`) | c | all 14 MODEL_LOCATION_UNSUPPORTED / 3 MODEL_LOCATION_UNSUPPORTED, 11 NO_INFORMATIVE_LOCATION | all 14 / 1 MODEL_LOCATION_UNSUPPORTED, 13 NO_INFORMATIVE_LOCATION |

- **GPD2** is modelled only in the mitochondrion. Its cytosol location
  rests on IBA, IEA, RCA and TAS, in the exports as in the fallback records,
  so it is ANNOTATED_LOCATION_ABSENT with all evidence (cause (b)
  non-experimental) and CONSISTENT on the mitochondrion (HDA, IDA) with
  experimental evidence only. The earlier exports also showed IMP on the
  cytosol. Neither GOA nor the review has an IMP cytosol row for GPD2; the IMP
  code most likely came from the review's core function, whose supporting
  rows include IMP annotations to other terms. Current exports give the
  core-function location no evidence code of its own.
- **POS5** is the mitochondrial NADH kinase. It is annotated to the
  mitochondrial matrix (EXP, IDA, ECO:0000269 in the exports) and the
  mitochondrion (HDA). The model also gives it the cytosolic NAD kinase
  reaction NADK, which nothing supports.
- **arg3** (ornithine carbamoyltransferase, model reaction OCBT) and **arg4**
  and **arg5** (carbamoyl-phosphate synthase, CBPS) are modelled in the
  cytosol and annotated to the mitochondrion with experimental evidence: arg3
  IDA, plus IMP and ECO:0000269 for the matrix in the exports; arg4 EXP and
  HDA, with ECO:0000269 in the exports; arg5 EXP, with ECO:0000269 in the
  exports. In all three, the mitochondrial location is absent from the
  model with cause (b) low-throughput.
- **Mitochondrial aminoacyl-tRNA synthetases in iDrosophila1.** All 14 in the
  model are cytosolic and annotated to the mitochondrion.
    - In the exports, SerRS-m and PheRS-m have experimental (IMP)
      mitochondrial matrix locations, and ArgRS-m has an IDA mitochondrion
      location; the other 11 have no experimental location.
    - In the fallback records, only ArgRS-m has one (IDA, mitochondrion).
    - ArgRS-m's row is on UniProt entry A0A0B4KFA0, whose UniProt record has
      no FlyBase cross-reference. The exports now add FBgn0037526 from
      FlyBase's own UniProt table (FB2026_04), as the fallback builder does,
      so iDrosophila1's `FlyBase:` key reaches it.
