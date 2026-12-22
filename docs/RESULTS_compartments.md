# Compartment comparison: six models

Run on 2026-12-21 with `gemgo compartments` for iML1515, iMM904, Recon3D,
iRP911, pomGEM and iDrosophila1, against two kinds of gene function records:

- **ai-gene-review exports** (schema 0.2, RHEA-COMP ids removed, location
  qualifiers set): `~/.cache/gem-reaction-alignment/aigr-export/genefunctions/<taxon>.yaml`.
  Locations come from GOA cellular component, UniProt subcellular location and
  the reviews.
- **fallback records** built by `gemgo build-genefunctions` under schema 0.2.
  Locations come from GOA cellular component only.

GO is go-basic `releases/2026-07-26`. Output is in `out/aigr_export/` and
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

## Categories and coverage

Coverage is the share of all model genes that have at least one informative
annotated location.

### All evidence

| model | genes | CONSISTENT | MODEL_LOC_UNSUPPORTED | ANNOT_LOC_ABSENT | NO_INFORMATIVE | coverage |
|---|---|---|---|---|---|---|
| iML1515 | 1516 | 1258 (1256) | 4 (4) | 18 (17) | 235 (238) | 84.4% (84.2%) |
| iMM904 | 905 | 354 (359) | 62 (62) | 439 (434) | 39 (39) | 94.5% (94.5%) |
| Recon3D | 1884 | 831 (832) | 303 (303) | 704 (700) | 22 (25) | 97.6% (97.4%) |
| iRP911 | 912 | 444 (442) | 11 (11) | 3 (3) | 449 (451) | 50.2% (50.0%) |
| pomGEM | 724 | 379 (378) | 61 (65) | 277 (274) | 6 (6) | 99.0% (99.0%) |
| iDrosophila1 | 2388 | 1055 (1057) | 714 (719) | 215 (216) | 401 (395) | 83.1% (83.4%) |

### Experimental evidence only

| model | genes | CONSISTENT | MODEL_LOC_UNSUPPORTED | ANNOT_LOC_ABSENT | NO_INFORMATIVE | coverage |
|---|---|---|---|---|---|---|
| iML1515 | 1516 | 1003 (972) | 3 (3) | 6 (5) | 503 (535) | 66.8% (64.6%) |
| iMM904 | 905 | 346 (300) | 102 (208) | 361 (192) | 85 (194) | 89.4% (77.3%) |
| Recon3D | 1884 | 647 (626) | 451 (459) | 374 (351) | 388 (424) | 78.1% (76.2%) |
| iRP911 | 912 | 1 (0) | 0 (0) | 0 (0) | 906 (907) | 0.1% (0.0%) |
| pomGEM | 724 | 320 (310) | 99 (103) | 193 (169) | 111 (141) | 84.5% (80.4%) |
| iDrosophila1 | 2388 | 339 (298) | 318 (321) | 42 (41) | 1686 (1727) | 29.3% (27.6%) |

All-evidence results barely differ between the exports and the fallback
records. With experimental evidence only, the exports cover more genes,
because they add UniProt's experimentally supported locations. The change is
largest for iMM904 (coverage 89.4% against 77.3%; MODEL_LOCATION_UNSUPPORTED
102 against 208). No iRP911 gene has an experimental informative location in
the fallback records, and only one does in the exports. Only 29.3% of
iDrosophila1 genes have one.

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
| iML1515 | 0 (0) | 6 (5) | 12 (12) | 0 (0) |
| iMM904 | 3 (3) | 242 (128) | 51 (123) | 143 (180) |
| Recon3D | 40 (40) | 311 (298) | 206 (215) | 147 (147) |
| iRP911 | 0 (0) | 0 (0) | 3 (3) | 0 (0) |
| pomGEM | 3 (3) | 123 (39) | 48 (74) | 103 (158) |
| iDrosophila1 | 39 (39) | 48 (50) | 122 (122) | 6 (5) |

### Experimental evidence only

| model | (a) compartment not in model | (b) in model, low-throughput experimental | (b) in model, non-experimental only | (c) in model, high-throughput only |
|---|---|---|---|---|
| iML1515 | 0 (0) | 6 (5) | 0 (0) | 0 (0) |
| iMM904 | 4 (5) | 225 (87) | 0 (0) | 132 (100) |
| Recon3D | 27 (27) | 233 (214) | 0 (0) | 114 (110) |
| iRP911 | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| pomGEM | 0 (0) | 102 (30) | 0 (0) | 91 (139) |
| iDrosophila1 | 7 (7) | 32 (31) | 0 (0) | 3 (3) |

The most frequent absent locations, all evidence, in the exports:

- **iMM904**:
    - (b) low-throughput: cytosol 73, nucleus 55, mitochondrion 45, ER 34.
    - (c) high-throughput only: mitochondrion 56, ER 54, nucleus 52,
      fungal-type vacuole 45.
    - (a) not in model: lipid droplet 23, endosome membrane 6.
- **Recon3D**:
    - (b) low-throughput: nucleus 91, ER 78, nucleoplasm 44, Golgi 37.
    - (c) high-throughput only: extracellular exosome 212, nucleus 48.
    - (a) not in model: endosome membrane 32, endosome 30.
- **pomGEM**:
    - (b) low-throughput: nucleus 81.
    - (c) high-throughput only: nucleus 70.
- **iDrosophila1**:
    - (b) low-throughput: nucleus 16, ER 10.
    - (a) not in model: V-type ATPase V0 domain 13 and V1 domain 10. These
      are complexes whose GO ancestry reaches a compartment the model lacks.

**Caveat on (b) low-throughput.** UniProt cites ECO:0000269 also for
localisations taken from large-scale studies, and ECO does not mark them as
high-throughput. Among genes in (b) low-throughput (exports, all evidence),
the only low-throughput code is UniProt's ECO:0000269 for 79 of 123 pomGEM
genes, 38 of 242 iMM904 genes, 9 of 311 Recon3D genes, 1 of 48 iDrosophila1
genes and 1 of 6 iML1515 genes. This is why pomGEM's (b) low-throughput rises
from 39 to 123 between the fallback records and the exports. Treat those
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
| iMM904 | 43 (43) | 19 (19) | c 48, m 8, e 4, x 3, r 2, v 1, n 1 |
| Recon3D | 114 (115) | 189 (188) | c 128, r 70, m 68, x 30, e 14, l 9, n 7, g 6, i 1 |
| iRP911 | 9 (9) | 2 (2) | c 9, p 2 |
| pomGEM | 26 (29) | 35 (36) | c 30, m 13, n 4, lp 4, ce 3, e 3, x 2, mm 2, v 2, gm 1, vm 1, r 1 |
| iDrosophila1 | 425 (431) | 289 (288) | c 521, m 85, r 71, n 69, s 43, p 37, g 32, l 27 |

### Experimental evidence only

| model | default only (`c`) | specific compartment | genes by unsupported compartment (exports) |
|---|---|---|---|
| iML1515 | 1 (1) | 2 (2) | p 2, c 1 |
| iMM904 | 68 (171) | 34 (37) | c 84, e 14, m 8, x 4, g 4, r 2, v 1, n 1 |
| Recon3D | 249 (258) | 202 (201) | c 303, m 76, r 67, x 38, g 18, l 15, e 11, n 5, i 2 |
| iRP911 | 0 (0) | 0 (0) |  |
| pomGEM | 30 (32) | 69 (71) | c 42, m 24, n 8, e 7, v 7, x 5, lp 5, vm 4, ce 4, gm 3, g 3, mm 3, r 1 |
| iDrosophila1 | 169 (172) | 149 (149) | c 227, m 41, n 39, r 36, s 28, p 18, g 16, l 13, i 1 |

iMM904's default-only count drops from 171 (fallback) to 68 (exports) under
experimental evidence. For the 105 genes that leave the default-only group,
the exports carry an experimentally supported cytosol location, most often
IDA or IMP (alone or with UniProt's ECO:0000269). Their fallback records do
not have one. The exports' experimental cytosol rows come from a newer GOA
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
| PSD2 (YGR170W) | g, v | PSERDv_SC [v] Phosphatidylserine decarboxylase  yeast specific  vacuolar | Golgi membrane (ECO:0000255, ECO:0000269, EXP, IEA); endosome (IDA, IEA); Golgi stack (IEA); cytosol (ECO:0000255, ECO:0000269, EXP, IEA, IGI, RCA); endosome membrane (ECO:0000255, ECO:0000269, IDA, IEA) |
| TRX1 (YLR043C) | c, n, x | THIORDXp [x] Hydrogen peroxide reductase  thioredoxin   peroxisomal | Golgi membrane (ECO:0000269, EXP, IEA); fungal-type vacuole (NAS); nucleus (ECO:0000269, EXP, HDA, IEA); mitochondrion (HDA); mitochondrial intermembrane space (ECO:0000269, IDA, IEA); cytosol (HDA, IBA, IDA, IPI) |
| PNC1 (YGL037C) | c, m | NNAMrm [m] Nicotinamidase  reversible  mitochondrial | nucleus (ECO:0000269, IBA, IDA, IEA); peroxisome (ECO:0000269, EXP, IDA, IEA); cytosol (ECO:0000269, EXP, IBA, IEA, IMP, RCA) |
| ERG10 (YPL028W) | c, m | ACACT1m [m] Acetyl CoA C acetyltransferase  mitochondrial | nucleus (HDA); vacuole (ECO:0000255, ECO:0000269, IBA, IDA, IEA, NAS, RCA); cytosol (ECO:0000255, ECO:0000269, IBA, IDA, IEA, RCA) |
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
| ACSL4 (2182) | c, m, r, x | RE3074X [x] Long-Chain-Fatty-Acid- Coenzyme A Ligase | mitochondrion (HTP, IEA); mitochondrial outer membrane (ECO:0000269, IDA, IEA, TAS); endoplasmic reticulum (IBA); endoplasmic reticulum membrane (ECO:0000269, EXP, IEA, TAS); lipid droplet (IBA, IDA, IEA); plasma membrane (ECO:0000269, EXP, IBA, IEA); extracellular exosome (HDA) |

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
| hcs1 (SPAC4F8.14c) | c, m | HMGCOASm [m] hydroxymethylglutaryl CoA synthase | nucleus (HDA); endoplasmic reticulum (IC); cytosol (ECO:0000255, ECO:0000305, HDA, IBA, IEA, IMP) |
| SPAC1851.02 (SPAC1851.02) | erm, lp | r_2340 [lp] 1-acyl-sn-glycerol-3-phosphate acyltransferase (1-16:0, 2-18:1), lipid particle; r_2341 [lp] 1-acyl-sn-glycerol-3-phosphate acyltransferase (1-16:1, 2-18:1), lipid particle; and 2 more | endoplasmic reticulum (HDA, IBA); endoplasmic reticulum membrane (ECO:0000269, IBA, IC, IEA) |
| SPAC1805.16c (SPAC1805.16c) | c, m, n | PUNP3m [m] guanosine phosphorylase | nucleus (ECO:0000269, HDA, IEA); cytosol (HDA, IBA, ISO) |
| SPBC1718.04 (SPBC1718.04) | erm, lp | r_2316 [lp] glycerol-3-phosphate acyltransferase (16:0), lipid particle; r_2317 [lp] glycerol-3-phosphate acyltransferase (16:1), lipid particle; and 6 more | endoplasmic reticulum (HDA, IBA); endoplasmic reticulum membrane (ECO:0000269, IEA) |

### iDrosophila1

| gene | modelled in | unsupported model reactions | annotated locations (evidence) |
|---|---|---|---|
| dlg1 (FBgn0001624) | c, m | HMR_4135 [m] ADP + GDP  <=> ATP + GMP | plasma membrane (ECO:0000256, ECO:0000269, EXP, HDA, IEA, IMP); basolateral plasma membrane (ECO:0000269, EXP, IEA, TAS); apicolateral plasma membrane (IDA); lateral plasma membrane (HDA, IDA); leading edge membrane (IDA); postsynaptic membrane (IDA); postsynaptic density membrane (IBA) |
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

## Known cases

| model | gene | modelled in | exports, all / experimental | fallback, all / experimental |
|---|---|---|---|---|
| iMM904 | GPD2 | m | ANNOTATED_LOCATION_ABSENT / ANNOTATED_LOCATION_ABSENT | ANNOTATED_LOCATION_ABSENT / CONSISTENT |
| iMM904 | POS5 | c, m | MODEL_LOCATION_UNSUPPORTED (NADK) / MODEL_LOCATION_UNSUPPORTED | same |
| pomGEM | arg3 | c | MODEL_LOCATION_UNSUPPORTED (OCBT) / same | same |
| pomGEM | arg4 | c | MODEL_LOCATION_UNSUPPORTED (CBPS) / same | same |
| pomGEM | arg5 | c | MODEL_LOCATION_UNSUPPORTED (CBPS) / same | same |
| iDrosophila1 | 14 mitochondrial aaRS (`*RS-m`) | c | all 14 MODEL_LOCATION_UNSUPPORTED / 2 MODEL_LOCATION_UNSUPPORTED, 12 NO_INFORMATIVE_LOCATION | all 14 / 1 MODEL_LOCATION_UNSUPPORTED, 13 NO_INFORMATIVE_LOCATION |

- **GPD2** is modelled only in the mitochondrion. In the exports its
  cytosol location has IMP evidence (with IBA, IEA, RCA, TAS), so it stays
  ANNOTATED_LOCATION_ABSENT under experimental evidence, cause (b)
  low-throughput. In the fallback records cytosol rests on IBA, IEA, RCA and
  TAS only, and the experimental variant is CONSISTENT on the mitochondrion
  (HDA, IDA).
- **POS5** is the mitochondrial NADH kinase. It is annotated to the
  mitochondrial matrix (EXP, IDA, ECO:0000269 in the exports) and the
  mitochondrion (HDA). The model also gives it the cytosolic NAD kinase
  reaction NADK, which nothing supports.
- **arg3** (ornithine carbamoyltransferase, model reaction OCBT) and **arg4**
  and **arg5** (carbamoyl-phosphate synthase, CBPS) are modelled in the
  cytosol and annotated to the mitochondrion with experimental evidence: arg3
  IDA, plus IMP and ECO:0000269 for the matrix in the exports; arg4 EXP and
  HDA; arg5 EXP. In all three, the mitochondrial location is absent from the
  model with cause (b) low-throughput.
- **Mitochondrial aminoacyl-tRNA synthetases in iDrosophila1.** All 14 in the
  model are cytosolic and annotated to the mitochondrion.
    - In the exports, SerRS-m and PheRS-m have experimental (IMP)
      mitochondrial matrix locations; the other 12 have no experimental
      location.
    - In the fallback records, only ArgRS-m has one (IDA, mitochondrion).
    - The exports miss ArgRS-m's IDA row because of a join gap. The row is
      on UniProt entry A0A0B4KFA0, whose UniProt record has no FlyBase
      cross-reference. gemgo's fallback builder adds FBgn0037526 from
      FlyBase's own UniProt table, but the export's record for A0A0B4KFA0
      carries only `ORF:CG10092`, `NCBIGene:40929` and `symbol:` ids, so
      iDrosophila1's `FlyBase:` key does not reach it.
