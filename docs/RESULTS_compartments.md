# Compartment comparison: six models against gene function records

Run on 2026-12-21 with `gemgo compartments` over fallback `GeneFunctionSet`
files (`gemgo build-genefunctions`, one per organism) built from the cached
UniProt tables and GOA molecular-function and cellular-component downloads,
with GO from go-basic `releases/2026-07-26`. Output: `out/compartments_summary.yaml`
(git-ignored) and per-model `out/<model>_compartments.yaml`. Known cases are
listed with `--cases src/gemgo/data/compartment_cases.yaml`.

Locations come only from GOA cellular component rows (`located_in`,
`part_of`, `is_active_in`; `colocalizes_with` rows are not used); fallback
records have no `occurs_in`. The
experimental variant keeps only rows with EXP, IDA, IPI, IMP, IGI, IEP or the
high-throughput codes.

The same comparison was run on the ai-gene-review exports
(`~/.cache/gem-reaction-alignment/aigr-export/genefunctions/<taxon>.yaml`,
ai-gene-review PR #9237), whose locations also include UniProt subcellular
locations and review assessments; see the last section.

## Gene categories (fallback records)

| model | genes with records | variant | CONSISTENT | MODEL_LOCATION_UNSUPPORTED | ANNOTATED_LOCATION_ABSENT | NO_INFORMATIVE_LOCATION | both flags |
|---|---|---|---|---|---|---|---|
| iML1515 | 1515/1516 | all evidence | 1256 | 4 | 17 | 238 | 4 |
| iML1515 | 1515/1516 | experimental | 972 | 3 | 5 | 535 | 3 |
| iMM904 | 894/905 | all evidence | 359 | 62 | 434 | 39 | 59 |
| iMM904 | 894/905 | experimental | 300 | 208 | 192 | 194 | 199 |
| Recon3D | 1860/1884 | all evidence | 832 | 303 | 700 | 25 | 191 |
| Recon3D | 1860/1884 | experimental | 626 | 459 | 351 | 424 | 332 |
| iRP911 | 907/912 | all evidence | 442 | 11 | 3 | 451 | 7 |
| iRP911 | 907/912 | experimental | 0 | 0 | 0 | 907 | 0 |
| pomGEM | 723/724 | all evidence | 378 | 65 | 274 | 6 | 44 |
| pomGEM | 723/724 | experimental | 310 | 103 | 169 | 141 | 73 |
| iDrosophila1 | 2387/2388 | all evidence | 1057 | 719 | 216 | 395 | 351 |
| iDrosophila1 | 2387/2388 | experimental | 298 | 321 | 41 | 1727 | 152 |

"Both flags" counts genes that have an unsupported model reaction and an
absent annotated location at once; they are reported as
MODEL_LOCATION_UNSUPPORTED.

## Reading the numbers

- **ANNOTATED_LOCATION_ABSENT mostly reflects wider annotation than
  modelling.** In iMM904 the most frequent absent terms are nucleus (144
  genes), mitochondrion (140) and ER (105); in Recon3D extracellular exosome
  (268), nucleus (256) and ER (135); in pomGEM nucleus (179). For iMM904's 144
  nucleus genes, 105 of the nucleus rows are HDA (high-throughput
  localisation) against 38 IDA. The evidence behind the other organisms'
  absent terms was not broken down.
- **The experimental variant raises MODEL_LOCATION_UNSUPPORTED** (iMM904
  62 to 208; Recon3D 303 to 459), almost all on the cytosolic code `c`
  (197 of 208 genes in iMM904). For these genes the
  cytosolic location rests only on non-experimental rows, so once those are
  removed the cytosolic model reaction loses its support while an
  experimental organelle annotation remains. Absence of
  experimental cytosol evidence is not evidence against cytosol; read this
  variant for its organelle disagreements.
- **No iRP911 gene has an experimental informative location**, so every
  gene is NO_INFORMATIVE_LOCATION in that variant.
- In the bacteria the cytosolic code maps to cytoplasm, so soluble enzyme
  complexes (acetolactate synthase complex, oxoglutarate dehydrogenase
  complex) count as cytoplasmic. A first run that mapped `c` to cytosol had
  47 iML1515 genes ANNOTATED_LOCATION_ABSENT (17 now) and 12
  MODEL_LOCATION_UNSUPPORTED (4 now).
- iDrosophila1 has the highest MODEL_LOCATION_UNSUPPORTED count (719 genes,
  521 of them on `c`). This was not broken down further here.

## Known cases

| model | gene | model compartments | all evidence | experimental | annotated (informative) |
|---|---|---|---|---|---|
| iMM904 | GPD2 (YOL059W) | m | ANNOTATED_LOCATION_ABSENT | CONSISTENT | nucleus, mitochondrion, cytosol; experimental: mitochondrion |
| iMM904 | POS5 (YPL188W) | c, m | MODEL_LOCATION_UNSUPPORTED (`c`, reaction NADK) | MODEL_LOCATION_UNSUPPORTED | mitochondrion, mitochondrial matrix |
| pomGEM | arg3 (SPAC4G9.10) | c | MODEL_LOCATION_UNSUPPORTED | MODEL_LOCATION_UNSUPPORTED | mitochondrion, mitochondrial matrix |
| pomGEM | arg4 (SPBC215.08c) | c | MODEL_LOCATION_UNSUPPORTED | MODEL_LOCATION_UNSUPPORTED | mitochondrion, mitochondrial matrix |
| pomGEM | arg5 (SPBC56F2.09c) | c | MODEL_LOCATION_UNSUPPORTED | MODEL_LOCATION_UNSUPPORTED | mitochondrion, mitochondrial matrix |
| iDrosophila1 | 14 mitochondrial aaRS (`*RS-m`) | c | MODEL_LOCATION_UNSUPPORTED (all 14) | NO_INFORMATIVE_LOCATION (13), MODEL_LOCATION_UNSUPPORTED (ArgRS-m) | mitochondrion (+ matrix for 5) |

- **GPD2**: the model places it only in the mitochondrion. GOA also has it in
  the cytosol and nucleus, so it comes out ANNOTATED_LOCATION_ABSENT; with
  experimental evidence only the mitochondrion remains, which the model has.
- **POS5**, the mitochondrial NADH kinase: the model also gives it the
  cytosolic NAD kinase reaction NADK, which no annotation supports.
- **arg3, arg4, arg5**: all three are annotated to the mitochondrion
  (experimentally too) and modelled only in the cytosol.
- **Mitochondrial aminoacyl-tRNA synthetases in iDrosophila1**: all 14 found
  in the model are modelled in the cytosol and annotated to the mitochondrion.
  Only ArgRS-m has an experimental informative location; the other 13 have
  none, so the experimental variant cannot judge them.
  One join note: FBgn0051739 (AspRS-m) also picks up a UniProt entry whose
  primary symbol is `mdy`, through FlyBase's UniProt table; the case is
  listed as `AspRS-m;mdy`.

## ai-gene-review exports

Output: `out/aigr_export/compartments_summary.yaml`. Locations here add
UniProt subcellular locations (UniProt's `ECO:0000269` counts as experimental)
and review assessments to the GOA rows, and the exports are built from newer
UniProt and GOA downloads than the fallback records.

| model | genes with records | variant | CONSISTENT | MODEL_LOCATION_UNSUPPORTED | ANNOTATED_LOCATION_ABSENT | NO_INFORMATIVE_LOCATION | both flags |
|---|---|---|---|---|---|---|---|
| iML1515 | 1515/1516 | all evidence | 1258 | 4 | 18 | 235 | 4 |
| iML1515 | 1515/1516 | experimental | 1004 | 3 | 6 | 502 | 3 |
| iMM904 | 894/905 | all evidence | 354 | 62 | 439 | 39 | 59 |
| iMM904 | 894/905 | experimental | 346 | 102 | 361 | 85 | 96 |
| Recon3D | 1860/1884 | all evidence | 831 | 303 | 704 | 22 | 192 |
| Recon3D | 1860/1884 | experimental | 648 | 450 | 375 | 387 | 323 |
| iRP911 | 907/912 | all evidence | 444 | 11 | 3 | 449 | 7 |
| iRP911 | 907/912 | experimental | 1 | 0 | 0 | 906 | 0 |
| pomGEM | 723/724 | all evidence | 379 | 61 | 277 | 6 | 41 |
| pomGEM | 723/724 | experimental | 320 | 98 | 193 | 112 | 71 |
| iDrosophila1 | 2385/2388 | all evidence | 1055 | 714 | 215 | 401 | 344 |
| iDrosophila1 | 2385/2388 | experimental | 339 | 318 | 42 | 1686 | 150 |

All-evidence numbers are close to the fallback ones. The experimental
variant changes most for iMM904 (MODEL_LOCATION_UNSUPPORTED 208 to 102): the
exports carry more experimentally supported locations (UniProt `ECO:0000269`
statements among them); which source restores each gene was not broken down.

Known cases come out the same, with one change: GPD2's experimental locations
now include cytosol as well as mitochondrion, so it is ANNOTATED_LOCATION_ABSENT
in both variants. POS5 and arg3/arg4/arg5 are MODEL_LOCATION_UNSUPPORTED in
both variants; all 14 mitochondrial aaRS in iDrosophila1 are
MODEL_LOCATION_UNSUPPORTED (all evidence), and 2 of them are in the
experimental variant (12 have no experimental informative location).
