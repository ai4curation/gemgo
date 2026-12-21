# Compartment comparison: six models against UniProt/GOA fallback records

Run on 2026-12-21 with `gemgo compartments` over fallback `GeneFunctionSet`
files (`gemgo build-genefunctions`, one per organism) built from the cached
UniProt tables and GOA molecular-function and cellular-component downloads,
with GO from go-basic `releases/2026-07-26`. Output: `out/compartments_summary.yaml`
(git-ignored) and per-model `out/<model>_compartments.yaml`. Known cases are
listed with `--cases src/gemgo/data/compartment_cases.yaml`.

Locations come only from GOA cellular component rows (`located_in`,
`part_of`, `is_active_in`); fallback records have no `occurs_in`. The
experimental variant keeps only rows with EXP, IDA, IPI, IMP, IGI, IEP or the
high-throughput codes.

## Gene categories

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
- **iRP911 has no experimental cellular component annotation** at all, so
  every gene is NO_INFORMATIVE_LOCATION in that variant.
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
