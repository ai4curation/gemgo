# Models

gemgo reads seven genome-scale metabolic models into one common form,
`gemgo.models.ModelReaction`. A loader keeps the reactions that have a gene
rule and are not exchange, demand, sink or biomass reactions. For each one
it records:

- the gene rule, parsed into a Python AST;
- the EC numbers, and the Rhea and MetaNetX cross-references;
- a compartment-free chemical signature, after mapping every compound to
  MetaNetX 4.5;
- the compartment codes the reaction touches.

The loader also gives each model gene the join keys by which it finds its
gene function records.

| model | organism (taxon) | format and source | join key |
|---|---|---|---|
| iML1515 | *Escherichia coli* K-12 MG1655 (83333) | BiGG JSON | `OLN:<b-number>` |
| iMM904 | *Saccharomyces cerevisiae* S288C (559292) | BiGG JSON | `OLN:<systematic name>`, BiGG's `_A` ending written `-A` (`YBR058C_A` → YBR058C-A) |
| Recon3D | *Homo sapiens* (9606) | BiGG JSON | `NCBIGene:<Entrez id>`, transcript suffix dropped (`2539_AT1` → 2539) |
| iRP911 | *Methylorubrum extorquens* AM1 (272630) | Additional files 2 and 3 of Peyraud et al. 2011 (xlsx) | `OLN:MexAM1_META<n>p<nnnn>` from `META<n>_<nnnn>` |
| pomGEM | *Schizosaccharomyces pombe* 972h- (284812) | SBML (fbc) in Zenodo record 6513463, checked by MD5 | `ORF:<PomBase systematic id>` from labels such as `SPAC10F6_03c` |
| iDrosophila1 | *Drosophila melanogaster* (7227) | JSON plus annotation workbook, SysBioGTU/iDrosophila at commit 72bcc45 | `FlyBase:<current FBgn>`, secondary FBgns resolved with FlyBase release 2026_04 |
| Fruitfly3 | *Drosophila melanogaster* (7227) | RAVEN `.mat` structs `Models/fruitfly3.mat` and `1_Gene_EC_annotataion_update/models/fruitfly1.mat`, sunjjmoon/FlyTissueGEMs at tag v1.0.0 (commit ec0d341, archived as Zenodo record 17684286) | `FlyBase:<FBgn>` from the gene symbol, with FlyBase release 2026_04 (see below) |

## How the models read

From `gemgo align` on the cached inputs:

| model | gene-associated reactions | with every compound mapped | genes | genes joined to UniProt |
|---|---|---|---|---|
| iML1515 | 2,266 | 2,266 | 1,516 | 1,515 |
| iMM904 | 1,043 | 1,043 | 905 | 904 |
| Recon3D | 5,938 | 5,938 | 1,884 | 1,860 |
| iRP911 | 936 | 916 | 910 | 907 |
| pomGEM | 2,107 | 2,090 | 724 | 723 |
| iDrosophila1 | 5,787 | 5,757 | 2,388 | 2,387 |
| Fruitfly3 | 6,952 | 6,952 | 1,844 | 1,819 |

Compounds are mapped to MetaNetX through the model's own cross-references
(BiGG ids, ChEBI, KEGG, and MetaNetX where the model carries a current,
structured MetaNetX id), then by exact ChEBI name or synonym, and failing
those are kept under the model's own id with the model's formula. The
summary reports how each model's compounds resolved (`compound_mapping`).
For example, iRP911's spreadsheet has fewer cross-references than BiGG, so
185 of its compounds resolve by name and 239 rest on the model's own formula.

Reactions get a MetaNetX reaction id from BiGG ids (BiGG models), from the
model's own MetaNetX or KEGG reaction cross-references (pomGEM, whose
summary reports `reaction_mnxr_route`), or from the annotation workbook
(iDrosophila1), or from Fruitfly1's MetaNetX, KEGG or BiGG reaction ids
(Fruitfly3, also reported as `reaction_mnxr_route`). iRP911 has no reaction
cross-references, so its reactions are matched by chemistry alone.

## Fruitfly3

Fruitfly3 is the parent model of the 32 tissue-specific fly models of Moon
et al. 2026 (Nature Communications 17, doi:10.1038/s41467-026-68395-3). Its
code availability statement points to
[sunjjmoon/FlyTissueGEMs](https://github.com/sunjjmoon/FlyTissueGEMs) and to
the Zenodo archive of its v1.0.0 release (doi:10.5281/zenodo.17684286). gemgo
reads `Models/fruitfly3.mat`, the base model that the README names and that
`script_2_run_tINITyml_multiple_specific.m` loads, from the commit of that tag
(`FLYTISSUE_SHA`). It is a RAVEN struct of 12,038 reactions, 9,782 metabolites
and 1,846 genes. Fruitfly3 is Fruitfly1 (Fruitfly-GEM, with Human-GEM's `MAR`
and `MAM` ids) with 36 genes and 654 EC numbers added. The loader handles four
quirks:

- **Cross-references.** Fruitfly3 dropped Fruitfly1's cross-reference fields.
  The loader reads them from `fruitfly1.mat` in the same commit: ChEBI, KEGG,
  MetaNetX and BiGG ids per compound, joined on the `MAM` id without its
  compartment code (every Fruitfly3 compound has an entry), and MetaNetX,
  KEGG, BiGG and Rhea ids and the name per reaction, joined on the `MAR` id.
  The model's MetaNetX compound ids are used only where MetaNetX 4.5 still
  has them, as for pomGEM.
- **Boundary compartment.** RAVEN puts each exchange metabolite in a boundary
  compartment `b`, so exchange reactions have two sides. The loader treats
  every reaction touching `b` as a boundary reaction (1,665, none with a gene
  rule) and reports the count as `boundary_compartment_reactions`.
- **Inner mitochondria.** Code `i` is the intermembrane space, as in Recon3D:
  complex I (MAR06921) pumps protons from `m` to `i`.
- **Gene symbols.** Gene rules name FlyBase symbols, not FBgns. Each symbol is
  resolved with FlyBase release 2026_04: first as a current symbol, then with
  Greek letters spelled out as FlyBase's tables write them (`ATPsynγ` →
  ATPsyngamma, `OstΔ` → OstDelta), then as an annotation id (CG number), then
  as a symbol synonym. A name that matches several genes is not resolved. The
  summary reports the route per gene (`gene_id_resolution`), every unresolved
  symbol (`gene_symbols_unresolved`) and symbols that resolve to the same gene
  (`gene_symbols_sharing_an_fbgn`).

Of the 1,844 genes in gene-associated reactions, 1,819 resolve: 1,567 by
current symbol, 55 with Greek letters spelled out, 108 by annotation id and
89 by synonym. Twelve are ambiguous (`E`, `GS`, `Mtor`, `NADK`, `sur` and
others match several genes) and 13 match nothing. Some look like symbols that
lost their parentheses (`Sudx` and `SuP` for Su(dx) and Su(P)), but the loader
does not guess at them.
Two pairs of model genes name one gene each: Argk and Argk1 (FBgn0000116),
Argk2 and CG5144 (FBgn0035957); the paper reports merging these pairs, but
both symbols are still in the released model.

## Compartment codes

From `src/gemgo/data/compartments.yaml` (see [Compartments](compartments.md)):

| model | codes |
|---|---|
| iML1515, iRP911 | `c` cytoplasm, `p` periplasmic space and peptidoglycan-based cell wall, `e` extracellular region |
| iMM904 | `c` cytosol, `e`, `g` Golgi, `m` mitochondrion, `n` nucleus, `r` ER, `v` vacuole, `x` peroxisome |
| Recon3D | as iMM904 without `v`, plus `i` mitochondrial intermembrane space and `l` lysosome |
| iDrosophila1 | `c`, `s` extracellular, `g`, `i`, `l`, `m`, `n`, `r`, `p` peroxisome |
| Fruitfly3 | as Recon3D; its boundary code `b` holds only exchange metabolites |
| pomGEM | `c`, `e`, `ce` cell periphery and cell wall, `g`, `gm` Golgi membrane, `m`, `mm` mitochondrial membrane, `n`, `r`, `erm` ER membrane, `v`, `vm` vacuolar membrane, `x`, `lp` lipid droplet |

## Adding a model

1. **Write a loader** in `gemgo/models.py` with the signature
   `(cache: Cache, ref: Reference) -> ModelData`.
    - Fetch the model through `cache.fetch(url, *path)` so that it gets a
      provenance sidecar.
    - Resolve each compound with `ref.resolve_compound(xrefs, name, formula,
      fallback_id)`, add the model's ChEBI ids with `ref.add_chebi`, and count
      the route in `ref.mapping[ref.last_resolution]`.
    - Build each reaction's signature with `make_signature` and
      `mark_comparable`, skipping boundary reactions (`is_boundary`) and
      reactions without a gene rule.
    - Return `ModelData(reactions, gene_keys, extra)`, where `gene_keys` maps
      every model gene to its join keys and `extra` holds any model-specific
      summary counts.
2. **Register it** in `MODELS` with a `ModelConfig`: the model id, organism,
   NCBI taxon, the ai-gene-review `genes/` subfolder for `--reviews-dir`, and
   the loader.
3. **Map its compartments**: add the model's codes and boundaries to
   `data/compartments.yaml`, and check every GO id and label against go-basic
   (the test does this).
4. **Make sure the organism's annotations join**. The fallback builder reads
   ordered locus names, ORF names and GeneIDs from UniProt. If the model uses
   other gene ids (such as FlyBase), or needs only reviewed entries, add a
   query for the taxon to `gemgo.fetch.UNIPROT`. Records from ai-gene-review
   must carry the same prefixes in `gene_ids`.
