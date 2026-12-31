"""Compare genome-scale metabolic models with curated gene function.

Commands: ``align``, ``compartments``, ``handcheck-sample``, ``phenotypes``,
``requirements``, ``build-genefunctions``, ``validate-genefunctions`` and ``fetch``.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import typer
import yaml

from gemgo import fetch
from gemgo.align import align_model
from gemgo.chem import Reference, RheaIndex
from gemgo.datamodel.gene_function import GeneFunctionSet
from gemgo.fetch import Cache
from gemgo.genefunction import (
    DERIVED_GO_REFS,
    MERGED_GO_REF,
    UNIPROT_OWN_SOURCES,
    VIEWS,
    GeneAnnotation,
    add_reviews,
    annotations_from_set,
    annotations_from_tables,
    build_gene_function_set,
    load_gene_function_set,
    write_document,
)
from gemgo.go import GoGraph
from gemgo.models import DEFAULT_MODELS, MODELS, ModelConfig, ModelData

app = typer.Typer(add_completion=False, help=__doc__)

CACHE_OPT = typer.Option(fetch.DEFAULT_CACHE, help="Download cache.")
TABLE_SOURCES = ["uniprot", "go", "go_independent"]


def known_models(models: list[str]) -> list[str]:
    """Reject a ``--model`` value that gemgo does not support."""
    for m in models:
        if m not in MODELS:
            raise typer.BadParameter(
                f"unknown model {m} (supported: {', '.join(MODELS)})"
            )
    return models


class NoAliasDumper(yaml.SafeDumper):
    """A YAML dumper that writes repeated objects in full instead of as anchors."""

    def ignore_aliases(self, data: Any) -> bool:
        return True


def dump_yaml(data: Any, path: Path) -> None:
    """Write ``data`` as YAML to ``path``, creating its folder."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        yaml.dump(data, fh, Dumper=NoAliasDumper, sort_keys=False, width=100)


def taxon_of(gfs: GeneFunctionSet) -> int:
    """The NCBI taxon number of a GeneFunctionSet."""
    return int(gfs.taxon.id.split(":")[-1])


def load_sets(paths: list[Path]) -> dict[int, GeneFunctionSet]:
    """GeneFunctionSet files by NCBI taxon number, one file per organism."""
    sets: dict[int, GeneFunctionSet] = {}
    used: dict[int, Path] = {}
    for path in paths:
        gfs = load_gene_function_set(path)
        taxon = taxon_of(gfs)
        if taxon in sets:
            raise typer.BadParameter(
                f"two --genefunctions files for NCBITaxon:{taxon}: "
                f"{used[taxon]} and {path}"
            )
        sets[taxon], used[taxon] = gfs, path
    return sets


def model_annotations(
    cfg: ModelConfig,
    data: ModelData,
    cache: Cache,
    ref: Reference,
    sets: dict[int, GeneFunctionSet],
    views: list[str],
    reviews_dir: Path | None,
) -> tuple[dict[str, GeneAnnotation], list[str]]:
    """Annotations for every model gene, and the sources they carry."""
    if sets:
        ann = annotations_from_set(sets[cfg.taxon], data.gene_keys, views, ref)
        sources = list(views)
    else:
        ann = annotations_from_tables(data.gene_keys, cache, cfg.taxon, ref)
        sources = [v for v in views if v in TABLE_SOURCES]
    if reviews_dir is not None:
        add_reviews(ann, reviews_dir / cfg.genes_dir, ref)
        if "aigr" not in sources:
            sources.append("aigr")
    return ann, sources


def check_organisms(models: list[str], sets: dict[int, GeneFunctionSet]) -> None:
    """Report every model that has no gene function file for its organism."""
    missing = [MODELS[m] for m in models if MODELS[m].taxon not in sets]
    if missing:
        names = ", ".join(f"{cfg.model} (NCBITaxon:{cfg.taxon})" for cfg in missing)
        raise typer.BadParameter(f"no --genefunctions file for {names}")


@app.command()
def align(
    models: list[str] = typer.Option(
        DEFAULT_MODELS, "--model", help="Models to align.", callback=known_models
    ),
    cache_dir: Path = CACHE_OPT,
    out_dir: Path = typer.Option(Path("out"), help="Output directory."),
    genefunctions: list[Path] = typer.Option(
        [],
        "--genefunctions",
        help="GeneFunctionSet files (YAML or JSON), one per organism. Without "
        "them, UniProt and GOA are read from the cached tables.",
    ),
    views: list[str] = typer.Option(
        TABLE_SOURCES,
        "--source",
        help=f"Sources to compare with: {', '.join(VIEWS)}. All but "
        f"{', '.join(TABLE_SOURCES)} need --genefunctions; aigr can come from "
        "--reviews-dir instead. gocam also compares the chemicals each GO-CAM "
        "activity states (has_input, has_output) with model reactions.",
    ),
    reviews_dir: Path | None = typer.Option(
        None,
        help="An ai-gene-review genes/ folder; adds the aigr source from its reviews.",
    ),
    refresh: bool = typer.Option(
        False, help="Re-download every source instead of reusing cached copies."
    ),
) -> None:
    """Align model reactions with annotated reactions, gene by gene."""
    if reviews_dir is not None:
        for m in models:
            folder = reviews_dir / MODELS[m].genes_dir
            if not folder.is_dir():
                raise typer.BadParameter(f"no review folder {folder} for {m}")
    for v in views:
        if v not in VIEWS:
            raise typer.BadParameter(f"unknown source view {v}")
        if v == "aigr" and reviews_dir is not None:
            continue
        if v not in TABLE_SOURCES and not genefunctions:
            raise typer.BadParameter(f"--source {v} needs --genefunctions")
    cache = Cache(cache_dir, refresh=refresh)
    sets = load_sets(genefunctions)
    if sets:
        check_organisms(models, sets)
    ref = Reference(cache)
    summaries = []
    for model_id in models:
        cfg = MODELS[model_id]
        print(f"aligning {model_id}", file=sys.stderr)
        ref.start_model()
        data = cfg.load(cache, ref)
        ann, sources = model_annotations(
            cfg, data, cache, ref, sets, list(views), reviews_dir
        )
        result = align_model(cfg, data, ann, sources, ref)
        summaries.append(result["summary"])
        dump_yaml(result["genes"], out_dir / f"{model_id}_genes.yaml")
    provenance = {
        **ref.describe(),
        "annotations": [str(p) for p in genefunctions]
        or "UniProt and GOA tables in the cache",
        "derived_go_refs_excluded_in_go_independent": [
            *sorted(DERIVED_GO_REFS),
            (
                f"{MERGED_GO_REF} (rows whose with/from sources all start with "
                f"{', '.join(UNIPROT_OWN_SOURCES)})"
            ),
        ],
        "files": cache.provenance(),
    }
    dump_yaml({"provenance": provenance, "models": summaries}, out_dir / "summary.yaml")


@app.command("build-genefunctions")
def build_genefunctions(
    taxon: int = typer.Option(..., help="NCBI taxon id, e.g. 83333."),
    output: Path = typer.Option(..., "--output", "-o", help="YAML or JSON file."),
    cache_dir: Path = CACHE_OPT,
    labels: bool = typer.Option(True, help="Add GO term labels from go-basic."),
) -> None:
    """Write a minimal GeneFunctionSet from the cached UniProt and GOA tables."""
    cache = Cache(cache_dir)
    go = GoGraph.load(cache) if labels else None
    doc = build_gene_function_set(cache, taxon, RheaIndex(cache), go)
    if not doc["genes"]:
        raise typer.BadParameter(f"UniProt has no entries for taxon {taxon}")
    write_document(doc, output)
    print(f"wrote {len(doc['genes'])} genes to {output}", file=sys.stderr)


@app.command("validate-genefunctions")
def validate_genefunctions(
    paths: list[Path] = typer.Argument(
        ..., help="GeneFunctionSet files (YAML or JSON)."
    ),
) -> None:
    """Validate GeneFunctionSet files against the schema."""
    for p in paths:
        gfs = load_gene_function_set(p)
        print(f"{p}: valid, {len(gfs.genes or [])} genes")


@app.command("fetch")
def fetch_inputs(
    models: list[str] = typer.Option(
        list(MODELS), "--model", help="Models.", callback=known_models
    ),
    cache_dir: Path = CACHE_OPT,
    refresh: bool = typer.Option(False, help="Re-download cached files."),
) -> None:
    """Download the reference data, models and annotation tables into the cache."""
    cache = Cache(cache_dir, refresh=refresh)
    ref = Reference(cache)
    fetch.fetch_go_basic(cache)
    for model_id in models:
        cfg = MODELS[model_id]
        ref.start_model()
        cfg.load(cache, ref)
        fetch.fetch_uniprot(cache, cfg.taxon)
        for aspect in ("molecular_function", "cellular_component"):
            fetch.fetch_goa(cache, cfg.taxon, aspect)
    for rec in cache.provenance():
        print(f"{rec['file']}\t{rec['url']}")


@app.command()
def compartments(
    models: list[str] = typer.Option(
        list(MODELS), "--model", help="Models.", callback=known_models
    ),
    genefunctions: list[Path] = typer.Option(
        ..., "--genefunctions", help="GeneFunctionSet files, one per organism."
    ),
    cache_dir: Path = CACHE_OPT,
    out_dir: Path = typer.Option(Path("out"), help="Output directory."),
    cases: Path | None = typer.Option(
        None,
        help="YAML mapping each model to a list of gene symbol regexes; matching genes are listed under cases in the summary.",
    ),
) -> None:
    """Compare model reaction compartments with annotated cellular components."""
    import re

    from gemgo.compartments import ModelCompartments, compare_model, load_config
    from gemgo.genefunction import join_records

    cache = Cache(cache_dir)
    sets = load_sets(genefunctions)
    check_organisms(models, sets)
    go = GoGraph.load(cache)
    config = load_config()
    wanted = yaml.safe_load(cases.read_text()) if cases else {}
    ref = Reference(cache)
    summaries: dict[str, Any] = {}
    for model_id in models:
        cfg = MODELS[model_id]
        print(f"compartments for {model_id}", file=sys.stderr)
        ref.start_model()
        data = cfg.load(cache, ref)
        mc = ModelCompartments.for_model(model_id, go, config)
        res = compare_model(data, join_records(sets[cfg.taxon], data.gene_keys), mc)
        pats = [re.compile(p) for p in wanted.get(model_id, [])]
        if pats:
            res["summary"]["cases"] = {
                g: v
                for g, v in res["genes"].items()
                if any(
                    p.fullmatch(s) for p in pats for s in (v["symbol"] or "").split(";")
                )
            }
        summaries[model_id] = res["summary"]
        dump_yaml(res["genes"], out_dir / f"{model_id}_compartments.yaml")
    provenance = {
        "annotations": [str(p) for p in genefunctions],
        "compartment_map": "gemgo/data/compartments.yaml",
        "files": cache.provenance(),
    }
    dump_yaml(
        {"provenance": provenance, "models": summaries},
        out_dir / "compartments_summary.yaml",
    )


@app.command()
def phenotypes(
    model_id: str = typer.Option(
        "pomGEM",
        "--model",
        help="Model. Without --edits only pomGEM is set up; with it, the models "
        "of gemgo/data/phenotypes.yaml.",
    ),
    genefunctions: list[Path] = typer.Option(
        [], "--genefunctions", help="GeneFunctionSet file for the model's organism."
    ),
    edits: str | None = typer.Option(
        None,
        "--edits",
        help="Compare the published model with the model edited from this source "
        "view (normally annotations), instead of scoring the hand repairs.",
    ),
    n_random: int = typer.Option(
        3, "--random", help="Random edit sets of the same size, with --edits."
    ),
    seed_prefix: str = typer.Option(
        "edits", help="Random draw i is seeded with <seed-prefix>-<model>-<i>."
    ),
    cache_dir: Path = CACHE_OPT,
    out_dir: Path = typer.Option(Path("out/phenotypes"), help="Output directory."),
) -> None:
    """Score single-gene knockouts against mutant viability.

    Without --edits: before and after the hand repairs of
    gemgo/data/repairs/<model>.yaml. Writes <out-dir>/<model>_phenotypes_summary.yaml
    (agreement at each stage and the genes each stage changes) and
    <out-dir>/<model>_phenotypes.yaml (the original and final call for each
    gene, and its observed phenotype).

    With --edits VIEW: the published model, the model with the edits the
    VIEW annotations support (gemgo/data/edits.yaml), and --random edit sets
    of the same size. Writes <out-dir>/<model>_edits_summary.yaml (agreement
    of each, and the genes whose call changed), <out-dir>/<model>_edits.yaml
    (each edit set) and <out-dir>/<model>_edit_calls.yaml (each gene's call
    under each, and its observed phenotype).
    """
    if edits is not None:
        phenotype_edits(
            model_id, genefunctions, edits, n_random, seed_prefix, cache_dir, out_dir
        )
        return
    from gemgo.phenotypes import SETUPS, score_stages

    if model_id not in SETUPS:
        raise typer.BadParameter(
            f"{model_id}: no phenotype setup (have {', '.join(SETUPS)})"
        )
    cache = Cache(cache_dir)
    res = score_stages(cache, model_id)
    provenance = {
        "repairs": f"gemgo/data/repairs/{model_id}.yaml",
        "files": cache.provenance(),
    }
    dump_yaml(
        {"provenance": provenance, "model": model_id, "stages": res["stages"]},
        out_dir / f"{model_id}_phenotypes_summary.yaml",
    )
    dump_yaml(res["genes"], out_dir / f"{model_id}_phenotypes.yaml")


def phenotype_edits(
    model_id: str,
    genefunctions: list[Path],
    view: str,
    n_random: int,
    seed_prefix: str,
    cache_dir: Path,
    out_dir: Path,
) -> None:
    """The --edits branch of ``gemgo phenotypes``."""
    from gemgo.genefunction import join_records
    from gemgo.phenotypes import compare_edits, load_setups

    setups = load_setups()["models"]
    if model_id not in setups:
        raise typer.BadParameter(
            f"{model_id}: no phenotype setup (have {', '.join(setups)})"
        )
    if view not in VIEWS:
        raise typer.BadParameter(f"unknown source view {view}")
    if not genefunctions:
        raise typer.BadParameter("--edits needs --genefunctions")
    cache = Cache(cache_dir)
    sets = load_sets(genefunctions)
    check_organisms([model_id], sets)
    cfg = MODELS[model_id]
    ref = Reference(cache)
    ref.start_model()
    data = cfg.load(cache, ref)
    ann, sources = model_annotations(cfg, data, cache, ref, sets, [view], None)
    aligned = align_model(cfg, data, ann, sources, ref)["genes"]
    joined = join_records(sets[cfg.taxon], data.gene_keys)
    res = compare_edits(
        cache, model_id, data, aligned, joined, view, ref, n_random, seed_prefix
    )
    calls = {k: v.pop("calls") for k, v in res["variants"].items()}
    observed_calls = res.pop("observed_calls", None)
    edit_sets = res.pop("edit_sets")
    provenance = {
        "annotations": [str(p) for p in genefunctions],
        "edit_config": "gemgo/data/edits.yaml",
        "phenotype_config": "gemgo/data/phenotypes.yaml",
        "files": cache.provenance(),
    }
    dump_yaml(
        {"provenance": provenance, **res}, out_dir / f"{model_id}_edits_summary.yaml"
    )
    dump_yaml(
        {
            "model": model_id,
            "view": view,
            "edit_sets": [{"name": k, "edits": v} for k, v in edit_sets.items()],
        },
        out_dir / f"{model_id}_edits.yaml",
    )
    dump_yaml(
        {"calls": calls, **({"observed": observed_calls} if observed_calls else {})},
        out_dir / f"{model_id}_edit_calls.yaml",
    )


@app.command()
def requirements(
    model_id: str = typer.Option(
        "iDrosophila1", "--model", help="Model (only iDrosophila1 is set up)."
    ),
    cache_dir: Path = CACHE_OPT,
    out_dir: Path = typer.Option(Path("out/requirements"), help="Output directory."),
) -> None:
    """Check a model against known dietary requirements, by single-nutrient drop-outs.

    Writes <out-dir>/<model>_requirements.yaml: for each stage (the published
    model with and without the nutrients its authors added to the diet, then
    with the biomass corrections), growth on the full diet, a call for
    dropping each component, and agreement with the requirements in
    gemgo/data/requirements/<model>.yaml.
    """
    from gemgo.requirements import LOADERS, check_requirements

    if model_id not in LOADERS:
        raise typer.BadParameter(
            f"{model_id}: no requirements setup (have {', '.join(LOADERS)})"
        )
    cache = Cache(cache_dir)
    res = check_requirements(cache, model_id)
    provenance = {
        "requirements": f"gemgo/data/requirements/{model_id}.yaml",
        "files": cache.provenance(),
    }
    dump_yaml(
        {"provenance": provenance, **res}, out_dir / f"{model_id}_requirements.yaml"
    )


@app.command("handcheck-sample")
def handcheck_sample_cmd(
    results_dir: Path = typer.Option(
        ...,
        help="Output directory of gemgo compartments (<model>_compartments.yaml).",
    ),
    models: list[str] = typer.Option(
        ["iMM904", "Recon3D", "pomGEM", "iDrosophila1"],
        "--model",
        help="Models.",
        callback=known_models,
    ),
    n: int = typer.Option(10, "--n", help="Genes per model."),
    seed_prefix: str = typer.Option(
        "handcheck", help="The seed of each model is <seed-prefix>-<model>."
    ),
    out_dir: Path = typer.Option(Path("out/handcheck"), help="Output directory."),
    cache_dir: Path = CACHE_OPT,
) -> None:
    """Draw a seeded sample of specific MODEL_LOCATION_UNSUPPORTED genes per model.

    The pool is every gene whose all-evidence category is
    MODEL_LOCATION_UNSUPPORTED of the specific kind; each sample is written to
    <out-dir>/<model>_sample.yaml.
    """
    from gemgo.compartments import handcheck_sample, load_config

    paths = {m: results_dir / f"{m}_compartments.yaml" for m in models}
    missing = [str(p) for p in paths.values() if not p.exists()]
    if missing:
        raise typer.BadParameter(f"no compartment results: {', '.join(missing)}")
    cache = Cache(cache_dir)
    ref = Reference(cache)
    go = GoGraph.load(cache)
    config = load_config()
    out_dir.mkdir(parents=True, exist_ok=True)
    for model_id in models:
        genes = yaml.safe_load(paths[model_id].read_text())
        ref.start_model()
        data = MODELS[model_id].load(cache, ref)
        sample = handcheck_sample(
            model_id,
            genes,
            data.reactions,
            go,
            config["models"][model_id]["compartments"],
            n,
            seed_prefix,
        )
        out = out_dir / f"{model_id}_sample.yaml"
        out.write_text(yaml.safe_dump(sample, sort_keys=False, width=200))
        picked = [g["gene"] for g in sample["genes"]]
        print(f"{model_id}: {sample['pool_size']} in pool, {picked}", file=sys.stderr)
