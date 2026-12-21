"""The port reproduces the ai-gene-review four-model alignment exactly.

``fixtures/aigr_summary.yaml`` is the committed ``out/summary.yaml`` of the
original script (see ``aigr_summary.source.yaml``). These tests run
``gemgo align`` on the same cached inputs and compare every model summary:
gene categories per source, level counts, the EC crosstab and the reviewed-gene
comparison.

They need the shared download cache (``GEMGO_CACHE``, default
``~/.cache/gem-reaction-alignment``) and an ai-gene-review ``genes/`` folder at
the fixture's commit (``GEMGO_AIGR_GENES``). Run with ``just test-slow``.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest
import yaml
from typer.testing import CliRunner

from gemgo.cli import app
from gemgo.models import DEFAULT_MODELS, MODELS

FIXTURE = Path(__file__).parent / "fixtures" / "aigr_summary.yaml"
CACHE = Path(
    os.environ.get("GEMGO_CACHE", "~/.cache/gem-reaction-alignment")
).expanduser()
GENES = os.environ.get("GEMGO_AIGR_GENES")

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(not CACHE.exists(), reason="download cache missing"),
    pytest.mark.skipif(not GENES, reason="GEMGO_AIGR_GENES not set"),
]
TABLE_SOURCES = ["uniprot", "go", "go_independent"]


def expected() -> dict[str, dict]:
    return {m["model"]: m for m in yaml.safe_load(FIXTURE.read_text())["models"]}


def run_align(out: Path, *extra: str) -> dict[str, dict]:
    args = ["align", "--cache-dir", str(CACHE), "--out-dir", str(out)]
    args += ["--reviews-dir", str(GENES), *extra]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    summary = yaml.safe_load((out / "summary.yaml").read_text())
    return {m["model"]: m for m in summary["models"]}


def assert_models_equal(got: dict, want: dict, sources: list[str]) -> None:
    for model in DEFAULT_MODELS:
        g, w = got[model], want[model]
        for src in sources:
            assert g["sources"][src] == w["sources"][src], (model, src)
        assert g["reviewed_genes"] == w["reviewed_genes"], model


@pytest.fixture(scope="module")
def genefunction_files(tmp_path_factory: pytest.TempPathFactory) -> list[Path]:
    out = tmp_path_factory.mktemp("gfs")
    paths = []
    for taxon in sorted({MODELS[m].taxon for m in DEFAULT_MODELS}):
        path = out / f"gfs_{taxon}.yaml"
        args = ["build-genefunctions", "--taxon", str(taxon), "-o", str(path)]
        result = CliRunner().invoke(app, [*args, "--cache-dir", str(CACHE)])
        assert result.exit_code == 0, result.output
        paths.append(path)
    return paths


def test_tables_reproduce_summary(tmp_path: Path) -> None:
    """Phase 1: UniProt and GOA read from the raw tables."""
    got = run_align(tmp_path)
    want = expected()
    assert_models_equal(got, want, [*TABLE_SOURCES, "aigr"])
    # Everything else in the model summaries matches too.
    for model in DEFAULT_MODELS:
        assert got[model] == want[model], model


def test_genefunction_sets_reproduce_summary(
    tmp_path: Path, genefunction_files: list[Path]
) -> None:
    """Phase 2: the same sources read from fallback-built GeneFunctionSet files."""
    extra = [x for p in genefunction_files for x in ("--genefunctions", str(p))]
    got = run_align(tmp_path, *extra)
    want = expected()
    assert_models_equal(got, want, [*TABLE_SOURCES, "aigr"])
    for model in DEFAULT_MODELS:
        assert got[model] == want[model], model
