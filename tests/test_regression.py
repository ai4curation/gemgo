"""gemgo's four-model alignment reproduces its pinned results.

``fixtures/summary.yaml`` is gemgo's own ``summary.yaml`` for the four default
models (see ``summary.source.yaml``). gemgo began as a port of the
ai-gene-review script, and an earlier fixture was that script's output, which
gemgo matched exactly; the current fixture adds gemgo's later fixes. These
tests run ``gemgo align`` on the cached inputs and compare the model summaries:
gene categories per source, level counts, the EC crosstab and the
reviewed-gene comparison. All four models must match exactly.

They need the shared download cache (``GEMGO_CACHE``, default
``~/.cache/gem-reaction-alignment``) and an ai-gene-review ``genes/`` folder at
the commit named in ``summary.source.yaml`` (``GEMGO_AIGR_GENES``). Run with
``just test-slow``.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest
import yaml
from typer.testing import CliRunner

from gemgo.cli import app
from gemgo.models import DEFAULT_MODELS, MODELS

FIXTURES = Path(__file__).parent / "fixtures"
CACHE = Path(
    os.environ.get("GEMGO_CACHE", "~/.cache/gem-reaction-alignment")
).expanduser()
GENES = os.environ.get("GEMGO_AIGR_GENES")

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(not CACHE.exists(), reason="download cache missing"),
]
needs_genes = pytest.mark.skipif(not GENES, reason="GEMGO_AIGR_GENES not set")
SOURCES = ["uniprot", "go", "go_independent", "aigr"]


def expected() -> dict[str, dict]:
    """Model summaries of the pinned fixture, by model."""
    models = yaml.safe_load((FIXTURES / "summary.yaml").read_text())["models"]
    return {m["model"]: m for m in models}


def run_align(out: Path, *extra: str) -> dict[str, dict]:
    args = ["align", "--cache-dir", str(CACHE), "--out-dir", str(out), *extra]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    summary = yaml.safe_load((out / "summary.yaml").read_text())
    return {m["model"]: m for m in summary["models"]}


def assert_matches(got: dict, want: dict, models: list[str]) -> None:
    for model in models:
        g, w = got[model], want[model]
        for src in SOURCES:
            assert g["sources"][src] == w["sources"][src], (model, src)
        assert g["reviewed_genes"] == w["reviewed_genes"], model
        assert g == w, model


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


@needs_genes
def test_tables_reproduce_summary(tmp_path: Path) -> None:
    """Phase 1: UniProt and GOA read from the raw tables."""
    got = run_align(tmp_path, "--reviews-dir", str(GENES))
    assert_matches(got, expected(), DEFAULT_MODELS)


@needs_genes
def test_genefunction_sets_reproduce_summary(
    tmp_path: Path, genefunction_files: list[Path]
) -> None:
    """Phase 2: the same sources read from fallback-built GeneFunctionSet files."""
    extra = [x for p in genefunction_files for x in ("--genefunctions", str(p))]
    got = run_align(tmp_path, *extra, "--reviews-dir", str(GENES))
    assert_matches(got, expected(), DEFAULT_MODELS)
