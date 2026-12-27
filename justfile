default:
    @just --list

# Install the gemgo command from this checkout, editable, so `gemgo` works from any directory
install-local:
    uv tool install --editable --force .

# Build the sdist and wheel into dist/
build:
    rm -rf dist
    uv build

test: pytest doctest lint mypy

pytest:
    uv run pytest tests

# Full regression against the ai-gene-review summary (needs the download
# cache and GEMGO_AIGR_GENES pointing at an ai-gene-review genes/ folder).
test-slow:
    uv run pytest tests -m slow -v

doctest:
    uv run pytest --doctest-modules src/gemgo

lint:
    uv run ruff check src tests
    uv run ruff format --check src tests

format:
    uv run ruff check --fix src tests
    uv run ruff format src tests

validate-schema:
    uv run linkml-lint src/gemgo/schema/gene_function.yaml --ignore-warnings

# Regenerate the pydantic data model from the LinkML schema.
gen-python:
    uv run gen-pydantic --extra-fields forbid --meta None src/gemgo/schema/gene_function.yaml > src/gemgo/datamodel/gene_function.py

mypy:
    uv run mypy src/gemgo --ignore-missing-imports

# Reference pages for the LinkML schema (written to docs/schema, git-ignored).
gen-schema-docs:
    rm -rf docs/schema
    uv run gen-doc --subfolder-type-separation -d docs/schema src/gemgo/schema/gene_function.yaml

docs-build: gen-schema-docs gen-cli-docs
    uv run mkdocs build --strict

docs-serve: gen-schema-docs
    uv run mkdocs serve

# Command-line reference, generated from the typer app (checked by tests/test_cli.py).
gen-cli-docs:
    uv run typer gemgo.cli utils docs --name gemgo --output docs/cli.md

# Redraw the documentation figures in docs/figures (needs pdflatex and poppler's pdftocairo)
figures:
    uv run --with matplotlib python figures/plot_alignment.py
    cd figures/tikz && mkdir -p build && for f in fig_reactions fig_matching fig_fba; do \
        pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build -jobname=$f "\def\fig{$f}\input{standalone}" >/dev/null && \
        pdftocairo -svg build/$f.pdf ../../docs/figures/$f.svg; done
