default:
    @just --list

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
