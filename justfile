default:
    @just --list

test: pytest doctest lint

pytest:
    uv run pytest tests

doctest:
    uv run pytest --doctest-modules src/gemgo

lint:
    uv run ruff check src tests
    uv run ruff format --check src tests

validate-schema:
    uv run linkml-lint src/gemgo/schema/gene_function.yaml --ignore-warnings
