"""Compare genome-scale metabolic models with curated gene function."""

from importlib.metadata import version

__version__ = version("gemgo")


def main() -> None:
    from gemgo.cli import app

    app()
