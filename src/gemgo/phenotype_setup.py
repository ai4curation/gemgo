"""Load packaged phenotype experiments and their model and medium inputs."""

from __future__ import annotations

import csv
import hashlib
import io
import re
import zipfile
from importlib import resources
from typing import TYPE_CHECKING, Any

import yaml

from gemgo.cobra import load_bigg_model
from gemgo.fetch import Cache

if TYPE_CHECKING:
    import cobra


def setup_ids() -> list[str]:
    folder = resources.files("gemgo") / "data" / "phenotypes"
    return sorted(
        p.name.removesuffix(".yaml")
        for p in folder.iterdir()
        if p.name.endswith(".yaml")
    )


def load_setup(model_id: str) -> dict[str, Any]:
    if model_id not in setup_ids():
        raise ValueError(
            f"{model_id}: no phenotype setup (have {', '.join(setup_ids())})"
        )
    path = resources.files("gemgo") / "data" / "phenotypes" / f"{model_id}.yaml"
    return yaml.safe_load(path.read_text())


def default_setup() -> str:
    """The unique setup selected when --model is omitted."""
    defaults = [name for name in setup_ids() if load_setup(name).get("default")]
    if len(defaults) != 1:
        raise ValueError(f"Expected one default phenotype setup, found {defaults}")
    return defaults[0]


def mapped_id(gene: str, mapping: dict[str, str] | None) -> str:
    """Apply the configured substitution, or use the model's own identifiers.

    >>> mapped_id("a.b", {"pattern": "[.]", "replacement": "_"})
    'a_b'
    """
    return re.sub(mapping["pattern"], mapping["replacement"], gene) if mapping else gene


def load_model(cache: Cache, setup: dict[str, Any]) -> cobra.Model:
    import cobra

    if setup["loader"] == "bigg_json":
        return load_bigg_model(cache, setup["model"])
    if setup["loader"] != "zipped_sbml":
        raise ValueError(f"Unsupported loader {setup['loader']}")
    source = setup["source"]
    path = cache.fetch(source["url"], source["path"])
    if (
        source.get("md5")
        and hashlib.md5(path.read_bytes()).hexdigest() != source["md5"]
    ):
        raise ValueError(f"{path}: archive checksum mismatch")
    with zipfile.ZipFile(path) as archive:
        xml = archive.read(source["member"]).decode()
        if member := setup.get("drop_group_member"):
            xml = re.sub(
                rf'<groups:member [^>]*groups:idRef="{re.escape(member)}"[^>]*/>',
                "",
                xml,
            )
        model = cobra.io.read_sbml_model(xml)
        if table := setup.get("medium_table"):
            for reaction in model.reactions:
                if table["reset_name_contains"] in (reaction.name or ""):
                    reaction.bounds = table["reset_lower"], table["reset_upper"]
            with io.TextIOWrapper(archive.open(table["member"])) as fh:
                for row in csv.DictReader(fh):
                    rid = row[table["reaction_column"]].removeprefix(
                        table.get("reaction_prefix", "")
                    )
                    model.reactions.get_by_id(rid).bounds = (
                        float(row[table["lower_column"]]),
                        float(row[table["upper_column"]]),
                    )
    return model
