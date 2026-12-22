"""The identifiers by which loaders join model genes to gene function records."""

from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import MagicMock

from gemgo.fetch import Cache
from gemgo.models import load_bigg


def test_imm904_genes_join_as_uniprot_writes_them(tmp_path: Path) -> None:
    """BiGG writes the locus YBR058C-A as YBR058C_A."""
    model = {
        "metabolites": [{"id": f"{m}_c", "compartment": "c"} for m in "ab"],
        "reactions": [
            {
                "id": "R",
                "metabolites": {"a_c": -1, "b_c": 1},
                "gene_reaction_rule": "YBR058C_A and YAL038W",
            }
        ],
    }
    (tmp_path / "iMM904.json").write_text(json.dumps(model))
    data = load_bigg(Cache(tmp_path), "iMM904", MagicMock())
    assert data.gene_keys == {
        "YBR058C_A": ["OLN:YBR058C-A"],
        "YAL038W": ["OLN:YAL038W"],
    }
