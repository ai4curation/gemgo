"""The FlyBase tables, which are pinned to one release."""

from __future__ import annotations

import gzip
from pathlib import Path

from gemgo.fetch import Cache
from gemgo.genefunction import flybase_uniprot
from gemgo.models import FlyIds


def test_tables_come_from_the_pinned_release(tmp_path: Path) -> None:
    """``releases/current`` stops holding these files when FlyBase moves on."""
    folder = tmp_path / "fly" / "flybase_2026_04"
    folder.mkdir(parents=True)
    names = [f"fbgn_{t}_fb_2026_04.tsv.gz" for t in ("annotation_ID", "NAseq_Uniprot")]
    for name in names:
        (folder / name).write_bytes(gzip.compress(b""))
    cache = Cache(tmp_path)
    FlyIds(cache)
    flybase_uniprot(cache)
    base = "https://s3ftp.flybase.org/releases/FB2026_04/precomputed_files/genes"
    assert sorted(cache.fetched.values()) == sorted(f"{base}/{n}" for n in names)
