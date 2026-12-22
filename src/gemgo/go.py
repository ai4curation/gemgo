"""The Gene Ontology, read from go-basic OBO: names and is_a/part_of ancestry."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

from gemgo import fetch
from gemgo.fetch import Cache

ANCESTRY_RELATIONS = {"part_of"}


class GoGraph:
    """GO term names and their is_a and part_of ancestors."""

    def __init__(self, names: dict[str, str], parents: dict[str, set[str]]) -> None:
        self.names = names
        self.parents = parents
        self._anc: dict[str, frozenset[str]] = {}

    @classmethod
    def from_obo(cls, path: Path) -> GoGraph:
        """Read a GO OBO file, keeping ``is_a`` and ``relationship: part_of``.

        >>> import tempfile, os
        >>> text = '''[Term]
        ... id: GO:2
        ... name: mitochondrial matrix
        ... relationship: part_of GO:1 ! mitochondrion
        ...
        ... [Term]
        ... id: GO:1
        ... name: mitochondrion
        ... is_a: GO:0 ! organelle
        ... '''
        >>> with tempfile.NamedTemporaryFile("w", suffix=".obo", delete=False) as fh:
        ...     _ = fh.write(text)
        >>> g = GoGraph.from_obo(Path(fh.name)); os.unlink(fh.name)
        >>> sorted(g.ancestors("GO:2"))
        ['GO:0', 'GO:1', 'GO:2']
        >>> g.label("GO:1")
        'mitochondrion'
        """
        names: dict[str, str] = {}
        parents: dict[str, set[str]] = defaultdict(set)
        cur = None
        in_term = False
        with path.open() as fh:
            for line in fh:
                line = line.rstrip("\n")
                if line.startswith("["):
                    in_term = line == "[Term]"
                    cur = None
                elif not in_term:
                    continue
                elif line.startswith("id: "):
                    cur = line[4:].strip()
                elif cur is None:
                    continue
                elif line.startswith("name: "):
                    names[cur] = line[6:].strip()
                elif line.startswith("is_a: "):
                    parents[cur].add(line.split()[1])
                elif line.startswith("relationship: "):
                    rel, target = line.split()[1:3]
                    if rel in ANCESTRY_RELATIONS:
                        parents[cur].add(target)
        return cls(names, dict(parents))

    @classmethod
    def load(cls, cache: Cache) -> GoGraph:
        """Read go-basic from the download cache, fetching it once."""
        return cls.from_obo(fetch.fetch_go_basic(cache))

    def label(self, term: str) -> str | None:
        """The term's GO name, or None if GO does not have it."""
        return self.names.get(term)

    def ancestors(self, term: str) -> frozenset[str]:
        """The term and every term above it through is_a and part_of."""
        if term not in self._anc:
            stack, seen = [term], set()
            while stack:
                t = stack.pop()
                if t not in seen:
                    seen.add(t)
                    stack.extend(self.parents.get(t, ()))
            self._anc[term] = frozenset(seen)
        return self._anc[term]

    def within(self, term: str, other: str) -> bool:
        """Whether ``term`` is ``other`` or lies below it."""
        return other in self.ancestors(term)
