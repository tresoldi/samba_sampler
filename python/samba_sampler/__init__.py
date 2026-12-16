"""
SAMBA: language samples, drawn and evaluated.

    import samba_sampler as samba
    world = samba.load()                         # the bundled dataset (glottogenera)
    result = world.sample("genus", k=100, seed=1)
    result.ids                                   # glottocodes
    world.evaluate(result.ids, baseline=1000)    # measures and percentiles

Every computation is in the C library (include/samba.h); this package loads
data and translates parameters. See docs/guide/ for the strategies, the
parameters and the measures.
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from . import _native

__version__ = "1.0.0.dev0"
__all__ = ["STRATEGIES", "Dataset", "Result", "SambaError", "bundle_path", "great_circle_km", "load"]

STRATEGIES = ("random", "genus", "family", "greedy-pd", "maxmin", "samba", "samba-progressive", "weighted", "grid",
              "quota", "gm", "dv", "perkins")


class SambaError(ValueError):
    """A request the C library refused: ``args`` are (message, status)."""

    @property
    def status(self) -> str:
        return self.args[1] if len(self.args) > 1 else ""

    def __str__(self) -> str:
        return f"{self.args[0]} ({self.status})" if len(self.args) > 1 else super().__str__()


_native._set_error(SambaError)


def bundle_path() -> Path:
    """The bundled data: inside the installed package, or data/bundle/ of a source checkout."""
    here = Path(__file__).resolve().parent
    for candidate in (here / "bundle", here.parent.parent / "data" / "bundle"):
        if (candidate / "manifest.json").exists():
            return candidate
    raise FileNotFoundError("the SAMBA bundle was not found; build it with tools/build_bundle.py")


Value = str | int | float | Sequence[str] | Mapping[str, object]


def _param(key: str, value: Value) -> str:
    """A parameter value as the C library reads it."""
    if isinstance(value, bool):
        raise TypeError(f"{key}: booleans are not parameters")
    if isinstance(value, (int, float)):
        return repr(value) if isinstance(value, float) else str(value)
    if isinstance(value, str):
        return value
    if isinstance(value, Mapping):
        if key == "where":
            # {"macroarea": ["Africa", "Eurasia"], "family!": "aust1307"}
            clauses = []
            for col, vals in value.items():
                op = "!=" if col.endswith("!") else "="
                items = [vals] if isinstance(vals, str) else list(vals)
                clauses.append(f"{col.rstrip('!')}{op}{'|'.join(items)}")
            return ",".join(clauses)
        if key == "distance":
            # {"tree": 1, "geo": 0.5}
            return ",".join(f"{src}*{w!r}" if w != 1 else src for src, w in value.items())
        raise TypeError(f"{key}: a mapping is only accepted for where and distance")
    return ",".join(str(v) for v in value)


@dataclass
class Result:
    """The samples drawn, as identifiers, and the recipe that reproduces them."""

    samples: list[list[str]]
    recipe: str

    @property
    def ids(self) -> list[str]:
        """The first (usually only) sample."""
        return self.samples[0]

    def __iter__(self):
        return iter(self.samples)

    def __len__(self) -> int:
        return len(self.samples)


class Dataset:
    """Languages, attributes, trees and matrices that samples are drawn from."""

    def __init__(self, languages: str | bytes, label: str = "", trees: Mapping[str, str] | None = None,
                 matrices: Mapping[str, str] | None = None, manifest: dict | None = None):
        self._c = _native.Dataset()
        self._c.load_languages(languages)
        if label:
            self._c.set_label(label)
        for name, text in (trees or {}).items():
            self._c.add_tree(name, text)
        for name, text in (matrices or {}).items():
            self._c.add_matrix(name, text)
        self.label = label
        self.manifest = manifest or {}
        self._ids = self._c.ids()
        self._index = {x: i for i, x in enumerate(self._ids)}

    @classmethod
    def from_files(cls, languages: Path, trees: Mapping[str, Path] | None = None,
                   matrices: Mapping[str, Path] | None = None, label: str = "") -> Dataset:
        """A user dataset: a TSV of languages (first column the identifier), Newick trees, TSV matrices."""
        read = lambda p: Path(p).read_text(encoding="utf-8")
        return cls(read(languages), label or Path(languages).name,
                   {k: read(v) for k, v in (trees or {}).items()}, {k: read(v) for k, v in (matrices or {}).items()})

    @property
    def ids(self) -> list[str]:
        return list(self._ids)

    @property
    def trees(self) -> list[str]:
        return self._c.trees()

    def column(self, name: str) -> list[str]:
        """The values of an attribute column, in the order of ``ids``."""
        return self._c.column(name)

    def add_tree(self, name: str, newick: str) -> None:
        self._c.add_tree(name, newick)

    def add_matrix(self, name: str, tsv: str) -> None:
        """A distance matrix as TSV rows: id1, id2, distance."""
        self._c.add_matrix(name, tsv)

    def __len__(self) -> int:
        return len(self._ids)

    def _indexes(self, ids: Iterable[str]) -> list[int]:
        out = []
        for x in ids:
            if x not in self._index:
                raise SambaError(f"unknown language {x}", "unknown name")
            out.append(self._index[x])
        return out

    def sample(self, strategy: str = "random", **params: Value) -> Result:
        """
        Draws ``samples`` samples (default 1) with a strategy (see STRATEGIES)
        and parameters such as k, seed, where, require, max_per_genus, tree,
        distance, scaling (docs/guide/parameters.md).
        """
        args = {"strategy": strategy, **{k: _param(k, v) for k, v in params.items()}}
        samples, recipe = _native.sample(self._c, args)
        return Result([[self._ids[i] for i in s] for s in samples], recipe)

    def evaluate(self, ids: Iterable[str], **params: Value) -> dict[str, float]:
        """
        Measures of a sample: coverage of genera, families and macroareas,
        duplicates, phylogenetic diversity (pd, mpd, mntd) on ``tree``,
        geographic spread, the ``distance`` score, and with ``baseline=N``
        their percentiles among N random samples of the same size.
        """
        args = {k: _param(k, v) for k, v in params.items()}
        return _native.evaluate(self._c, args, self._indexes(ids))


def load(path: str | Path | None = None) -> Dataset:
    """The bundled dataset, or a bundle directory (manifest.json, languages.tsv, trees/)."""
    folder = Path(path) if path else bundle_path()
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
    languages = (folder / "languages.tsv").read_text(encoding="utf-8")
    trees = {m["id"]: (folder / "trees" / f"{m['id']}.nwk").read_text(encoding="utf-8") for m in manifest["models"]}
    return Dataset(languages, manifest["name"], trees, manifest=manifest)


def great_circle_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """The great-circle distance SAMBA uses, identical on every platform."""
    return _native.great_circle_km(lat1, lon1, lat2, lon2)
