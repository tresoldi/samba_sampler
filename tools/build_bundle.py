"""
Builds the SAMBA runtime bundle from glottogenera (docs/guide/bundle.md):

    data/bundle/manifest.json      versions, sources, models, flags, SHA-256 of every file
    data/bundle/languages.tsv      one row per language: coordinates, family,
                                   macroareas, genera of every model, availability flags
    data/bundle/trees/<model>.nwk  each model's tree, with branch lengths

Every in-scope language of glottogenera (Glottolog 5.3) is a row. A model's
tree has the model's node values as heights: a node's height is the largest
value at or below it (so heights never decrease towards the root), languages
are at height 0, and nodes joining Glottolog families are dropped, so that the
families meet at a common root just above the largest height.

Availability flags are 1 when the language, or one of its dialects, is in the
source at the pinned version. Sources are downloaded into data/sources/ and
checked against their SHA-256.

    python tools/build_bundle.py [--glottogenera PATH_TO_REPOSITORY]
"""

import argparse
import csv
import hashlib
import io
import json
import sys

sys.setrecursionlimit(100000)
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "bundle"
SOURCES = ROOT / "data" / "sources"
BUNDLE_FORMAT = 1
ROOT_MARGIN = 0.05  # the common root sits 5% above the largest height
DIGITS = 6

# Sources of availability flags: a CLDF LanguageTable with a Glottocode column.
FLAG_SOURCES = {
    "grambank": {
        "title": "Grambank",
        "version": "v1.0.3",
        "url": "https://raw.githubusercontent.com/grambank/grambank/v1.0.3/cldf/languages.csv",
        "sha256": "25042195d5fb84806fba3877fd47ad47b4946c84e32a822adcf5bb4832a5b416",
        "licence": "CC-BY-4.0",
        "citation": "Skirgård et al. 2023. Grambank reveals the importance of genealogical constraints on "
        "linguistic diversity and highlights the impact of language loss. Science Advances 9(16). "
        "doi:10.1126/sciadv.adg6175",
    },
    "phoible": {
        "title": "PHOIBLE",
        "version": "v2.0.1",
        "url": "https://raw.githubusercontent.com/cldf-datasets/phoible/v2.0.1/cldf/languages.csv",
        "sha256": "88dffcc3f81c1d6bed493c923917804c893c07168784037518fd46d0a005c257",
        "licence": "CC-BY-SA-3.0",
        "citation": "Moran, Steven & McCloy, Daniel (eds.) 2019. PHOIBLE 2.0. Jena: Max Planck Institute "
        "for the Science of Human History. https://phoible.org",
    },
    "lexibank": {
        "title": "Lexibank (lexibank-analysed)",
        "version": "v2.2",
        "url": "https://raw.githubusercontent.com/lexibank/lexibank-analysed/v2.2/cldf/languages.csv",
        "sha256": "324471478232de35c6d2840abd1e56fa602ea3fa5038b7da9e9e272678b19e42",
        "licence": "CC-BY-4.0",
        "citation": "List, Johann-Mattis et al. 2022. Lexibank, a public repository of standardized wordlists "
        "with computed phonological and lexical features. Scientific Data 9: 316. "
        "doi:10.1038/s41597-022-01432-0",
    },
}


def fetch(name: str, spec: dict) -> bytes:
    path = SOURCES / f"{name}-{spec['version']}-languages.csv"
    if not path.exists():
        SOURCES.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(spec["url"], timeout=60) as resp:
            path.write_bytes(resp.read())
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != spec["sha256"]:
        raise SystemExit(f"{path}: SHA-256 {digest}, expected {spec['sha256']}")
    return data


def language_of(glottolog, inscope: set) -> dict:
    """{glottocode of a language or dialect: its in-scope language}."""
    out = {}
    for gc in glottolog.by_gc:
        if gc in inscope:
            out[gc] = gc
            continue
        for anc in reversed(glottolog.ancestors(gc)):
            if anc in inscope:
                out[gc] = anc
                break
    return out


def newick(parent: dict, values: dict, leaves: list) -> tuple:
    """
    The Newick text of the tree and the height of its root. A node's height is
    the largest finite value at or below it; nodes with an infinite value (those
    joining families) are dropped, so their children hang from the common root.
    """
    inf = float("inf")
    par = {}
    for node, p in parent.items():
        if values.get(node) == inf:
            continue
        while p is not None and values.get(p) == inf:
            p = parent.get(p)
        par[node] = p
    children = {}
    for node, p in sorted(par.items()):
        children.setdefault(p, []).append(node)
    leaf_set = set(leaves)
    height = {}

    def measure(node):
        v = values.get(node)
        own = v if v is not None and v != inf and node not in leaf_set else 0.0
        h = max([own] + [measure(k) for k in children.get(node, [])])
        height[node] = round(h, DIGITS)
        return h

    roots = children.get(None, [])
    top = max(measure(r) for r in roots)
    root_h = round(top * (1 + ROOT_MARGIN), DIGITS) if top > 0 else 1.0

    def write(node, up):
        kids = children.get(node, [])
        here = root_h if node is None else height[node]
        inner = "(" + ",".join(write(k, here) for k in kids) + ")" if kids else ""
        if node is None:
            return inner
        return f"{inner}{node}:{up - here:.{DIGITS}f}"

    return write(None, root_h) + ";\n", root_h


# Dryer's (1992: 83) six areas from Glottolog's macroareas and families. His key: "Africa includes
# Semitic languages of southwest Asia"; "SEAsia&Oc = Southeast Asia (Sino-Tibetan, Thai, and
# Mon-Khmer) and Oceania (Austronesian)", with Munda in Eurasia (Miestamo et al. 2016: 240);
# "Aus-NewGui = Australia and New Guinea, excluding Austronesian languages of New Guinea"; "SAmer =
# South America, including languages in Central America except Mayan and Aztecan languages".
# Hmong-Mien goes with Southeast Asia, and the Central American families are named, since Glottolog
# puts Central America in North America (docs/guide/bundle.md).
DRYER_SEAO = {"Sino-Tibetan", "Tai-Kadai", "Austroasiatic", "Austronesian", "Hmong-Mien"}
DRYER_CENTRAL = {"Chibchan", "Misumalpan", "Lencan", "Jicaquean", "Xincan"}
MUNDA = "mund1335"


def dryer_area(macroarea: str, family: str, ancestors: set) -> str:
    first = macroarea.split(";")[0]
    if family == "Afro-Asiatic":
        return "Africa"
    if family in DRYER_SEAO and MUNDA not in ancestors:
        return "Southeast Asia & Oceania"
    if first in ("Australia", "Papunesia"):
        return "Australia-New Guinea"
    if first == "North America" and family in DRYER_CENTRAL:
        return "South America"
    return first


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--glottogenera", type=Path, required=True,
                    help="the glottogenera repository (for the release parameters and WALS)")
    args = ap.parse_args()

    import glottogenera
    from glottogenera import tree as gt
    from glottogenera.divergence import ENVELOPE_RULE, envelope
    from glottogenera.glottolog import Glottolog
    from glottogenera.models import MODELS

    glottolog = Glottolog.load()
    inscope_rows = sorted(glottolog.in_scope_languages(), key=lambda r: r["glottocode"])
    inscope = [r["glottocode"] for r in inscope_rows]
    inscope_set = set(inscope)
    to_language = language_of(glottolog, inscope_set)

    models = [m for m in MODELS.values() if m.kind == "release" or glottogenera._folder(m.id).exists()]
    trees = {}
    genera = {}
    manifest_models = []
    for m in models:
        if m.kind == "release":
            measured = {r["node"]: {"D": float(r["crown_divergence"])} for r in glottogenera.load_nodes()}
            t = glottolog.tree()
            values = envelope(glottolog, measured, ENVELOPE_RULE)
            parent = {n: p for n, p in t.parent.items()}
        else:
            rows = list(csv.DictReader((glottogenera._folder(m.id) / "nodes.tsv").open(encoding="utf-8"),
                                       delimiter="\t"))
            t = gt.Tree({r["node"]: r["parent"] or None for r in rows}, inscope)
            values = gt.cut_values(t, {r["node"]: float(r["value"]) for r in rows if r["value"] != ""})
            parent = dict(t.parent)
        # only the nodes above in-scope languages
        needed = set()
        for leaf in inscope:
            n = leaf
            while n is not None and n not in needed:
                needed.add(n)
                n = parent.get(n)
        parent = {n: p for n, p in parent.items() if n in needed}
        text, root_h = newick(parent, values, inscope)
        trees[m.id] = text
        genera[m.id] = {r["glottocode"]: r["genus_id"] for r in glottogenera.load_genera(model=None if m.kind == "release" else m.id)}
        if m.kind == "release":
            params = json.loads((args.glottogenera / "data" / "params.json").read_text(encoding="utf-8"))
            threshold = params["divergence"]["delta"]
        else:
            threshold = glottogenera.load_model_params(m.id)["calibration"]["threshold"]
        manifest_models.append({
            "id": m.id, "title": m.title, "kind": m.kind, "units": m.units, "threshold": threshold,
            "root_height": root_h, "genus_column": "genus" if m.kind == "release" else f"genus.{m.id}",
            "citation": m.citation,
        })

    # WALS: the genus of every language WALS maps to Glottolog (as in glottogenera's calibration)
    from glottogenera.config import sources_dir
    from glottogenera.wals import load_wals, wals_eval_set

    wals = wals_eval_set(glottolog, load_wals(sources_dir(args.glottogenera / "data")))
    release = {r["glottocode"]: r for r in glottogenera.load_genera()}

    flags = {}
    flag_meta = {}
    for name, spec in FLAG_SOURCES.items():
        data = fetch(name, spec).decode("utf-8")
        have, unmapped = set(), 0
        for row in csv.DictReader(io.StringIO(data)):
            gc = (row.get("Glottocode") or "").strip()
            if not gc:
                continue
            lang = to_language.get(gc)
            if lang is None:
                unmapped += 1
                continue
            have.add(lang)
        flags[name] = have
        flag_meta[name] = {k: spec[k] for k in ("title", "version", "url", "sha256", "licence", "citation")}
        flag_meta[name]["languages"] = len(have)
        flag_meta[name]["glottocodes_not_mapped"] = unmapped

    columns = ["id", "name", "latitude", "longitude", "iso", "family", "family_name", "macroarea", "genus",
               "genus_name", "dryer_area"] + [f"genus.{m['id']}" for m in manifest_models if m["kind"] != "release"] + [
               "wals_genus", "glottolog", "asjp", "wals"] + list(FLAG_SOURCES)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "trees").mkdir(exist_ok=True)
    lines = ["\t".join(columns)]
    gparent = glottolog.tree().parent

    def ancestors(gc):
        out, n = set(), gc
        while n is not None:
            out.add(n)
            n = gparent.get(n)
        return out

    for r in inscope_rows:
        gc = r["glottocode"]
        fam = glottolog.family_gc(gc)
        rel = release[gc]
        row = {
            "id": gc, "name": r["name"], "latitude": r["latitude"], "longitude": r["longitude"],
            "iso": r["iso"], "family": fam, "family_name": glottolog.name(fam) if fam != gc else r["name"],
            "macroarea": r["macroareas"], "genus": rel["genus_id"], "genus_name": rel["genus_name"],
            "dryer_area": dryer_area(r["macroareas"], glottolog.name(fam) if fam != gc else "", ancestors(gc)),
            "wals_genus": wals.get(gc, ""), "glottolog": "1", "asjp": rel["has_usable_wordlist"],
            "wals": "1" if gc in wals else "0",
        }
        for m in manifest_models:
            if m["kind"] != "release":
                row[f"genus.{m['id']}"] = genera[m["id"]][gc]
        for name in FLAG_SOURCES:
            row[name] = "1" if gc in flags[name] else "0"
        for k, v in row.items():
            if "\t" in str(v) or "\n" in str(v):
                raise SystemExit(f"{gc}: a tab or line break in {k}")
        lines.append("\t".join(str(row[c]) for c in columns))
    (OUT / "languages.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    for mid, text in trees.items():
        (OUT / "trees" / f"{mid}.nwk").write_text(text, encoding="utf-8")

    files = {"languages.tsv": sha256(OUT / "languages.tsv")}
    files.update({f"trees/{mid}.nwk": sha256(OUT / "trees" / f"{mid}.nwk") for mid in trees})
    manifest = {
        "format": BUNDLE_FORMAT,
        "name": f"glottogenera-{glottogenera.__version__}",
        "glottogenera": glottogenera.__version__,
        "glottolog": "5.3",
        "languages": len(inscope_rows),
        "columns": columns,
        "models": manifest_models,
        "default_tree": "glottolog-asjp",
        "tree_heights": "the largest model value at or below each node; families meet at a common root "
                        f"{ROOT_MARGIN:.0%} above the largest height",
        "flags": {
            "glottolog": {"title": "Glottolog", "version": "5.3", "languages": len(inscope_rows)},
            "asjp": {"title": "ASJP (a usable 40-concept wordlist, as in glottogenera)",
                     "languages": sum(1 for r in release.values() if r["has_usable_wordlist"] == "1")},
            "wals": {"title": "WALS (mapped to Glottolog as in glottogenera)", "languages": len(wals)},
            **flag_meta,
        },
        "files": files,
    }
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"{len(inscope_rows)} languages; trees: {', '.join(trees)}; flags: "
          + ", ".join(f"{k} {v['languages']}" for k, v in manifest["flags"].items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
