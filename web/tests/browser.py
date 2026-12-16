"""
Browser check of the web tool, served with a strict Content-Security-Policy
(scripts, styles, workers and requests only from the site; WebAssembly
allowed): the data load, a sample is drawn and measured, its languages and
recipe agree with the Python package, a list is evaluated, own data load,
and the exports download. Usage:

    python tools/build_site.py --out build/site
    uv run --no-project --with playwright python web/tests/browser.py build/site [screenshots-dir]
"""

import functools
import http.server
import json
import os
import subprocess
import sys
import threading
from pathlib import Path
from typing import ClassVar

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[2]
SITE = Path(sys.argv[1]).resolve()
SHOTS = Path(sys.argv[2]) if len(sys.argv) > 2 else None
CSP = ("default-src 'self'; script-src 'self' 'wasm-unsafe-eval'; style-src 'self'; img-src 'self' data: blob:; "
       "worker-src 'self'; connect-src 'self'; object-src 'none'; base-uri 'none'")


class Handler(http.server.SimpleHTTPRequestHandler):
    extensions_map: ClassVar[dict[str, str]] = {**http.server.SimpleHTTPRequestHandler.extensions_map, ".wasm": "application/wasm"}

    def end_headers(self):
        self.send_header("Content-Security-Policy", CSP)
        super().end_headers()

    def log_message(self, *args):
        pass


def serve():
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Handler, directory=str(SITE)))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    return httpd, f"http://127.0.0.1:{httpd.server_address[1]}/"


def expected(strategy, **params):
    """The Python package's sample (in the project's environment, PYTHON or .venv)."""
    python = os.environ.get("PYTHON", str(ROOT / ".venv" / "bin" / "python"))
    code = ("import json, sys, samba_sampler as s; a = json.loads(sys.argv[1]); "
            "r = s.load().sample(a.pop('strategy'), **a); print(json.dumps({'ids': r.ids, 'recipe': r.recipe}))")
    out = subprocess.run([python, "-c", code, json.dumps({"strategy": strategy, **params})],
                         capture_output=True, text=True, check=True).stdout
    return json.loads(out)


def main() -> int:
    errors = []
    httpd, base = serve()

    def shot(page, name):
        if SHOTS:
            SHOTS.mkdir(parents=True, exist_ok=True)
            page.screenshot(path=str(SHOTS / f"{name}.png"))

    with sync_playwright() as p:
        browser = p.chromium.launch()
        page = browser.new_page(viewport={"width": 1366, "height": 900}, accept_downloads=True)
        page.on("pageerror", lambda e: errors.append(f"pageerror: {e}"))
        page.on("console", lambda m: m.type == "error" and errors.append(f"console: {m.text}"))

        # a permalink: gm, k = 50, seed 7, only Grambank languages
        page.goto(base + "#mode=sample&strategy=gm&k=50&seed=7&require=grambank&baseline=100")
        page.wait_for_selector("table.measures td.pct .pbar", timeout=60000)
        shot(page, "sample")
        # the legend: gm on Grambank repeats families, which get their own colours
        if page.locator("#legend-items .swatch").count() < 2:
            errors.append("no family legend")
        page.select_option("#colour-by", "macroarea")
        if "Africa" not in page.inner_text("#legend-items"):
            errors.append("no macroarea legend")
        page.select_option("#colour-by", "family")
        page.click("[data-tab=methods]")
        methods = page.inner_text(".tabbody")
        for want_text in ("Genus–Macroarea method (Miestamo et al. 2016)", "with data in Grambank", "random seed was 7",
                          "Against 100 random samples", "Miestamo, Matti, Dik Bakker & Antti Arppe. 2016.",
                          "Tresoldi 2026b", "Tresoldi, Tiago. 2026a. Glottogenera: Defining"):
            if want_text not in methods:
                errors.append(f"methods text lacks {want_text!r}")
        shot(page, "methods")
        with page.expect_download() as d:
            page.click("[data-download=methods]")
        if "References" not in Path(d.value.path()).read_text(encoding="utf-8"):
            errors.append("methods download has no references")
        page.click("[data-tab=recipe]")
        recipe = page.inner_text("#recipe-text")
        want = expected("gm", k=50, seed=7, require="grambank")
        if recipe.strip() != want['recipe'].strip():
            errors.append(f"recipe differs:\n{recipe}\n---\n{want['recipe']}")
        with page.expect_download() as d:
            page.click("[data-download=tsv]")
        rows = Path(d.value.path()).read_text(encoding="utf-8").splitlines()[1:]
        got = sorted(r.split("\t")[0] for r in rows)
        if got != sorted(want['ids']):
            errors.append(f"languages differ: {len(got)} vs {len(want['ids'])}")
        page.click("[data-tab=code]")
        if "world.sample(\"gm\"" not in page.inner_text(".tabbody"):
            errors.append("no Python snippet")
        for kind in ("geojson", "measures", "recipe"):
            with page.expect_download() as d:
                page.click(f"[data-download={kind}]")
            if not Path(d.value.path()).stat().st_size:
                errors.append(f"empty {kind} download")

        # several samples, disjoint, with the form
        page.goto(base)
        page.wait_for_selector("#run:not([disabled])", timeout=60000)
        page.select_option("#strategy", "perkins")
        page.fill("#k", "0")
        page.fill("#cell", "20")
        page.fill("#samples", "3")
        page.fill("#max_uses", "1")
        page.click("#run")
        page.wait_for_selector(".samples button[data-sample='2']", timeout=60000)
        page.wait_for_selector("table.measures td.pct .pbar", timeout=60000)
        page.click("[data-sample='2']")
        page.wait_for_selector("[data-sample='2'].on")
        page.wait_for_selector("table.measures td.pct .pbar", timeout=60000)
        shot(page, "perkins")

        # every strategy draws without an error
        options = page.locator("#strategy option")
        for st in [options.nth(i).get_attribute("value") for i in range(options.count())]:
            page.select_option("#strategy", st)
            page.fill("#samples", "1")
            page.fill("#k", "20")
            page.fill("#baseline", "20")
            page.click("#run")
            page.wait_for_selector("#run:not([disabled])", timeout=60000)
            if "error" in (page.get_attribute("#status", "class") or ""):
                errors.append(f"{st}: {page.inner_text('#status')}")

        # a list, with a name, an ISO code, a glottocode and an unknown word
        page.click("[data-mode=evaluate]")
        page.fill("#list", "English, fra, mand1415, nonsense")
        page.click("#run")
        page.wait_for_selector("table.measures td.pct .pbar", timeout=60000)
        if "not found: nonsense" not in page.inner_text("#list-status"):
            errors.append("unknown word not reported")
        if "3 languages" not in page.inner_text("#list-status"):
            errors.append("list not resolved: " + page.inner_text("#list-status"))
        shot(page, "evaluate")

        # own data
        page.click("[data-mode=data]")
        tmp = SITE.parent / "own-test"
        tmp.mkdir(exist_ok=True)
        (tmp / "langs.tsv").write_text(
            "id\tname\tlatitude\tlongitude\tfamily\tgenus\tmacroarea\n"
            "a1\tA one\t10\t10\tA\tA1\tAfrica\na2\tA two\t11\t11\tA\tA2\tAfrica\n"
            "b1\tB one\t-20\t140\tB\tB1\tAustralia\nc1\tC one\t50\t-100\tC\tC1\tNorth America\n", encoding="utf-8")
        (tmp / "toy.nwk").write_text("((a1:1,a2:1):1,b1:2,c1:2);", encoding="utf-8")
        page.set_input_files("#own-languages", str(tmp / "langs.tsv"))
        page.set_input_files("#own-trees", str(tmp / "toy.nwk"))
        page.click("#use-own")
        page.wait_for_selector("#form:not([hidden]) #run:not([disabled])", timeout=30000)
        if "4 languages" not in page.inner_text("#dataset"):
            errors.append("own data not in use: " + page.inner_text("#dataset"))
        page.select_option("#strategy", "family")
        page.fill("#k", "0")
        page.fill("#baseline", "10")
        page.click("#run")
        page.wait_for_selector("table.measures", timeout=30000)
        page.click("[data-tab=languages]")
        if page.locator("table.langs tbody tr").count() != 3:
            errors.append("own data: family k=0 is not 3 languages")

        page.click("[data-mode=about]")
        page.wait_for_selector("#strategy-list dt")
        shot(page, "about")
        browser.close()
    httpd.shutdown()
    for e in errors:
        print(e)
    print("ok" if not errors else f"{len(errors)} problems")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
