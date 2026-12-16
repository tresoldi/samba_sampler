"""The WebAssembly build gives the samples and the measures of the Python build, bit for bit."""

import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import samba_sampler as samba

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
from wasm_inputs import inputs_hash


def test_wasm_build_is_current():
    info = dict(line.split(" ", 1) for line in (ROOT / "web" / "BUILD_INFO").read_text().splitlines())
    assert info["inputs"] == inputs_hash(), "web/samba.wasm is stale: run web/build-wasm.sh"


@pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")
def test_wasm_matches_python():
    out = json.loads(subprocess.run(["node", str(ROOT / "tests" / "wasm" / "golden.cjs")], check=True,
                                    capture_output=True, text=True).stdout)
    golden = json.loads((ROOT / "tests" / "golden" / "samples.json").read_text())
    world = samba.load()
    assert out["version"] == samba._native.version()
    for case, got in zip(golden["cases"], out["cases"], strict=True):
        assert got["samples"] == case["samples"], case["params"]
        py = world.sample(**case["params"])
        assert got["recipe"] == py.recipe
        ev = world.evaluate(py.ids, baseline=50, seed=1, distance="tree,geo", between="0.5")
        assert set(ev) == set(got["evaluation"])
        for k, v in ev.items():
            w = got["evaluation"][k]
            assert (w is None and math.isnan(v)) or w == v, (case["params"], k, v, w)
    assert out["errors"] == [["SambaError", "infeasible request"]]
    assert out["great_circle"] == samba.great_circle_km(59.8586, 17.6389, -33.8688, 151.2093)


def test_r_copies_are_current():
    """r/ carries copies of the C core, the bundle and the golden samples (tools/sync_r_sources.py)."""
    res = subprocess.run([sys.executable, str(ROOT / "tools" / "sync_r_sources.py"), "--check"],
                         check=False, capture_output=True, text=True)
    assert res.returncode == 0, res.stdout
