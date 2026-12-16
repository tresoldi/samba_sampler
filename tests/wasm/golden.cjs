// Draws the golden samples (tests/golden/samples.json) and evaluates them with
// the WebAssembly build under Node, printing JSON for python/tests/test_wasm.py.
//   node tests/wasm/golden.cjs
const fs = require("fs");
const path = require("path");
const root = path.join(__dirname, "..", "..");
const createSamba = require(path.join(root, "web", "samba.js"));
const { Samba } = require(path.join(root, "web", "samba-api.js"));

(async () => {
  const samba = await Samba.create(createSamba);
  const bundle = path.join(root, "data", "bundle");
  await samba.loadBundle("", async (name) => fs.readFileSync(path.join(bundle, name), "utf8"));
  const golden = JSON.parse(fs.readFileSync(path.join(root, "tests", "golden", "samples.json"), "utf8"));
  const out = { version: samba.version, cases: [], errors: [] };
  for (const c of golden.cases) {
    const r = samba.sample(c.params);
    const e = samba.evaluate(r.samples[0], { baseline: 50, seed: 1, distance: "tree,geo", between: "0.5" });
    out.cases.push({ samples: r.samples, recipe: r.recipe, evaluation: e });
  }
  try {
    samba.sample({ strategy: "random", k: 5, where: { macroarea: "Atlantis" } });
  } catch (err) {
    out.errors.push([err.name, err.status]);
  }
  out.great_circle = samba.greatCircleKm(59.8586, 17.6389, -33.8688, 151.2093);
  samba.free();
  process.stdout.write(JSON.stringify(out));
})().catch((e) => {
  console.error(e);
  process.exit(1);
});
