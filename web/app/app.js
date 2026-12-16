/*
 * The SAMBA web tool: a form, a map and the measures, over worker.js (the
 * WebAssembly build). No server code; the page state is in the URL's hash.
 */
/* global L */
"use strict";

const STRATEGIES = [
  ["random", "Random", "Languages drawn at random, with the filters and caps."],
  ["genus", "One per genus", "Random genera, one random language from each (k = 0: every genus)."],
  ["family", "One per family", "Random families, one random language from each (k = 0: every family)."],
  ["perkins", "Perkins", "One language per family and per area (Perkins 1992), with equal-area grid cells for the areas (k = 0: as many as fit)."],
  ["gm", "Genus–Macroarea", "Miestamo et al. (2016): shares of Dryer's six areas in proportion to their genera, one language per genus, families in rotation."],
  ["quota", "Quotas", "Shares of k over the strata of a column (macroareas by default), in proportion to their genera, languages, or equal; one language per genus within each."],
  ["dv", "Diversity Value", "Rijkhoff et al. (1993): languages shared out down the tree by the diversity of each branch (provisional, after Cysouw 2005)."],
  ["greedy-pd", "Greedy PD", "Languages added one at a time, each the one that adds the most branch length of the tree."],
  ["maxmin", "Max-min dispersion", "Languages added one at a time, each the farthest from those already chosen, by the distance."],
  ["samba", "SAMBA", "The best of many random samples (candidates) by mean pairwise distance."],
  ["samba-progressive", "SAMBA progressive", "Languages added one at a time, each the best for mean distance among a random pool."],
  ["grid", "Grid", "Equal-area cells of the globe, one language from each of k random cells (k = 0: every cell)."],
  ["weighted", "Weighted", "Random draws with weights: tree weights (GSC), or the inverse size of the genus or family."],
];

const MEASURES = [
  ["Coverage", [
    ["size", "Languages", "", null],
    ["genera", "Genera", "", "genus_coverage"],
    ["families", "Families", "", "family_coverage"],
    ["macroareas", "Macroareas", "", "macroarea_coverage"],
    ["genus_duplicates", "Languages beyond one per genus", "lower is better", null, true],
    ["family_duplicates", "Languages beyond one per family", "lower is better", null, true],
  ]],
  ["Genealogy (on the tree)", [
    ["pd", "Phylogenetic diversity (PD)", "summed branch length to the root"],
    ["mpd", "Mean pairwise distance (MPD)", "almost constant when families meet at a common root"],
    ["mpd_within", "MPD within families", "pairs of the same family only"],
    ["mntd", "Mean nearest-neighbour distance", ""],
  ]],
  ["Geography (great circle)", [
    ["geo_mean_km", "Mean distance (km)", ""],
    ["geo_min_km", "Closest pair (km)", "a low percentile: closer than chance", null, true],
    ["geo_mntd_km", "Mean nearest-neighbour (km)", ""],
  ]],
  ["Score", [
    ["score", "Mean pairwise distance (scaled)", "the evaluation's distance"],
    ["score_within", "The same, within families", ""],
  ]],
];

const PALETTE = ["#d1495b", "#00798c", "#edae49", "#66a182", "#2e4057", "#8d96a3", "#a05195", "#f95d6a"];
// families with several languages in the sample (Tableau 10, without its grey)
const FAMILY_COLOURS = ["#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f", "#edc948", "#b07aa1", "#ff9da7", "#9c755f"];
const SINGLE = "#8c8c8c";
const OTHER = "#3b3b3b";
const MACRO_COLOURS = { Africa: "#e15759", Eurasia: "#4e79a7", Papunesia: "#59a14f", Australia: "#edc948", "North America": "#b07aa1", "South America": "#f28e2b" };

const S = {
  worker: null, calls: new Map(), next: 1,
  mode: "sample",
  data: null,          // {label, columns, rows, byId, manifest, own}
  result: null,        // {samples, recipe, params, evalParams}
  current: 0,          // the sample shown
  report: null,
  map: null, land: null, universeLayer: null, sampleLayer: null,
  colourBy: "family",  // family, macroarea or sample
};

const $ = (id) => document.getElementById(id);
const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);
const fmt = (v, d) => (v === null || v === undefined || Number.isNaN(v) ? "–" : Number(v).toLocaleString("en", { maximumFractionDigits: d, minimumFractionDigits: d }));

/* ---- the worker ---- */

function call(op, args) {
  return new Promise((resolve, reject) => {
    const id = S.next++;
    S.calls.set(id, { resolve, reject });
    S.worker.postMessage({ id, op, ...args });
  });
}

function startWorker() {
  S.worker = new Worker("worker.js");
  S.worker.onmessage = (e) => {
    const c = S.calls.get(e.data.id);
    if (!c) return;
    S.calls.delete(e.data.id);
    if (e.data.ok) c.resolve(e.data.value);
    else c.reject(new Error(e.data.error));
  };
  S.worker.onerror = (e) => status("The computation failed to start: " + (e.message || "worker error"), true);
}

/* ---- data ---- */

function parseTsv(text) {
  const lines = text.replace(/\r\n?/g, "\n").split("\n").filter((l) => l.length);
  const columns = lines[0].split("\t");
  const rows = lines.slice(1).map((l) => {
    const cells = l.split("\t");
    const row = {};
    columns.forEach((c, i) => { row[c] = cells[i] ?? ""; });
    row._lat = parseFloat(row.latitude);
    row._lon = parseFloat(row.longitude);
    return row;
  });
  return { columns, rows };
}

function setData(label, tsv, manifest, own) {
  const { columns, rows } = parseTsv(tsv);
  const id = columns[0];
  const byId = new Map(rows.map((r) => [r[id], r]));
  const byIso = new Map();
  const byName = new Map();
  for (const r of rows) {
    if (r.iso) byIso.set(r.iso.toLowerCase(), r);
    if (r.name) {
      const n = r.name.toLowerCase();
      byName.set(n, byName.has(n) ? null : r);   // ambiguous names resolve to nothing
    }
  }
  S.data = { label, columns, rows, idColumn: id, byId, byIso, byName, manifest, own };
  const located = rows.filter((r) => !Number.isNaN(r._lat)).length;
  $("dataset").innerHTML = `Data: <b>${esc(label)}</b> · ${rows.length.toLocaleString("en")} languages`
    + (manifest ? ` · Glottolog ${esc(manifest.glottolog)}` : "")
    + (located < rows.length ? ` · ${(rows.length - located).toLocaleString("en")} without coordinates` : "")
    + ` · <button type="button" class="link" data-goto="data">change</button>`;
  fillChoices();
  drawUniverse();
  S.result = null;
  S.report = null;
  $("out").innerHTML = "";
  $("run").disabled = false;
}

function isFlag(column) {
  let seen = 0;
  for (const r of S.data.rows) {
    const v = r[column];
    if (v !== "0" && v !== "1" && v !== "") return false;
    if (v === "1") seen++;
  }
  return seen > 0;
}

function distinctItems(column) {
  const set = new Set();
  for (const r of S.data.rows) for (const v of (r[column] || "").split(";")) if (v) set.add(v);
  return [...set].sort();
}

function fillChoices() {
  const d = S.data;
  const models = d.manifest ? d.manifest.models : (d.trees || []).map((t) => ({ id: t, title: t }));
  $("tree").innerHTML = models.length
    ? models.map((m) => `<option value="${esc(m.id)}" title="${esc(m.title)}">${esc(m.id)}${m.kind === "release" ? " (release)" : ""}</option>`).join("")
    : `<option value="">(no tree)</option>`;
  const genus = d.columns.filter((c) => c === "genus" || c.startsWith("genus.") || c === "wals_genus");
  $("genus").innerHTML = genus.length ? genus.map((c) => `<option>${esc(c)}</option>`).join("") : `<option value="genus">genus</option>`;
  const textColumns = d.columns.slice(1).filter((c) => !["name", "latitude", "longitude"].includes(c) && !isFlag(c));
  $("stratum").innerHTML = textColumns.map((c) => `<option${c === "macroarea" ? " selected" : ""}>${esc(c)}</option>`).join("");
  const flags = d.columns.slice(1).filter(isFlag);
  $("test").innerHTML = `<option value="">(none)</option>` + flags.map((c) => `<option>${esc(c)}</option>`).join("");
  const areas = d.columns.includes("macroarea") ? distinctItems("macroarea") : [];
  $("macroareas").innerHTML = "<legend>Macroareas</legend>" + (areas.length
    ? areas.map((a) => `<label class="check"><input type="checkbox" name="macroarea" value="${esc(a)}" checked> ${esc(a)}</label>`).join("")
    : `<span class="help">no macroarea column</span>`);
  $("flags").innerHTML = "<legend>Only languages with data in</legend>" + (flags.length
    ? flags.map((c) => `<label class="check"><input type="checkbox" name="require" value="${esc(c)}"> ${esc(c)}</label>`).join("")
    : `<span class="help">no yes/no columns</span>`);
  $("flags").hidden = !flags.length;
  readHash(false);
}

async function loadBundle() {
  status("Loading the data…");
  const [info, tsv] = await Promise.all([call("load-bundle", { base: "bundle/" }), fetch("bundle/languages.tsv").then((r) => r.text())]);
  S.version = info.version;
  setData(info.manifest.name, tsv, info.manifest, false);
  status("");
}

async function loadOwn() {
  const lang = $("own-languages").files[0];
  const st = $("own-status");
  if (!lang) { st.textContent = "Choose a languages table first."; return; }
  st.textContent = "Loading…";
  try {
    const text = await lang.text();
    const stem = (f) => f.name.replace(/\.[^.]+$/, "");
    const trees = await Promise.all([...$("own-trees").files].map(async (f) => [stem(f), await f.text()]));
    const matrices = await Promise.all([...$("own-matrices").files].map(async (f) => [stem(f), await f.text()]));
    await call("load-own", { languages: text, trees, matrices, label: lang.name });
    setData(lang.name, text, null, true);
    S.data.trees = trees.map((t) => t[0]);
    fillChoices();
    st.textContent = `Loaded ${S.data.rows.length} languages, ${trees.length} trees, ${matrices.length} matrices.`;
  } catch (err) {
    st.textContent = "Not loaded: " + err.message;
    st.classList.add("error");
    loadBundle();
  }
}

/* ---- the form ---- */

function value(id) { return $(id).value.trim(); }
function num(id) { return Number($(id).value); }

function universeParams() {
  const p = {};
  if (value("tree")) p.tree = value("tree");
  if (value("genus") !== "genus") p.genus = value("genus");
  if ($("between-mode").value === "forest") p.between = value("between") || "0";
  const all = [...document.querySelectorAll("input[name=macroarea]")];
  const on = all.filter((c) => c.checked).map((c) => c.value);
  if (all.length && on.length < all.length) p.where = { macroarea: on.length ? on : ["(none)"] };
  const req = [...document.querySelectorAll("input[name=require]:checked")].map((c) => c.value);
  if (req.length) p.require = req;
  if (num("max_per_genus") > 0) p.max_per_genus = num("max_per_genus");
  if (num("max_per_family") > 0) p.max_per_family = num("max_per_family");
  if (value("exclude")) p.exclude = value("exclude").split(/[\s,;]+/).filter(Boolean);
  return p;
}

function extraParams() {
  const p = {};
  for (const line of $("extra").value.split("\n")) {
    const t = line.trim();
    if (!t || t.startsWith("#")) continue;
    const i = t.indexOf("=");
    if (i < 1) throw new Error(`"${t}" is not key=value`);
    p[t.slice(0, i).trim()] = t.slice(i + 1).trim();
  }
  return p;
}

const EVAL_KEYS = new Set(["ids", "exclude", "require", "where", "max_per_genus", "max_per_family", "genus", "family", "macroarea", "tree", "between", "scaling", "test", "areas", "seed", "baseline", "distance"]);

function sampleParams() {
  const st = value("strategy");
  const p = { strategy: st, k: num("k"), seed: value("seed") || "0" };
  if (num("samples") > 1) {
    p.samples = num("samples");
    if (num("max_uses") > 0) p.max_uses = num("max_uses");
  }
  Object.assign(p, universeParams());
  if (["maxmin", "samba", "samba-progressive"].includes(st)) {
    p.distance = value("distance") || "tree";
    if (value("scaling") !== "max") p.scaling = value("scaling");
  }
  if (st === "samba") p.candidates = num("candidates");
  if (st === "samba-progressive") p.pool = value("pool");
  if (st === "quota") Object.assign(p, { stratum: value("stratum"), allocation: value("allocation"), quota_min: num("quota_min") });
  if (st === "grid" || st === "perkins") p.cell = value("cell");
  if (st === "weighted") p.weighting = value("weighting");
  return Object.assign(p, extraParams());
}

function evalParams() {
  const p = universeParams();
  p.distance = value("eval-distance") || "tree,geo";
  p.baseline = num("baseline");
  p.seed = value("seed") || "0";
  if (value("test")) p.test = value("test");
  for (const [k, v] of Object.entries(extraParams())) if (EVAL_KEYS.has(k)) p[k] = v;
  return p;
}

function showFields() {
  const st = value("strategy");
  for (const el of document.querySelectorAll("[data-for]")) el.hidden = !el.dataset.for.split(" ").includes(st);
  for (const el of document.querySelectorAll("[data-for-samples]")) el.hidden = num("samples") <= 1;
  $("between").hidden = $("between-mode").value !== "forest";
  const s = STRATEGIES.find((x) => x[0] === st);
  $("strategy-help").textContent = s ? s[2] : "";
}

function setMode(mode) {
  S.mode = mode;
  for (const b of document.querySelectorAll("nav [data-mode]")) b.classList.toggle("on", b.dataset.mode === mode);
  const page = mode === "data" || mode === "about";
  $("page").hidden = !page;
  $("panel").hidden = page;
  $("results").hidden = page;
  for (const el of document.querySelectorAll("[data-show]")) el.hidden = !el.dataset.show.split(" ").includes(mode);
  $("run").textContent = mode === "evaluate" ? "Evaluate" : "Draw";
  if (page) {
    $("page").innerHTML = "";
    $("page").append($(mode + "-page").content.cloneNode(true));
    if (mode === "data") {
      $("data-current").innerHTML = S.data ? `In use: <b>${esc(S.data.label)}</b>, ${S.data.rows.length.toLocaleString("en")} languages.` : "";
      $("use-bundle").onclick = () => loadBundle().then(() => setMode("sample"));
      $("use-own").onclick = () => loadOwn().then(() => { if (S.data && S.data.own) setMode("sample"); });
    } else {
      $("strategy-list").innerHTML = STRATEGIES.map(([id, name, help]) => `<dt>${esc(name)} <code>${esc(id)}</code></dt><dd>${esc(help)}</dd>`).join("");
      $("about-version").textContent = `SAMBA library ${S.version || ""} · data ${S.data ? S.data.label : ""}`;
    }
  } else if (S.map) {
    setTimeout(() => S.map.invalidateSize(), 0);
  }
}

/* ---- the URL ---- */

const HASHED = ["strategy", "k", "samples", "seed", "distance", "scaling", "candidates", "pool", "stratum", "allocation", "quota_min", "cell", "weighting", "max_uses", "tree", "genus", "between-mode", "between", "max_per_genus", "max_per_family", "exclude", "baseline", "eval-distance", "test", "extra", "list"];

function writeHash() {
  const q = new URLSearchParams();
  q.set("mode", S.mode);
  for (const id of HASHED) {
    const el = $(id);
    if (id === "list" && S.mode !== "evaluate") continue;
    if (el.value !== el.defaultValue && !(el.tagName === "SELECT" && el.selectedIndex === 0 && !el.dataset.touched)) q.set(id, el.value);
  }
  const areas = [...document.querySelectorAll("input[name=macroarea]")];
  if (areas.some((c) => !c.checked)) q.set("macroarea", areas.filter((c) => c.checked).map((c) => c.value).join("|"));
  const req = [...document.querySelectorAll("input[name=require]:checked")].map((c) => c.value);
  if (req.length) q.set("require", req.join("|"));
  history.replaceState(null, "", "#" + q.toString());
}

function readHash(run) {
  const q = new URLSearchParams(location.hash.slice(1));
  if (!q.has("mode")) return;
  for (const id of HASHED) if (q.has(id)) { $(id).value = q.get(id); $(id).dataset.touched = "1"; }
  if (q.has("macroarea")) {
    const on = new Set(q.get("macroarea").split("|"));
    for (const c of document.querySelectorAll("input[name=macroarea]")) c.checked = on.has(c.value);
  }
  if (q.has("require")) {
    const on = new Set(q.get("require").split("|"));
    for (const c of document.querySelectorAll("input[name=require]")) c.checked = on.has(c.value);
  }
  showFields();
  if (run) {
    const mode = q.get("mode");
    if (mode === "sample" || mode === "evaluate") {
      setMode(mode);
      if (q.has("strategy") || q.has("list")) submit();
    }
  }
}

/* ---- running ---- */

function status(text, error) {
  $("status").textContent = text;
  $("status").classList.toggle("error", !!error);
}

function resolveList() {
  const words = $("list").value.split(/[\n,;\t]+/).map((w) => w.trim()).filter(Boolean);
  const ids = [];
  const unknown = [];
  const seen = new Set();
  for (const w of words) {
    const lw = w.toLowerCase();
    const r = S.data.byId.get(w) || S.data.byId.get(lw) || S.data.byIso.get(lw) || S.data.byName.get(lw);
    if (!r) {
      // "a b c" pasted with spaces: try each word
      const parts = w.split(/\s+/);
      const hits = parts.map((p) => S.data.byId.get(p) || S.data.byIso.get(p.toLowerCase()));
      if (parts.length > 1 && hits.every(Boolean)) {
        for (const h of hits) if (!seen.has(h[S.data.idColumn])) { seen.add(h[S.data.idColumn]); ids.push(h[S.data.idColumn]); }
        continue;
      }
      unknown.push(w);
      continue;
    }
    const id = r[S.data.idColumn];
    if (!seen.has(id)) { seen.add(id); ids.push(id); }
  }
  $("list-status").innerHTML = `${ids.length} languages` + (unknown.length ? `; not found: <span class="error">${esc(unknown.join(", "))}</span>` : "");
  return ids;
}

async function submit(e) {
  if (e) e.preventDefault();
  if (!S.data) return;
  $("run").disabled = true;
  const t0 = performance.now();
  try {
    let samples;
    let recipe = null;
    let params = null;
    if (S.mode === "evaluate") {
      samples = [resolveList()];
      if (!samples[0].length) throw new Error("no languages to evaluate");
    } else {
      params = sampleParams();
      status("Drawing…");
      const r = await call("sample", { params });
      samples = r.samples;
      recipe = r.recipe;
    }
    S.result = { samples, recipe, params, mode: S.mode };
    S.current = 0;
    writeHash();
    await evaluateCurrent();
    status(`Done in ${((performance.now() - t0) / 1000).toFixed(1)} s.`);
  } catch (err) {
    status(err.message, true);
  } finally {
    $("run").disabled = false;
  }
}

async function evaluateCurrent() {
  const ids = S.result.samples[S.current];
  drawSample(ids);
  S.report = null;
  renderOut();
  const p = evalParams();
  status(p.baseline ? `Measuring against ${p.baseline} random samples…` : "Measuring…");
  S.result.evalParams = p;
  S.report = await call("evaluate", { ids, params: p });
  renderOut();
}

/* ---- the map ---- */

function initMap() {
  const css = getComputedStyle(document.documentElement);
  S.map = L.map("map", { preferCanvas: true, minZoom: 1, maxZoom: 10, worldCopyJump: false, attributionControl: true }).setView([15, 10], 2);
  S.map.attributionControl.setPrefix("");
  S.map.attributionControl.addAttribution('<a href="https://leafletjs.com/">Leaflet</a> · <a href="https://www.naturalearthdata.com/">Natural Earth</a>');
  initLegend();
  fetch("data/world.json").then((r) => r.json()).then((world) => {
    S.land = L.geoJSON(world, {
      interactive: false,
      style: { color: css.getPropertyValue("--border").trim(), weight: 0.5, fillColor: css.getPropertyValue("--land").trim(), fillOpacity: 1 },
    }).addTo(S.map);
    S.land.bringToBack();
  });
}

function drawUniverse() {
  if (!S.map) return;
  if (S.universeLayer) S.universeLayer.remove();
  const css = getComputedStyle(document.documentElement);
  const dot = css.getPropertyValue("--dot").trim();
  S.universeLayer = L.layerGroup(S.data.rows.filter((r) => !Number.isNaN(r._lat)).map((r) =>
    L.circleMarker([r._lat, r._lon], { radius: 1.5, stroke: false, fillColor: dot, fillOpacity: 0.7, interactive: false }))).addTo(S.map);
}

function popup(r) {
  const id = r[S.data.idColumn];
  const glottolog = /^[a-z]{4}[0-9]{4}$/.test(id) ? ` · <a href="https://glottolog.org/resource/languoid/id/${esc(id)}" target="_blank" rel="noopener">Glottolog</a>` : "";
  return `<b>${esc(r.name || id)}</b> <code>${esc(id)}</code>${glottolog}<br>`
    + (r.family_name || r.family ? `family: ${esc(r.family_name || r.family)}<br>` : "")
    + (r.genus_name || r.genus ? `genus: ${esc(r.genus_name || r.genus)}<br>` : "")
    + (r.macroarea ? `macroarea: ${esc(r.macroarea)}` : "");
}

// the colour of each language of a sample, and the legend: [colour, label, count]
function colouring(ids) {
  const rows = ids.map((id) => S.data.byId.get(id)).filter(Boolean);
  const by = S.colourBy;
  const colour = new Map();
  const legend = [];
  if (by === "family" && S.data.columns.includes("family")) {
    const count = new Map();
    for (const r of rows) count.set(r.family, (count.get(r.family) || 0) + 1);
    const name = (f) => { const r = rows.find((x) => x.family === f); return (r && r.family_name) || f; };
    const several = [...count].filter(([f, c]) => f && c > 1).sort((a, b) => b[1] - a[1] || name(a[0]).localeCompare(name(b[0])));
    const fam = new Map();
    several.slice(0, FAMILY_COLOURS.length).forEach(([f, c], i) => { fam.set(f, FAMILY_COLOURS[i]); legend.push([FAMILY_COLOURS[i], name(f), c]); });
    const rest = several.slice(FAMILY_COLOURS.length);
    if (rest.length) legend.push([OTHER, `${rest.length} more families with several languages`, rest.reduce((a, [, c]) => a + c, 0)]);
    const singles = [...count].filter(([f, c]) => !f || c === 1).length;
    if (singles) legend.push([SINGLE, several.length ? `one language from each of ${singles} other families` : `one language from each of ${singles} families`, singles]);
    for (const r of rows) {
      const c = count.get(r.family);
      colour.set(r[S.data.idColumn], fam.get(r.family) || (r.family && c > 1 ? OTHER : SINGLE));
    }
  } else if (by === "macroarea" && S.data.columns.includes("macroarea")) {
    const count = new Map();
    for (const r of rows) {
      const a = (r.macroarea || "").split(";")[0] || "(none)";
      count.set(a, (count.get(a) || 0) + 1);
      colour.set(r[S.data.idColumn], MACRO_COLOURS[a] || SINGLE);
    }
    for (const [a, c] of [...count].sort((x, y) => x[0].localeCompare(y[0]))) legend.push([MACRO_COLOURS[a] || SINGLE, a, c]);
  } else {
    const c = PALETTE[S.current % PALETTE.length];
    for (const r of rows) colour.set(r[S.data.idColumn], c);
    legend.push([c, S.result && S.result.samples.length > 1 ? `sample ${S.current + 1}` : "the sample", rows.length]);
  }
  return { colour, legend };
}

function drawSample(ids) {
  if (S.sampleLayer) S.sampleLayer.remove();
  const { colour, legend } = colouring(ids);
  const markers = [];
  for (const id of ids) {
    const r = S.data.byId.get(id);
    if (!r || Number.isNaN(r._lat)) continue;
    for (const shift of [0, -360, 360]) {
      markers.push(L.circleMarker([r._lat, r._lon + shift], { radius: 5, color: "#fff", weight: 1, fillColor: colour.get(id), fillOpacity: 0.95 }).bindPopup(popup(r)));
    }
  }
  S.sampleLayer = L.layerGroup(markers).addTo(S.map);
  drawLegend(legend);
}

function initLegend() {
  const Legend = L.Control.extend({
    onAdd() {
      const div = L.DomUtil.create("div", "legend");
      L.DomEvent.disableClickPropagation(div);
      L.DomEvent.disableScrollPropagation(div);
      div.innerHTML = `<label>Colour by <select id="colour-by"><option value="family">family</option><option value="macroarea">macroarea</option><option value="sample">sample</option></select></label><div id="legend-items"></div>`;
      return div;
    },
  });
  new Legend({ position: "topright" }).addTo(S.map);
  $("colour-by").value = S.colourBy;
  $("colour-by").addEventListener("change", () => {
    S.colourBy = $("colour-by").value;
    if (S.result) { drawSample(S.result.samples[S.current]); renderOut(); }
  });
}

function drawLegend(items) {
  const el = $("legend-items");
  if (!el) return;
  el.innerHTML = items.map(([c, label, n]) => `<div><span class="swatch" data-c="${c}"></span>${esc(label)} <span class="muted">${n}</span></div>`).join("");
  for (const sw of el.querySelectorAll("[data-c]")) sw.style.background = sw.dataset.c;
}

/* ---- results ---- */

function pctCell(p, lowerBetter) {
  if (p === null || p === undefined) return `<td class="pct"></td>`;
  const good = lowerBetter ? 1 - p : p;
  const cls = good >= 0.95 ? "hi" : good <= 0.05 ? "lo" : "";
  return `<td class="pct ${cls}" title="share of random samples that score below (ties count half)"><span class="pbar"><span data-w="${(p * 100).toFixed(0)}"></span></span> ${p.toFixed(2)}</td>`;
}

function measuresTable(rep) {
  const rows = [];
  for (const [group, items] of MEASURES) {
    rows.push(`<tr class="group"><th colspan="4">${esc(group)}</th></tr>`);
    for (const [key, label, help, coverage, lower] of items) {
      if (!(key in rep)) continue;
      const v = rep[key];
      const digits = /km$/.test(key) ? 0 : ["size", "genera", "families", "macroareas", "genus_duplicates", "family_duplicates"].includes(key) ? 0 : key === "pd" ? 1 : 3;
      const cov = coverage && rep[coverage] !== null ? ` <span class="muted">(${(rep[coverage] * 100).toFixed(1)}%)</span>` : "";
      rows.push(`<tr><td>${esc(label)}${help ? `<div class="help">${esc(help)}</div>` : ""}</td><td class="num">${fmt(v, digits)}${cov}</td>`
        + pctCell(rep[key + "_percentile"], lower) + "</tr>");
    }
  }
  if ("dryer_areas" in rep) {
    rows.push(`<tr class="group"><th colspan="4">Dryer's area test of ${esc(S.result.evalParams.test)}</th></tr>`);
    const areas = Object.keys(rep).filter((k) => k.startsWith("dryer_yes:")).map((k) => k.slice(10));
    for (const a of areas) {
      const y = rep["dryer_yes:" + a];
      const n = rep["dryer_no:" + a];
      rows.push(`<tr><td>${esc(a)}</td><td class="num">${y} with, ${n} without</td><td class="pct">${y > n ? "conforms" : y < n ? "against" : "tie"}</td></tr>`);
    }
    rows.push(`<tr><td>Areas conforming</td><td class="num">${rep.dryer_conforming} of ${rep.dryer_areas} (${rep.dryer_against} against)</td><td class="pct">p = ${fmt(rep.dryer_p, 4)}</td></tr>`);
    rows.push(`<tr><td>Mean share with the type</td><td class="num">${fmt(rep.dryer_proportion, 3)}</td><td></td></tr>`);
  }
  return `<table class="measures"><thead><tr><th>measure</th><th class="num">value</th><th>percentile</th></tr></thead><tbody>${rows.join("")}</tbody></table>`
    + (rep.outside_universe ? `<p class="help">${rep.outside_universe} of the languages are outside the languages sampled from (the filters).</p>` : "");
}

const LANG_COLUMNS = [["name", "name"], ["_id", "id"], ["iso", "ISO"], ["family_name", "family"], ["genus_name", "genus"], ["macroarea", "macroarea"]];

function languagesTable(ids) {
  const cols = LANG_COLUMNS.filter(([c]) => c === "_id" || S.data.columns.includes(c));
  const sortKey = S.sortKey || "name";
  const rows = ids.map((id) => S.data.byId.get(id) || { [S.data.idColumn]: id });
  const key = (r) => (sortKey === "_id" ? r[S.data.idColumn] : r[sortKey] || "");
  rows.sort((a, b) => key(a).localeCompare(key(b)));
  const { colour } = colouring(ids);
  return `<table class="langs"><thead><tr>${cols.map(([c, l]) => `<th><button type="button" class="link" data-sort="${c}">${esc(l)}${c === sortKey ? " ↓" : ""}</button></th>`).join("")}</tr></thead><tbody>`
    + rows.map((r) => "<tr>" + cols.map(([c], i) => `<td>${i ? "" : `<span class="swatch" data-c="${colour.get(r[S.data.idColumn]) || SINGLE}"></span>`}${esc(c === "_id" ? r[S.data.idColumn] : r[c])}</td>`).join("") + "</tr>").join("")
    + "</tbody></table>";
}

function pyValue(v) {
  if (typeof v === "number") return String(v);
  if (Array.isArray(v)) return "[" + v.map((x) => JSON.stringify(String(x))).join(", ") + "]";
  if (v && typeof v === "object") return "{" + Object.entries(v).map(([k, x]) => `${JSON.stringify(k)}: ${pyValue(x)}`).join(", ") + "}";
  return /^-?\d+(\.\d+)?$/.test(v) ? v : JSON.stringify(String(v));
}
function rValue(v) {
  if (typeof v === "number") return String(v);
  if (Array.isArray(v)) return "c(" + v.map((x) => JSON.stringify(String(x))).join(", ") + ")";
  if (v && typeof v === "object") return "list(" + Object.entries(v).map(([k, x]) => `${k} = ${rValue(x)}`).join(", ") + ")";
  return /^-?\d+(\.\d+)?$/.test(v) ? v : JSON.stringify(String(v));
}

function methodsExplained() {
  const res = S.result;
  return explain({
    mode: res.mode,
    params: res.recipe ? parseRecipe(res.recipe) : null,
    evalParams: res.evalParams,
    report: S.report,
    size: res.samples[S.current].length,
    samples: res.samples.length,
    current: S.current,
    version: S.version,
    label: S.data.label,
    languages: S.data.rows.length,
    manifest: S.data.manifest,
  });
}

function methodsText() {
  if (!S.report) return `<p class="muted">Measuring…</p>`;
  const { paragraphs, references } = methodsExplained();
  return `<p class="help">A draft for a methods section, generated from the request and the measures: check it, and adapt it to your study.
    <button type="button" class="link" data-copy="methods">Copy</button></p>
    <div class="methods">${paragraphs.map((t) => `<p>${esc(t)}</p>`).join("")}
    <h3>References</h3><ul class="refs">${references.map((t) => `<li>${esc(t)}</li>`).join("")}</ul></div>`;
}

function methodsPlain() {
  const { paragraphs, references } = methodsExplained();
  return paragraphs.join("\n\n") + "\n\nReferences\n\n" + references.join("\n") + "\n";
}

function codeSnippets() {
  const p = { ...S.result.params };
  const st = p.strategy;
  delete p.strategy;
  const py = Object.entries(p).map(([k, v]) => `${k}=${pyValue(v)}`).join(", ");
  const r = Object.entries(p).map(([k, v]) => `${k} = ${rValue(v)}`).join(", ");
  const ep = S.result.evalParams || {};
  const pye = Object.entries(ep).map(([k, v]) => `${k}=${pyValue(v)}`).join(", ");
  const re = Object.entries(ep).map(([k, v]) => `${k} = ${rValue(v)}`).join(", ");
  const data = S.data.own ? "  # your own data: samba.Dataset(...)\n" : "";
  return `<h3>Python</h3><pre>import samba_sampler as samba
${data}world = samba.load()
r = world.sample(${JSON.stringify(st)}, ${py})
world.evaluate(r.ids, ${pye})</pre>
<h3>R</h3><pre>library(sambasampler)
world &lt;- samba_load()
r &lt;- samba_sample(world, ${JSON.stringify(st)}, ${esc(r)})
samba_evaluate(world, r$samples[[1]], ${esc(re)})</pre>`;
}

function renderOut() {
  const res = S.result;
  if (!res) { $("out").innerHTML = ""; return; }
  const ids = res.samples[S.current];
  const tabs = res.mode === "sample" ? ["measures", "methods", "languages", "recipe", "code"] : ["measures", "methods", "languages"];
  const tab = tabs.includes(S.tab) ? S.tab : "measures";
  let body;
  if (tab === "measures") body = S.report ? measuresTable(S.report) : `<p class="muted">Measuring…</p>`;
  else if (tab === "methods") body = methodsText();
  else if (tab === "languages") body = languagesTable(ids);
  else if (tab === "recipe") body = `<p class="help">Every parameter in effect: the same recipe on the same data gives the same samples in Python, R and here.</p><pre id="recipe-text">${esc(res.recipe)}</pre>`;
  else body = codeSnippets();
  const chooser = res.samples.length > 1
    ? `<div class="samples">Sample ${res.samples.map((_, i) => `<button type="button" data-sample="${i}" class="${i === S.current ? "on" : ""}" data-c="${PALETTE[i % PALETTE.length]}">${i + 1}</button>`).join("")}</div>` : "";
  $("out").innerHTML = `${chooser}
    <div class="tabs">${tabs.map((t) => `<button type="button" data-tab="${t}" class="${t === tab ? "on" : ""}">${{ measures: "Measures", methods: "Methods text", languages: `Languages (${ids.length})`, recipe: "Recipe", code: "Python and R" }[t]}</button>`).join("")}
      <span class="downloads">Download:
        <button type="button" class="link" data-download="tsv">languages TSV</button>
        <button type="button" class="link" data-download="geojson">GeoJSON</button>
        ${S.report ? `<button type="button" class="link" data-download="measures">measures</button>` : ""}
        ${res.recipe ? `<button type="button" class="link" data-download="recipe">recipe</button>` : ""}
        ${S.report ? `<button type="button" class="link" data-download="methods">methods text</button>` : ""}
      </span></div>
    <div class="tabbody">${body}</div>`;
  // styles set through the DOM, not as attributes: the pages run under a strict CSP
  for (const el of $("out").querySelectorAll("[data-w]")) el.style.width = el.dataset.w + "%";
  for (const el of $("out").querySelectorAll(".samples [data-c]")) el.style.setProperty("--c", el.dataset.c);
  for (const el of $("out").querySelectorAll(".swatch[data-c]")) el.style.background = el.dataset.c;
}

function download(name, text, type) {
  const url = URL.createObjectURL(new Blob([text], { type }));
  const a = document.createElement("a");
  a.href = url;
  a.download = name;
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function exportAs(kind) {
  const res = S.result;
  const stem = res.mode === "sample" ? `samba-${res.params.strategy}-k${res.samples[0].length}-seed${res.params.seed}` : "samba-list";
  const cols = S.data.columns;
  if (kind === "tsv") {
    const multi = res.samples.length > 1;
    const lines = [(multi ? ["sample"] : []).concat(cols).join("\t")];
    res.samples.forEach((ids, s) => ids.forEach((id) => {
      const r = S.data.byId.get(id) || {};
      lines.push((multi ? [s + 1] : []).concat(cols.map((c) => r[c] ?? "")).join("\t"));
    }));
    download(stem + ".tsv", lines.join("\n") + "\n", "text/tab-separated-values");
  } else if (kind === "geojson") {
    const features = res.samples[S.current].map((id) => S.data.byId.get(id)).filter((r) => r && !Number.isNaN(r._lat)).map((r) => ({
      type: "Feature", geometry: { type: "Point", coordinates: [r._lon, r._lat] },
      properties: Object.fromEntries(cols.filter((c) => c !== "latitude" && c !== "longitude").map((c) => [c, r[c]])),
    }));
    download(stem + ".geojson", JSON.stringify({ type: "FeatureCollection", features }), "application/geo+json");
  } else if (kind === "measures") {
    const lines = ["measure\tvalue"].concat(Object.entries(S.report).map(([k, v]) => `${k}\t${v === null ? "NaN" : v}`));
    const header = Object.entries(res.evalParams).map(([k, v]) => `# ${k}=${Array.isArray(v) ? v.join(",") : typeof v === "object" ? JSON.stringify(v) : v}`);
    download(stem + "-measures.tsv", header.concat(lines).join("\n") + "\n", "text/tab-separated-values");
  } else if (kind === "methods") {
    download(stem + "-methods.txt", methodsPlain(), "text/plain");
  } else if (kind === "recipe") {
    download(stem + "-recipe.txt", res.recipe + "\n", "text/plain");
  }
}

/* ---- start ---- */

function init() {
  $("strategy").innerHTML = STRATEGIES.map(([id, name]) => `<option value="${id}">${esc(name)}</option>`).join("");
  $("strategy").value = "genus";
  $("strategy").defaultValue = "genus";
  for (const o of $("strategy").options) o.defaultSelected = o.value === "genus";
  document.addEventListener("click", (e) => {
    const t = e.target.closest("button");
    if (!t) return;
    if (t.dataset.mode) setMode(t.dataset.mode);
    else if (t.dataset.goto) setMode(t.dataset.goto);
    else if (t.dataset.tab) { S.tab = t.dataset.tab; renderOut(); }
    else if (t.dataset.sort) { S.sortKey = t.dataset.sort; renderOut(); }
    else if (t.dataset.download) exportAs(t.dataset.download);
    else if (t.dataset.copy) {
      navigator.clipboard.writeText(methodsPlain()).then(() => { t.textContent = "Copied"; }, () => { t.textContent = "Copy failed: select the text"; });
    }
    else if (t.dataset.sample) { S.current = Number(t.dataset.sample); evaluateCurrent().catch((err) => status(err.message, true)); }
  });
  $("form").addEventListener("submit", submit);
  $("form").addEventListener("change", (e) => { if (e.target.id) e.target.dataset.touched = "1"; showFields(); });
  $("samples").addEventListener("input", showFields);
  $("new-seed").onclick = () => { $("seed").value = String(Math.floor(Math.random() * 1e9)); };
  $("list").addEventListener("input", () => { if (S.data) resolveList(); });
  showFields();
  setMode("sample");
  initMap();
  startWorker();
  loadBundle().then(() => readHash(true)).catch((err) => status("The data did not load: " + err.message, true));
}

init();
