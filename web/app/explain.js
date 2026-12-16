/*
 * A methods paragraph for a sample or a list: what was done, on which data,
 * and how the result compares with random samples, with the references it
 * cites. explain(ctx) -> {paragraphs: [text], references: [text]}.
 *
 * ctx: {mode, params, evalParams, report, size, samples, current, version,
 *       label, languages, manifest}
 */
/* exported explain, parseRecipe */
"use strict";

// Checked on 2026-12-16 against Crossref and the publishers' records (pages, DOIs), the MPG
// repository for Cysouw (2005), and the byline of the Bouckaert et al. preprint (version 2.0).
const REFERENCES = {
  miestamo2016: "Miestamo, Matti, Dik Bakker & Antti Arppe. 2016. Sampling for variety. Linguistic Typology 20(2): 233–296. doi:10.1515/lingty-2016-0006.",
  rijkhoff1993: "Rijkhoff, Jan, Dik Bakker, Kees Hengeveld & Peter Kahrel. 1993. A method of language sampling. Studies in Language 17(1): 169–203. doi:10.1075/sl.17.1.07rij.",
  rijkhoff1998: "Rijkhoff, Jan & Dik Bakker. 1998. Language sampling. Linguistic Typology 2(3): 263–314. doi:10.1515/lity.1998.2.3.263.",
  cysouw2005: "Cysouw, Michael. 2005. Quantitative methods in typology. In Reinhard Köhler, Gabriel Altmann & Rajmund G. Piotrowski (eds.), Quantitative Linguistik / Quantitative Linguistics: Ein internationales Handbuch / An International Handbook, 554–578. Berlin: Walter de Gruyter. doi:10.1515/9783110155785.9.554.",
  perkins1992: "Perkins, Revere D. 1992. Deixis, Grammar, and Culture (Typological Studies in Language 24). Amsterdam: John Benjamins. doi:10.1075/tsl.24.",
  dryer1989: "Dryer, Matthew S. 1989. Large linguistic areas and language sampling. Studies in Language 13(2): 257–292. doi:10.1075/sl.13.2.03dry.",
  dryer1992: "Dryer, Matthew S. 1992. The Greenbergian word order correlations. Language 68(1): 81–138. doi:10.2307/416370.",
  gerstein1994: "Gerstein, Mark, Erik L. L. Sonnhammer & Cyrus Chothia. 1994. Volume changes in protein evolution. Journal of Molecular Biology 236(4): 1067–1078. doi:10.1016/0022-2836(94)90012-4.",
  faith1992: "Faith, Daniel P. 1992. Conservation evaluation and phylogenetic diversity. Biological Conservation 61(1): 1–10. doi:10.1016/0006-3207(92)91201-3.",
  glottogenera: "Tresoldi, Tiago. 2026. Glottogenera: Defining linguistic genera by a divergence threshold on a language tree. Data 11(12): 323. doi:10.3390/data11120323.",
  bouckaert: "Bouckaert, Remco, David Redding, Artur Trebski, Oliver Sheehan, Thanos Kyritsis, Russell D. Gray, Kate E. Jones & Quentin D. Atkinson. 2026. Global language diversification is linked to socio-ecology and threat status. Version 2.0. SocArXiv. doi:10.31235/osf.io/f8tr6_v2.",
};

function explain(ctx) {
  const refs = new Map();
  const cite = (key, text) => { refs.set(key, text || REFERENCES[key]); };
  const p = ctx.params || {};
  const e = ctx.evalParams || {};
  const m = ctx.manifest;
  const models = m ? Object.fromEntries(m.models.map((x) => [x.id, x])) : {};
  const treeId = e.tree || p.tree || (m && m.default_tree) || "";
  const tree = models[treeId];
  const n = (x) => Number(x).toLocaleString("en");
  const list = (xs) => (xs.length < 2 ? xs.join("") : xs.slice(0, -1).join(", ") + " and " + xs[xs.length - 1]);
  const items = (v) => (Array.isArray(v) ? v : String(v).split(",")).map((x) => String(x).trim()).filter(Boolean);

  cite("samba", `Tresoldi, Tiago. 2026. SAMBA: Sampling And Measuring Balance Across languages, version ${ctx.version}. https://github.com/tresoldi/samba_sampler.`);

  // the data
  let data;
  const genusModel = (p.genus || e.genus || "genus").replace(/^genus\./, "");
  if (m) {
    const release = m.models.find((x) => x.kind === "release");
    cite("glottolog", `Hammarström, Harald, Robert Forkel, Martin Haspelmath & Sebastian Bank. 2026. Glottolog ${m.glottolog}. Leipzig: Max Planck Institute for Evolutionary Anthropology.${m.glottolog === "5.3" ? " doi:10.5281/zenodo.18840935." : ""}`);
    if (release) cite("glottogenera");
    data = `the ${n(ctx.languages)} languages of Glottolog ${m.glottolog} (Hammarström et al. 2026), with the genera of Glottogenera (@GLOTTOGENERA@)`
      + (genusModel !== "genus" ? ` as cut on the ${genusModel === "wals_genus" ? "WALS" : genusModel} model` : "");
  } else {
    data = `the ${n(ctx.languages)} languages of the dataset ${ctx.label}`;
  }
  const where = [];
  for (const [col, op, vals] of clauses(p.where || e.where)) {
    const what = list(vals);
    if (col === "macroarea") where.push(op === "=" ? `in the macroareas ${what}` : `outside the macroareas ${what}`);
    else where.push(`whose ${col} is ${op === "=" ? "" : "not "}${vals.join(" or ")}`);
  }
  const req = items(p.require || e.require || "");
  if (req.length) where.push(`with data in ${list(req.map(flagName))}`);
  const exc = items(p.exclude || e.exclude || "");
  if (exc.length) where.push(`leaving out ${exc.length} language${exc.length > 1 ? "s" : ""}`);
  const caps = [];
  const cap = (key) => Number(p[key] || e[key] || 0);
  if (cap("max_per_genus")) caps.push(`at most ${cap("max_per_genus")} per genus`);
  if (cap("max_per_family")) caps.push(`at most ${cap("max_per_family")} per family`);

  // the tree
  let treeText = treeId;
  if (tree && tree.kind === "dated-posterior") {
    cite("bouckaert");
    treeText = `the dated tree of Bouckaert et al. (2026)`;
  } else if (tree && tree.kind === "release") {
    treeText = "the Glottogenera tree";
  } else if (tree) {
    treeText = `the ${tree.id} tree of Glottogenera`;
  }
  const between = p.between || e.between || "root";
  const forest = between !== "root";
  const treeNote = forest ? `, with families as separate trees ${between} × twice the root height apart` : "";

  const paragraphs = [];
  let first;
  if (ctx.mode === "evaluate") {
    first = `We evaluated a list of ${n(ctx.size)} languages with SAMBA ${ctx.version} (@SAMBA@) against ${data}`
      + (where.length ? `, restricted to languages ${list(where)}` : "") + ".";
  } else {
    const several = ctx.samples > 1;
    first = (several ? `We drew ${ctx.samples} samples of ${n(ctx.size)} languages each` : `We drew a sample of ${n(ctx.size)} languages`)
      + ` with SAMBA ${ctx.version} (@SAMBA@) from ${data}`
      + (where.length ? `, restricted to languages ${list(where)}` : "") + ". "
      + strategySentence(p, treeText + treeNote, cite)
      + (caps.length ? ` Caps of ${list(caps)} applied throughout.` : "")
      + (several && Number(p.max_uses) ? (Number(p.max_uses) === 1 ? " The samples share no language." : ` No language was used in more than ${p.max_uses} samples.`) : "")
      + ` The random seed was ${p.seed}; the recipe, which lists every parameter and reproduces the sample${several ? "s" : ""} exactly in SAMBA's Python, R and web versions, is given in the supplementary material.`;
  }
  paragraphs.push(first);

  // the measures
  const r = ctx.report;
  if (r) {
    const which = ctx.samples > 1 ? `Sample ${ctx.current + 1}` : ctx.mode === "evaluate" ? "The list" : "The sample";
    const parts = [];
    if (r.genera !== null && r.genera !== undefined) parts.push(`${n(r.genera)} genera (${pct(r.genus_coverage)} of those of the languages sampled from)`);
    if (r.families !== null && r.families !== undefined) parts.push(`${n(r.families)} families (${pct(r.family_coverage)})`);
    if (r.macroareas !== null && r.macroareas !== undefined) parts.push(`${r.macroareas} of ${Math.round(r.macroareas / r.macroarea_coverage)} macroareas`);
    let text = parts.length ? `${which} covers ${list(parts)}.` : "";
    if (r.pd !== null && r.pd !== undefined) {
      cite("faith1992");
      text += ` Its phylogenetic diversity (Faith 1992) on ${treeText} is ${fmt1(r.pd)}${tree && tree.units === "thousand years" ? " thousand years of branch length" : ""}`;
      text += r.geo_mntd_km !== null && r.geo_mntd_km !== undefined ? `, and the mean distance from each language to its nearest neighbour in the sample is ${n(Math.round(r.geo_mntd_km))} km.` : ".";
    }
    paragraphs.push(text.trim());
    if (r.baseline) {
      const scores = [
        ["genus coverage", r.genus_coverage_percentile],
        ["family coverage", r.family_coverage_percentile],
        ["phylogenetic diversity", r.pd_percentile],
        ["geographic spread (mean nearest-neighbour distance)", r.geo_mntd_km_percentile],
      ].filter(([, v]) => v !== null && v !== undefined);
      if (scores.length) {
        let s = `Against ${n(r.baseline)} random samples of the same size from the same languages${caps.length ? " and with the same caps" : ""}, `
          + `its percentiles are ${list(scores.map(([k, v]) => `${v.toFixed(2)} for ${k}`))}`
          + " (the share of random samples it outscores, ties counting half: 0.5 is what chance gives).";
        const strong = scores.filter(([, v]) => v >= 0.95).map(([k]) => k.replace(/ \(.*/, ""));
        const weak = scores.filter(([, v]) => v < 0.5).map(([k]) => k.replace(/ \(.*/, ""));
        if (strong.length === scores.length) s += " It is better balanced than nearly every random sample on all of these measures.";
        else if (weak.length) s += ` On ${list(weak)} it is no better than chance.`;
        paragraphs.push(s);
      }
    }
    if (r.dryer_areas) {
      cite("dryer1989");
      cite("dryer1992");
      paragraphs.push(`Following Dryer (1989, 1992), we counted genera with and without ${e.test} in each of ${r.dryer_areas} large areas: `
        + `genera with it outnumber those without in ${r.dryer_conforming} areas and are outnumbered in ${r.dryer_against}`
        + ` (one-sided sign test over the untied areas, p = ${Number(r.dryer_p).toPrecision(3)}).`);
    }
  }
  // two works by one author in one year: 2026a (Glottogenera) and 2026b (SAMBA)
  const both = refs.has("glottogenera");
  const year = (key) => (both ? (key === "glottogenera" ? "2026a" : "2026b") : "2026");
  if (both) {
    refs.set("glottogenera", refs.get("glottogenera").replace("2026.", "2026a."));
    refs.set("samba", refs.get("samba").replace("2026.", "2026b."));
  }
  for (let i = 0; i < paragraphs.length; i++) {
    paragraphs[i] = paragraphs[i].replaceAll("@SAMBA@", "Tresoldi " + year("samba")).replaceAll("@GLOTTOGENERA@", "Tresoldi " + year("glottogenera"));
  }
  const order = ["samba", "glottolog", "glottogenera", "bouckaert"];
  const keys = [...refs.keys()].sort((a, b) => {
    const ra = refs.get(a);
    const rb = refs.get(b);
    return ra.localeCompare(rb) || order.indexOf(a) - order.indexOf(b);
  });
  return { paragraphs, references: keys.map((k) => refs.get(k)) };
}

// where clauses, from the form ({column: [values]}) or a recipe ("col=a|b,col2!=c")
function clauses(w) {
  if (!w) return [];
  if (typeof w === "object") {
    return Object.entries(w).map(([col, vals]) => [col.replace(/!$/, ""), col.endsWith("!") ? "!=" : "=", (Array.isArray(vals) ? vals : [vals]).map(String)]);
  }
  return String(w).split(",").filter(Boolean).map((c) => {
    const m = c.match(/^([^!=]+)(!?=)(.*)$/);
    return m ? [m[1], m[2], m[3].split("|")] : [c, "=", []];
  });
}

// a recipe ("samba 1.0.0; key=value; ...") as an object of strings
function parseRecipe(recipe) {
  const out = {};
  for (const part of String(recipe || "").split("; ")) {
    const i = part.indexOf("=");
    if (i > 0) out[part.slice(0, i)] = part.slice(i + 1);
  }
  return out;
}

function flagName(c) {
  return { glottolog: "Glottolog", asjp: "ASJP", wals: "WALS", grambank: "Grambank", phoible: "PHOIBLE", lexibank: "Lexibank" }[c] || c;
}
function pct(x) { return x === null || x === undefined ? "–" : (x * 100).toFixed(1) + "%"; }
function fmt1(x) { return Number(x).toLocaleString("en", { maximumFractionDigits: 1, minimumFractionDigits: 1 }); }

function distanceText(d, treeText) {
  const parts = String(d || "tree").split(",").map((s) => s.trim()).filter(Boolean).map((s) => {
    const [src, weight] = s.split("*");
    const name = src === "tree" ? `patristic distance on ${treeText}` : src === "geo" ? "great-circle distance"
      : src.startsWith("tree:") ? `patristic distance on the ${src.slice(5)} tree` : src.startsWith("matrix:") ? `the distances of ${src.slice(7)}` : src;
    return weight ? `${name} (weight ${weight})` : name;
  });
  return parts.length > 1 ? list2(parts) + ", each scaled to a common range" : parts[0];
}
function list2(xs) { return xs.slice(0, -1).join(", ") + " and " + xs[xs.length - 1]; }

function strategySentence(p, treeText, cite) {
  const k = Number(p.k);
  const st = p.strategy;
  switch (st) {
    case "random": return "Languages were drawn at random.";
    case "genus": return k ? `One language was drawn at random from each of ${k} genera, themselves drawn at random.` : "One language was drawn at random from every genus.";
    case "family": return k ? `One language was drawn at random from each of ${k} families (isolates counting as families), themselves drawn at random.` : "One language was drawn at random from every family (isolates counting as families).";
    case "perkins":
      cite("perkins1992");
      return `Following Perkins (1992), languages were taken in random order and kept when neither their family nor their area was already represented${k ? `, until ${k} were chosen` : ""}; equal-area grid cells of ${p.cell}° stood in for his cultural areas.`;
    case "gm":
      cite("miestamo2016");
      cite("dryer1992");
      return "We used the Genus–Macroarea method (Miestamo et al. 2016): the sample was shared among Dryer's (1992) six large areas in proportion to their number of genera, and one language was drawn per genus, with families taken in rotation within each area.";
    case "quota":
      cite("miestamo2016");
      return `The sample was shared among ${p.stratum === "macroarea" ? "the macroareas" : `the strata of the column ${p.stratum}`} ${p.allocation === "equal" ? "equally" : `in proportion to their number of ${p.allocation}`}`
        + (Number(p.quota_min) ? `, with at least ${p.quota_min} each` : "")
        + ", and one language was drawn per genus within each stratum, with families taken in rotation (Miestamo et al. 2016).";
    case "dv":
      cite("rijkhoff1993");
      cite("rijkhoff1998");
      cite("cysouw2005");
      return `The sample was shared out down ${treeText} by the Diversity Value of each branch (Rijkhoff et al. 1993; Rijkhoff & Bakker 1998), computed as formulated by Cysouw (2005).`;
    case "greedy-pd":
      cite("faith1992");
      return `Languages were added one at a time, each the one adding the most phylogenetic diversity (Faith 1992) on ${treeText}.`;
    case "maxmin":
      return `Languages were added one at a time, each the farthest from those already chosen (max-min dispersion), by ${distanceText(p.distance, treeText)}.`;
    case "samba":
      return `Of ${Number(p.candidates).toLocaleString("en")} random samples, the one with the largest mean pairwise distance was kept, by ${distanceText(p.distance, treeText)}.`;
    case "samba-progressive":
      return `Languages were added one at a time, each the one that most increased the mean pairwise distance among a random pool of ${Math.round(Number(p.pool) * 100)}% of the remaining languages, by ${distanceText(p.distance, treeText)}.`;
    case "grid":
      return `The globe was divided into equal-area cells of ${p.cell}°, and one language was drawn from ${k ? `each of ${k} cells drawn at random` : "every cell with languages"}.`;
    case "weighted":
      if (p.weighting === "gsc") cite("gerstein1994");
      return "Languages were drawn at random without replacement, each weighted by "
        + (p.weighting === "gsc" ? `its tree weight on ${treeText} (Gerstein et al. 1994).` : `the inverse of the size of its ${p.weighting}.`);
    default: return `Strategy: ${st}.`;
  }
}

if (typeof module === "object" && module.exports) module.exports = { explain, parseRecipe };
