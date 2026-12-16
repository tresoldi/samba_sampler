/*
 * SAMBA in JavaScript, over the WebAssembly build (samba.js, samba.wasm).
 * The same requests as the Python package, the same samples.
 *
 *   const samba = await Samba.create();            // loads the module
 *   await samba.loadBundle("bundle/");             // manifest.json, languages.tsv, trees/
 *   const r = samba.sample({strategy: "genus", k: 100, seed: 1});
 *   samba.evaluate(r.samples[0], {baseline: 1000});
 */
(function (root) {
  "use strict";

  // a parameter value as the C library reads it (as samba_sampler._param)
  function paramValue(key, value) {
    if (typeof value === "boolean") throw new TypeError(key + ": booleans are not parameters");
    if (typeof value === "number" || typeof value === "string") return String(value);
    if (Array.isArray(value)) return value.map(String).join(",");
    if (value && typeof value === "object") {
      if (key === "where") {
        return Object.entries(value).map(([col, vals]) => {
          const op = col.endsWith("!") ? "!=" : "=";
          const items = Array.isArray(vals) ? vals : [vals];
          return col.replace(/!$/, "") + op + items.join("|");
        }).join(",");
      }
      if (key === "distance") {
        return Object.entries(value).map(([src, w]) => (w === 1 ? src : src + "*" + w)).join(",");
      }
    }
    throw new TypeError(key + ": unsupported value");
  }

  function paramText(params) {
    return Object.entries(params || {})
      .filter(([, v]) => v !== undefined && v !== null && v !== "")
      .map(([k, v]) => k + "=" + paramValue(k, v)).join("\n");
  }

  class SambaError extends Error {
    constructor(message, status) {
      super(message);
      this.name = "SambaError";
      this.status = status;
    }
  }

  class Samba {
    constructor(module) {
      this.m = module;
      this.ds = module._samba_dataset_new();
      this.manifest = null;
    }

    static async create(factory, options) {
      const make = factory || root.createSamba;
      return new Samba(await make(options || {}));
    }

    get version() { return this.m.UTF8ToString(this.m._samba_version()); }

    // calls a C function returning a JSON string, freeing the strings it was given
    _call(name, args) {
      const ptrs = [];
      const cargs = args.map((a) => {
        if (typeof a === "string") {
          const p = this.m.stringToNewUTF8(a);
          ptrs.push(p);
          return p;
        }
        return a;
      });
      const out = this.m["_" + name](this.ds, ...cargs);
      ptrs.forEach((p) => this.m._free(p));
      const text = this.m.UTF8ToString(out);
      this.m._samba_free(out);
      const value = JSON.parse(text);
      if (value && value.error !== undefined) throw new SambaError(value.error, value.status);
      return value;
    }

    loadLanguages(tsv) { this._call("samba_dataset_load_languages", [tsv]); }
    addTree(name, newick) { this._call("samba_dataset_add_tree", [name, newick]); }
    addMatrix(name, tsv) { this._call("samba_dataset_add_matrix", [name, tsv]); }
    setLabel(label) { this._call("samba_dataset_set_label", [label]); }

    // a bundle from a base URL (browser) or any `read(name) -> Promise<string>`
    async loadBundle(base, read) {
      const get = read || (async (name) => {
        const resp = await fetch(base + name);
        if (!resp.ok) throw new Error(name + ": " + resp.status);
        return resp.text();
      });
      this.manifest = JSON.parse(await get("manifest.json"));
      this.loadLanguages(await get("languages.tsv"));
      this.setLabel(this.manifest.name);
      for (const model of this.manifest.models) this.addTree(model.id, await get("trees/" + model.id + ".nwk"));
      return this.manifest;
    }

    sample(params) { return this._call("samba_sample", [paramText(params)]); }

    evaluate(ids, params) { return this._call("samba_evaluate", [paramText(params), ids.join(",")]); }

    greatCircleKm(lat1, lon1, lat2, lon2) {
      const out = this.m._samba_great_circle_km(lat1, lon1, lat2, lon2);
      const text = this.m.UTF8ToString(out);
      this.m._samba_free(out);
      return JSON.parse(text);
    }

    free() {
      if (this.ds) this.m._samba_dataset_free(this.ds);
      this.ds = 0;
    }
  }

  const api = { Samba, SambaError, paramText };
  if (typeof module === "object" && module.exports) module.exports = api;
  else root.SambaApi = api;
})(typeof globalThis !== "undefined" ? globalThis : this);
