/*
 * The computation, off the page's thread: one SAMBA dataset over the
 * WebAssembly build. Messages in: {id, op, ...}; out: {id, ok, value|error}.
 *
 *   load-bundle {base}                      the bundled world
 *   load-own {languages, trees, matrices}   the user's files (texts)
 *   sample {params}                         {samples, recipe}
 *   evaluate {ids, params}                  the report
 */
/* global importScripts, createSamba, SambaApi */
"use strict";
importScripts("samba.js", "samba-api.js");

let samba = null;

async function fresh() {
  if (samba) samba.free();
  samba = await SambaApi.Samba.create(createSamba);
  return samba;
}

const ops = {
  async "load-bundle"(msg) {
    const s = await fresh();
    const manifest = await s.loadBundle(msg.base);
    return { manifest, version: s.version };
  },
  async "load-own"(msg) {
    const s = await fresh();
    s.loadLanguages(msg.languages);
    s.setLabel(msg.label || "user data");
    for (const [name, text] of msg.trees || []) s.addTree(name, text);
    for (const [name, text] of msg.matrices || []) s.addMatrix(name, text);
    return { version: s.version };
  },
  async sample(msg) {
    return samba.sample(msg.params);
  },
  async evaluate(msg) {
    return samba.evaluate(msg.ids, msg.params);
  },
};

self.onmessage = async (e) => {
  const msg = e.data;
  try {
    const value = await ops[msg.op](msg);
    self.postMessage({ id: msg.id, ok: true, value });
  } catch (err) {
    self.postMessage({ id: msg.id, ok: false, error: String(err && err.message ? err.message : err), status: err && err.status });
  }
};
