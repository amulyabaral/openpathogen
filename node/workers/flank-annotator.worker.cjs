/* flank-annotator.worker.cjs — Node.js runner that executes the exact browser
 * `js/flank-annotator.worker.js` verbatim inside a lightweight vm sandbox
 * backed by `prodigal/prodigal.js`, `annotator/annotator.js`, `js/flank-motifs.js`,
 * and native `node:zlib` gunzip. Zero duplicated annotation logic.
 */
'use strict';

const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const zlib = require('node:zlib');
const { parentPort } = require('node:worker_threads');

const PKG_ROOT = path.resolve(__dirname, '..', '..');
const PRODIGAL_DIR = path.join(PKG_ROOT, 'prodigal');
const ANNOT_DIR = path.join(PKG_ROOT, 'annotator');

const rawCreateProdigal = require(path.join(PRODIGAL_DIR, 'prodigal.js'));
const rawCreateAnnotator = require(path.join(ANNOT_DIR, 'annotator.js'));

const fflateShim = {
  gunzipSync(u8) {
    const buf = zlib.gunzipSync(u8);
    return new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength);
  },
};

function createWrappedProdigal(opts = {}) {
  return rawCreateProdigal({
    ...opts,
    locateFile: (p) => path.join(PRODIGAL_DIR, path.basename(p)),
  });
}

function createWrappedAnnotator(opts = {}) {
  return rawCreateAnnotator({
    ...opts,
    locateFile: (p) => path.join(ANNOT_DIR, path.basename(p)),
  });
}

const sandbox = {
  console,
  performance,
  TextDecoder,
  TextEncoder,
  Uint8Array,
  Int32Array,
  Float64Array,
  ArrayBuffer,
  Map,
  Set,
  Math,
  Number,
  String,
  Array,
  Object,
  JSON,
  Error,
  RegExp,
  Promise,
  fflate: fflateShim,
  createProdigalModule: createWrappedProdigal,
  createAnnotatorModule: createWrappedAnnotator,
  postMessage(msg) {
    parentPort.postMessage(msg);
  },
  importScripts(...urls) {
    for (const u of urls) {
      if (u.includes('flank-motifs.js')) {
        const code = fs.readFileSync(path.join(PKG_ROOT, 'js', 'flank-motifs.js'), 'utf8');
        vm.runInContext(code, ctx, { filename: 'flank-motifs.js' });
      }
      // fflate, prodigal, and annotator are already injected into sandbox above.
    }
  },
};
sandbox.self = sandbox;
sandbox.globalThis = sandbox;
const ctx = vm.createContext(sandbox);

const workerCode = fs.readFileSync(path.join(PKG_ROOT, 'js', 'flank-annotator.worker.js'), 'utf8');
vm.runInContext(workerCode, ctx, { filename: 'flank-annotator.worker.js' });

parentPort.on('message', (msg) => {
  if (typeof sandbox.onmessage === 'function') {
    sandbox.onmessage({ data: msg });
  }
});
