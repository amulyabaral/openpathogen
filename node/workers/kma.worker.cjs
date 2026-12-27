/* kma.worker.cjs — Isolated Node.js worker_threads runner for KMA WASM
 * (kma/kma.js for wasm64 or kma/kma32.js for wasm32).
 *
 * Mounts local input FASTQs zero-copy via host-fs.cjs and runs kma_start() on
 * a pthread so the worker event loop services reads and stdio without blocking.
 */
'use strict';

const fs = require('node:fs');
const path = require('node:path');
const { parentPort } = require('node:worker_threads');
const { mountHostInputFiles } = require('../host-fs.cjs');

const PKG_ROOT = path.resolve(__dirname, '..', '..');
const KMA_DIR = path.join(PKG_ROOT, 'kma');

let modulePromise = null;

function createWasm32Memory() {
  const initial = 67108864 / 65536;
  for (const mb of [4096, 2048, 1024, 512]) {
    try {
      return [new WebAssembly.Memory({ initial, maximum: mb * 16, shared: true }), mb];
    } catch (_) { /* try smaller */ }
  }
  return [null, 0];
}

function loadModule(engine, threads) {
  if (modulePromise) return modulePromise;
  const jsName = engine === 'wasm32' ? 'kma32.js' : 'kma.js';
  const jsPath = path.join(KMA_DIR, jsName);
  modulePromise = new Promise((resolve, reject) => {
    const Module = {
      noExitRuntime: true,
      locateFile(p) { return path.join(KMA_DIR, p); },
      print(text) { parentPort.postMessage({ type: 'log', level: 'stdout', text: String(text) }); },
      printErr(text) { parentPort.postMessage({ type: 'log', level: 'stderr', text: String(text) }); },
      onRuntimeInitialized() { resolve(Module); },
      onAbort(reason) { reject(new Error('KMA module aborted: ' + reason)); },
    };
    if (engine === 'wasm32') {
      Module.kmaPoolSize = 2 * Math.max(threads || 4, 4) + 4;
      const [memory] = createWasm32Memory();
      if (memory) Module.wasmMemory = memory;
    }
    try {
      const code = fs.readFileSync(jsPath, 'utf8');
      const fn = new Function('Module', 'require', '__filename', '__dirname', 'module', 'exports', code);
      fn(Module, require, jsPath, KMA_DIR, { exports: {} }, {});
    } catch (err) {
      reject(err);
    }
  });
  return modulePromise;
}

function runKmaAsync(Module, argsStr) {
  return new Promise((resolve, reject) => {
    let settled = false;
    let timer = null;
    const finish = (code) => {
      if (settled) return;
      settled = true;
      if (timer) clearInterval(timer);
      Module._onKmaDone = null;
      resolve(code);
    };
    Module._onKmaDone = (code) => finish(code);
    const rc = Module.ccall('kma_start', 'number', ['string'], [argsStr]);
    if (rc !== 0) {
      settled = true;
      Module._onKmaDone = null;
      reject(new Error(`kma_start failed to launch (code ${rc})`));
      return;
    }
    timer = setInterval(() => {
      try {
        if (Module.ccall('kma_state', 'number') === 2) {
          finish(Module.ccall('kma_code', 'number'));
        }
      } catch (_) {}
    }, 100);
  });
}

parentPort.on('message', async (job) => {
  if (!job || job.type !== 'run') return;
  let stagedIn = null;
  try {
    const Module = await loadModule(job.engine || 'wasm64', job.threads || 4);
    const FS = Module.FS;

    for (const dir of job.mkdirs || []) {
      try { FS.mkdir(dir); } catch (_) { /* exists */ }
    }
    for (const w of job.writes || []) {
      const data = w.data instanceof Uint8Array ? w.data : new Uint8Array(w.data);
      FS.writeFile(w.path, data);
    }

    const inDir = job.inputDir || '/mnt/input';
    stagedIn = mountHostInputFiles(Module, job.inputFiles, inDir);

    const exitCode = await runKmaAsync(Module, job.args);

    const outputs = {};
    const transfer = [];
    for (const o of job.outputs || []) {
      try {
        if (o.binary) {
          const raw = FS.readFile(o.path);
          if (raw && raw.length) {
            // Copy out of shared/WASM heap into standalone transferable Uint8Array
            const copy = new Uint8Array(raw.length);
            copy.set(raw);
            outputs[o.ext] = { data: copy, binary: true };
            transfer.push(copy.buffer);
          }
        } else {
          const text = FS.readFile(o.path, { encoding: 'utf8' });
          if (text && text.trim().length) {
            outputs[o.ext] = { data: text, binary: false };
          }
        }
      } catch (_) { /* optional output not produced */ }
    }

    parentPort.postMessage({ type: 'done', exitCode, outputs }, transfer);
  } catch (err) {
    parentPort.postMessage({ type: 'error', message: (err && err.message) || String(err) });
  } finally {
    try { stagedIn?.cleanup(); } catch (_) {}
  }
});
