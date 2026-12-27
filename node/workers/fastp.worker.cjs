/* fastp.worker.cjs — Isolated Node.js worker_threads runner for fastp WASM
 * (fastp/fastp.js for wasm64 or fastp/fastp32.js for wasm32).
 *
 * Mounts input FASTQs zero-copy via host-fs.cjs and writes filtered FASTQs
 * straight to a real OS temp directory with 0 bytes buffered in WASM RAM.
 */
'use strict';

const fs = require('node:fs');
const path = require('node:path');
const { parentPort } = require('node:worker_threads');
const { mountHostInputFiles, mountHostWorkDir, isGzipFile } = require('../host-fs.cjs');

const PKG_ROOT = path.resolve(__dirname, '..', '..');
const FASTP_DIR = path.join(PKG_ROOT, 'fastp');

let modulePromise = null;

function createWasm32Memory() {
  const initial = 67108864 / 65536;
  for (const mb of [4096, 2048, 1024, 512]) {
    try {
      return new WebAssembly.Memory({ initial, maximum: mb * 16, shared: true });
    } catch (_) {}
  }
  return null;
}

function loadModule(engine) {
  if (modulePromise) return modulePromise;
  const jsName = engine === 'wasm32' ? 'fastp32.js' : 'fastp.js';
  const jsPath = path.join(FASTP_DIR, jsName);
  modulePromise = new Promise((resolve, reject) => {
    const Module = {
      noExitRuntime: true,
      locateFile(p) { return path.join(FASTP_DIR, p); },
      print(text) { parentPort.postMessage({ type: 'log', text: String(text) }); },
      printErr(text) { parentPort.postMessage({ type: 'log', text: String(text) }); },
      onRuntimeInitialized() { resolve(Module); },
      onAbort(reason) { reject(new Error('fastp module aborted: ' + reason)); },
    };
    if (engine === 'wasm32') {
      const mem = createWasm32Memory();
      if (mem) Module.wasmMemory = mem;
    }
    try {
      const code = fs.readFileSync(jsPath, 'utf8');
      const fn = new Function('Module', 'require', '__filename', '__dirname', 'module', 'exports', code);
      fn(Module, require, jsPath, FASTP_DIR, { exports: {} }, {});
    } catch (err) {
      reject(err);
    }
  });
  return modulePromise;
}

const IUPAC_ADAPTER_RE = /^[ACGTURYSWKMBDHVN]{5,100}$/;
function cleanAdapter(seq) {
  const s = String(seq || '').replace(/\s+/g, '').toUpperCase();
  if (!s) return null;
  return IUPAC_ADAPTER_RE.test(s) ? s : undefined;
}

function clampInt(v, fallback, lo, hi) {
  const n = Math.round(Number(v));
  return Number.isFinite(n) ? Math.min(hi, Math.max(lo, n)) : fallback;
}

function buildArgs(inNames, outNames, options, { paired, nanopore, threads }) {
  const o = options || {};
  const args = ['--in1', inNames[0]];
  if (paired) args.push('--in2', inNames[1]);

  if (nanopore) {
    const ontThreads = clampInt(threads, 4, 1, 4);
    args.push(
      '--json', '/out/report.json', '--html', '/out/report.html',
      '--thread', String(ontThreads),
      '--disable_adapter_trimming', '--disable_quality_filtering',
      '--disable_length_filtering', '--disable_trim_poly_g',
      '--dont_eval_duplication',
    );
    return args;
  }

  args.push('--out1', outNames[0]);
  if (paired) args.push('--out2', outNames[1]);
  args.push('--json', '/out/report.json', '--html', '/out/report.html', '--thread', '1');

  if (o.adapterTrim === false) {
    args.push('--disable_adapter_trimming');
  } else {
    const a1 = cleanAdapter(o.adapterR1);
    const a2 = paired ? cleanAdapter(o.adapterR2) : null;
    if (a1) args.push('--adapter_sequence', a1);
    if (a2) args.push('--adapter_sequence_r2', a2);
    if (paired && !a1 && !a2) args.push('--detect_adapter_for_pe');
  }

  if (o.qualityFilter === false) {
    args.push('--disable_quality_filtering');
  } else {
    args.push(
      '--qualified_quality_phred', String(clampInt(o.qualifiedPhred, 15, 1, 40)),
      '--unqualified_percent_limit', String(clampInt(o.unqualifiedPercent, 40, 0, 100)),
      '--n_base_limit', String(clampInt(o.nBaseLimit, 5, 0, 50)),
    );
  }

  if (o.lengthFilter === false) {
    args.push('--disable_length_filtering');
  } else {
    args.push('--length_required', String(clampInt(o.minLength, 15, 1, 1000)));
    const maxLen = clampInt(o.maxLength, 0, 0, 100000);
    if (maxLen > 0) args.push('--length_limit', String(maxLen));
  }

  if (o.polyG === 'on') args.push('--trim_poly_g');
  else if (o.polyG === 'off') args.push('--disable_trim_poly_g');

  if (paired && o.correction) args.push('--correction');

  return args;
}

function runFastpAsync(Module, args) {
  return new Promise((resolve, reject) => {
    let settled = false;
    let timer = null;
    const finish = (code) => {
      if (settled) return;
      settled = true;
      if (timer) clearInterval(timer);
      Module._onFastpDone = null;
      resolve(code);
    };
    Module._onFastpDone = (code) => finish(code);
    const rc = Module.ccall('fastp_run', 'number', ['string'], [args.join(' ')]);
    if (rc !== 0) {
      settled = true;
      Module._onFastpDone = null;
      reject(new Error(`fastp_run failed to start (code ${rc})`));
      return;
    }
    timer = setInterval(() => {
      try {
        if (Module.ccall('fastp_state', 'number') === 2) {
          finish(Module.ccall('fastp_code', 'number'));
        }
      } catch (_) {}
    }, 100);
  });
}

parentPort.on('message', async (job) => {
  if (!job || job.type !== 'run') return;
  let stagedIn = null;
  let hostOut = null;
  try {
    const Module = await loadModule(job.engine || 'wasm64');
    const FS = Module.FS;
    for (const dir of ['/tmp', '/in', '/out']) {
      try { FS.mkdir(dir); } catch (_) {}
    }

    const paired = Boolean(job.paired && job.inputPaths.length === 2);
    const nanopore = Boolean(job.nanopore);
    const keepIntermediates = Boolean(job.keepIntermediates);

    const inEntries = job.inputPaths.map((hostPath, i) => ({
      name: `r${i + 1}.fastq${isGzipFile(hostPath) ? '.gz' : ''}`,
      hostPath,
    }));
    stagedIn = mountHostInputFiles(Module, inEntries, '/in');

    const ext = keepIntermediates ? '.fastq.gz' : '.fastq';
    const outBasenames = paired ? [`filtered_1${ext}`, `filtered_2${ext}`] : [`filtered${ext}`];

    let outVfsPaths = [];
    if (!nanopore) {
      hostOut = mountHostWorkDir(Module, job.outDir, '/opfs');
      outVfsPaths = outBasenames.map(n => hostOut.pathOf(n));
    }

    const args = buildArgs(stagedIn.paths, outVfsPaths, job.options, {
      paired,
      nanopore,
      threads: job.threads || 4,
    });
    const exitCode = await runFastpAsync(Module, args);
    if (exitCode !== 0) {
      throw new Error(`fastp exited with code ${exitCode}`);
    }

    let report = null;
    try {
      report = JSON.parse(FS.readFile('/out/report.json', { encoding: 'utf8' }));
    } catch (_) {}
    let html = null;
    try {
      html = FS.readFile('/out/report.html', { encoding: 'utf8' });
    } catch (_) {}

    const outputPaths = [];
    if (hostOut) {
      hostOut.flushAll();
      for (const name of outBasenames) {
        const hp = hostOut.hostPathOf(name);
        if (fs.existsSync(hp) && fs.statSync(hp).size > 0) outputPaths.push(hp);
      }
    }

    parentPort.postMessage({ type: 'done', report, html, outputPaths, paired });
  } catch (err) {
    parentPort.postMessage({ type: 'error', message: (err && err.message) || String(err) });
  } finally {
    try { stagedIn?.cleanup(); } catch (_) {}
    try { hostOut?.cleanup(); } catch (_) {}
  }
});
