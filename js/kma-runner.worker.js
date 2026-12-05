/* kma-runner.worker.js — runs ONE KMA analysis in an isolated Web Worker.
 *
 * Why a worker:
 *   - KMA is multithreaded (pthreads). A fresh worker is spawned per run and
 *     terminated afterwards, giving clean KMA globals every run and returning
 *     any grown linear memory back to the OS immediately.
 *   - Input FASTQs mount zero-copy via WORKERFS (4 MiB FileBuff reads; 0 bytes
 *     of raw FASTQ staged in MEMFS), while kma_start() runs kma_main() on a
 *     wrapper pthread so this worker's JS event loop services WORKERFS reads
 *     and stdio proxies with zero latency.
 *
 * Loaded as a CLASSIC worker so it can importScripts() the Emscripten glue.
 */

const KMA_BUILD = 'wasm32c';
const KMA_DIR_URL = new URL('../kma/', self.location.href).href;

// Emscripten 7+ spawns pthread pool workers at self.location.href with
// self.name === 'em-pthread'; route them directly to the matching WASM glue.
if (self.name === 'em-pthread') {
  const p = new URLSearchParams(self.location.search).get('engine');
  const mem64 = (() => {
    try {
      const m = new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0, 5, 3, 1, 4, 1]);
      return WebAssembly.validate(m) && !!new WebAssembly.Memory({ address: 'i64', initial: 1n, maximum: 1n });
    } catch (_) { return false; }
  })();
  const eng = p === 'wasm32' || p === 'wasm64' ? p : (mem64 ? 'wasm64' : 'wasm32');
  importScripts(KMA_DIR_URL + (eng === 'wasm32' ? 'kma32.js' : 'kma.js') + '?v=' + KMA_BUILD);
} else {

const WORKER_IO_URL = new URL('./worker-io.js?v=' + KMA_BUILD, self.location.href).href;

importScripts(WORKER_IO_URL);
const WIO = self.WorkerIO;

let modulePromise = null;

// A shared memory reserves its maximum up front, and phones refuse large
// reservations, so the wasm32 build gets the largest maximum the device
// accepts (the module's own ceiling is 4 GB). Returns [memory, MB].
function createWasm32Memory() {
  const initial = 67108864 / 65536; // INITIAL_MEMORY in Makefile.wasm32
  for (const mb of [4096, 2048, 1024, 512]) {
    try {
      return [new WebAssembly.Memory({ initial, maximum: mb * 16, shared: true }), mb];
    } catch (_) { /* try a smaller reservation */ }
  }
  return [null, 0];
}

// Load + initialise the Emscripten module once in this worker. engine is
// 'wasm64' (kma.js) or 'wasm32' (kma32.js, for browsers without Memory64).
function loadModule(engine, threads) {
  if (modulePromise) return modulePromise;
  const jsName = engine === 'wasm32' ? 'kma32.js' : 'kma.js';
  const jsUrl = KMA_DIR_URL + jsName + '?v=' + KMA_BUILD;
  modulePromise = new Promise((resolve, reject) => {
    const Module = {
      noExitRuntime: true,
      // KMA spawns its pthread workers via `new Worker(mainScriptUrlOrBlob)`.
      // We must point that at the glue itself — importScripts() leaves
      // self.location (and Emscripten's _scriptName) pointing at THIS runner
      // script, which would spawn the wrong file as a pthread.
      mainScriptUrlOrBlob: jsUrl,
      locateFile(path) { return KMA_DIR_URL + path + '?v=' + KMA_BUILD; },
      print(text) { post({ type: 'log', level: 'stdout', text }); },
      printErr(text) { post({ type: 'log', level: 'stderr', text }); },
      onRuntimeInitialized() { resolve(Module); },
      onAbort(reason) { reject(new Error('KMA module aborted: ' + reason)); },
    };
    if (engine === 'wasm32') {
      // Producer and consumer stages may each run -t threads, plus the pipe
      // threads and the async kma_start wrapper pthread.
      Module.kmaPoolSize = 2 * Math.max(threads || 4, 4) + 4;
      const [memory, mb] = createWasm32Memory();
      if (memory) {
        Module.wasmMemory = memory;
        post({ type: 'log', level: 'info', text: `32-bit engine, memory limit ${mb >= 1024 ? mb / 1024 + ' GB' : mb + ' MB'}` });
      }
    }
    self.Module = Module;
    try {
      importScripts(jsUrl);
    } catch (e) {
      reject(e);
    }
  });
  return modulePromise;
}

function post(msg, transfer) { self.postMessage(msg, transfer || []); }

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
    }, 200);
  });
}

self.onmessage = async (e) => {
  const job = e.data;
  if (!job || job.type !== 'run') return;

  let stagedIn = null;
  try {
    const Module = await loadModule(job.engine, job.threads);
    const FS = Module.FS;

    // Stage the database directories + index files into MEMFS.
    for (const dir of job.mkdirs) {
      try { FS.mkdir(dir); } catch (_) { /* already exists */ }
    }
    for (const w of job.writes) {
      FS.writeFile(w.path, w.data);
    }

    // Mount input FASTQs zero-copy via WORKERFS (0 bytes of raw FASTQ in MEMFS),
    // falling back to streamed MEMFS staging only if FileReaderSync is unavailable.
    const inDir = job.inputDir || '/mnt/input';
    stagedIn = await WIO.stageInputFiles(
      Module,
      job.inputFiles.map(inp => ({ name: inp.name, file: inp.file, bytes: inp.bytes })),
      inDir,
    );

    const exitCode = await runKmaAsync(Module, job.args);

    // Read outputs back out of MEMFS, transferring binary buffers zero-copy.
    const outputs = {};
    const transfer = [];
    for (const o of job.outputs) {
      try {
        if (o.binary) {
          const data = FS.readFile(o.path); // Uint8Array
          if (data && data.length) {
            outputs[o.ext] = { data, binary: true };
            transfer.push(data.buffer);
          }
        } else {
          const data = FS.readFile(o.path, { encoding: 'utf8' });
          if (data && data.trim().length) {
            outputs[o.ext] = { data, binary: false };
          }
        }
      } catch (_) { /* output not produced for this run */ }
    }

    post({ type: 'done', exitCode, outputs }, transfer);
  } catch (err) {
    post({ type: 'error', message: (err && err.message) || String(err) });
  } finally {
    try { stagedIn?.cleanup(); } catch (_) {}
  }
};

} // end non-pthread runner worker
