/* fastp-runner.worker.js — QC + adapter/quality trimming via fastp (WASM,
 * wasm64 + pthreads build — see fastp/WASM_BUILD.md). Loaded as a CLASSIC
 * worker so it can importScripts() the Emscripten glue, like the KMA runner.
 *
 * Job: { type: 'run', files: [File, File?], paired: bool, nanopore: bool,
 *        options?: object, engine?: 'wasm64' | 'wasm32', threads?: number,
 *        tmpRunId?: string }
 * Posts:
 *   { type:'log', text }                     progress lines
 *   { type:'done', report, reads:[File...], html, paired }  on success
 *   { type:'error', message }                on failure
 *
 * Streaming metagenome pipeline:
 *   - Input FASTQs mount zero-copy via WORKERFS (4 MiB gzbuffer chunks; 0 bytes
 *     of raw FASTQ staged in WASM RAM).
 *   - Filtered output FASTQs stream straight to OPFS FileSystemSyncAccessHandles
 *     and return disk-backed File objects (0 bytes held in WASM or JS RAM).
 *   - In Nanopore mode, fastp runs stats-only (no --out1, no trimming, no
 *     filtering, no duplication bitmap) using up to 4 threads.
 */

const FASTP_BUILD = 'wasm32d';
const FASTP_DIR_URL = new URL('../fastp/', self.location.href).href;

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
  importScripts(FASTP_DIR_URL + (eng === 'wasm32' ? 'fastp32.js' : 'fastp.js') + '?v=' + FASTP_BUILD);
} else {

const WORKER_IO_URL = new URL('./worker-io.js?v=' + FASTP_BUILD, self.location.href).href;

importScripts(WORKER_IO_URL);
const WIO = self.WorkerIO;

const post = (msg) => self.postMessage(msg);

let modulePromise = null;

// wasm32 build: a shared memory reserves its maximum up front and phones
// refuse large reservations, so take the largest maximum the device accepts
// (the module's own ceiling is 4 GB). Same rule as the KMA runner.
function createWasm32Memory() {
  const initial = 67108864 / 65536; // INITIAL_MEMORY of the fastp32 build
  for (const mb of [4096, 2048, 1024, 512]) {
    try {
      return new WebAssembly.Memory({ initial, maximum: mb * 16, shared: true });
    } catch (_) { /* try a smaller reservation */ }
  }
  return null;
}

// engine is 'wasm64' (fastp.js) or 'wasm32' (fastp32.js, for browsers
// without Memory64; see fastp/WASM_BUILD.md).
function loadModule(engine) {
  if (modulePromise) return modulePromise;
  const jsUrl = FASTP_DIR_URL + (engine === 'wasm32' ? 'fastp32.js' : 'fastp.js') + '?v=' + FASTP_BUILD;
  modulePromise = new Promise((resolve, reject) => {
    const Module = {
      noExitRuntime: true,
      locateFile(path) {
        return FASTP_DIR_URL + path + '?v=' + FASTP_BUILD;
      },
      // pthread workers must spawn from the glue itself, not this runner
      // script (self.location points at js/, like the KMA runner)
      mainScriptUrlOrBlob: jsUrl,
      print(text) { post({ type: 'log', text: String(text) }); },
      printErr(text) { post({ type: 'log', text: String(text) }); },
      onRuntimeInitialized() { resolve(Module); },
      onAbort(reason) { reject(new Error('fastp module aborted: ' + reason)); },
    };
    if (engine === 'wasm32') {
      const memory = createWasm32Memory();
      if (memory) Module.wasmMemory = memory;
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

// Adapter sequences: 5–100 IUPAC bases. Returns the cleaned sequence, null
// for blank, or undefined when invalid (caller warns and falls back to auto).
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
    // fastp is Illumina-oriented; for ONT we only want statistics without
    // trimming, dropping reads, evaluating Illumina duplication, or wasting
    // time/RAM re-gzipping an untouched output FASTQ. Without --out1, multiple
    // consumer threads produce identical summary statistics (pool fits <= 4).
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
  args.push(
    '--json', '/out/report.json', '--html', '/out/report.html',
    // Single-threaded on purpose when writing filtered FASTQs: with >1
    // consumer thread fastp's output read order is nondeterministic, and
    // proxied FS writes serialise on the runtime thread anyway.
    '--thread', '1');

  // ── Adapter trimming ──
  if (o.adapterTrim === false) {
    args.push('--disable_adapter_trimming');
  } else {
    const a1 = cleanAdapter(o.adapterR1);
    if (a1 === undefined) {
      post({ type: 'log', text: 'Ignoring adapter R1: expected 5–100 IUPAC bases (A C G T U R Y S W K M B D H V N); using auto-detection instead.' });
    }
    const a2 = paired ? cleanAdapter(o.adapterR2) : null;
    if (a2 === undefined) {
      post({ type: 'log', text: 'Ignoring adapter R2: expected 5–100 IUPAC bases (A C G T U R Y S W K M B D H V N); using auto-detection instead.' });
    }
    if (a1) args.push('--adapter_sequence', a1);
    if (a2) args.push('--adapter_sequence_r2', a2);
    // An explicit sequence is an explicit choice — only auto-detect when the
    // user left both fields blank.
    if (paired && !a1 && !a2) args.push('--detect_adapter_for_pe');
  }

  // ── Quality filtering (on by default, with fastp's thresholds — the UI
  // pre-fills the same values; opt out to keep every trimmed read) ──
  if (o.qualityFilter === false) {
    args.push('--disable_quality_filtering');
  } else {
    args.push('--qualified_quality_phred', String(clampInt(o.qualifiedPhred, 15, 1, 40)),
              '--unqualified_percent_limit', String(clampInt(o.unqualifiedPercent, 40, 0, 100)),
              '--n_base_limit', String(clampInt(o.nBaseLimit, 5, 0, 50)));
  }

  // ── Length filtering (on by default, min 15 bp, no upper limit) ──
  if (o.lengthFilter === false) {
    args.push('--disable_length_filtering');
  } else {
    args.push('--length_required', String(clampInt(o.minLength, 15, 1, 1000)));
    const maxLen = clampInt(o.maxLength, 0, 0, 100000);
    if (maxLen > 0) args.push('--length_limit', String(maxLen));
  }

  // ── Poly-G tails (two-color chemistry: NextSeq/NovaSeq) ──
  if (o.polyG === 'on') args.push('--trim_poly_g');
  else if (o.polyG === 'off') args.push('--disable_trim_poly_g');

  // ── Overlap-based base correction (paired only) ──
  if (paired && o.correction) args.push('--correction');

  return args;
}

// Run fastp via the wasm_wrapper entry point: fastp_run spawns a pthread that
// runs fastp's native threaded pipeline while this worker's JS event loop stays
// free to service WORKERFS reads and OPFS writes. Completion is signalled
// immediately via MAIN_THREAD_ASYNC_EM_ASM (_onFastpDone), with a light fallback
// state poll so background-tab timer throttling never stalls completion.
function runFastp(Module, args) {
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
    }, 200);
  });
}

self.onmessage = async (e) => {
  const job = e.data;
  if (!job || job.type !== 'run') return;
  let stagedIn = null;
  let opfsOut = null;
  try {
    const Module = await loadModule(job.engine);
    const FS = Module.FS;
    for (const dir of ['/tmp', '/in', '/out']) {
      try { FS.mkdir(dir); } catch (_) { /* exists */ }
    }

    const paired = !!job.paired && job.files.length === 2;
    const nanopore = !!job.nanopore;
    const keepIntermediates = !!job.keepIntermediates;
    const gzFlags = await Promise.all(job.files.map(WIO.isGzipBlob));

    // Mount input FASTQs zero-copy via WORKERFS (fastp only gzopens paths ending in .gz).
    const inEntries = job.files.map((file, i) => ({
      name: `r${i + 1}.fastq${gzFlags[i] ? '.gz' : ''}`,
      file,
    }));
    stagedIn = await WIO.stageInputFiles(Module, inEntries, '/in');

    // When keepIntermediates is off (default) and OPFS is available, write
    // plain .fastq so fastp skips zlib deflate (~70% of its CPU time) and
    // downstream Deacon / KMA / ARGjacent skip zlib inflate as well. When
    // keepIntermediates is on (or OPFS is unavailable and falling back to
    // MEMFS), write .fastq.gz.
    const gzNames = paired
      ? ['filtered_1.fastq.gz', 'filtered_2.fastq.gz']
      : ['filtered.fastq.gz'];
    const plainNames = paired
      ? ['filtered_1.fastq', 'filtered_2.fastq']
      : ['filtered.fastq'];

    opfsOut = nanopore
      ? null
      : await WIO.mountOpfsPreopened(
          Module,
          job.tmpRunId,
          keepIntermediates ? gzNames : [...plainNames, ...gzNames],
          '/opfs',
        );
    const usePlain = Boolean(!nanopore && !keepIntermediates && opfsOut?.backedByOpfs);
    const outBaseNames = usePlain ? plainNames : gzNames;
    const outMime = usePlain ? 'text/plain' : 'application/gzip';
    const outPaths = nanopore ? [] : outBaseNames.map(n => opfsOut.pathOf(n));

    const args = buildArgs(stagedIn.paths, outPaths, job.options, { paired, nanopore, threads: job.threads });

    post({ type: 'log', text: `$ fastp ${args.join(' ')}` });
    const exitCode = await runFastp(Module, args);
    if (exitCode !== 0) throw new Error(`fastp exited with code ${exitCode}`);

    const reportRaw = FS.readFile('/out/report.json', { encoding: 'utf8' });
    const report = JSON.parse(reportRaw);

    const reads = [];
    if (!nanopore && opfsOut) {
      for (const name of outBaseNames) {
        const file = await opfsOut.takeFile(name, outMime);
        if (file) reads.push(file);
      }
    }

    let html = null;
    try {
      html = FS.readFile('/out/report.html', { encoding: 'utf8' });
    } catch (_) { /* optional */ }

    try { stagedIn?.cleanup(); stagedIn = null; } catch (_) {}
    try { await opfsOut?.cleanup(); opfsOut = null; } catch (_) {}

    post({ type: 'done', report, reads, html, paired });
  } catch (err) {
    try { stagedIn?.cleanup(); } catch (_) {}
    try { await opfsOut?.cleanup(); } catch (_) {}
    post({ type: 'error', message: (err && err.message) || String(err) });
  }
};

} // end non-pthread runner worker
