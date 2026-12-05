/* argjacent-runner.worker.js — runs ONE complete ARGjacent pipeline in an isolated Web Worker.
 *
 * Stages inside this worker:
 *   1. Mount R1 and R2 via zero-copy WORKERFS (4 MiB gzbuffer streaming — 0 bytes of raw FASTQ in WASM RAM)
 *   2. Run `aw`   (2-pass anchor walk + read recruitment, auto-partitioning into P parts if graph > -m MB)
 *   3. Run `awx`  (branching context proposer on recruited reads, redo = 0 & 300)
 *   4. Run `awv`  (single-pass dual strict + tolerant read-to-candidate record builder, `-q -Z`)
 *   5. Run `ArgjacentVerify` (exact JS port of verify.py + other_genes + pair.py + gfa.py + cli.py)
 *
 * Loaded as a classic Web Worker so it can importScripts() the Emscripten pthread glue
 * (`argjacent.js` for wasm64 or `argjacent32.js` for wasm32) and `argjacent-verify.js`.
 */

const ARGJACENT_BUILD = 'v060c';
const ARGJ_DIR_URL = new URL('../argjacent/', self.location.href).href;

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
  importScripts(ARGJ_DIR_URL + (eng === 'wasm32' ? 'argjacent32.js' : 'argjacent.js') + '?v=' + ARGJACENT_BUILD);
} else {

const VERIFY_URL = new URL('./argjacent-verify.js?v=' + ARGJACENT_BUILD, self.location.href).href;
const WORKER_IO_URL = new URL('./worker-io.js?v=' + ARGJACENT_BUILD, self.location.href).href;

importScripts(VERIFY_URL, WORKER_IO_URL);
const AV = self.ArgjacentVerify;
const WIO = self.WorkerIO;

let modulePromise = null;
let wasm32LimitMb = 0;
let lastDiagErr = '';

function isDiagnosticErr(line) {
  const s = String(line || '').trim();
  if (!s) return false;
  return /^(?:aw|awx|awv):\s+(?!warning:|part \d|the map of this sample (?:does not fit|has more)|redo \d|\d+ reads|\d+ gene ends|job \d)/.test(s);
}

function createWasm32Memory() {
  const initial = 67108864 / 65536;
  for (const mb of [4096, 2048, 1024, 512]) {
    try {
      return [new WebAssembly.Memory({ initial, maximum: mb * 16, shared: true }), mb];
    } catch (_) { /* try smaller reservation */ }
  }
  return [null, 0];
}

function post(msg, transfer) {
  self.postMessage(msg, transfer || []);
}

function loadModule(engine, threads) {
  if (modulePromise) return modulePromise;
  const jsName = engine === 'wasm32' ? 'argjacent32.js' : 'argjacent.js';
  const jsUrl = ARGJ_DIR_URL + jsName + '?v=' + ARGJACENT_BUILD;
  modulePromise = new Promise((resolve, reject) => {
    const Module = {
      noExitRuntime: true,
      mainScriptUrlOrBlob: jsUrl,
      argjacentPoolSize: Math.min(Math.max((threads || 4) + 2, 4), 16),
      locateFile(path) { return ARGJ_DIR_URL + path + '?v=' + ARGJACENT_BUILD; },
      print(text) { post({ type: 'log', level: 'stdout', text }); },
      printErr(text) {
        if (isDiagnosticErr(text)) lastDiagErr = String(text).trim();
        post({ type: 'log', level: 'stderr', text });
      },
      onRuntimeInitialized() { resolve(Module); },
      onAbort(reason) { reject(new Error('ARGjacent WASM aborted: ' + reason)); },
    };
    if (engine === 'wasm32') {
      const [memory, mb] = createWasm32Memory();
      wasm32LimitMb = mb || 1024;
      if (memory) {
        Module.wasmMemory = memory;
        post({ type: 'log', level: 'info', text: `ARGjacent 32-bit engine, memory ceiling ${mb >= 1024 ? (mb / 1024) + ' GB' : mb + ' MB'}` });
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

function callC(Module, fnName, argTypes, args) {
  try {
    return Module.ccall(fnName, 'number', argTypes, args);
  } catch (err) {
    if (err && (err.name === 'ExitStatus' || typeof err.status === 'number')) {
      return err.status || 1;
    }
    throw err;
  }
}

function safeUnlink(FS, path) {
  try { FS.unlink(path); } catch (_) { /* ignore */ }
}

function mkdirp(FS, path) {
  try { FS.mkdir(path); } catch (_) { /* already exists */ }
}

self.onmessage = async (e) => {
  const job = e.data;
  if (!job || job.type !== 'run') return;

  let stagedIn = null;
  let opfsWork = null;
  try {
    const engine = job.engine || 'wasm64';
    const threads = Math.max(1, Math.min(16, job.threads || 4));
    const flank = Math.max(100, job.flank || 10000);
    const k = job.k || 21;
    const w = job.w || 11;
    const minShare = job.minShare ?? 0.002;
    const maxPaths = job.maxPaths || AV.PATHS_DEFAULT;
    const maxAnchors = job.maxAnchors || 2000000;
    const pairBp = job.pairBp || 500;

    post({ type: 'progress', text: 'Initialising ARGjacent engine…' });
    const Module = await loadModule(engine, threads);
    const FS = Module.FS;

    mkdirp(FS, '/mnt');
    mkdirp(FS, '/work');
    mkdirp(FS, '/work/c');
    mkdirp(FS, '/work/v');
    mkdirp(FS, '/work/vt');

    const genes = AV.parseGenesFasta(job.genesFasta);
    FS.writeFile('/work/genes.fa', job.genesFasta);

    // Mount R1 & R2 zero-copy via WORKERFS when File/Blob objects are given,
    // or write Uint8Array buffers directly in test environments. Detect gzip by
    // magic bytes (1f 8b) so autoBloomBits always scales compressed vs plain sizes.
    let r1IsGz = /\.gz$/i.test(job.r1Name || '');
    let r2IsGz = /\.gz$/i.test(job.r2Name || '');
    let r1Size = job.r1Size || 0;
    let r2Size = job.r2Size || 0;

    if (job.r1Blob && job.r2Blob) {
      [r1IsGz, r2IsGz] = await Promise.all([WIO.isGzipBlob(job.r1Blob), WIO.isGzipBlob(job.r2Blob)]);
      r1Size = job.r1Blob.size;
      r2Size = job.r2Blob.size;
      const r1MountName = r1IsGz ? 'r1.fq.gz' : 'r1.fq';
      const r2MountName = r2IsGz ? 'r2.fq.gz' : 'r2.fq';
      stagedIn = await WIO.stageInputFiles(Module, [
        { name: r1MountName, file: job.r1Blob },
        { name: r2MountName, file: job.r2Blob },
      ], '/mnt');
    } else if (job.r1Bytes && job.r2Bytes) {
      r1IsGz = (job.r1Bytes.byteLength >= 2 && job.r1Bytes[0] === 0x1f && job.r1Bytes[1] === 0x8b) || r1IsGz;
      r2IsGz = (job.r2Bytes.byteLength >= 2 && job.r2Bytes[0] === 0x1f && job.r2Bytes[1] === 0x8b) || r2IsGz;
      r1Size = job.r1Bytes.byteLength;
      r2Size = job.r2Bytes.byteLength;
      const r1MountName = r1IsGz ? 'r1.fq.gz' : 'r1.fq';
      const r2MountName = r2IsGz ? 'r2.fq.gz' : 'r2.fq';
      stagedIn = await WIO.stageInputFiles(Module, [
        { name: r1MountName, bytes: job.r1Bytes },
        { name: r2MountName, bytes: job.r2Bytes },
      ], '/mnt');
    } else {
      throw new Error('Missing paired-end read inputs (r1 and r2) for ARGjacent.');
    }

    const [r1Path, r2Path] = stagedIn.paths;
    const r1MountName = r1IsGz ? 'r1.fq.gz' : 'r1.fq';
    const r2MountName = r2IsGz ? 'r2.fq.gz' : 'r2.fq';

    // Back multi-part aw.map and recruited aw.reads.tsv with OPFS on disk so
    // giant metagenomes never hold multi-GB map files in WASM linear memory.
    opfsWork = await WIO.mountOpfsPreopened(
      Module,
      job.tmpRunId,
      ['aw.map', 'aw.genes.tsv', 'aw.stats.txt', 'aw.reads.tsv'],
      '/opfs',
    );
    const awPrefix = opfsWork.dir + '/aw';
    const awReadsPath = awPrefix + '.reads.tsv';

    // Memory budget & Bloom sizing (matching cli.py)
    const defaultBudgetMb = engine === 'wasm32'
      ? Math.max(180, Math.floor((wasm32LimitMb || 1024) * 0.42))
      : 2400;
    const budgetMb = job.maxMemMb || defaultBudgetMb;
    let bits = job.bloomBits || AV.autoBloomBits([
      { size: r1Size, name: r1MountName },
      { size: r2Size, name: r2MountName },
    ], w);
    while (bits > 24 && Math.pow(2, bits - 3) / 1048576.0 > 0.35 * budgetMb && !job.bloomBits) {
      bits--;
    }
    const mapBudgetMb = (budgetMb - Math.min(0.1 * budgetMb, 256.0)).toFixed(1);

    // ── [1/4] Anchor walk (`aw`) ──
    post({ type: 'progress', text: `Anchor walk across paired reads (${genes.length} target gene${genes.length === 1 ? '' : 's'}, ±${(flank / 1000).toFixed(0)} kb)…` });
    const awArgs = [
      '-k', String(k),
      '-w', String(w),
      '-D', String(flank),
      '-b', String(bits),
      '-p', String(minShare),
      '-M', String(maxAnchors),
      '-t', String(threads),
      '-m', mapBudgetMb,
    ];
    if (job.forceParts) awArgs.push('-P', String(job.forceParts));
    awArgs.push('-g', '/work/genes.fa', '-o', awPrefix, r1Path, r2Path);

    lastDiagErr = '';
    let rc = callC(Module, 'argjacent_aw_run', ['string'], [awArgs.join(' ')]);
    if (rc !== 0) throw new Error(`ARGjacent anchor walk (aw) exited with status ${rc}${lastDiagErr ? ` (${lastDiagErr})` : ''}`);

    const awStats = AV.parseAwStats(FS.readFile(awPrefix + '.stats.txt', { encoding: 'utf8' }));
    const genesTsvLines = FS.readFile(awPrefix + '.genes.tsv', { encoding: 'utf8' }).trim().split('\n');
    const presentIndices = [];
    for (let i = 1; i < genesTsvLines.length; i++) {
      const cols = genesTsvLines[i].split('\t');
      if (parseInt(cols[3] || '0', 10) > 0) presentIndices.push(i - 1);
    }

    const readLen = parseInt(awStats.read_len_median || '0', 10) || 0;
    const keptReads = parseInt(awStats.kept_reads || '0', 10) || 0;
    const meanRl = parseFloat(awStats.read_len_mean || '150') || 150.0;

    // ── [2/4] Propose branching candidate contexts (`awx`) ──
    let candsByGene = new Map();
    let candsFastaByGene = new Map();
    let mergeStats = { candidates: 0 };

    if (presentIndices.length > 0) {
      post({ type: 'progress', text: `Extending candidate flanks from ${presentIndices.length} detected gene${presentIndices.length === 1 ? '' : 's'}…` });
      const seedsFa = AV.buildSeedsFasta(genes, presentIndices);
      FS.writeFile('/work/seeds.fa', seedsFa);

      const needMb = keptReads * (meanRl * (0.5 + 10.0 / 8.0) + 10.0) / 1048576.0 + 160.0;
      const awxArgs = ['-c', String(maxPaths), '-D', String(flank), '-r', '0,300', '-t', String(threads)];
      if (needMb > 0.85 * budgetMb) awxArgs.push('-S', '16');
      awxArgs.push('/work/seeds.fa', '/work/x', awReadsPath);

      lastDiagErr = '';
      rc = callC(Module, 'argjacent_awx_run', ['string'], [awxArgs.join(' ')]);
      if (rc !== 0) throw new Error(`ARGjacent proposer (awx) exited with status ${rc}${lastDiagErr ? ` (${lastDiagErr})` : ''}`);

      const r0Tsv = FS.readFile('/work/x.r0.tsv', { encoding: 'utf8' });
      const r0Fa = FS.readFile('/work/x.r0.fa', { encoding: 'utf8' });
      const r300Tsv = FS.readFile('/work/x.r300.tsv', { encoding: 'utf8' });
      const r300Fa = FS.readFile('/work/x.r300.fa', { encoding: 'utf8' });
      safeUnlink(FS, '/work/x.r0.tsv');
      safeUnlink(FS, '/work/x.r0.fa');
      safeUnlink(FS, '/work/x.r300.tsv');
      safeUnlink(FS, '/work/x.r300.fa');

      const merged = AV.mergeAwxRuns(genes, r0Tsv, r0Fa, r300Tsv, r300Fa);
      candsByGene = merged.cands;
      candsFastaByGene = merged.candsFastaByGene;
      mergeStats = merged.stats;
      for (const [gi, fa] of candsFastaByGene.entries()) {
        FS.writeFile(`/work/c/${gi}.cands.fa`, fa);
      }
    }

    // ── [3/4] Verify candidate contexts (`awv` dual strict+tolerant + `ArgjacentVerify`) ──
    const verByGene = new Map();
    const failedGenes = new Map();
    if (candsByGene.size > 0) {
      post({ type: 'progress', text: `Certifying ${mergeStats.candidates} candidate contexts (strict + tolerant rules)…` });
      // Deduplicate genes with identical candidate signatures (matching cli.py)
      const canonOf = new Map();
      const uniqGenes = [];
      const sigToGene = new Map();
      for (const gi of [...candsByGene.keys()].sort((a, b) => a - b)) {
        const sig = candsByGene.get(gi).map(c => `${c.side}|${c.cand}|${c.gene_part}|${c.seq}`).join('\n');
        const c0 = sigToGene.get(sig);
        if (c0 === undefined) {
          sigToGene.set(sig, gi);
          canonOf.set(gi, gi);
          uniqGenes.push(gi);
        } else {
          canonOf.set(gi, c0);
        }
      }

      const vJobs = uniqGenes.map(gi => `/work/c/${gi}.cands.fa\t/work/v/${gi}`).join('\n') + '\n';
      const vtJobs = uniqGenes.map(gi => `/work/c/${gi}.cands.fa\t/work/vt/${gi}`).join('\n') + '\n';
      FS.writeFile('/work/v/jobs.tsv', vJobs);
      FS.writeFile('/work/vt/jobs.tsv', vtJobs);

      const awvArgs = [
        '-t', String(threads),
        '-q',
        '-Z', '/work/vt/jobs.tsv',
        ...AV.TOLERANT_ARGS,
        '/work/v/jobs.tsv',
        awReadsPath,
      ];
      lastDiagErr = '';
      rc = callC(Module, 'argjacent_awv_run', ['string'], [awvArgs.join(' ')]);
      if (rc !== 0) throw new Error(`ARGjacent record program (awv) exited with status ${rc}${lastDiagErr ? ` (${lastDiagErr})` : ''}`);

      const rlForRules = readLen || 150;
      for (const gi of uniqGenes) {
        try {
          const candsFaText = candsFastaByGene.get(gi);
          const loadDir = (dir) => ({
            idxText: FS.readFile(`/work/${dir}/${gi}.idx`, { encoding: 'utf8' }),
            i32Bytes: FS.readFile(`/work/${dir}/${gi}.i32`),
            entBytes: FS.readFile(`/work/${dir}/${gi}.ent`),
            levBytes: FS.readFile(`/work/${dir}/${gi}.lev`),
            tplBytes: FS.readFile(`/work/${dir}/${gi}.tpl`),
            candsFaText,
          });
          const sRes = AV.verifyGeneFromBuffers(loadDir('v'), rlForRules, false);
          const tRes = AV.verifyGeneFromBuffers(loadDir('vt'), rlForRules, true);
          for (const dir of ['v', 'vt']) {
            for (const ext of ['.idx', '.i32', '.ent', '.lev', '.tpl']) {
              safeUnlink(FS, `/work/${dir}/${gi}${ext}`);
            }
          }
          verByGene.set(gi, AV.mergeMeasures(sRes, tRes));
        } catch (err) {
          failedGenes.set(genes[gi][0], err.message || String(err));
        }
      }

      for (const [gi, c0] of canonOf.entries()) {
        if (gi === c0) continue;
        const g0Name = genes[c0][0];
        if (failedGenes.has(g0Name)) {
          failedGenes.set(genes[gi][0], failedGenes.get(g0Name));
        } else if (verByGene.has(c0)) {
          const pOld = `${c0}|`, pNew = `${gi}|`;
          const cloned = new Map();
          for (const [kName, val] of verByGene.get(c0).entries()) {
            const newName = pNew + kName.slice(pOld.length);
            cloned.set(newName, { ...val, name: pNew + val.name.slice(pOld.length) });
          }
          verByGene.set(gi, cloned);
        }
      }
    }

    // ── Co-localized target genes on flanking paths (`other_genes`) ──
    let otherGenesMap = new Map();
    if (genes.length > 1 && candsByGene.size > 0) {
      let allFa = '';
      for (const [gi, cs] of candsByGene.entries()) {
        for (const c of cs) allFa += `>${gi}|${c.side}|${c.cand}\n${c.seq}\n`;
      }
      FS.writeFile('/work/all_cands.fa', allFa);
      const rc1 = callC(Module, 'argjacent_aw_anchors', ['number', 'number', 'string', 'string'],
        [k, w, '/work/genes.fa', '/work/gene_anc.tsv']);
      const rc2 = callC(Module, 'argjacent_aw_anchors', ['number', 'number', 'string', 'string'],
        [k, w, '/work/all_cands.fa', '/work/cand_anc.tsv']);
      safeUnlink(FS, '/work/all_cands.fa');
      if (rc1 === 0 && rc2 === 0) {
        const gAnc = FS.readFile('/work/gene_anc.tsv', { encoding: 'utf8' });
        const cAnc = FS.readFile('/work/cand_anc.tsv', { encoding: 'utf8' });
        otherGenesMap = AV.parseOtherGenes(gAnc, cAnc, genes.map(g => g[0]), candsByGene);
      }
      safeUnlink(FS, '/work/gene_anc.tsv');
      safeUnlink(FS, '/work/cand_anc.tsv');
    }

    // ── [4/4] Pair two-sided contexts & build GFA v1.0 graph ──
    post({ type: 'progress', text: 'Pairing two-sided flanks and building GFA neighborhood graph…' });
    let readsStream = null;
    try {
      const stream = FS.open(awReadsPath, 'r');
      let closed = false;
      readsStream = {
        read(buf) {
          if (closed) return 0;
          return FS.read(stream, buf, 0, buf.length);
        },
        close() {
          if (!closed) {
            closed = true;
            try { FS.close(stream); } catch (_) {}
          }
        },
      };
    } catch (_) { /* empty */ }

    let assembled;
    try {
      assembled = AV.assembleOutputs({
        genes,
        presentIndices,
        candsByGene,
        verByGene,
        failedGenes,
        otherGenesMap,
        awStats,
        readsTsvBytes: readsStream,
        params: {
          flank,
          k,
          w,
          min_share: minShare,
          max_paths: maxPaths,
          pair_bp: pairBp,
          no_pair: Boolean(job.noPair),
          no_gfa: Boolean(job.noGfa),
        },
      });
    } finally {
      try { readsStream?.close(); } catch (_) {}
    }

    safeUnlink(FS, awReadsPath);
    try { stagedIn?.cleanup(); stagedIn = null; } catch (_) {}
    try { await opfsWork?.cleanup(); opfsWork = null; } catch (_) {}

    post({
      type: 'done',
      exitCode: failedGenes.size > 0 ? 1 : 0,
      summaryTsv: assembled.summaryTsv,
      contextsTsv: assembled.contextsTsv,
      flanksFa: assembled.flanksFa,
      pairsTsv: assembled.pairsTsv,
      flanksJson: assembled.flanksJson,
      gfaText: assembled.gfaText,
      gfaStats: assembled.gfaStats,
      uiGraphs: assembled.uiGraphs,
      flanksDoc: assembled.flanksDoc,
      counts: assembled.counts,
      nContexts: assembled.nContexts,
      nCertain1kb: assembled.nCertain1kb,
      nPairs: assembled.nPairs,
      mergeStats,
    });
  } catch (err) {
    try { stagedIn?.cleanup(); } catch (_) {}
    try { await opfsWork?.cleanup(); } catch (_) {}
    post({ type: 'error', message: (err && err.message) || String(err) });
  }
};

} // end non-pthread runner worker
