/* pipeline.js — Headless Node.js end-to-end OpenPathogen pipeline engine.
 *
 * Runs the exact same WebAssembly engines (`fastp`, `Deacon`, `KMA`, `ARGjacent`,
 * `Prodigal`, `minimap2+ProtSearch`) and exact same pure JS verification modules
 * (`evidence.js`, `hits.js`, `pointfinder.js`, `cabbage.js`, `hamronize.js`,
 * `dossier.js`) as openpathogen.org, streaming multi-GB local FASTQs zero-copy
 * from disk via `host-fs.cjs`.
 */

import fs from 'node:fs';
import fsp from 'node:fs/promises';
import os from 'node:os';
import path from 'node:path';
import { Worker } from 'node:worker_threads';
import { fileURLToPath } from 'node:url';

import {
  PKG_VERSION,
  KMA_DATABASES,
  ensureNodeBootstrap,
  pickNodeEngine,
  defaultThreads,
  loadKmaDatabaseBytes,
  loadCabbageData,
  loadPointFinderFiles,
  loadFlankAnnotBuffersNode,
  fetchAccessionToCache,
} from './runtime.js';
import { depleteHostReadsNode, DEACON_THRESHOLDS } from './deacon.js';
import { kmaIdentityFloor, normaliseThresholds } from '../js/thresholds.js';
import {
  pointfinderSpecies,
  evaluatePointFinder,
  pointfinderTsv,
  pointfinderPositionsTsv,
  mutationLabel,
} from '../js/pointfinder.js';
import {
  extractTargetGenesFromResults,
  ARGJACENT_VERSION,
} from '../js/argjacent.js';
import {
  hamronizeResults,
  toTsv as hamronizedTsv,
  toJson as hamronizedJson,
} from '../js/hamronize.js';
import {
  resolveSpecies,
  linkedEvidence,
  pointEvidence,
  STANDARDS,
  DEFAULT_STANDARD,
} from '../js/cabbage.js';
import { linkedAntibiotics } from '../js/antibiotic-classes.js';
import {
  buildAiDossier,
  formatAiDossierJson,
  formatAiDossierMarkdown,
  summarizeGeneEvidence,
} from '../js/dossier.js';
import { lookupGenePhenotype } from '../js/resfinder-db.js';
import { describeHit } from '../js/genes.js';

const WORKERS_DIR = path.join(path.dirname(fileURLToPath(import.meta.url)), 'workers');
const OUTPUT_EXTS = ['.res', '.frag.gz', '.aln', '.fsa', '.vcf.gz', '.mat.gz', '.mapstat', '.sam'];

const DB_ALIASES = {
  resfinder: 'resfinder',
  card: 'card_homolog',
  card_homolog: 'card_homolog',
  vfdb: 'vfdb_core',
  vfdb_core: 'vfdb_core',
  pointfinder: 'pointfinder',
};

export function normalizeDbList(dbs) {
  if (!dbs || (Array.isArray(dbs) && dbs.length === 0)) {
    return ['resfinder', 'pointfinder'];
  }
  const raw = Array.isArray(dbs)
    ? dbs
    : String(dbs).split(/[\s,]+/).filter(Boolean);
  const out = [];
  const add = (k) => { if (k && !out.includes(k)) out.push(k); };
  for (const token of raw) {
    const t = String(token).trim().toLowerCase();
    if (t === 'all') {
      for (const k of ['resfinder', 'card_homolog', 'vfdb_core', 'pointfinder']) add(k);
    } else if (DB_ALIASES[t]) {
      add(DB_ALIASES[t]);
    } else {
      throw new Error(`Unknown database "${token}". Valid options: resfinder, card, vfdb, pointfinder, all.`);
    }
  }
  return out;
}

function detectSampleName(inputPaths, fallback = 'sample') {
  if (!inputPaths?.length) return fallback;
  const n0 = path.basename(inputPaths[0]);
  const re = /[_.](?:R?([12]))(?=\.(fastq|fq)(\.gz)?$)/i;
  if (inputPaths.length === 2) {
    const n1 = path.basename(inputPaths[1]);
    const m1 = n0.match(re);
    const m2 = n1.match(re);
    if (m1 && m2 && m1[1] !== m2[1]) {
      return n0.slice(0, m1.index) || n0;
    }
  }
  return n0.replace(/\.(fastq|fq)(\.gz)?$/i, '') || fallback;
}

function sanitizeToken(v) {
  return String(v).replace(/[^A-Za-z0-9._-]+/g, '_').replace(/^_+|_+$/g, '');
}

function makeUniqueSafeInputEntries(inputPaths) {
  const used = new Set();
  return inputPaths.map((hostPath, idx) => {
    const raw = path.basename(hostPath);
    const extMatch = raw.match(/(\.[A-Za-z0-9]{1,8}(?:\.[A-Za-z0-9]{1,8})?)$/);
    const ext = extMatch ? extMatch[1] : '';
    const base = sanitizeToken(ext ? raw.slice(0, -ext.length) : raw) || `input_${idx + 1}`;
    const safeExt = sanitizeToken(ext);
    let name = `${base}${safeExt}` || `input_${idx + 1}`;
    let n = 1;
    while (used.has(name)) {
      name = `${base}_${idx + 1}_${n++}${safeExt}`;
    }
    used.add(name);
    return { name, hostPath: path.resolve(hostPath) };
  });
}

function effectiveCompressedBytes(inputPaths) {
  let total = 0;
  for (const p of inputPaths) {
    const sz = fs.statSync(p).size;
    total += /\.gz$/i.test(p) ? sz : sz * 0.3;
  }
  return total;
}

// ── Worker runners ──

export async function runKmaNode(inputPaths, dbKeyOrSpec, {
  dbBytes = null,
  readType = 'paired',
  threads = null,
  engine = null,
  log,
} = {}) {
  ensureNodeBootstrap();
  const db = typeof dbKeyOrSpec === 'string' ? KMA_DATABASES[dbKeyOrSpec] : dbKeyOrSpec;
  if (!db) throw new Error(`Unknown KMA database: ${dbKeyOrSpec}`);
  const bytesByExt = dbBytes || await loadKmaDatabaseBytes(db, { log });

  const nanopore = readType === 'nanopore';
  const paired = readType === 'paired' && inputPaths.length === 2;
  const kmaEngine = pickNodeEngine({ force: engine, inputBytes: effectiveCompressedBytes(inputPaths) });
  const kmaThreads = threads || defaultThreads(nanopore);

  const runDir = '/work/run';
  const inputDir = '/mnt/input';
  const mkdirs = ['/tmp', '/work', runDir, '/mnt'];
  {
    const parts = db.prefix.split('/');
    parts.pop();
    let acc = '/work';
    for (const p of parts) { acc += '/' + p; mkdirs.push(acc); }
  }

  const writes = [];
  for (const [ext, data] of Object.entries(bytesByExt)) {
    const copy = new Uint8Array(data.byteLength);
    copy.set(data);
    writes.push({ path: '/work/' + db.prefix + ext, data: copy });
  }

  const inputFiles = makeUniqueSafeInputEntries(inputPaths);
  const vfsInputPaths = inputFiles.map(e => `${inputDir}/${e.name}`);

  const args = [];
  if (paired) args.push('-ipe', vfsInputPaths.join(' '));
  else args.push('-i', vfsInputPaths.join(' '));
  args.push('-t_db', '/work/' + db.prefix, '-o', runDir + '/output');
  args.push('-ef', '-matrix', '-vcf', '-t', String(kmaThreads));
  args.push('-e', '1.0', '-apm', 'p', '-cge', '-1t1');
  if (nanopore) args.push('-bcNano', '-mp', '20', '-ont', '-md', '5');
  args.push('-ID', String(kmaIdentityFloor()));
  const argsStr = args.join(' ');

  const outputs = OUTPUT_EXTS.map(ext => ({
    ext,
    path: runDir + '/output' + ext,
    binary: ext.endsWith('.gz'),
  }));

  log?.(`Running KMA (${db.displayName}, ${kmaEngine}, ${kmaThreads} threads)…`, 'info');
  const t0 = performance.now();

  const workerResult = await new Promise((resolve, reject) => {
    const worker = new Worker(path.join(WORKERS_DIR, 'kma.worker.cjs'));
    const finish = () => { worker.terminate().catch(() => {}); };
    worker.on('message', (msg) => {
      if (!msg) return;
      if (msg.type === 'log') {
        // Keep KMA stderr quiet unless caller wants verbose logs
      } else if (msg.type === 'done') {
        finish();
        resolve({ exitCode: msg.exitCode, outputs: msg.outputs });
      } else if (msg.type === 'error') {
        finish();
        reject(new Error(msg.message));
      }
    });
    worker.on('error', (err) => { finish(); reject(err); });
    worker.postMessage({
      type: 'run',
      engine: kmaEngine,
      threads: kmaThreads,
      mkdirs,
      writes,
      inputDir,
      inputFiles,
      args: argsStr,
      outputs,
    });
  });

  const elapsed = ((performance.now() - t0) / 1000).toFixed(2);
  log?.(`KMA (${db.displayName}) finished in ${elapsed}s (exit ${workerResult.exitCode})`, workerResult.exitCode === 0 ? 'ok' : 'warn');

  return {
    sampleName: detectSampleName(inputPaths),
    sampleType: paired ? 'paired' : 'single',
    database: db.shortName,
    dbLabel: db.displayName,
    species: db.species || null,
    exitCode: workerResult.exitCode,
    elapsed,
    command: `kma ${argsStr}`,
    files: workerResult.outputs,
    resTable: workerResult.outputs['.res']?.data || null,
    inputFileNames: inputPaths.map(p => path.basename(p)),
  };
}

export async function runFastpNode(inputPaths, {
  readType = 'paired',
  outDir,
  options = {},
  keepIntermediates = false,
  threads = null,
  engine = null,
  log,
} = {}) {
  const nanopore = readType === 'nanopore';
  const paired = readType === 'paired' && inputPaths.length === 2;
  const fpEngine = pickNodeEngine({ force: engine, inputBytes: effectiveCompressedBytes(inputPaths) });
  const fpThreads = nanopore ? (threads || defaultThreads(true)) : 1;

  log?.(`Running fastp QC (${fpEngine})…`, 'info');
  const t0 = performance.now();

  const out = await new Promise((resolve, reject) => {
    const worker = new Worker(path.join(WORKERS_DIR, 'fastp.worker.cjs'));
    const finish = () => { worker.terminate().catch(() => {}); };
    worker.on('message', (msg) => {
      if (!msg) return;
      if (msg.type === 'done') {
        finish();
        resolve(msg);
      } else if (msg.type === 'error') {
        finish();
        reject(new Error(msg.message));
      }
    });
    worker.on('error', (err) => { finish(); reject(err); });
    worker.postMessage({
      type: 'run',
      engine: fpEngine,
      inputPaths: inputPaths.map(p => path.resolve(p)),
      paired,
      nanopore,
      outDir,
      options,
      keepIntermediates,
      threads: fpThreads,
    });
  });

  const sec = ((performance.now() - t0) / 1000).toFixed(2);
  log?.(`fastp finished in ${sec}s`, 'ok');
  return out;
}

export async function runArgjacentNode(inputPaths, results, thresholds, {
  workDir,
  flankBp = 10000,
  maxPaths = 16,
  pairBp = 500,
  annotate = true,
  threads = null,
  engine = null,
  log,
} = {}) {
  ensureNodeBootstrap();
  if (!inputPaths || inputPaths.length < 2) {
    return { skipped: true, reason: 'requires_paired_reads', targets: [], templateToId: {}, idToMeta: {} };
  }
  const { targets, genesFasta, templateToId, idToMeta } = extractTargetGenesFromResults(results, thresholds);
  if (!targets.length) {
    log?.('ARGjacent skipped: no called genes to extend.', 'info');
    return { skipped: true, reason: 'no_genes', targets: [], templateToId, idToMeta };
  }

  const argjEngine = pickNodeEngine({ force: engine, inputBytes: effectiveCompressedBytes(inputPaths) });
  const argjThreads = threads || defaultThreads(false);
  const argjWork = path.join(workDir, 'argjacent');
  fs.mkdirSync(argjWork, { recursive: true });

  log?.(`Running ARGjacent ${ARGJACENT_VERSION} on ${targets.length} gene${targets.length === 1 ? '' : 's'} (±${(flankBp / 1000).toFixed(0)} kb, ${argjEngine})…`, 'info');
  const t0 = performance.now();

  const out = await new Promise((resolve, reject) => {
    const worker = new Worker(path.join(WORKERS_DIR, 'argjacent.worker.cjs'));
    const finish = () => { worker.terminate().catch(() => {}); };
    worker.on('message', (msg) => {
      if (!msg) return;
      if (msg.type === 'done') {
        finish();
        resolve(msg);
      } else if (msg.type === 'error') {
        finish();
        reject(new Error(msg.message));
      }
    });
    worker.on('error', (err) => { finish(); reject(err); });
    worker.postMessage({
      type: 'run',
      engine: argjEngine,
      threads: argjThreads,
      flank: flankBp,
      maxPaths,
      pairBp,
      workDir: argjWork,
      genesFasta,
      r1Path: path.resolve(inputPaths[0]),
      r2Path: path.resolve(inputPaths[1]),
    });
  });

  const seconds = (performance.now() - t0) / 1000;
  log?.(`ARGjacent reconstructed ${out.nContexts} context(s) (${out.nCertain1kb} >=1 kb certified, ${out.nPairs} two-sided pair(s)) in ${seconds.toFixed(1)}s`, 'ok');

  const contextResult = {
    ...out,
    seconds,
    skipped: false,
    targets,
    genesFasta,
    templateToId,
    idToMeta,
  };

  if (annotate && (out.nContexts || 0) > 0 && out.flanksDoc?.genes) {
    try {
      log?.('Annotating certified flanking loci (minimap2 + Prodigal + ProtSearch + motifs)…', 'info');
      const buffers = await loadFlankAnnotBuffersNode({ log });
      const annot = await new Promise((resolve, reject) => {
        const worker = new Worker(path.join(WORKERS_DIR, 'flank-annotator.worker.cjs'));
        const finish = () => { worker.terminate().catch(() => {}); };
        worker.on('message', (msg) => {
          if (!msg) return;
          if (msg.type === 'done') {
            finish();
            resolve(msg);
          } else if (msg.type === 'error') {
            finish();
            reject(new Error(msg.message));
          }
        });
        worker.on('error', (err) => { finish(); reject(err); });
        worker.postMessage({
          type: 'annotate',
          reqId: 1,
          buffers,
          targets,
          flanksDoc: out.flanksDoc,
        });
      });
      contextResult.annotations = {
        version: '1.0.0',
        byGene: annot.byGene || {},
        classifications: annot.classifications || {},
        gff3Text: annot.gff3Text || '',
        tsvText: annot.tsvText || '',
        stats: annot.stats || {},
      };
      const st = annot.stats || {};
      log?.(`Flank annotator: ${st.loci || 0} loci, ${st.orfs || 0} ORFs, ${st.mgeHits || 0} MGE/plasmid features (${st.ms || 0} ms)`, 'ok');
    } catch (err) {
      log?.(`Flank annotation skipped: ${err.message}`, 'warn');
    }
  }

  return contextResult;
}

function summarizeFastpReport(report) {
  if (!report?.summary) return { summary: null, verdict: null };
  const b = report.summary.before_filtering;
  const a = report.summary.after_filtering;
  const retained = b.total_reads ? a.total_reads / b.total_reads : 0;
  const summary = {
    rawReads: b.total_reads,
    rawBases: b.total_bases,
    afterReads: a.total_reads,
    afterBases: a.total_bases,
    q30Before: b.q30_rate,
    q30After: a.q30_rate,
    gcBefore: b.gc_content,
    retained,
    duplication: report.duplication?.rate ?? null,
  };
  let tone = 'ok';
  const bits = [];
  if (summary.q30After >= 0.85) bits.push(`${(100 * summary.q30After).toFixed(1)}% Q30 after trimming (good)`);
  else if (summary.q30After >= 0.7) { bits.push(`${(100 * summary.q30After).toFixed(1)}% Q30 after trimming (moderate)`); tone = 'warn'; }
  else { bits.push(`only ${(100 * summary.q30After).toFixed(1)}% Q30 after trimming (poor)`); tone = 'bad'; }
  if (retained < 0.5) { bits.push(`only ${(100 * retained).toFixed(1)}% of reads retained`); tone = 'bad'; }
  return { summary, verdict: { tone, text: bits.join(' · ') } };
}

function buildCabbageCsv(dossier) {
  const species = dossier.sample?.species_resolved;
  if (!species) return null;
  const rows = [];
  const std = dossier.provenance?.cabbage_standard || 'CLSI 2025';
  for (const g of dossier.acquired_resistance_genes || []) {
    const cab = g.cabbage_phenotype_evidence;
    if (!cab?.rates?.length) continue;
    const dbs = g.databases.map(d => d.split(' ')[0]).join('+');
    for (const r of cab.rates) {
      rows.push([
        species, g.gene, cab.cabbage_symbol, dbs, r.antibiotic,
        r.resistant, r.intermediate, r.susceptible, r.n_tested,
        (r.resistant / r.n_tested).toFixed(4),
        ((r.resistant + r.intermediate) / r.n_tested).toFixed(4),
        r.background_n ?? '',
        r.background_resistant_pct != null ? (r.background_resistant_pct / 100).toFixed(4) : '',
        std,
      ]);
    }
  }
  for (const m of dossier.point_mutations?.detected || []) {
    const cab = m.cabbage_phenotype_evidence;
    if (!cab?.rates?.length) continue;
    for (const r of cab.rates) {
      rows.push([
        species, m.label, cab.cabbage_symbol, 'PointFinder', r.antibiotic,
        r.resistant, r.intermediate, r.susceptible, r.n_tested,
        (r.resistant / r.n_tested).toFixed(4),
        ((r.resistant + r.intermediate) / r.n_tested).toFixed(4),
        r.background_n ?? '',
        r.background_resistant_pct != null ? (r.background_resistant_pct / 100).toFixed(4) : '',
        std,
      ]);
    }
  }
  if (!rows.length) return null;
  const csvCell = (v) => {
    const s = String(v);
    return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const header = 'species,gene,cabbage_symbol,gene_database,antibiotic,resistant,intermediate,susceptible,n,resistant_rate,non_susceptible_rate,background_n,background_resistant_rate,breakpoints';
  return [header, ...rows.map(r => r.map(csvCell).join(','))].join('\n') + '\n';
}

function buildDeaconSummaryJson(host) {
  if (!host?.stats) return null;
  const { readsIn, readsOut, basesIn, basesOut } = host.stats;
  const ratio = (a, b) => (b ? a / b : 0);
  const kw = /k=(\d+), w=(\d+)/.exec(host.info || '');
  return {
    version: 'deacon 0.18.0 (deacon-wasm)',
    index: 'panhuman-1.k31w61.b16.pidx',
    input: host.inputNames?.[0] || null,
    input2: host.inputNames?.[1] || null,
    output: host.outputNames?.[0] || null,
    output2: host.outputNames?.[1] || null,
    k: kw ? Number(kw[1]) : 31,
    w: kw ? Number(kw[2]) : 61,
    abs_threshold: DEACON_THRESHOLDS.absThreshold,
    rel_threshold: DEACON_THRESHOLDS.relThreshold,
    deplete: true,
    seqs_in: readsIn,
    seqs_out: readsOut,
    seqs_out_proportion: ratio(readsOut, readsIn),
    seqs_removed: readsIn - readsOut,
    seqs_removed_proportion: ratio(readsIn - readsOut, readsIn),
    bp_in: basesIn,
    bp_out: basesOut,
    bp_removed: basesIn - basesOut,
    time: host.seconds,
  };
}

/**
 * End-to-end headless pathogen profiling pipeline.
 */
export async function profileReads({
  r1 = null,
  r2 = null,
  accession = null,
  readType = null,
  species = '',
  dbs = ['resfinder', 'pointfinder'],
  qc = false,
  fastpOptions = {},
  depleteHost = false,
  context = true,
  annotateContext = true,
  flankBp = 10000,
  minIdentity = 90,
  minCoverage = 90,
  standard = DEFAULT_STANDARD,
  keepIntermediates = false,
  sampleName = null,
  outDir = null,
  threads = null,
  engine = null,
  log = null,
} = {}) {
  ensureNodeBootstrap();

  let inputPaths = [];
  let effectiveReadType = readType;
  let effectiveSpecies = species || '';
  let accessionMeta = null;

  if (accession) {
    accessionMeta = await fetchAccessionToCache(accession, { log });
    inputPaths = accessionMeta.localPaths;
    if (!effectiveReadType) effectiveReadType = accessionMeta.readType;
    if (!effectiveSpecies && accessionMeta.organism) effectiveSpecies = accessionMeta.organism;
  } else {
    if (!r1) throw new Error('Provide at least r1 (FASTQ path) or accession (SRR/ERR/DRR).');
    inputPaths = [path.resolve(r1)];
    if (r2) inputPaths.push(path.resolve(r2));
    for (const p of inputPaths) {
      if (!fs.existsSync(p)) throw new Error(`Input file not found: ${p}`);
    }
    if (!effectiveReadType) effectiveReadType = inputPaths.length === 2 ? 'paired' : 'single';
  }

  const effectiveSample = sampleName || accessionMeta?.accession || detectSampleName(inputPaths);
  const dbList = normalizeDbList(dbs);
  const thresholds = normaliseThresholds({
    identity: minIdentity > 1 ? minIdentity / 100 : minIdentity,
    coverage: minCoverage > 1 ? minCoverage / 100 : minCoverage,
  });

  const tmpDir = await fsp.mkdtemp(path.join(os.tmpdir(), 'openpathogen-'));
  let analysisPaths = inputPaths;
  let qcReport = null;
  let qcHtml = null;
  let hostResult = null;
  let contextResult = null;
  const results = [];

  try {
    // 1. Optional fastp QC
    if (qc) {
      try {
        const fpOut = await runFastpNode(analysisPaths, {
          readType: effectiveReadType,
          outDir: keepIntermediates && outDir ? path.resolve(outDir) : path.join(tmpDir, 'fastp'),
          options: fastpOptions,
          keepIntermediates,
          threads,
          engine,
          log,
        });
        qcReport = fpOut.report;
        qcHtml = fpOut.html;
        if (fpOut.outputPaths?.length) analysisPaths = fpOut.outputPaths;
      } catch (err) {
        log?.(`fastp failed (${err.message}); continuing with unfiltered reads.`, 'warn');
      }
    }

    // 2. Optional Deacon human read depletion
    if (depleteHost) {
      try {
        const hostOutDir = keepIntermediates && outDir ? path.resolve(outDir) : path.join(tmpDir, 'deacon');
        hostResult = await depleteHostReadsNode({
          inputPaths: analysisPaths,
          outDir: hostOutDir,
          sampleName: effectiveSample,
          compressOutput: keepIntermediates,
          log,
        });
        const removed = hostResult.stats.readsIn - hostResult.stats.readsOut;
        const pct = hostResult.stats.readsIn ? ((100 * removed) / hostResult.stats.readsIn).toFixed(1) : '0.0';
        log?.(`Deacon removed ${removed.toLocaleString('en-US')} / ${hostResult.stats.readsIn.toLocaleString('en-US')} human reads (${pct}%) in ${hostResult.seconds.toFixed(1)}s`, 'ok');
        analysisPaths = hostResult.outputPaths;
      } catch (err) {
        hostResult = { error: err.message };
        log?.(`Deacon host depletion failed (${err.message}); continuing with un-depleted reads.`, 'warn');
      }
    }

    // 3. KMA screening (ResFinder, CARD, VFDB, PointFinder)
    const pfSelected = dbList.includes('pointfinder');
    const pfFolder = pfSelected ? pointfinderSpecies(effectiveSpecies) : null;
    if (pfSelected && !pfFolder) {
      log?.(
        effectiveSpecies
          ? `PointFinder has no reference table for "${effectiveSpecies}"; skipping chromosomal mutations.`
          : 'No species specified; skipping PointFinder chromosomal mutations.',
        'info',
      );
    }

    for (const dbKey of dbList) {
      if (dbKey === 'pointfinder') {
        if (!pfFolder) continue;
        try {
          const { manifest, catalogue, dbSpec, bytesByExt } = await loadPointFinderFiles(pfFolder, { log });
          const r = await runKmaNode(analysisPaths, dbSpec, {
            dbBytes: bytesByExt,
            readType: effectiveReadType,
            threads,
            engine,
            log,
          });
          r.pointfinderVersion = manifest.version;
          r.pointfinderCommit = manifest.commit;
          if (r.exitCode === 0) {
            r.pointfinder = evaluatePointFinder(r, catalogue, { nanopore: effectiveReadType === 'nanopore' });
            log?.(`PointFinder (${r.pointfinder.label}): ${r.pointfinder.found.length} mutation(s) found; ${r.pointfinder.read}/${r.pointfinder.screened} positions read`, 'ok');
          }
          results.push(r);
        } catch (err) {
          log?.(`PointFinder failed: ${err.message}`, 'warn');
          results.push({
            database: 'pointfinder',
            dbLabel: 'PointFinder',
            exitCode: -1,
            files: {},
            resTable: null,
            pointfinderError: err.message,
          });
        }
      } else {
        const r = await runKmaNode(analysisPaths, dbKey, {
          readType: effectiveReadType,
          threads,
          engine,
          log,
        });
        results.push(r);
      }
    }

    // 4. Optional ARGjacent ±10 kb flanking context + 3-layer MGE/ORF annotation (paired-end)
    if (context && effectiveReadType === 'paired' && analysisPaths.length === 2) {
      try {
        contextResult = await runArgjacentNode(analysisPaths, results, thresholds, {
          workDir: tmpDir,
          flankBp,
          annotate: annotateContext,
          threads,
          engine,
          log,
        });
      } catch (err) {
        contextResult = { error: err.message };
        log?.(`ARGjacent context failed (${err.message}); gene calls are unaffected.`, 'warn');
      }
    }

    // 5. Load CABBAGE empirical genotype-to-phenotype rates (best-effort)
    let cabbage = null;
    try {
      cabbage = await loadCabbageData({ log });
    } catch (err) {
      log?.(`CABBAGE data unavailable (${err.message}); continuing without empirical AST rates.`, 'warn');
    }

    // 6. Build AI Dossier + hAMRonization + CSVs
    const { summary: qcSummary, verdict: qcVerdict } = summarizeFastpReport(qcReport);
    const dossier = buildAiDossier({
      results,
      readType: effectiveReadType,
      inputNames: inputPaths.map(p => path.basename(p)),
      sampleName: effectiveSample,
      thresholds,
      species: effectiveSpecies,
      standard,
      assoc: cabbage?.assoc || null,
      cabbageRelease: cabbage?.release || null,
      qc: qcReport,
      qcSummary,
      qcVerdict,
      host: hostResult,
      context: contextResult,
      pointRun: { selected: pfSelected, species: effectiveSpecies },
      version: `v${PKG_VERSION}`,
    });
    const markdown = formatAiDossierMarkdown(dossier);
    const json = formatAiDossierJson(dossier);

    const hamronized = hamronizeResults(results, {
      sample: effectiveSample,
      version: `v${PKG_VERSION}`,
      thresholds,
    });
    const hamrTsv = hamronizedTsv(hamronized);
    const hamrJson = hamronizedJson(hamronized);
    const cabbageCsv = buildCabbageCsv(dossier);
    const deaconSummary = buildDeaconSummaryJson(hostResult);

    // 7. Write structured artifacts if outDir requested
    let writtenFiles = [];
    if (outDir) {
      const absOut = path.resolve(outDir);
      await fsp.mkdir(absOut, { recursive: true });
      const writeText = async (name, text) => {
        const fp = path.join(absOut, name);
        await fsp.writeFile(fp, text, 'utf8');
        writtenFiles.push(fp);
      };
      await writeText('ai_dossier.json', json);
      await writeText('ai_dossier.md', markdown);
      await writeText('hamronized_report.tsv', hamrTsv);
      await writeText('hamronized_report.json', hamrJson);
      if (cabbageCsv) await writeText('cabbage_predictions.csv', cabbageCsv);
      if (qcReport) await writeText('fastp_report.json', JSON.stringify(qcReport, null, 2) + '\n');
      if (qcHtml) await writeText('fastp_report.html', qcHtml);
      if (deaconSummary) await writeText('deacon_summary.json', JSON.stringify(deaconSummary, null, 2) + '\n');
      for (const r of results) {
        if (r.pointfinder) {
          await writeText('pointfinder_results.tsv', pointfinderTsv(r.pointfinder));
          await writeText('pointfinder_positions.tsv', pointfinderPositionsTsv(r.pointfinder));
        }
        if (r.resTable) {
          await writeText(`${r.database}.res`, r.resTable);
        }
      }
      if (contextResult && !contextResult.skipped && !contextResult.error) {
        if (contextResult.summaryTsv) await writeText('argjacent_summary.tsv', contextResult.summaryTsv);
        if (contextResult.contextsTsv) await writeText('argjacent_contexts.tsv', contextResult.contextsTsv);
        if (contextResult.flanksFa) await writeText('argjacent_flanks.fa', contextResult.flanksFa);
        if (contextResult.pairsTsv) await writeText('argjacent_pairs.tsv', contextResult.pairsTsv);
        if (contextResult.flanksJson) await writeText('argjacent_flanks.json', contextResult.flanksJson);
        if (contextResult.gfaText) await writeText('argjacent_graph.gfa', contextResult.gfaText);
        if (contextResult.annotations?.gff3Text) await writeText('argjacent_annotations.gff3', contextResult.annotations.gff3Text);
        if (contextResult.annotations?.tsvText) await writeText('argjacent_annotations.tsv', contextResult.annotations.tsvText);
      }
    }

    return {
      dossier,
      json,
      markdown,
      hamronized,
      hamronizedTsv: hamrTsv,
      hamronizedJson: hamrJson,
      cabbageCsv,
      deaconSummary,
      writtenFiles,
      // Keep raw state for follow-up `inspectGeneEvidence()` calls in MCP / SDK
      _state: {
        results,
        thresholds,
        context: contextResult,
        species: effectiveSpecies,
        assoc: cabbage?.assoc || null,
        standard,
      },
    };
  } finally {
    await fsp.rm(tmpDir, { recursive: true, force: true }).catch(() => {});
  }
}

/**
 * Standalone instant CABBAGE empirical genotype-to-phenotype resistance lookup
 * (170,750 sequenced isolates / 1.7M lab ASTs; no FASTQ needed).
 */
export async function lookupCabbagePhenotype({
  species,
  gene = null,
  mutation = null,
  antibiotics = null,
  standard = DEFAULT_STANDARD,
  log = null,
} = {}) {
  ensureNodeBootstrap();
  const { assoc, release } = await loadCabbageData({ log });
  if (!species) {
    return {
      cabbage_release: release,
      available_standards: Object.keys(STANDARDS),
      supported_species: assoc.species,
    };
  }
  const resolved = resolveSpecies(assoc.species, species);
  if (!resolved) {
    return {
      error: `Species "${species}" not found in CABBAGE.`,
      cabbage_release: release,
      supported_species: assoc.species,
    };
  }
  const std = assoc.standards.includes(standard) ? standard : assoc.defaultStandard;
  const stdLabel = STANDARDS[std]?.label || std;

  if (mutation) {
    // Allow either AMRFinderPlus format ("gyrA_S83L") or space/colon ("gyrA S83L", "gyrA p.S83L")
    const cleaned = String(mutation).trim().replace(/^([A-Za-z0-9-]+)[\s:]+(?:p\.)?([A-Za-z0-9*>-]+)$/, '$1_$2');
    const gInfo = assoc.genes.get(cleaned);
    let targetAbs = antibiotics?.length ? antibiotics : [];
    if (!targetAbs.length && gInfo?.links?.size) {
      const expanded = new Set();
      for (const link of gInfo.links) {
        for (const ab of linkedAntibiotics(link)) expanded.add(ab);
      }
      targetAbs = [...expanded];
    }
    const ev = pointEvidence(assoc, resolved, [cleaned], targetAbs, std);
    const rows = ev?.rows || [];
    const symbol = ev?.symbol || gInfo?.symbol || cleaned;
    return {
      cabbage_release: release,
      species: resolved,
      query_mutation: mutation,
      cabbage_symbol: symbol,
      breakpoint_standard: stdLabel,
      min_isolates: assoc.minN,
      rates: rows.map(r => ({
        antibiotic: r.antibiotic,
        resistant: r.r,
        intermediate: r.i,
        susceptible: r.s,
        n_tested: r.n,
        resistant_pct: Number(((100 * r.r) / r.n).toFixed(1)),
        non_susceptible_pct: Number(((100 * (r.r + r.i)) / r.n).toFixed(1)),
        background_resistant_pct: r.background && r.background.n >= 20
          ? Number(((100 * r.background.r) / r.background.n).toFixed(1))
          : null,
        background_n: r.background && r.background.n >= 20 ? r.background.n : null,
      })),
    };
  }

  if (gene) {
    // Enrich with ResFinder curated antibiotic list if available
    let listedAbs = antibiotics || [];
    if (!listedAbs.length) {
      const pheno = lookupGenePhenotype(gene);
      if (pheno?.phenotype) {
        const hit = describeHit(gene, 'resfinder', { _phenotype: pheno });
        listedAbs = hit.antibiotics || [];
      }
    }
    const ev = linkedEvidence(assoc, resolved, [gene], listedAbs, std);
    return {
      cabbage_release: release,
      species: resolved,
      query_gene: gene,
      cabbage_symbol: ev?.symbol || null,
      breakpoint_standard: stdLabel,
      min_isolates: assoc.minN,
      rates: (ev?.rows || []).map(r => ({
        antibiotic: r.antibiotic,
        resistant: r.r,
        intermediate: r.i,
        susceptible: r.s,
        n_tested: r.n,
        resistant_pct: Number(((100 * r.r) / r.n).toFixed(1)),
        non_susceptible_pct: Number(((100 * (r.r + r.i)) / r.n).toFixed(1)),
        background_resistant_pct: r.background && r.background.n >= 20
          ? Number(((100 * r.background.r) / r.background.n).toFixed(1))
          : null,
        background_n: r.background && r.background.n >= 20 ? r.background.n : null,
      })),
    };
  }

  // Species overview: top species background resistance rates
  const tbl = assoc.tables[std];
  const prefix = resolved + '\x00';
  const bg = [];
  for (const [k, v] of tbl.backgroundSeq.entries()) {
    if (!k.startsWith(prefix) || v.n < assoc.minN) continue;
    bg.push({
      antibiotic: k.slice(prefix.length),
      resistant: v.r,
      intermediate: v.i,
      susceptible: v.s,
      n_tested: v.n,
      resistant_pct: Number(((100 * v.r) / v.n).toFixed(1)),
    });
  }
  bg.sort((a, b) => b.n_tested - a.n_tested);
  return {
    cabbage_release: release,
    species: resolved,
    breakpoint_standard: stdLabel,
    species_background_rates: bg.slice(0, 30),
  };
}

export function generateWebLink({
  accession,
  species = null,
  dbs = null,
  qc = null,
  host = null,
  context = null,
  minIdentity = null,
  minCoverage = null,
  autorun = false,
} = {}) {
  const params = new URLSearchParams();
  if (accession) params.set('run', String(accession).trim().toUpperCase());
  if (species) params.set('species', String(species).trim());
  if (dbs) params.set('dbs', Array.isArray(dbs) ? dbs.join(',') : String(dbs));
  if (qc != null) params.set('qc', qc ? '1' : '0');
  if (host != null) params.set('host', host ? '1' : '0');
  if (context != null) params.set('context', context ? '1' : '0');
  if (minIdentity != null) params.set('id', String(Math.round(minIdentity)));
  if (minCoverage != null) params.set('cov', String(Math.round(minCoverage)));
  if (autorun) params.set('autorun', '1');
  const q = params.toString();
  return q ? `https://openpathogen.org/?${q}` : 'https://openpathogen.org/';
}

export function inspectGeneEvidenceFromRun(runResult, geneQuery) {
  if (!runResult?._state) throw new Error('Invalid run result object.');
  return summarizeGeneEvidence(runResult._state, geneQuery);
}
