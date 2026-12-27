/* flank-annotator.js — Client-side 3-layer operon, MGE, plasmid, integron,
 * prophage & chromosomal housekeeping annotator for certified ARGjacent flanks.
 *
 *   Layer 1: minimap2 v2.28 (WASM SIMD128) nucleotide mapping against
 *            PlasmidFinder, MGEdb (ISfinder, Tn Registry, MITEs, IMEs) &
 *            NCBI AMRFinderPlus stress/biocide/metal/AMR genes.
 *   Layer 2: Prodigal 2.6.3 (-p meta) de novo ORF prediction + ProtSearch
 *            dual-spaced-seed BLOSUM62 Smith-Waterman against ISfinder,
 *            AMRFinderPlus, mobileOG-db 1.6, and UniProtKB/Swiss-Prot.
 *   Layer 3: Structural mobility motif scan (attI1, attC hairpins, TIRs, TSDs)
 *            and holistic evidence-scored context classification.
 *
 * Database files under databases/flank_annot/ are SHA-256 verified against
 * js/integrity.js before use or caching in IndexedDB.
 */

import { cacheDBFile, getCachedDBFile, deleteDBFile } from './db.js';
import { fetchAssetWithProgress } from './assets.js';
import { verifyPinned } from './integrity.js';

export const FLANK_ANNOT_VERSION = '1.0.0';
const WORKER_BUILD = 'v100a';
const FLANK_DB_BASE = 'https://data.openpathogen.org/databases/flank_annot/';

const DATA_FILES = [
  'prodigal_meta.bin.gz',
  'nt_mge.fa.gz',
  'prot_annot.pdb.gz',
  'catalog.json.gz',
];

let manifestPromise = null;

export function getFlankAnnotManifest() {
  if (!manifestPromise) {
    manifestPromise = (async () => {
      const tryUrls = FLANK_DB_BASE
        ? ['databases/flank_annot/manifest.json', `${FLANK_DB_BASE}manifest.json`]
        : ['databases/flank_annot/manifest.json'];
      for (const url of tryUrls) {
        let bytes = null;
        try {
          const resp = await fetch(url);
          if (resp.ok) {
            const ct = resp.headers.get('content-type') || '';
            if (!ct.includes('text/html')) bytes = new Uint8Array(await resp.arrayBuffer());
          }
        } catch (_) { /* try next */ }
        if (bytes) {
          await verifyPinned('databases/flank_annot/manifest.json', bytes);
          return JSON.parse(new TextDecoder().decode(bytes));
        }
      }
      throw new Error('Flank annotation manifest not found (databases/flank_annot/manifest.json)');
    })();
    manifestPromise.catch(() => { manifestPromise = null; });
  }
  return manifestPromise;
}

export async function isFlankAnnotCached(cachedKeys = null) {
  if (cachedKeys) {
    const keySet = cachedKeys instanceof Set ? cachedKeys : new Set(cachedKeys);
    return DATA_FILES.every(f => keySet.has('flank_annot:' + f));
  }
  for (const f of DATA_FILES) {
    const data = await getCachedDBFile('flank_annot:' + f);
    if (!data || !data.byteLength) return false;
  }
  return true;
}

async function fetchOneDbFile(file, expectedBytes, onFileProgress) {
  const cacheKey = 'flank_annot:' + file;
  const pinPath = `databases/flank_annot/${file}`;
  let data = await getCachedDBFile(cacheKey);
  if (data && data.byteLength) {
    try {
      await verifyPinned(pinPath, data);
      onFileProgress?.(data.byteLength);
      return data instanceof Uint8Array ? data : new Uint8Array(data);
    } catch (_) {
      try { await deleteDBFile(cacheKey); } catch (_) {}
    }
  }

  const tryPaths = FLANK_DB_BASE
    ? [`databases/flank_annot/${file}`, `${FLANK_DB_BASE}${file}`]
    : [`databases/flank_annot/${file}`];
  let lastErr = null;
  for (const p of tryPaths) {
    try {
      data = await fetchAssetWithProgress(p, expectedBytes, (got) => onFileProgress?.(got), { chunked: false });
      if (data && data.byteLength) {
        await verifyPinned(pinPath, data);
        try { await cacheDBFile(cacheKey, data); } catch (_) {}
        return data instanceof Uint8Array ? data : new Uint8Array(data);
      }
    } catch (err) {
      lastErr = err;
    }
  }
  throw lastErr || new Error(`Failed to download ${pinPath}`);
}

let inflightDbLoad = null;

export async function loadFlankAnnotBuffers(onProgress) {
  if (inflightDbLoad) return inflightDbLoad;
  inflightDbLoad = (async () => {
    const manifest = await getFlankAnnotManifest();
    const totalBytes = manifest.total_bytes || DATA_FILES.reduce((s, f) => s + (manifest.files?.[f]?.bytes || 0), 0);
    let completedBytes = 0;
    const loaded = {};
    for (const f of DATA_FILES) {
      const fBytes = manifest.files?.[f]?.bytes || 0;
      const buf = await fetchOneDbFile(f, fBytes, (got) => {
        if (totalBytes > 0) {
          onProgress?.(Math.min(completedBytes + got, totalBytes), totalBytes);
        }
      });
      completedBytes += buf.byteLength;
      onProgress?.(Math.min(completedBytes, totalBytes || completedBytes), totalBytes || completedBytes);
      loaded[f] = buf;
    }
    return {
      prodigalMetaGz: loaded['prodigal_meta.bin.gz'],
      ntMgeFaGz: loaded['nt_mge.fa.gz'],
      protPdbGz: loaded['prot_annot.pdb.gz'],
      catalogJsonGz: loaded['catalog.json.gz'],
    };
  })();
  try {
    return await inflightDbLoad;
  } finally {
    inflightDbLoad = null;
  }
}

export async function preloadFlankAnnotDb(onProgress) {
  await loadFlankAnnotBuffers(onProgress);
}

// Keep a warm annotation worker so subsequent runs skip index construction (0 ms init).
let warmWorker = null;
let workerInitialized = false;
let reqSeq = 1;
const pendingReqs = new Map();

function getOrCreateWorker() {
  if (warmWorker) return warmWorker;
  const w = new Worker(new URL(`./flank-annotator.worker.js?v=${WORKER_BUILD}`, import.meta.url));
  w.onmessage = (e) => {
    const m = e.data;
    if (!m || m.reqId == null) return;
    const entry = pendingReqs.get(m.reqId);
    if (!entry) return;
    if (m.type === 'progress') {
      entry.onProgress?.(m.text);
    } else if (m.type === 'init-done' || m.type === 'done') {
      pendingReqs.delete(m.reqId);
      workerInitialized = true;
      entry.resolve(m);
    } else if (m.type === 'error') {
      pendingReqs.delete(m.reqId);
      entry.reject(new Error(m.message || 'Flank annotator worker error'));
    }
  };
  w.onerror = (err) => {
    const msg = err?.message || 'Flank annotator worker crashed';
    for (const [, entry] of pendingReqs.entries()) entry.reject(new Error(msg));
    pendingReqs.clear();
    try { w.terminate(); } catch (_) {}
    warmWorker = null;
    workerInitialized = false;
  };
  warmWorker = w;
  return w;
}

export function resetFlankAnnotWorker() {
  if (warmWorker) {
    try { warmWorker.terminate(); } catch (_) {}
    warmWorker = null;
    workerInitialized = false;
  }
}

export async function annotateArgjacentContext(contextResult, { onProgress, log } = {}) {
  if (!contextResult || contextResult.skipped || contextResult.error || !contextResult.flanksDoc?.genes) {
    return null;
  }
  const t0 = performance.now();
  let buffers = null;
  if (!workerInitialized) {
    onProgress?.('Loading flank annotation databases (MGEs, replicons, mobileOG & Swiss-Prot)…');
    buffers = await loadFlankAnnotBuffers((got, total) => {
      if (total > 0) {
        const pct = Math.min(100, Math.round((100 * got) / total));
        onProgress?.(`Loading flank annotation databases (${pct}%)…`);
      }
    });
  }

  const worker = getOrCreateWorker();
  const reqId = reqSeq++;
  const res = await new Promise((resolve, reject) => {
    pendingReqs.set(reqId, { resolve, reject, onProgress });
    worker.postMessage({
      type: 'annotate',
      reqId,
      buffers,
      targets: contextResult.targets || [],
      flanksDoc: contextResult.flanksDoc,
    });
  });

  const wallSec = (performance.now() - t0) / 1000;
  const st = res.stats || {};
  log?.(
    `Flank annotator characterized ${st.loci || 0} certified ${st.loci === 1 ? 'locus' : 'loci'}: `
    + `${st.orfs || 0} de novo ORF${st.orfs === 1 ? '' : 's'}, `
    + `${st.mgeHits || 0} MGE/plasmid/phage feature${st.mgeHits === 1 ? '' : 's'}, `
    + `${st.motifs || 0} integron/repeat motif${st.motifs === 1 ? '' : 's'} `
    + `(${st.ms || Math.round(wallSec * 1000)} ms engine, ${wallSec.toFixed(2)}s total).`,
    'ok',
  );

  const annotations = {
    version: FLANK_ANNOT_VERSION,
    byGene: res.byGene || {},
    classifications: res.classifications || {},
    gff3Text: res.gff3Text || '',
    tsvText: res.tsvText || '',
    stats: st,
  };
  contextResult.annotations = annotations;
  return annotations;
}
