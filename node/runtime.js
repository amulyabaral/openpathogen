/* runtime.js — Node.js bootstrap, SHA-256-verified database manager, cache,
 * and public ENA/SRA accession fetcher for OpenPathogen.
 *
 * Resolution order for every pinned database file:
 *   1. Local repo/package `databases/...` (zero-download offline dev/self-host)
 *   2. User cache directory (`$OPENPATHOGEN_CACHE_DIR` or `~/.cache/openpathogen`)
 *   3. Cloudflare R2 CDN (`https://data.openpathogen.org/databases/...`)
 *
 * Every byte is verified against js/integrity.js before use or caching.
 */

import fs from 'node:fs';
import fsp from 'node:fs/promises';
import os from 'node:os';
import path from 'node:path';
import zlib from 'node:zlib';
import { fileURLToPath } from 'node:url';
import { verifyPinned, getPinnedHash } from '../js/integrity.js';
import { setPhenotypesText } from '../js/resfinder-db.js';
import { associationsFrom } from '../js/cabbage.js';
import { lookupRun } from '../js/fetch-run.js';
import { POINTFINDER_SPECIES_NAMES } from '../js/pointfinder.js';

export const PKG_ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
export const DATA_CDN_BASE = 'https://data.openpathogen.org/';
export const PKG_VERSION = (() => {
  try {
    return JSON.parse(fs.readFileSync(path.join(PKG_ROOT, 'package.json'), 'utf8')).version || '1.0.0';
  } catch (_) {
    return '1.0.0';
  }
})();

export const KMA_DATABASES = {
  resfinder: {
    key: 'resfinder',
    prefix: 'databases/kma_index_resfinder_2_7_0',
    shortName: 'resfinder',
    displayName: 'ResFinder 2.7.0',
    exts: ['.comp.b', '.length.b', '.name', '.seq.b'],
    license: 'Apache-2.0',
  },
  card_homolog: {
    key: 'card_homolog',
    prefix: 'databases/kma_index_card_4_0_1_homolog',
    shortName: 'card_homolog',
    displayName: 'CARD 4.0.1: Protein Homolog',
    exts: ['.comp.b', '.length.b', '.name', '.seq.b'],
    license: 'CARD non-commercial / academic terms (see THIRD_PARTY_NOTICES.md)',
  },
  vfdb_core: {
    key: 'vfdb_core',
    prefix: 'databases/VFDB_setA_nt.fas.gz',
    shortName: 'vfdb_core',
    displayName: 'VFDB Set A (core virulence factors)',
    exts: ['.comp.b', '.length.b', '.name', '.seq.b'],
    license: 'CC BY-NC 4.0',
  },
};

export const HOST_INDEX_PATH = 'databases/deacon/panhuman-1.k31w61.b16.pidx';
export const FLANK_ANNOT_FILES = [
  'databases/flank_annot/manifest.json',
  'databases/flank_annot/prodigal_meta.bin.gz',
  'databases/flank_annot/nt_mge.fa.gz',
  'databases/flank_annot/prot_annot.pdb.gz',
  'databases/flank_annot/catalog.json.gz',
];

let bootstrapped = false;

/**
 * Install the native `node:zlib` fflate shim on `globalThis.fflate` and load
 * the bundled ResFinder phenotype table so every pure module in `js/` works
 * verbatim in Node.js.
 */
export function ensureNodeBootstrap() {
  if (bootstrapped) return;
  if (!globalThis.fflate) {
    globalThis.fflate = {
      gunzipSync(u8) {
        const buf = zlib.gunzipSync(u8);
        return new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength);
      },
      gzipSync(u8) {
        const buf = zlib.gzipSync(u8);
        return new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength);
      },
      strFromU8(u8) {
        return Buffer.from(u8.buffer, u8.byteOffset, u8.byteLength).toString('utf8');
      },
      strToU8(str) {
        const buf = Buffer.from(String(str), 'utf8');
        return new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength);
      },
    };
  }
  const phenoPath = path.join(PKG_ROOT, 'resfinder_db', 'phenotypes.txt');
  if (fs.existsSync(phenoPath)) {
    setPhenotypesText(fs.readFileSync(phenoPath, 'utf8'));
  }
  bootstrapped = true;
}

export function hasMemory64() {
  try {
    const mod = new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0, 5, 3, 1, 4, 1]);
    if (!WebAssembly.validate(mod)) return false;
    new WebAssembly.Memory({ address: 'i64', initial: 1n, maximum: 1n });
    return true;
  } catch (_) {
    return false;
  }
}

export function pickNodeEngine({ force = null, inputBytes = 0 } = {}) {
  if (force === 'wasm32' || force === 'wasm64') return force;
  if (!hasMemory64()) return 'wasm32';
  // Same optimization as js/engine.js: <= 512 MB compressed fits wasm32 comfortably
  // and avoids Memory64 bounds-check overhead, while > 512 MB uses wasm64.
  return inputBytes > 0 && inputBytes <= 512 * 1024 * 1024 ? 'wasm32' : 'wasm64';
}

export function defaultThreads(nanopore = false) {
  const cores = Math.max(1, os.availableParallelism ? os.availableParallelism() : os.cpus().length);
  return Math.min(cores, nanopore ? 10 : 4);
}

export function getCacheDir() {
  if (process.env.OPENPATHOGEN_CACHE_DIR) return path.resolve(process.env.OPENPATHOGEN_CACHE_DIR);
  if (process.platform === 'win32' && process.env.LOCALAPPDATA) {
    return path.join(process.env.LOCALAPPDATA, 'openpathogen');
  }
  const xdg = process.env.XDG_CACHE_HOME || path.join(os.homedir(), '.cache');
  return path.join(xdg, 'openpathogen');
}

function localFilePath(relPath) {
  return path.join(PKG_ROOT, relPath);
}

function cachedFilePath(relPath) {
  return path.join(getCacheDir(), relPath);
}

async function readVerifiedIfPresent(filePath, pinPath) {
  if (!fs.existsSync(filePath)) return null;
  const buf = await fsp.readFile(filePath);
  const u8 = new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength);
  await verifyPinned(pinPath, u8);
  return u8;
}

/**
 * Fetch a SHA-256-pinned database asset from local repo, OS cache, or Cloudflare R2 CDN.
 */
export async function loadPinnedAsset(relPath, { log } = {}) {
  ensureNodeBootstrap();
  // 1. Local repo / self-hosted databases/ directory
  const localP = localFilePath(relPath);
  try {
    const localBytes = await readVerifiedIfPresent(localP, relPath);
    if (localBytes) return { bytes: localBytes, source: 'local', path: localP };
  } catch (err) {
    log?.(`Local ${relPath} failed integrity check (${err.message}); falling back to cache/CDN.`, 'warn');
  }

  // 2. OS user cache
  const cacheP = cachedFilePath(relPath);
  try {
    const cachedBytes = await readVerifiedIfPresent(cacheP, relPath);
    if (cachedBytes) return { bytes: cachedBytes, source: 'cache', path: cacheP };
  } catch (_) {
    try { await fsp.unlink(cacheP); } catch (__) {}
  }

  // 3. Cloudflare R2 CDN (zero egress)
  const url = DATA_CDN_BASE + relPath;
  log?.(`Downloading ${relPath} from ${DATA_CDN_BASE}…`, 'info');
  const resp = await fetch(url);
  if (!resp.ok) {
    throw new Error(`Failed to fetch ${url} (HTTP ${resp.status})`);
  }
  const ab = await resp.arrayBuffer();
  const bytes = new Uint8Array(ab);
  await verifyPinned(relPath, bytes);

  // Atomically cache to disk
  await fsp.mkdir(path.dirname(cacheP), { recursive: true });
  const tmpP = `${cacheP}.${process.pid}.${Date.now()}.tmp`;
  await fsp.writeFile(tmpP, bytes);
  await fsp.rename(tmpP, cacheP);
  return { bytes, source: 'cdn', path: cacheP };
}

export async function loadKmaDatabaseBytes(dbKeyOrSpec, { log } = {}) {
  const db = typeof dbKeyOrSpec === 'string' ? KMA_DATABASES[dbKeyOrSpec] : dbKeyOrSpec;
  if (!db) throw new Error(`Unknown KMA database: ${dbKeyOrSpec}`);
  const exts = db.exts || ['.comp.b', '.length.b', '.name', '.seq.b'];
  const gzipped = db.gzipped || [];
  const entries = await Promise.all(exts.map(async (ext) => {
    const storedExt = gzipped.includes(ext) ? ext + '.gz' : ext;
    const { bytes } = await loadPinnedAsset(db.prefix + storedExt, { log });
    const unpacked = storedExt === ext ? bytes : globalThis.fflate.gunzipSync(bytes);
    return [ext, unpacked];
  }));
  return Object.fromEntries(entries);
}

let cabbageCache = null;
export async function loadCabbageData({ log } = {}) {
  ensureNodeBootstrap();
  if (cabbageCache) return cabbageCache;
  const [{ bytes: manBytes }, { bytes: assocGz }] = await Promise.all([
    loadPinnedAsset('databases/cabbage/manifest.json', { log }),
    loadPinnedAsset('databases/cabbage/associations.json.gz', { log }),
  ]);
  const manifest = JSON.parse(Buffer.from(manBytes).toString('utf8'));
  const assocJson = JSON.parse(zlib.gunzipSync(assocGz).toString('utf8'));
  cabbageCache = {
    manifest,
    release: manifest.release || null,
    assoc: associationsFrom(assocJson),
  };
  return cabbageCache;
}

export async function loadPointFinderFiles(folder, { log } = {}) {
  ensureNodeBootstrap();
  const [{ bytes: manBytes }, { bytes: catGz }] = await Promise.all([
    loadPinnedAsset('databases/pointfinder/manifest.json', { log }),
    loadPinnedAsset(`databases/pointfinder/${folder}/catalogue.json.gz`, { log }),
  ]);
  const manifest = JSON.parse(Buffer.from(manBytes).toString('utf8'));
  const catalogue = JSON.parse(zlib.gunzipSync(catGz).toString('utf8'));
  const dbSpec = {
    prefix: `databases/pointfinder/${folder}/${folder}`,
    shortName: 'pointfinder',
    displayName: `PointFinder ${manifest.version} (${catalogue.label || folder})`,
    exts: ['.comp.b', '.length.b', '.name', '.seq.b'],
    gzipped: ['.comp.b'],
  };
  const bytesByExt = await loadKmaDatabaseBytes(dbSpec, { log });
  return { manifest, catalogue, dbSpec, bytesByExt };
}

export async function loadFlankAnnotBuffersNode({ log } = {}) {
  ensureNodeBootstrap();
  await loadPinnedAsset('databases/flank_annot/manifest.json', { log });
  const [prodigalMetaGz, ntMgeFaGz, protPdbGz, catalogJsonGz] = await Promise.all([
    loadPinnedAsset('databases/flank_annot/prodigal_meta.bin.gz', { log }).then(r => r.bytes),
    loadPinnedAsset('databases/flank_annot/nt_mge.fa.gz', { log }).then(r => r.bytes),
    loadPinnedAsset('databases/flank_annot/prot_annot.pdb.gz', { log }).then(r => r.bytes),
    loadPinnedAsset('databases/flank_annot/catalog.json.gz', { log }).then(r => r.bytes),
  ]);
  return { prodigalMetaGz, ntMgeFaGz, protPdbGz, catalogJsonGz };
}

export async function loadHostIndexNode({ log } = {}) {
  const { bytes } = await loadPinnedAsset(HOST_INDEX_PATH, { log });
  return bytes;
}

/**
 * Fetch a public ENA/SRA run by accession (`SRR...`, `ERR...`, `DRR...`) to disk cache.
 */
export async function fetchAccessionToCache(accession, { log } = {}) {
  const run = await lookupRun(accession);
  const runDir = path.join(getCacheDir(), 'runs', run.accession);
  await fsp.mkdir(runDir, { recursive: true });

  const localPaths = [];
  for (const spec of run.files) {
    const dest = path.join(runDir, spec.name);
    if (fs.existsSync(dest)) {
      const st = fs.statSync(dest);
      if (!spec.bytes || st.size === spec.bytes) {
        log?.(`Using cached ${spec.name} (${st.size} bytes)`, 'info');
        localPaths.push(dest);
        continue;
      }
    }
    log?.(`Downloading ${spec.name} (${spec.bytes ? `${(spec.bytes / 1e6).toFixed(1)} MB` : 'unknown size'}) from ENA…`, 'info');
    const resp = await fetch(spec.url);
    if (!resp.ok || !resp.body) {
      throw new Error(`Failed to download ${spec.url} (HTTP ${resp.status})`);
    }
    const tmp = `${dest}.${process.pid}.tmp`;
    const ws = fs.createWriteStream(tmp);
    const reader = resp.body.getReader();
    try {
      for (;;) {
        const { done, value } = await reader.read();
        if (done) break;
        if (!ws.write(value)) {
          await new Promise(resolve => ws.once('drain', resolve));
        }
      }
      await new Promise((resolve, reject) => {
        ws.on('finish', resolve);
        ws.on('error', reject);
        ws.end();
      });
    } catch (err) {
      ws.destroy();
      try { fs.unlinkSync(tmp); } catch (_) {}
      throw err;
    }
    await fsp.rename(tmp, dest);
    localPaths.push(dest);
  }
  return { ...run, localPaths };
}

function assetAvailability(relPaths) {
  let local = true;
  let cached = true;
  let bytes = 0;
  for (const rel of relPaths) {
    const lp = localFilePath(rel);
    const cp = cachedFilePath(rel);
    const hasL = fs.existsSync(lp);
    const hasC = fs.existsSync(cp);
    if (!hasL) local = false;
    if (!hasC) cached = false;
    if (hasL) bytes += fs.statSync(lp).size;
    else if (hasC) bytes += fs.statSync(cp).size;
  }
  return {
    available_locally: local || cached,
    source: local ? 'repo' : (cached ? 'cache' : 'cdn_on_demand'),
    bytes_on_disk: bytes,
    pinned_files: relPaths.length,
    all_sha256_pinned: relPaths.every(p => Boolean(getPinnedHash(p))),
  };
}

export function getDatabaseCatalogStatus() {
  const kmaList = Object.values(KMA_DATABASES).map(db => ({
    key: db.key,
    name: db.displayName,
    license: db.license,
    ...assetAvailability(db.exts.map(e => db.prefix + e)),
  }));
  return {
    version: PKG_VERSION,
    cache_dir: getCacheDir(),
    cdn_base: DATA_CDN_BASE,
    wasm_memory64_supported: hasMemory64(),
    kma_databases: kmaList,
    pointfinder: {
      version: '4.2.0',
      supported_species: POINTFINDER_SPECIES_NAMES,
      ...assetAvailability(['databases/pointfinder/manifest.json']),
    },
    cabbage: {
      description: 'Empirical genotype-phenotype resistance rates (170,750 isolates / 1.7M ASTs, NAR 2026)',
      ...assetAvailability(['databases/cabbage/manifest.json', 'databases/cabbage/associations.json.gz']),
    },
    deacon_host_index: {
      name: 'panhuman-1 (k=31, w=61)',
      ...assetAvailability([HOST_INDEX_PATH]),
    },
    flank_annotator: {
      name: '3-layer MGE/plasmid/integron/ORF annotator',
      ...assetAvailability(FLANK_ANNOT_FILES),
    },
  };
}

export async function prefetchDatabases(keys = ['resfinder', 'cabbage'], { log } = {}) {
  const normalized = new Set(keys.map(k => String(k).toLowerCase()));
  if (normalized.has('all')) {
    for (const k of ['resfinder', 'card', 'vfdb', 'cabbage', 'flank', 'deacon', 'pointfinder']) normalized.add(k);
  }
  const fetched = [];
  if (normalized.has('resfinder')) {
    await loadKmaDatabaseBytes('resfinder', { log });
    fetched.push('resfinder');
  }
  if (normalized.has('card') || normalized.has('card_homolog')) {
    await loadKmaDatabaseBytes('card_homolog', { log });
    fetched.push('card_homolog');
  }
  if (normalized.has('vfdb') || normalized.has('vfdb_core')) {
    await loadKmaDatabaseBytes('vfdb_core', { log });
    fetched.push('vfdb_core');
  }
  if (normalized.has('cabbage')) {
    await loadCabbageData({ log });
    fetched.push('cabbage');
  }
  if (normalized.has('flank') || normalized.has('context')) {
    await loadFlankAnnotBuffersNode({ log });
    fetched.push('flank_annot');
  }
  if (normalized.has('deacon') || normalized.has('host')) {
    await loadHostIndexNode({ log });
    fetched.push('deacon_host_index');
  }
  if (normalized.has('pointfinder')) {
    const { bytes } = await loadPinnedAsset('databases/pointfinder/manifest.json', { log });
    const manifest = JSON.parse(Buffer.from(bytes).toString('utf8'));
    for (const folder of Object.keys(manifest.species || {})) {
      await loadPointFinderFiles(folder, { log });
    }
    fetched.push('pointfinder');
  }
  return fetched;
}

export async function clearCacheDir() {
  const dir = getCacheDir();
  if (!fs.existsSync(dir)) return { cleared: false, cache_dir: dir };
  await fsp.rm(dir, { recursive: true, force: true });
  return { cleared: true, cache_dir: dir };
}
