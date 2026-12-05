/* deacon-runner.worker.js — removes human reads with Deacon in a Web Worker
 * (deacon/, see deacon/WASM_BUILD.md). One run per worker; terminating it
 * frees the index and the module's memory.
 *
 * A MODULE worker, unlike the KMA and fastp runners: the wasm-bindgen glue
 * is an ES module. Deacon is single-threaded and 32-bit, so every browser
 * runs the same build and there is no shared memory to set up.
 *
 * Job:   { type:'run', index: Uint8Array (transferred), files: [File, File?],
 *          names: [output name per file], tmpRunId?: string,
 *          keepIntermediates?: boolean, absThreshold, relThreshold }
 * Posts: { type:'progress', done, total }   input bytes read so far
 *        { type:'done', reads: [File…], stats, info, seconds }
 *        { type:'error', message }
 *
 * Streaming modes:
 *   - Inputs read in 4 MiB FileReaderSync slices (cutting JS↔WASM boundary
 *     calls ~64x vs default 64 KiB ReadableStream chunks on giant metagenomes).
 *   - When keepIntermediates is false (default) and OPFS is active, kept reads
 *     stream uncompressed (.fastq) directly to OPFS so Deacon skips gzip
 *     encoding and downstream KMA + ARGjacent skip gzip decoding as well.
 *   - When keepIntermediates is true, kept reads are gzipped (.fastq.gz) for
 *     user download.
 */

import init, { WasmIndex, FilterSession, PairedFilterSession } from '../deacon/deacon_wasm.js?v=0.18.0';
import { createStreamingFileSink } from './opfs-tmp.js?v=0.18.3';

const WASM_URL = new URL('../deacon/deacon_wasm_bg.wasm?v=0.18.0', import.meta.url);
const READ_CHUNK_BYTES = 4 * 1024 * 1024;

const post = (msg) => self.postMessage(msg);

// Input compression is read from the bytes, not the name: gzip starts 1f 8b.
async function isGzip(file) {
  const head = new Uint8Array(await file.slice(0, 2).arrayBuffer());
  return head.length >= 2 && head[0] === 0x1f && head[1] === 0x8b;
}

// Synchronous 4 MiB slice reader via FileReaderSync inside workers, with async
// stream fallback for non-FileReaderSync environments.
function createChunkReader(file) {
  if (typeof FileReaderSync !== 'undefined' && typeof file.slice === 'function') {
    const syncReader = new FileReaderSync();
    let offset = 0;
    const size = file.size;
    return {
      async read() {
        if (offset >= size) return { done: true, value: null };
        const end = Math.min(offset + READ_CHUNK_BYTES, size);
        const ab = syncReader.readAsArrayBuffer(file.slice(offset, end));
        offset = end;
        return { done: false, value: new Uint8Array(ab) };
      },
      releaseLock() {},
    };
  }
  const reader = file.stream().getReader();
  return {
    read: () => reader.read(),
    releaseLock: () => reader.releaseLock(),
  };
}

// Reports the bytes read at most every 250 ms.
function progressReporter(total) {
  let done = 0;
  let last = 0;
  return (n) => {
    done += n;
    const now = performance.now();
    if (now - last >= 250) {
      last = now;
      post({ type: 'progress', done, total });
    }
  };
}

function stripGz(name) {
  return String(name || 'reads.fastq').replace(/\.gz$/i, '');
}

function ensureGz(name) {
  const s = String(name || 'reads.fastq.gz');
  return /\.gz$/i.test(s) ? s : `${s}.gz`;
}

async function filterSingle(index, file, name, opts, onBytes, tmpRunId, keepIntermediates) {
  const inGz = await isGzip(file);
  const prelimName = keepIntermediates ? ensureGz(name) : stripGz(name);
  const sink = await createStreamingFileSink(
    tmpRunId,
    prelimName,
    keepIntermediates ? 'application/gzip' : 'text/plain',
  );
  // Compress output when keeping downloadable .fastq.gz files, or when OPFS is
  // unavailable and fallback chunks must stay compact in memory.
  const compressOut = Boolean(keepIntermediates || !sink.backedByOpfs);
  const session = new FilterSession(index, true, opts.absThreshold, opts.relThreshold,
    inGz, compressOut, false, false);
  const reader = createChunkReader(file);
  try {
    for (;;) {
      const { done, value } = await reader.read();
      if (done) break;
      onBytes(value.length);
      const chunk = session.push_chunk(value);
      if (chunk.length) sink.write(chunk);
    }
    const tail = session.finish();
    if (tail.length) sink.write(tail);
    let outFile = await sink.finish();
    if (compressOut && !/\.gz$/i.test(outFile.name)) {
      outFile = new File([outFile], ensureGz(outFile.name), { type: 'application/gzip' });
    }
    return { reads: [outFile], stats: session.stats() };
  } catch (err) {
    await sink.abort();
    throw err;
  } finally {
    reader.releaseLock();
    session.free();
  }
}

// R1 and R2 are read in turn, one 4 MiB chunk each, so neither mate's parser
// runs far ahead of the other (records pair up in order).
async function filterPaired(index, files, names, opts, onBytes, tmpRunId, keepIntermediates) {
  const [gz1, gz2] = await Promise.all(files.map(isGzip));
  const prelimNames = names.map(n => (keepIntermediates ? ensureGz(n) : stripGz(n)));
  const [sink1, sink2] = await Promise.all(
    prelimNames.map(n => createStreamingFileSink(
      tmpRunId,
      n,
      keepIntermediates ? 'application/gzip' : 'text/plain',
    )),
  );
  const compressOut = Boolean(keepIntermediates || !sink1.backedByOpfs || !sink2.backedByOpfs);
  const session = new PairedFilterSession(index, true, opts.absThreshold, opts.relThreshold,
    gz1, gz2, compressOut, compressOut, false, false);
  const keep = (o) => {
    if (o.r1.length) sink1.write(o.r1);
    if (o.r2.length) sink2.write(o.r2);
  };
  const readers = files.map(createChunkReader);
  const finished = [false, false];
  try {
    while (!finished[0] || !finished[1]) {
      for (const m of [0, 1]) {
        if (finished[m]) continue;
        const { done, value } = await readers[m].read();
        if (done) {
          finished[m] = true;
          keep(m === 0 ? session.finish_r1() : session.finish_r2());
        } else {
          onBytes(value.length);
          keep(m === 0 ? session.push_r1(value) : session.push_r2(value));
        }
      }
    }
    let reads = await Promise.all([sink1.finish(), sink2.finish()]);
    if (compressOut) {
      reads = reads.map(f => (/\.gz$/i.test(f.name)
        ? f
        : new File([f], ensureGz(f.name), { type: 'application/gzip' })));
    }
    return {
      reads,
      stats: session.stats(),
    };
  } catch (err) {
    await Promise.all([sink1.abort(), sink2.abort()]);
    throw err;
  } finally {
    readers.forEach(r => r.releaseLock());
    session.free();
  }
}

self.onmessage = async (e) => {
  const job = e.data;
  if (!job || job.type !== 'run') return;
  let index = null;
  try {
    await init({ module_or_path: WASM_URL });
    index = new WasmIndex(job.index, undefined);
    job.index = null; // the module holds its own copy now
    const info = index.info();
    const opts = { absThreshold: job.absThreshold ?? 2, relThreshold: job.relThreshold ?? 0.01 };
    const total = job.files.reduce((n, f) => n + f.size, 0);
    const onBytes = progressReporter(total);
    const keepIntermediates = Boolean(job.keepIntermediates);
    const t0 = performance.now();
    const result = job.files.length === 2
      ? await filterPaired(index, job.files, job.names, opts, onBytes, job.tmpRunId, keepIntermediates)
      : await filterSingle(index, job.files[0], job.names[0], opts, onBytes, job.tmpRunId, keepIntermediates);
    post({ type: 'done', ...result, info, seconds: (performance.now() - t0) / 1000 });
  } catch (err) {
    post({ type: 'error', message: (err && err.message) || String(err) });
  } finally {
    try { index?.free(); } catch (_) {}
  }
};
