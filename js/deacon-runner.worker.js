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
 *          absThreshold, relThreshold }
 * Posts: { type:'progress', done, total }   input bytes read so far
 *        { type:'done', reads: [File…], stats, info, seconds }
 *        { type:'error', message }
 *
 * Both input and output stream end-to-end: reads stream in from disk, are
 * decompressed, classified, and gzipped as they go, and kept chunks write
 * directly to OPFS FileSystemSyncAccessHandles (0 bytes of raw or filtered
 * FASTQ held in RAM, even on 50+ GB metagenomes).
 */

import init, { WasmIndex, FilterSession, PairedFilterSession } from '../deacon/deacon_wasm.js?v=0.18.0';
import { createStreamingFileSink } from './opfs-tmp.js?v=0.18.1';

const WASM_URL = new URL('../deacon/deacon_wasm_bg.wasm?v=0.18.0', import.meta.url);

const post = (msg) => self.postMessage(msg);

// Input compression is read from the bytes, not the name: gzip starts 1f 8b.
async function isGzip(file) {
  const head = new Uint8Array(await file.slice(0, 2).arrayBuffer());
  return head.length >= 2 && head[0] === 0x1f && head[1] === 0x8b;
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

async function filterSingle(index, file, name, opts, onBytes, tmpRunId) {
  const session = new FilterSession(index, true, opts.absThreshold, opts.relThreshold,
    await isGzip(file), true, false, false);
  const sink = await createStreamingFileSink(tmpRunId, name, 'application/gzip');
  const reader = file.stream().getReader();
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
    const outFile = await sink.finish();
    return { reads: [outFile], stats: session.stats() };
  } catch (err) {
    await sink.abort();
    throw err;
  } finally {
    reader.releaseLock();
    session.free();
  }
}

// R1 and R2 are read in turn, one chunk each, so neither mate's parser runs
// far ahead of the other (records pair up in order).
async function filterPaired(index, files, names, opts, onBytes, tmpRunId) {
  const [gz1, gz2] = await Promise.all(files.map(isGzip));
  const session = new PairedFilterSession(index, true, opts.absThreshold, opts.relThreshold,
    gz1, gz2, true, true, false, false);
  const [sink1, sink2] = await Promise.all(
    names.map(n => createStreamingFileSink(tmpRunId, n, 'application/gzip')),
  );
  const keep = (o) => {
    if (o.r1.length) sink1.write(o.r1);
    if (o.r2.length) sink2.write(o.r2);
  };
  const readers = files.map(f => f.stream().getReader());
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
    const reads = await Promise.all([sink1.finish(), sink2.finish()]);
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
  try {
    await init({ module_or_path: WASM_URL });
    const index = new WasmIndex(job.index, undefined);
    job.index = null; // the module holds its own copy now
    const info = index.info();
    const opts = { absThreshold: job.absThreshold ?? 2, relThreshold: job.relThreshold ?? 0.01 };
    const total = job.files.reduce((n, f) => n + f.size, 0);
    const onBytes = progressReporter(total);
    const t0 = performance.now();
    const result = job.files.length === 2
      ? await filterPaired(index, job.files, job.names, opts, onBytes, job.tmpRunId)
      : await filterSingle(index, job.files[0], job.names[0], opts, onBytes, job.tmpRunId);
    post({ type: 'done', ...result, info, seconds: (performance.now() - t0) / 1000 });
  } catch (err) {
    post({ type: 'error', message: (err && err.message) || String(err) });
  }
};
