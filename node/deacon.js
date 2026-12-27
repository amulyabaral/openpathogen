/* deacon.js — Local Node.js streaming human-read depletion via Deacon 0.18.0
 * (deacon/deacon_wasm.js + deacon_wasm_bg.wasm).
 *
 * Streams 4 MiB chunks straight from/to disk so multi-GB clinical FASTQs never
 * buffer in RAM. Uses the exact same panhuman-1 SHA-256-pinned index and
 * thresholds (abs=2, rel=0.01) as the browser app.
 */

import fs from 'node:fs';
import path from 'node:path';
import { initSync, WasmIndex, FilterSession, PairedFilterSession } from '../deacon/deacon_wasm.js';
import { PKG_ROOT, loadHostIndexNode } from './runtime.js';

const READ_CHUNK_BYTES = 4 * 1024 * 1024;
export const DEACON_THRESHOLDS = { absThreshold: 2, relThreshold: 0.01 };

let wasmInitialized = false;

function ensureDeaconWasm() {
  if (wasmInitialized) return;
  const wasmPath = path.join(PKG_ROOT, 'deacon', 'deacon_wasm_bg.wasm');
  const bytes = fs.readFileSync(wasmPath);
  initSync({ module: bytes });
  wasmInitialized = true;
}

function isGzipPath(filePath) {
  const fd = fs.openSync(filePath, 'r');
  try {
    const head = Buffer.alloc(2);
    const n = fs.readSync(fd, head, 0, 2, 0);
    return n >= 2 && head[0] === 0x1f && head[1] === 0x8b;
  } finally {
    fs.closeSync(fd);
  }
}

function writeAll(fd, u8) {
  if (!u8 || !u8.length) return;
  let off = 0;
  while (off < u8.length) {
    const n = fs.writeSync(fd, u8, off, u8.length - off);
    if (n <= 0) throw new Error('Short write while writing Deacon output');
    off += n;
  }
}

/**
 * Remove human reads from single-end or paired-end FASTQ(.gz) files on disk.
 * Returns { outputPaths, stats, info, seconds, inputNames, outputNames }.
 */
export async function depleteHostReadsNode({
  inputPaths,
  outDir,
  sampleName = 'sample',
  compressOutput = false,
  absThreshold = DEACON_THRESHOLDS.absThreshold,
  relThreshold = DEACON_THRESHOLDS.relThreshold,
  log,
} = {}) {
  if (!inputPaths?.length) throw new Error('depleteHostReadsNode requires at least one FASTQ file.');
  ensureDeaconWasm();
  fs.mkdirSync(outDir, { recursive: true });

  const idxBytes = await loadHostIndexNode({ log });
  const index = new WasmIndex(idxBytes, undefined);
  const info = index.info();
  const ext = compressOutput ? '.fastq.gz' : '.fastq';
  const outNames = inputPaths.length === 2
    ? [`${sampleName}_nohuman_1${ext}`, `${sampleName}_nohuman_2${ext}`]
    : [`${sampleName}_nohuman${ext}`];
  const outputPaths = outNames.map(n => path.join(outDir, n));

  const t0 = performance.now();
  const buf = Buffer.allocUnsafe(READ_CHUNK_BYTES);
  let stats;

  try {
    if (inputPaths.length === 2) {
      const gz1 = isGzipPath(inputPaths[0]);
      const gz2 = isGzipPath(inputPaths[1]);
      const session = new PairedFilterSession(
        index, true, absThreshold, relThreshold, gz1, gz2, compressOutput, compressOutput, false, false,
      );
      const in1 = fs.openSync(inputPaths[0], 'r');
      const in2 = fs.openSync(inputPaths[1], 'r');
      const out1 = fs.openSync(outputPaths[0], 'w');
      const out2 = fs.openSync(outputPaths[1], 'w');
      const keep = (o) => {
        if (o?.r1?.length) writeAll(out1, o.r1);
        if (o?.r2?.length) writeAll(out2, o.r2);
      };
      const done = [false, false];
      const fds = [in1, in2];
      try {
        while (!done[0] || !done[1]) {
          for (const m of [0, 1]) {
            if (done[m]) continue;
            const n = fs.readSync(fds[m], buf, 0, READ_CHUNK_BYTES, null);
            if (n <= 0) {
              done[m] = true;
              keep(m === 0 ? session.finish_r1() : session.finish_r2());
            } else {
              const chunk = new Uint8Array(buf.buffer, buf.byteOffset, n);
              keep(m === 0 ? session.push_r1(chunk) : session.push_r2(chunk));
            }
          }
        }
        stats = session.stats();
      } finally {
        fs.closeSync(in1);
        fs.closeSync(in2);
        fs.closeSync(out1);
        fs.closeSync(out2);
        session.free();
      }
    } else {
      const inGz = isGzipPath(inputPaths[0]);
      const session = new FilterSession(
        index, true, absThreshold, relThreshold, inGz, compressOutput, false, false,
      );
      const inFd = fs.openSync(inputPaths[0], 'r');
      const outFd = fs.openSync(outputPaths[0], 'w');
      try {
        for (;;) {
          const n = fs.readSync(inFd, buf, 0, READ_CHUNK_BYTES, null);
          if (n <= 0) break;
          const chunk = new Uint8Array(buf.buffer, buf.byteOffset, n);
          const outChunk = session.push_chunk(chunk);
          if (outChunk.length) writeAll(outFd, outChunk);
        }
        const tail = session.finish();
        if (tail.length) writeAll(outFd, tail);
        stats = session.stats();
      } finally {
        fs.closeSync(inFd);
        fs.closeSync(outFd);
        session.free();
      }
    }
  } finally {
    index.free();
  }

  return {
    outputPaths,
    stats,
    info,
    seconds: (performance.now() - t0) / 1000,
    inputNames: inputPaths.map(p => path.basename(p)),
    outputNames: outNames,
  };
}
