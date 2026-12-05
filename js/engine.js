/* engine.js — which WebAssembly build of KMA and fastp this browser runs.
 *
 * wasm64 (Memory64) is the main build: Chrome 133+, Firefox 134+. Browsers
 * without Memory64 — every iOS browser (all are WebKit) and Safari as of
 * 27.0 — get the wasm32 build of the same sources (kma/kma32.*,
 * fastp/fastp32.*), which addresses at most 4 GB and runs fewer threads.
 * Both need cross-origin isolation for their threads.
 *
 * ?engine=wasm32 or ?engine=wasm64 forces a specific build for testing.
 */

function hasMemory64() {
  try {
    // A module that declares one 64-bit memory (flags 0x04), and the memory
    // descriptor the Emscripten glue itself uses.
    const mod = new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0, 5, 3, 1, 4, 1]);
    if (!WebAssembly.validate(mod)) return false;
    new WebAssembly.Memory({ address: 'i64', initial: 1n, maximum: 1n });
    return true;
  } catch (_) {
    return false;
  }
}

function forced() {
  try {
    return new URLSearchParams(self.location.search).get('engine');
  } catch (_) {
    return null;
  }
}

const FORCED_PARAM = forced();
export const ENGINE_FORCED = FORCED_PARAM === 'wasm32' || FORCED_PARAM === 'wasm64';
const HAS_MEM64 = hasMemory64();
export const ENGINE = FORCED_PARAM === 'wasm32' || !HAS_MEM64 ? 'wasm32' : 'wasm64';

// Up to this compressed input size, wasm32 comfortably fits in 4 GB linear
// memory (KMA streams intermediates through a 16 MiB ring buffer) and runs
// ~10% faster in V8 by avoiding Memory64 bounds-check overhead and spawning
// fewer pthread workers.
export const WASM32_FAST_MAX_BYTES = 512 * 1024 * 1024;

export function pickKmaEngine(inputBytes = 0) {
  if (ENGINE === 'wasm32' || FORCED_PARAM === 'wasm64') return ENGINE;
  return inputBytes > 0 && inputBytes <= WASM32_FAST_MAX_BYTES ? 'wasm32' : 'wasm64';
}

// KMA threads per worker. Divides cores across concurrent database workers.
// Illumina runs hit single-threaded gzip limits around 4 threads, so capping
// Illumina workers at 4 avoids excess pthread startup and contention; Nanopore
// long reads are alignment-bound and scale well across all available cores
// (capped at 10 on Memory64 to stay well within KMA's pthread pool).
export function threadCount(concurrency = 1, { nanopore = false } = {}) {
  if (!self.crossOriginIsolated) return 1;
  const cores = navigator.hardwareConcurrency || 4;
  const perWorker = Math.max(1, Math.floor(cores / Math.max(1, concurrency)));
  const cap = concurrency === 1
    ? (nanopore && ENGINE === 'wasm64' ? 10 : 4)
    : 4;
  return Math.min(perWorker, cap);
}

// Inputs stream via WORKERFS and intermediates spill to OPFS, so linear memory
// holds only indexes and working buffers. Warn on wasm32 (4 GB ceiling, and
// tighter on mobile tabs) only when inputs are multi-GB metagenomes.
export const WASM32_INPUT_WARN_BYTES = 2 * 1024 * 1024 * 1024;
