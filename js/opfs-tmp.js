/* opfs-tmp.js — Origin Private File System (OPFS) temporary storage, multi-tab
 * garbage collection via Web Locks, streaming disk sinks for workers, and
 * Screen Wake Lock management for long metagenome runs.
 *
 * Why OPFS:
 *   Giant metagenomes (10–100+ GB .fastq.gz) cannot hold trimmed or
 *   host-depleted intermediate FASTQs in WebAssembly linear memory or JS Blob
 *   arrays without hitting browser RAM ceilings. OPFS FileSystemSyncAccessHandle
 *   writes sequentially to disk inside Web Workers and returns standard File
 *   handles (`fileHandle.getFile()`) with 0 bytes of RAM residency, which
 *   downstream stages (Deacon, KMA, ARGjacent) then stream straight from disk.
 */

const TMP_ROOT_NAME = 'openpathogen-tmp';
const LOCK_PREFIX = 'openpathogen-tmp:';

async function getTmpRoot(create = false) {
  if (!globalThis.navigator?.storage?.getDirectory) return null;
  try {
    const root = await navigator.storage.getDirectory();
    return await root.getDirectoryHandle(TMP_ROOT_NAME, { create });
  } catch (_) {
    return null;
  }
}

// Sweep any leftover temp directories from closed or crashed tabs. Directories
// owned by another live tab hold an exclusive Web Lock and are left untouched.
export async function sweepStaleTmpRuns() {
  const tmpRoot = await getTmpRoot(false);
  if (!tmpRoot) return;
  try {
    const names = [];
    for await (const [name] of tmpRoot.entries()) {
      names.push(name);
    }
    for (const name of names) {
      if (globalThis.navigator?.locks?.request) {
        await navigator.locks.request(LOCK_PREFIX + name, { ifAvailable: true }, async (lock) => {
          if (!lock) return; // owned by an active tab
          try { await tmpRoot.removeEntry(name, { recursive: true }); } catch (_) {}
        });
      } else {
        try { await tmpRoot.removeEntry(name, { recursive: true }); } catch (_) {}
      }
    }
  } catch (_) {
    /* best-effort cleanup */
  }
}

// Create a per-run temp directory ID guarded by an exclusive Web Lock until
// release() is called (or the tab closes).
export async function acquireTmpRun() {
  await sweepStaleTmpRuns();
  const id = `run-${Date.now().toString(36)}-${Math.random().toString(36).slice(2, 8)}`;
  let releaseLock = null;
  let released = false;

  if (globalThis.navigator?.locks?.request) {
    navigator.locks.request(LOCK_PREFIX + id, { mode: 'exclusive' }, () => new Promise((resolve) => {
      releaseLock = resolve;
      if (released) resolve();
    })).catch(() => {});
  }

  // Ensure directory can actually be created if OPFS is supported
  const tmpRoot = await getTmpRoot(true);
  let available = false;
  if (tmpRoot) {
    try {
      await tmpRoot.getDirectoryHandle(id, { create: true });
      available = true;
    } catch (_) {
      available = false;
    }
  }

  return {
    id: available ? id : null,
    async release() {
      if (released) return;
      released = true;
      try {
        const root = await getTmpRoot(false);
        if (root) await root.removeEntry(id, { recursive: true });
      } catch (_) {}
      if (releaseLock) releaseLock();
    },
  };
}

// Delete specific temporary files inside an active run directory once the next
// pipeline stage has finished reading them (used in fast mode when fastp feeds
// Deacon so OPFS never holds both stages' uncompressed files at once).
export async function deleteTmpFiles(tmpRunId, fileNames = []) {
  if (!tmpRunId || !fileNames.length) return;
  const tmpRoot = await getTmpRoot(false);
  if (!tmpRoot) return;
  try {
    const runDir = await tmpRoot.getDirectoryHandle(tmpRunId, { create: false });
    for (const name of fileNames) {
      if (!name) continue;
      try { await runDir.removeEntry(name); } catch (_) {}
    }
  } catch (_) {}
}

// Prevent display/system sleep during multi-hour metagenome runs. Re-acquires
// automatically if the tab returns to visibility while the run is still active.
export async function acquireWakeLock() {
  if (!globalThis.navigator?.wakeLock?.request || typeof document === 'undefined') {
    return { release() {} };
  }
  let sentinel = null;
  let active = true;
  const request = async () => {
    if (!active || document.visibilityState !== 'visible') return;
    try {
      sentinel = await navigator.wakeLock.request('screen');
    } catch (_) {
      sentinel = null;
    }
  };
  const onVis = () => {
    if (active && document.visibilityState === 'visible' && (!sentinel || sentinel.released)) {
      request();
    }
  };
  document.addEventListener('visibilitychange', onVis);
  await request();
  return {
    async release() {
      active = false;
      document.removeEventListener('visibilitychange', onVis);
      try { await sentinel?.release(); } catch (_) {}
      sentinel = null;
    },
  };
}

// Worker-only streaming output sink: writes Uint8Array chunks synchronously to
// an OPFS FileSystemSyncAccessHandle (0 bytes held in RAM), falling back to an
// in-memory Blob chunk array only when OPFS sync handles are unavailable.
export async function createStreamingFileSink(tmpRunId, fileName, mimeType = 'application/gzip') {
  if (tmpRunId) {
    const tmpRoot = await getTmpRoot(true);
    if (tmpRoot) {
      try {
        const runDir = await tmpRoot.getDirectoryHandle(tmpRunId, { create: true });
        const fileHandle = await runDir.getFileHandle(fileName, { create: true });
        if (typeof fileHandle.createSyncAccessHandle === 'function') {
          const syncHandle = await fileHandle.createSyncAccessHandle();
          syncHandle.truncate(0);
          let pos = 0;
          let closed = false;
          let scratch = null;
          const isSharedBuf = (b) => typeof SharedArrayBuffer !== 'undefined' && b instanceof SharedArrayBuffer;

          return {
            backedByOpfs: true,
            write(chunk) {
              if (!chunk || !chunk.byteLength || closed) return;
              let view = chunk;
              if (isSharedBuf(chunk.buffer)) {
                if (!scratch || scratch.byteLength < chunk.byteLength) {
                  scratch = new Uint8Array(Math.max(chunk.byteLength, 1024 * 1024));
                }
                scratch.set(chunk, 0);
                view = scratch.subarray(0, chunk.byteLength);
              }
              let written = 0;
              while (written < view.byteLength) {
                const sub = written === 0 ? view : view.subarray(written);
                const n = syncHandle.write(sub, { at: pos });
                if (!n) throw new Error(`Disk write stalled on ${fileName} (storage full?).`);
                pos += n;
                written += n;
              }
            },
            async finish() {
              if (closed) throw new Error(`Sink ${fileName} already closed.`);
              closed = true;
              syncHandle.truncate(pos);
              syncHandle.flush();
              syncHandle.close();
              return await fileHandle.getFile();
            },
            async abort() {
              if (!closed) {
                closed = true;
                try { syncHandle.close(); } catch (_) {}
              }
              try { await runDir.removeEntry(fileName); } catch (_) {}
            },
          };
        }
      } catch (_) {
        /* fall through to in-memory chunks */
      }
    }
  }

  const chunks = [];
  return {
    backedByOpfs: false,
    write(chunk) {
      if (!chunk || !chunk.byteLength) return;
      if (typeof SharedArrayBuffer !== 'undefined' && chunk.buffer instanceof SharedArrayBuffer) {
        chunks.push(chunk.slice());
      } else {
        chunks.push(chunk);
      }
    },
    async finish() {
      return new File(chunks, fileName, { type: mimeType });
    },
    async abort() {
      chunks.length = 0;
    },
  };
}
