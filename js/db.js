// IndexedDB cache for database indexes, CABBAGE snapshots, and fetched runs.
// Binary payloads are stored as Blobs rather than raw Uint8Arrays: Chromium
// Incognito aborts transactions on raw TypedArrays above ~127 MiB, whereas
// Blobs (including the 239 MB Deacon index and up to 1 GB ENA runs) succeed
// cleanly without hitting the inline IPC limit.
const DB_NAME = 'dart';
const DB_VERSION = 2;

let dbPromise = null;

function openDB() {
  if (dbPromise) return dbPromise;
  dbPromise = new Promise((resolve, reject) => {
    const req = indexedDB.open(DB_NAME, DB_VERSION);
    req.onupgradeneeded = (e) => {
      const db = e.target.result;
      // Drop legacy stores from previous versions if present.
      for (const old of ['runs', 'files']) {
        if (db.objectStoreNames.contains(old)) db.deleteObjectStore(old);
      }
      if (!db.objectStoreNames.contains('dbcache')) {
        db.createObjectStore('dbcache', { keyPath: 'key' });
      }
    };
    req.onsuccess = () => resolve(req.result);
    req.onerror = () => { dbPromise = null; reject(req.error); };
  });
  return dbPromise;
}

function readReq(fn) {
  return openDB().then((db) => new Promise((resolve, reject) => {
    const tx = db.transaction('dbcache', 'readonly');
    const req = fn(tx.objectStore('dbcache'));
    let settled = false;
    const done = (ok, val) => { if (!settled) { settled = true; ok ? resolve(val) : reject(val); } };
    req.onsuccess = () => done(true, req.result);
    req.onerror = () => done(false, req.error);
    tx.onabort = () => done(false, tx.error || new Error('IndexedDB transaction aborted'));
    tx.onerror = () => done(false, tx.error || new Error('IndexedDB transaction failed'));
  }));
}

function writeTx(fn) {
  return openDB().then((db) => new Promise((resolve, reject) => {
    const tx = db.transaction('dbcache', 'readwrite');
    let result;
    let settled = false;
    const done = (ok, val) => { if (!settled) { settled = true; ok ? resolve(val) : reject(val); } };
    tx.oncomplete = () => done(true, result);
    tx.onabort = () => done(false, tx.error || new Error('IndexedDB write aborted'));
    tx.onerror = () => done(false, tx.error || new Error('IndexedDB write failed'));
    try {
      const req = fn(tx.objectStore('dbcache'));
      if (req) {
        req.onsuccess = () => { result = req.result; };
        req.onerror = () => done(false, req.error);
      }
    } catch (err) {
      done(false, err);
    }
  }));
}

export async function cacheDBFile(key, data) {
  const payload = data instanceof Blob ? data : new Blob([data]);
  return writeTx((s) => s.put({ key, data: payload }));
}

export async function getCachedDBFile(key) {
  const record = await readReq((s) => s.get(key));
  const data = record?.data;
  if (!data) return null;
  if (data instanceof Blob) return new Uint8Array(await data.arrayBuffer());
  if (data instanceof Uint8Array) return data;
  if (data instanceof ArrayBuffer) return new Uint8Array(data);
  if (ArrayBuffer.isView(data)) return new Uint8Array(data.buffer, data.byteOffset, data.byteLength);
  return null;
}

// Fast metadata-only existence checks that never load cached blobs into RAM.
export async function hasCachedDBFile(key) {
  const found = await readReq((s) => s.getKey(key));
  return found !== undefined;
}

export async function getCachedDBKeys() {
  const keys = await readReq((s) => s.getAllKeys());
  return new Set(keys || []);
}

// Drop one entry (used when cached bytes fail their integrity check, so the
// next load re-downloads instead of failing forever).
export async function deleteDBFile(key) {
  return writeTx((s) => s.delete(key));
}

// Wipe the whole cache (database indexes, CABBAGE snapshots, example and
// fetched-run FASTQs). Returns the number of entries removed. Anything the
// page still holds in memory (loaded databases, results) is unaffected; it
// disappears on reload.
export async function clearDBCache() {
  const keys = await readReq((s) => s.getAllKeys());
  await writeTx((s) => s.clear());
  return (keys || []).length;
}
