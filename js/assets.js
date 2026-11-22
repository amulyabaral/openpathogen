/* assets.js — fetch helper for static assets that may exceed Cloudflare
 * Pages' 25 MiB per-file cap (Deacon's human index). The production build
 * ships such files as `<name>.part00`, `<name>.part01`, … ; this helper
 * fetches the parts in parallel into a single pre-allocated buffer (when the
 * total size is known) to minimise both download time and peak memory.
 *
 * The plain URL is tried first, so local dev against the repo root
 * (unsplit files) keeps working unchanged.
 */

// Cloudflare Pages serves SPA fallback (index.html, HTTP 200, text/html)
// for unknown paths, so a 200 alone does not mean we got the real file.
function respHasAsset(resp) {
  if (!resp.ok) return false;
  const type = resp.headers.get('content-type') || '';
  return !type.includes('text/html');
}

function partPath(path, i) {
  return path + '.part' + String(i).padStart(2, '0'); // matches split -d -a 2
}

function concat(parts) {
  const bufs = parts.map(p => (p instanceof Uint8Array ? p : new Uint8Array(p)));
  const total = bufs.reduce((n, p) => n + p.length, 0);
  const out = new Uint8Array(total);
  let offset = 0;
  for (const p of bufs) { out.set(p, offset); offset += p.length; }
  return out;
}

async function readStreamed(resp, total, onProgress) {
  if (!resp.body || !resp.body.getReader) {
    const buf = new Uint8Array(await resp.arrayBuffer());
    onProgress?.(buf.length, total || buf.length);
    return buf;
  }
  const reader = resp.body.getReader();
  // When the total byte length is known up front, stream straight into one
  // pre-allocated buffer so large assets avoid the 2x concat copy spike.
  if (total > 0) {
    let out = new Uint8Array(total);
    let received = 0;
    let overflow = null;
    for (;;) {
      const { done, value } = await reader.read();
      if (done) break;
      if (!overflow && received + value.length <= out.length) {
        out.set(value, received);
      } else {
        if (!overflow) overflow = received ? [out.subarray(0, received)] : [];
        overflow.push(value);
      }
      received += value.length;
      onProgress?.(received, Math.max(total, received));
    }
    if (overflow) return concat(overflow);
    return received === out.length ? out : out.slice(0, received);
  }
  const chunks = [];
  let received = 0;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    chunks.push(value);
    received += value.length;
    onProgress?.(received, total);
  }
  return concat(chunks);
}

const PART_CONCURRENCY = 4;

export async function fetchAssetWithProgress(path, expectedBytes, onProgress, { chunked = true } = {}) {
  const single = await fetch(path).catch(() => null);
  if (single && respHasAsset(single)) {
    const total = Number(single.headers.get('content-length')) || expectedBytes || 0;
    return readStreamed(single, total, onProgress);
  }

  if (!chunked) {
    throw new Error(`${path}: not found (HTTP ${single ? single.status : 'network error'})`);
  }

  // Probe part00 first to confirm chunked hosting and determine the chunk size.
  const firstResp = await fetch(partPath(path, 0)).catch(() => null);
  if (!firstResp || !respHasAsset(firstResp)) {
    throw new Error(`${path}: not found (HTTP ${single ? single.status : 'network error'})`);
  }
  const firstTotal = Number(firstResp.headers.get('content-length')) || 0;
  const firstBuf = await readStreamed(firstResp, firstTotal,
    (got) => onProgress?.(got, expectedBytes || firstTotal));

  // When total size is known, download remaining parts concurrently into one
  // pre-allocated buffer (saves ~2-3x wall time and halves peak RAM for 239 MB+).
  const partSize = firstBuf.length;
  if (expectedBytes > partSize && partSize > 0) {
    const nParts = Math.ceil(expectedBytes / partSize);
    const out = new Uint8Array(expectedBytes);
    out.set(firstBuf, 0);
    const partGot = new Float64Array(nParts);
    partGot[0] = partSize;
    let totalGot = partSize;
    let nextIdx = 1;
    let totalWritten = partSize;
    let sizeMismatch = false;

    const worker = async () => {
      for (;;) {
        const idx = nextIdx++;
        if (idx >= nParts) return;
        const resp = await fetch(partPath(path, idx)).catch(() => null);
        if (!resp || !respHasAsset(resp)) {
          throw new Error(`${partPath(path, idx)}: missing chunk`);
        }
        const offset = idx * partSize;
        const expectedPartLen = Math.min(partSize, expectedBytes - offset);
        const buf = await readStreamed(resp, Number(resp.headers.get('content-length')) || expectedPartLen, (got) => {
          totalGot += got - partGot[idx];
          partGot[idx] = got;
          onProgress?.(totalGot, expectedBytes);
        });
        totalGot += buf.length - partGot[idx];
        partGot[idx] = buf.length;
        if (offset + buf.length > out.length || (idx < nParts - 1 && buf.length !== partSize)) {
          sizeMismatch = true;
          throw new Error(`Unexpected chunk size for ${partPath(path, idx)}`);
        }
        out.set(buf, offset);
        totalWritten += buf.length;
        onProgress?.(totalGot, expectedBytes);
      }
    };

    try {
      await Promise.all(Array.from({ length: Math.min(PART_CONCURRENCY, nParts - 1) }, worker));
      const finalBuf = totalWritten === out.length ? out : out.slice(0, totalWritten);
      onProgress?.(finalBuf.length, finalBuf.length);
      return finalBuf;
    } catch (err) {
      if (!sizeMismatch) throw err;
      // Fall through to sequential chunk assembly if part sizes weren't uniform.
    }
  }

  // Sequential fallback when expectedBytes is unknown or chunk sizes vary.
  const bufs = [firstBuf];
  let received = firstBuf.length;
  for (let i = 1; i < 100; i++) {
    const resp = await fetch(partPath(path, i)).catch(() => null);
    if (!resp || !respHasAsset(resp)) break;
    const partTotal = Number(resp.headers.get('content-length')) || 0;
    const buf = await readStreamed(resp, partTotal,
      (got) => onProgress?.(received + got, expectedBytes));
    received += buf.length;
    bufs.push(buf);
  }
  const out = concat(bufs);
  onProgress?.(out.length, out.length);
  return out;
}
