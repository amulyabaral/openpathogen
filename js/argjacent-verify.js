/* argjacent-verify.js — Exact JavaScript port of ARGjacent v0.6.0 post-processing:
 *   - pipeline.py : seed extraction (redo 0 & 300), sample/database end merging, co-localized gene anchor scan
 *   - verify.py   : strict + tolerant read-to-candidate certification (rules G, J, B, F, U + bridging + 30-bp trim)
 *   - pair.py     : 4-tier single-sample two-sided [left + gene + right] flank pairing
 *   - gfa.py      : lossless blunt-end (0M) compacted gene-centered GFA v1.0 graph + round-trip verification
 *   - cli.py      : summary.tsv, contexts.tsv, flanks.fa, pairs.tsv, flanks.json, and structured UI model
 *
 * Works both inside a classic Web Worker via importScripts() (self.ArgjacentVerify)
 * and in Node.js test harnesses via require().
 */
(function (root) {
  'use strict';

  const VERSION = '0.6.0';
  const PATHS_DEFAULT = 16;

  // ── pipeline.py constants ──
  const SEED = 400;
  const REDO = 300;
  const MAXDIFF = 30;
  const P_NEAR = 100;
  const NEARDIFF = 10;
  const MAXNEAR = 15;
  const TIP = 30;
  const MAXTIP = 9;
  const TOLERANT_ARGS = ['-T', '50', '-B', '1', '-I', '12', '-g', '30', '-w', '9'];

  // ── verify.py constants ──
  const NARR = 20;
  const A_EXACT = 1, A_S31 = 2, A_S61 = 3, A_ENTER = 6, A_LEAVE = 7, A_SOFT = 14, A_RAGR = 17, A_RAGL = 18, A_PATH = 19;
  const BIG = 1 << 29;
  const UCB95 = [3.0, 4.75, 6.3, 7.76, 9.16, 10.52, 11.85, 13.15, 14.44, 15.71, 16.97];
  const LCB95 = [0.0, 0.05, 0.36, 0.82, 1.37, 1.97, 2.61, 3.29, 3.98, 4.70, 5.43, 6.17, 6.92, 7.69, 8.46, 9.25, 10.04, 10.83, 11.63, 12.44, 13.25];

  const DELTA = 15;
  const Z = 2.5;
  const ZR = 4.0;
  const ZC = 2.0;
  const KAPPA = 2.0;
  const FCAP = true;
  const BSIG = 3.0;
  const FARB = 70;
  const SOFTW = 300;
  const SOFTF = 0.25;
  const GINSIDE = true;
  const GMARGIN = 60;
  const FQ = 0.1;
  const TJ = 8;
  const COHD = 15.0;
  const BMIN = 8.0;
  const ZB = 1.0;
  const LMIN = 2;
  const UNEV = 0.20;
  const UPOW = 2.0;
  const FCAPU = false;
  const UBLOCK = 300;
  const BRIDGE = 100;
  const SUSTAIN = 300;
  const BRQ = 0.2;
  const AFTERG = true;
  const NEAR = 100;
  const INSIDE = 300;
  const REACH = 400;
  const ATTMIN = 8;
  const RESOPEN = 0.1;
  const LAMFRAC = 0.1;
  const TFRAC = 0.1;
  const SOFTK = 2.0, SOFTADD = 10.0;
  const BEXP = 6.0, BT0 = 8;
  const RHO = 0.8;
  const MROOM = 700;
  const SDET = 0.5;
  const GAP = 0.2, GAPQ = 0.1;
  const CUT = 30;
  const DEPTH_BIN = 100;
  const ULEV = true;
  const UMAXD = 20.0;
  const UMARG = 20;
  const UNECK = 90;
  const USUST = 180;
  const UMIN_PSPAN = 1;
  const U_TG_MIN = 1;
  const U_CONCORDANT_1EV = false;

  const PAIR_UNEV = 0.18;

  const STOPS = {
    'reached target': 'reached_target',
    'ran out of reads': 'ran_out_of_reads',
    'work cap': 'work_limit',
    'loop': 'loop',
  };

  // ── Math & sequence helpers (matching Python 3 / NumPy semantics) ──

  function pyRound(x) {
    const f = Math.floor(x);
    const diff = x - f;
    if (diff < 0.5) return f;
    if (diff > 0.5) return f + 1;
    return (f % 2 === 0) ? f : f + 1;
  }

  function pyRoundDec(x, dec) {
    const p = Math.pow(10, dec);
    return pyRound(x * p) / p;
  }

  function fmtFixed0(x) {
    return String(pyRound(x));
  }

  function fmtFixed(x, dec) {
    return pyRoundDec(x, dec).toFixed(dec);
  }

  const COMP_MAP = {
    A: 'T', C: 'G', G: 'C', T: 'A', N: 'N',
    a: 't', c: 'g', g: 'c', t: 'a', n: 'n',
  };

  function revComp(seq) {
    const n = seq.length;
    const out = new Array(n);
    for (let i = 0; i < n; i++) {
      const ch = seq[n - 1 - i];
      out[i] = COMP_MAP[ch] || ch;
    }
    return out.join('');
  }

  function reverseStr(seq) {
    let out = '';
    for (let i = seq.length - 1; i >= 0; i--) out += seq[i];
    return out;
  }

  function sortedFloat64(arr, start, end) {
    const n = end - start;
    if (n <= 0) return new Float64Array(0);
    const out = new Float64Array(n);
    for (let i = 0; i < n; i++) out[i] = arr[start + i];
    out.sort();
    return out;
  }

  function medianSlice(arr, start, end) {
    const s = sortedFloat64(arr, start, end);
    const n = s.length;
    if (n === 0) return 0.0;
    const mid = n >> 1;
    return (n & 1) ? s[mid] : 0.5 * (s[mid - 1] + s[mid]);
  }

  function medianArray(arr) {
    const n = arr.length;
    if (n === 0) return 0.0;
    const s = Float64Array.from(arr);
    s.sort();
    const mid = n >> 1;
    return (n & 1) ? s[mid] : 0.5 * (s[mid - 1] + s[mid]);
  }

  function percentile90(vals) {
    const n = vals.length;
    if (n === 0) return 0;
    const s = Float64Array.from(vals);
    s.sort();
    if (n === 1) return Math.trunc(s[0]);
    const idx = 0.90 * (n - 1);
    const lo = Math.floor(idx);
    const hi = Math.ceil(idx);
    const frac = idx - lo;
    return Math.trunc(s[lo] + frac * (s[hi] - s[lo]));
  }

  function searchSortedLeft(sorted, val) {
    let lo = 0, hi = sorted.length;
    while (lo < hi) {
      const mid = (lo + hi) >>> 1;
      if (sorted[mid] < val) lo = mid + 1;
      else hi = mid;
    }
    return lo;
  }

  function searchSortedRight(sorted, val) {
    let lo = 0, hi = sorted.length;
    while (lo < hi) {
      const mid = (lo + hi) >>> 1;
      if (sorted[mid] <= val) lo = mid + 1;
      else hi = mid;
    }
    return lo;
  }

  function lcb(n) {
    const ni = Math.trunc(n);
    return ni < LCB95.length ? LCB95[ni] : ni - 1.645 * Math.sqrt(ni);
  }

  function ucb(n) {
    const ni = pyRound(n);
    return ni < UCB95.length ? UCB95[ni] : ni + 1.645 * Math.sqrt(ni) + 1.5;
  }

  function interpUcb95(v) {
    if (v <= 0) return UCB95[0];
    const i = Math.floor(v);
    if (i >= UCB95.length - 1) return UCB95[UCB95.length - 1];
    const frac = v - i;
    return UCB95[i] + frac * (UCB95[i + 1] - UCB95[i]);
  }

  function ucbf(v) {
    const x = Math.max(0.0, Number(v));
    return x < UCB95.length - 1 ? interpUcb95(x) : x + 1.645 * Math.sqrt(x) + 1.5;
  }

  function ucbScalarForArray(v) {
    return v <= 10.0 ? interpUcb95(v) : v + 1.645 * Math.sqrt(v) + 1.5;
  }

  function readLengthConstants(readLen) {
    const L = Math.max(60, Math.min(150, Math.trunc(readLen || 150)));
    return {
      L,
      eff: pyRoundDec((L - 52) / L, 2),
      show: L - 52,
      tail: L - 12,
      stretch_max: L - 25,
      far: Math.min(FARB, pyRound(FARB * L / 150.0)),
    };
  }

  // Exact sliding median of width 41 (edge-padded by 20 on both sides) in O(L)
  function med41(a) {
    const n = a.length;
    const out = new Float64Array(n);
    if (n === 0) return out;
    const win = new Int32Array(41);
    for (let i = 0; i <= 20; i++) win[i] = a[0];
    for (let i = 1; i <= 20; i++) win[20 + i] = a[Math.min(n - 1, i)];
    win.sort();
    out[0] = win[20];

    for (let x = 1; x < n; x++) {
      const oldVal = a[Math.max(0, x - 21)];
      const newVal = a[Math.min(n - 1, x + 20)];
      if (oldVal !== newVal) {
        // Binary search oldVal
        let lo = 0, hi = 40;
        while (lo < hi) {
          const mid = (lo + hi) >>> 1;
          if (win[mid] < oldVal) lo = mid + 1;
          else hi = mid;
        }
        const remIdx = lo;
        // Binary search insertion point for newVal in remaining 40 elements
        if (newVal > oldVal) {
          let ins = remIdx;
          while (ins < 40 && win[ins + 1] < newVal) {
            win[ins] = win[ins + 1];
            ins++;
          }
          win[ins] = newVal;
        } else {
          let ins = remIdx;
          while (ins > 0 && win[ins - 1] > newVal) {
            win[ins] = win[ins - 1];
            ins--;
          }
          win[ins] = newVal;
        }
      }
      out[x] = win[20];
    }
    return out;
  }

  // ── FASTA & CLI helpers (cli.py + pipeline.py) ──

  function parseGenesFasta(fastaText) {
    const recs = [];
    let name = null;
    let seqParts = [];
    const lines = String(fastaText || '').split(/\r?\n/);
    for (const raw of lines) {
      if (!raw) continue;
      if (raw[0] === '>') {
        if (name !== null) recs.push([name, seqParts.join('')]);
        const words = raw.slice(1).trim().split(/[ \t\v\f\r\n]+/);
        if (!words[0]) throw new Error('A FASTA header in genes.fa has no name.');
        name = words[0];
        seqParts = [];
      } else {
        const clean = raw.replace(/\s+/g, '');
        if (clean) {
          if (name === null) throw new Error('genes.fa does not start with a > header.');
          seqParts.push(clean);
        }
      }
    }
    if (name !== null) recs.push([name, seqParts.join('')]);
    if (!recs.length) throw new Error('No target gene sequences provided.');
    const seen = new Set();
    for (const [n] of recs) {
      if (seen.has(n)) throw new Error(`Duplicate target gene name: ${n}`);
      seen.add(n);
    }
    return recs;
  }

  function autoBloomBits(fileSpecs, w) {
    // fileSpecs: [{ size, name }]
    let raw = 0;
    for (const f of fileSpecs) {
      const gz = /\.gz$/i.test(f.name || '');
      raw += (f.size || 0) * (gz ? 4.0 : 1.0);
    }
    const anchors = raw * 0.45 * 2.0 / (w + 1);
    const words = Math.max(anchors * 0.5 / 9.8, 1.0);
    return Math.min(Math.max(6 + Math.ceil(Math.log2(words)), 24), 33);
  }

  function parseAwStats(text) {
    const st = {};
    for (const tok of String(text || '').trim().split(/\s+/)) {
      const eq = tok.indexOf('=');
      if (eq > 0) st[tok.slice(0, eq)] = tok.slice(eq + 1);
    }
    return st;
  }

  function buildSeedsFasta(genes, presentIndices) {
    let out = '';
    for (const i of presentIndices) {
      const s = genes[i][1].toUpperCase();
      const g = Math.min(SEED, s.length);
      const rightSeed = s.slice(s.length - g);
      const leftSeed = revComp(s.slice(0, g));
      out += `>${i}|right|${g}\n${rightSeed}\n>${i}|left|${g}\n${leftSeed}\n`;
    }
    return out;
  }

  function readAwxRun(tsvText, faText) {
    const info = new Map();
    const tLines = String(tsvText || '').split('\n');
    const head = (tLines[0] || '').split('\t');
    for (let li = 1; li < tLines.length; li++) {
      const ln = tLines[li];
      if (!ln) continue;
      const cols = ln.split('\t');
      const row = {};
      for (let k = 0; k < head.length; k++) row[head[k]] = cols[k] ?? '';
      info.set(`${row.gene}|${row.side}|${row.cand}`, row);
    }
    const out = new Map();
    let hdr = null;
    for (const ln of String(faText || '').split('\n')) {
      if (!ln) continue;
      if (ln[0] === '>') {
        hdr = ln.slice(1).trim().split('|');
      } else if (hdr) {
        const [gi, side, candN, gl] = hdr;
        const idx = parseInt(gi, 10);
        if (!out.has(idx)) out.set(idx, []);
        out.get(idx).push([side, candN, parseInt(gl, 10), ln.trim(), info.get(`${gi}|${side}|${candN}`) || { stop: 'unknown' }]);
      }
    }
    return out;
  }

  function endDiffs(geneSeq, side, gl, seq, last = REDO) {
    const s = geneSeq.toUpperCase();
    const g = Math.min(gl, s.length);
    const seed = side === 'right' ? s.slice(s.length - g) : revComp(s.slice(0, g));
    const part = seq.slice(0, gl);
    if (part.length !== seed.length) return 1000000;
    const a = part.slice(Math.max(0, part.length - last));
    const b = seed.slice(Math.max(0, seed.length - last));
    let d = 0;
    for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) d++;
    return d;
  }

  function mergeAwxRuns(genes, r0Tsv, r0Fa, r300Tsv, r300Fa) {
    const plain = readAwxRun(r0Tsv, r0Fa);
    const redo = readAwxRun(r300Tsv, r300Fa);
    const allIdx = [...new Set([...plain.keys(), ...redo.keys()])].sort((a, b) => a - b);
    const out = new Map();
    const candsFastaByGene = new Map();
    const st = {
      sides_sample_end: 0,
      sides_database_end: 0,
      sides_sample_end_too_far: 0,
      dropped_too_far: 0,
      candidates: 0,
    };

    for (const i of allIdx) {
      const p = plain.get(i) || [];
      const r = redo.get(i) || [];
      const sides = [];
      for (const c of p.concat(r)) if (!sides.includes(c[0])) sides.push(c[0]);
      const cands = [];
      const seqI = genes[i][1];

      for (const side of sides) {
        const rs = [];
        for (const c of r) {
          if (c[0] !== side) continue;
          rs.push([
            c,
            endDiffs(seqI, side, c[2], c[3], REDO),
            endDiffs(seqI, side, c[2], c[3], P_NEAR),
            endDiffs(seqI, side, c[2], c[3], TIP),
          ]);
        }
        let keep = rs
          .filter(([, d, dn, dt]) => d <= MAXDIFF && dn <= MAXNEAR && dt <= MAXTIP)
          .map(([c, d, dn, dt]) => [c, d, dn, dt, 'sample']);
        if (keep.length > 0) {
          st.sides_sample_end++;
          st.dropped_too_far += rs.length - keep.length;
        } else {
          keep = p
            .filter(c => c[0] === side)
            .map(c => [
              c,
              endDiffs(seqI, side, c[2], c[3], REDO),
              endDiffs(seqI, side, c[2], c[3], P_NEAR),
              endDiffs(seqI, side, c[2], c[3], TIP),
              'database',
            ]);
          st.sides_database_end++;
          if (rs.length > 0) st.sides_sample_end_too_far++;
        }
        for (let idx = 0; idx < keep.length; idx++) {
          const [c, d, dn, dt, src] = keep[idx];
          cands.push({
            side,
            cand: idx + 1,
            gene_part: c[2],
            seq: c[3],
            stop: c[4].stop || 'unknown',
            gene_end: src,
            gene_end_diffs: d,
            run_cand: parseInt(c[1], 10),
            gene_end_diffs_near: dn,
            gene_end_diffs_tip: dt,
          });
        }
        st.candidates += keep.length;
      }

      if (cands.length > 0) {
        out.set(i, cands);
        let fa = '';
        for (const c of cands) {
          fa += `>${i}|${c.side}|${c.cand}|${c.gene_part}|0|0\n${c.seq}\n`;
        }
        candsFastaByGene.set(i, fa);
      }
    }
    return { cands: out, stats: st, candsFastaByGene };
  }

  // ── verify.py: candidate record loading & certification rules ──

  function toInt32View(u8) {
    if (!u8 || u8.byteLength === 0) return new Int32Array(0);
    if ((u8.byteOffset & 3) === 0) {
      return new Int32Array(u8.buffer, u8.byteOffset, u8.byteLength >> 2);
    }
    const copy = u8.slice();
    return new Int32Array(copy.buffer, 0, copy.byteLength >> 2);
  }

  function groupByCand(flatI32, cols) {
    const nRows = Math.floor(flatI32.length / cols);
    if (nRows === 0) {
      return { rows: new Int32Array(0), cuts: new Int32Array([0]), cols };
    }
    // Stable sort row indices by column 0 (candidate index)
    const order = new Int32Array(nRows);
    let sorted = true;
    for (let i = 0; i < nRows; i++) {
      order[i] = i;
      if (i > 0 && flatI32[i * cols] < flatI32[(i - 1) * cols]) sorted = false;
    }
    let rows = flatI32;
    if (!sorted) {
      const idxArr = Array.from(order);
      idxArr.sort((a, b) => (flatI32[a * cols] - flatI32[b * cols]) || (a - b));
      rows = new Int32Array(nRows * cols);
      for (let i = 0; i < nRows; i++) {
        const src = idxArr[i] * cols;
        const dst = i * cols;
        for (let k = 0; k < cols; k++) rows[dst + k] = flatI32[src + k];
      }
    }
    const maxCand = rows[(nRows - 1) * cols];
    const cuts = new Int32Array(maxCand + 2);
    let r = 0;
    for (let c = 0; c <= maxCand + 1; c++) {
      while (r < nRows && rows[r * cols] < c) r++;
      cuts[c] = r;
    }
    return { rows, cuts, cols };
  }

  function candForkLimits(candsFaText, idxRows) {
    const n = idxRows.length;
    const lims = new Int32Array(n).fill(BIG);
    if (!candsFaText) return lims;
    const seqs = new Map();
    let cur = null;
    let buf = [];
    for (const raw of String(candsFaText).split(/\r?\n/)) {
      if (!raw) continue;
      if (raw[0] === '>') {
        if (cur !== null) seqs.set(cur, buf.join(''));
        cur = raw.slice(1).trim();
        buf = [];
      } else {
        buf.push(raw.trim());
      }
    }
    if (cur !== null) seqs.set(cur, buf.join(''));

    const bySide = new Map();
    const arrs = new Array(n).fill(null);
    for (let ci = 0; ci < n; ci++) {
      const { name, ln } = idxRows[ci];
      const s = seqs.get(name) || '';
      if (s.length === ln) {
        const a = new Uint8Array(ln);
        for (let k = 0; k < ln; k++) a[k] = s.charCodeAt(k);
        arrs[ci] = a;
      }
      const sd = name.split('|')[1];
      if (!bySide.has(sd)) bySide.set(sd, []);
      bySide.get(sd).push(ci);
    }

    for (const cis of bySide.values()) {
      if (cis.length < 2) continue;
      for (let ia = 0; ia < cis.length; ia++) {
        const ca = cis[ia];
        const aa = arrs[ca];
        const ga = idxRows[ca].g;
        if (!aa) continue;
        for (let ib = ia + 1; ib < cis.length; ib++) {
          const cb = cis[ib];
          const ab = arrs[cb];
          if (!ab || idxRows[cb].g !== ga) continue;
          const m = Math.min(aa.length, ab.length);
          if (m <= ga + 30) continue;
          let fk = -1;
          for (let pos = ga; pos < m; pos++) {
            if (aa[pos] !== ab[pos]) { fk = pos; break; }
          }
          if (fk < 0 || fk < ga + 10) continue;
          const wEnd = Math.min(m, fk + 30);
          if (wEnd - fk >= 15) {
            let mm = 0;
            for (let pos = fk; pos < wEnd; pos++) if (aa[pos] !== ab[pos]) mm++;
            if (mm >= Math.max(8, Math.floor((wEnd - fk) / 3))) {
              if (fk < lims[ca]) lims[ca] = fk;
              if (fk < lims[cb]) lims[cb] = fk;
            }
          }
        }
      }
    }
    return lims;
  }

  function loadRecordsFromBuffers(files) {
    // files: { idxText, i32Bytes, entBytes, levBytes, tplBytes, candsFaText }
    const idxRows = [];
    for (const line of String(files.idxText || '').split('\n')) {
      if (!line) continue;
      const [name, lnStr, offStr] = line.split('\t');
      idxRows.push({
        name,
        ln: parseInt(lnStr, 10),
        off: parseInt(offStr, 10),
        g: parseInt(name.split('|')[3], 10),
      });
    }
    const i32All = toInt32View(files.i32Bytes);
    const ent = groupByCand(toInt32View(files.entBytes), 8);
    const lev = groupByCand(toInt32View(files.levBytes), 8);
    const tpl = groupByCand(toInt32View(files.tplBytes), 3);
    const fkLims = candForkLimits(files.candsFaText, idxRows);
    return { idxRows, i32All, ent, lev, tpl, fkLims };
  }

  function verifyCore(loaded, readLen, patches, inside, onlySet) {
    const { idxRows, i32All, ent, lev, tpl, fkLims } = loaded;
    const BUB = Boolean(patches);
    const rc = readLengthConstants(readLen);
    const eff = rc.eff, rl = rc.L, farb = rc.far;
    const dlj = patches ? rl : DELTA;
    const softw = Math.max(30, pyRound(SOFTW * rl / 150.0));
    const out = [];

    for (let ci = 0; ci < idxRows.length; ci++) {
      const { name, ln, off, g } = idxRows[ci];
      if (onlySet && !onlySet.has(name)) continue;
      const L1 = ln + 1;
      const baseOff = off >> 2; // byte offset -> int32 index
      const arr = (j) => i32All.subarray(baseOff + j * L1, baseOff + (j + 1) * L1);

      const aExact = arr(A_EXACT);
      const s31 = arr(A_S31);
      const s61 = arr(A_S61);
      const aEnter = arr(A_ENTER);
      const aLeave = arr(A_LEAVE);
      const aSoft = arr(A_SOFT);
      const aRagr = arr(A_RAGR);
      const aRagl = arr(A_RAGL);
      const aPath = arr(A_PATH);

      const dex = Float64Array.from(aExact);
      const ds = med41(aExact);
      const dp = med41(aPath);

      // Templates for candidate ci
      const t0 = ci + 1 < tpl.cuts.length ? tpl.cuts[ci] : 0;
      const t1 = ci + 1 < tpl.cuts.length ? tpl.cuts[ci + 1] : 0;
      const nTplAll = t1 - t0;
      const stAll = new Int32Array(nTplAll);
      const enAll = new Int32Array(nTplAll);
      const ispairAll = new Uint8Array(nTplAll);
      for (let k = 0; k < nTplAll; k++) {
        const s = tpl.rows[(t0 + k) * 3 + 1];
        const e = tpl.rows[(t0 + k) * 3 + 2];
        stAll[k] = s;
        enAll[k] = e;
        ispairAll[k] = (e - s) > rl + 2 ? 1 : 0;
      }
      if (nTplAll >= 3) {
        const ipCopy = Uint8Array.from(ispairAll);
        for (let k = 2; k < nTplAll; k++) {
          const w0 = enAll[k] - stAll[k];
          const w1 = enAll[k - 1] - stAll[k - 1];
          const w2 = enAll[k - 2] - stAll[k - 2];
          const m12 = ((stAll[k] === stAll[k - 2] && enAll[k] === enAll[k - 1])
                    || (stAll[k] === stAll[k - 1] && enAll[k] === enAll[k - 2]));
          if (m12 && w0 >= Math.max(w1, w2)) ipCopy[k] = 1;
        }
        ispairAll.set(ipCopy);
      }

      let st = stAll, en = enAll, ispair = ispairAll;
      if (nTplAll > 0) {
        // np.convolve(arr[:ln+1], np.ones(4), mode="same"): sum of arr[max(0,x-2) .. min(ln,x+1)]
        const ptsOf = (src) => {
          const hits = [];
          for (let x = 0; x <= ln; x++) {
            const c = (x >= 2 ? src[x - 2] : 0) + (x >= 1 ? src[x - 1] : 0) + src[x] + (x + 1 <= ln ? src[x + 1] : 0);
            const thr = Math.max(2.0, TFRAC * eff * ds[x]);
            if (c >= thr) hits.push(x);
          }
          return Int32Array.from(hits);
        };
        const LP = ptsOf(aLeave);
        const EP = ptsOf(aEnter);
        if (LP.length > 0 && EP.length > 0) {
          let kept = 0;
          const keepMask = new Uint8Array(nTplAll);
          for (let k = 0; k < nTplAll; k++) {
            const g0 = stAll[k] + rl;
            const g1 = enAll[k] - rl;
            const i = searchSortedLeft(LP, g0);
            const pl = LP[Math.min(i, LP.length - 1)];
            const c1 = (i < LP.length) && (pl < g1) && (g1 > g0);
            const j = searchSortedRight(EP, pl);
            const pe = EP[Math.min(j, EP.length - 1)];
            const c2 = (j < EP.length) && (pe < g1);
            if (!(c1 && c2)) { keepMask[k] = 1; kept++; }
          }
          if (kept < nTplAll) {
            st = new Int32Array(kept);
            en = new Int32Array(kept);
            ispair = new Uint8Array(kept);
            let w = 0;
            for (let k = 0; k < nTplAll; k++) {
              if (keepMask[k]) {
                st[w] = stAll[k];
                en[w] = enAll[k];
                ispair[w] = ispairAll[k];
                w++;
              }
            }
          }
        }
      }

      const sortedEndsBefore = (stArr, enArr, limit) => {
        let cnt = 0;
        for (let k = 0; k < stArr.length; k++) if (stArr[k] <= limit) cnt++;
        if (cnt === 0) return new Int32Array(0);
        const ends = new Int32Array(cnt);
        let w = 0;
        for (let k = 0; k < stArr.length; k++) if (stArr[k] <= limit) ends[w++] = enArr[k];
        ends.sort();
        return ends;
      };

      const thruSingle = (p, xPos, dl = DELTA) => {
        const ends = sortedEndsBefore(st, en, p - dl);
        return ends.length - searchSortedRight(ends, xPos);
      };
      const thruAllSingle = (p, xPos) => {
        const ends = sortedEndsBefore(stAll, enAll, p - DELTA);
        return ends.length - searchSortedRight(ends, xPos);
      };

      // ---- reads that come on (ent) ----
      const e0Idx = ci + 1 < ent.cuts.length ? ent.cuts[ci] : 0;
      const e1Idx = ci + 1 < ent.cuts.length ? ent.cuts[ci + 1] : 0;
      const minEntPos = Math.max(0, g - inside);
      const rawE = [];
      for (let r = e0Idx; r < e1Idx; r++) {
        const base = r * 8;
        if (ent.rows[base + 1] >= minEntPos) {
          rawE.push([
            ent.rows[base], ent.rows[base + 1], ent.rows[base + 2], ent.rows[base + 3],
            ent.rows[base + 4], ent.rows[base + 5], ent.rows[base + 6], ent.rows[base + 7],
            rawE.length,
          ]);
        }
      }
      rawE.sort((a, b) => (a[1] - b[1]) || (a[8] - b[8]));

      let eRows = [];
      let egl = [];
      let eamb = [];
      let ebub = new Int32Array(0);
      if (BUB) {
        const bubPos = [];
        for (const r of rawE) {
          const gl = Math.floor(r[4] / 10000);
          const rem4 = r[4] % 10000;
          const cls = Math.floor(rem4 / 1000);
          r[4] = rem4 % 1000;
          if (cls === 1) {
            bubPos.push(r[1]);
          } else {
            eRows.push(r);
            egl.push(gl);
            eamb.push(cls === 2);
          }
        }
        ebub = Int32Array.from(bubPos);
        ebub.sort();
      } else {
        for (const r of rawE) {
          egl.push(Math.floor(r[4] / 10000));
          r[4] = r[4] % 10000;
          eRows.push(r);
        }
      }

      const bshare = (posLo, posHi, n0, whereSorted) => {
        const n1 = searchSortedRight(whereSorted, posHi + 3) - searchSortedLeft(whereSorted, posLo - 3);
        return Math.min(1.0, (n0 + 1.0) / (n0 + n1 + 1.0));
      };

      const groups = [];
      for (let i = 0; i < eRows.length; ) {
        let j = i + 1;
        while (j < eRows.length && eRows[j][1] - eRows[j - 1][1] <= 3) j++;
        groups.push([i, j]);
        i = j;
      }

      let jpool = 1.0;
      let sE = 0, sN = 0;
      for (const [i, j] of groups) {
        if (j - i >= 2 && eRows[i][1] + MROOM <= ln) {
          let fwCnt = 0, emCnt = 0;
          for (let k = i; k < j; k++) {
            if (eRows[k][5] === -1 && eRows[k][6] !== -3) {
              fwCnt++;
              if (eRows[k][6] >= 0 || eRows[k][6] === -2) emCnt++;
            }
          }
          if (fwCnt < 4) {
            sN += fwCnt;
            sE += emCnt;
          }
        }
      }
      if (sN >= 8) jpool = Math.min(1.0, ucb(sE) / sN);

      const joins = [];   // [s0, nf, s1, n, r_, isopen, p0]
      const came = [];    // [p0, nf / eff]
      const cameu = [];   // [p0, fa]
      const islands = []; // [p0, u, n]
      const deep = [];

      for (const [i, j] of groups) {
        let n = j - i;
        if (n < 2) continue;
        let nf = n;
        const p0 = eRows[i][1];
        if (p0 < g - NEAR) {
          let like = 0, foreign = 0;
          for (let k = i; k < j; k++) {
            if (egl[k] === 1) like++;
            else if (egl[k] === 2) foreign++;
          }
          if (like >= 1 && like >= foreign) continue;
        }
        if (BUB) {
          let n2 = 0;
          for (let k = i; k < j; k++) if (eamb[k]) n2++;
          if (n2 > 0) {
            nf = (n - n2) + n2 * bshare(p0, eRows[j - 1][1], n - n2, ebub);
          }
          if (nf < 2) continue;
        }
        if (p0 < g - NEAR) deep.push(p0);

        const goneEe = [];
        for (let k = i; k < j; k++) {
          const ee = eRows[k][2], bb = eRows[k][3], a40 = eRows[k][4];
          if (bb - ee >= 12 && a40 >= 2) goneEe.push(ee);
        }
        let u = BIG;
        let frr = 1.0;
        if (goneEe.length > 0) {
          const q = percentile90(goneEe);
          let stay = 0, leftCnt = 0;
          for (let k = i; k < j; k++) {
            const ee = eRows[k][2], bb = eRows[k][3], a40 = eRows[k][4];
            const isGone = (bb - ee >= 12) && (a40 >= 2);
            if (isGone && ee < q + 15) leftCnt++;
            else if (bb >= q + 15) stay++;
          }
          frr = (stay + 0.5) / (leftCnt + stay + 1.0);
          u = q + 5;
        }
        let fa = ucb(nf) / eff;
        let nfar = 0;
        for (let k = i; k < j; k++) {
          if (eRows[k][1] - (eRows[k][3] - rl) >= farb) nfar++;
        }
        fa = Math.max(fa, nfar * rl / Math.max(10, rl - 40 - farb));
        if (BUB && nf < n) n = Math.max(2, pyRound(nf));

        let nfm = 0, Em = 0;
        for (let k = i; k < j; k++) {
          if (eRows[k][5] === -1 && eRows[k][6] !== -3) {
            nfm++;
            if (eRows[k][6] >= 0 || eRows[k][6] === -2) Em++;
          }
        }
        const frp = (p0 + MROOM > ln) ? 1.0 : (nfm >= 4 ? (Em + 0.5) / (nfm + 1.0) : jpool);
        const pr = Math.min(p0 + REACH, ln);
        came.push([p0, nf / eff]);
        cameu.push([p0, fa]);

        const seg = (s0, s1, f_) => {
          if (s1 <= s0) return;
          const r_ = fa * f_;
          const isopen = f_ >= 1.0 ? true : (r_ > RESOPEN * Math.max(1.0, ds[Math.min(ln, s0)]));
          joins.push([s0, nf, s1, n, r_, isopen, p0]);
        };

        if (BUB) {
          seg(p0, BIG, 1.0);
        } else if (u < pr) {
          joins.push([p0, nf, u, n, fa, true, p0]);
          islands.push([p0, u, n]);
          seg(Math.min(u, ln), pr, frr);
          seg(pr, BIG, Math.min(frr, frp));
        } else {
          seg(p0, pr, 1.0);
          seg(pr, BIG, Math.min(frr, frp));
        }
      }

      if (ln - g > 200) {
        const rmax = new Float64Array(L1);
        let curMax = 0.0;
        for (let x = 0; x <= ln; x++) {
          const v = x >= g ? ds[x] : 0.0;
          if (v > curMax) curMax = v;
          rmax[x] = curMax;
        }
        const dsg = g <= ln ? ds[g] : 0.0;
        const rmg = g <= ln ? rmax[g] : 0.0;
        const rlag = new Float64Array(L1);
        for (let x = 0; x <= ln; x++) {
          const base = x < 150 ? rmg : rmax[x - 150];
          rlag[x] = Math.max(base, dsg);
        }
        const recDiff = new Float64Array(ln + 2);
        for (const [p0, , , , fa] of joins) {
          if (p0 <= ln) {
            const pClamped = Math.max(0, p0);
            recDiff[pClamped] += fa;
            recDiff[Math.min(ln + 1, pClamped + 200)] -= fa;
          }
        }
        let recRun = 0.0;
        let lastSoft = -1e9;
        for (let xs = 0; xs <= ln; xs++) {
          recRun += recDiff[xs];
          if (xs > g + 30 && ds[xs] > SOFTK * (rlag[xs] + recRun) + SOFTADD) {
            if (xs - lastSoft < 300) continue;
            lastSoft = xs;
            const faS = ds[Math.min(ln, xs + 150)] - rlag[xs];
            if (faS > 0) {
              const pSoft = Math.max(g, xs - 20);
              joins.push([pSoft, faS * eff, BIG, -1, faS, true, pSoft]);
              came.push([pSoft, faS]);
              cameu.push([pSoft, faS]);
            }
          }
        }
      }

      // Stable sort joins by [0]
      joins.forEach((z, idx) => { z._i = idx; });
      joins.sort((a, b) => (a[0] - b[0]) || (a._i - b._i));

      const Nsum = new Float64Array(ln + 2);
      const Fsoft = new Float64Array(ln + 2);
      const pstar = new Int32Array(L1).fill(-1);
      for (const [p0, n, u, nraw, fa, isopen, anc] of joins) {
        const hi = Math.min(u, ln + 1);
        if (hi > p0) {
          if (nraw < 0) {
            Fsoft[p0] += fa;
            Fsoft[hi] -= fa;
          } else {
            const part = n * fa / (ucb(n) / eff);
            Nsum[p0] += part;
            Nsum[hi] -= part;
          }
          if (isopen) {
            for (let x = p0; x < hi; x++) {
              if (pstar[x] < 0 || pstar[x] > anc) pstar[x] = anc;
            }
          }
        }
      }

      const Fa = new Float64Array(L1);
      let nsAcc = 0.0, fsAcc = 0.0;
      for (let x = 0; x <= ln; x++) {
        nsAcc += Nsum[x];
        fsAcc += Fsoft[x];
        const Ns = Math.max(0.0, nsAcc);
        const uNs = Ns > 1e-9
          ? (Ns < 10.0 ? interpUcb95(Ns) : Ns + 1.645 * Math.sqrt(Ns) + 1.5) / eff
          : 0.0;
        Fa[x] = uNs + fsAcc;
      }

      // ---- base path checks: thin & hole ----
      const dref = new Float64Array(L1);
      if (ln >= 100) {
        for (let x = 0; x <= ln; x++) {
          const leftD = x >= 100 ? ds[x - 100] : 1e9;
          const rightD = x + 100 <= ln ? ds[x + 100] : 1e9;
          dref[x] = Math.min(leftD, rightD);
        }
      } else {
        dref.set(ds);
      }

      const evc = new Float64Array(ln + 2);
      for (let x = 0; x <= ln; x++) evc[x + 1] = evc[x] + aEnter[x] + aLeave[x];

      const rg = new Float64Array(L1);
      for (let x = 0; x <= ln; x++) rg[x] = aRagr[x] + aRagl[x];
      const pile = new Float64Array(L1);
      for (let x = 0; x <= ln; x++) {
        pile[x] = rg[x] + (x > 0 ? rg[x - 1] : 0.0) + (x < ln ? rg[x + 1] : 0.0);
      }

      // Exact 67-bp window max of pile ([x - 63 .. x + 3]) matching verify.py doubling
      let m67 = new Float64Array(L1 + 66);
      m67.set(pile, 63);
      for (const sh of [1, 2, 4, 8, 16, 32]) {
        const nxt = new Float64Array(m67.length - sh);
        for (let i = 0; i < nxt.length; i++) nxt[i] = Math.max(m67[i], m67[i + sh]);
        m67 = nxt;
      }
      const mx = new Float64Array(L1);
      for (let x = 0; x <= ln; x++) mx[x] = Math.max(m67[x], m67[x + 3]);

      const thin = new Uint8Array(L1);
      const hole = new Uint8Array(L1);
      const base = new Uint8Array(L1);
      for (let x = 0; x <= ln; x++) {
        const dr = dref[x];
        const isThin = (s61[x] < 2) && (dr >= COHD) && (dr < 1e8);
        thin[x] = isThin ? 1 : 0;
        const ev = evc[Math.min(ln + 1, x + 16)] - evc[Math.max(0, x - 75)];
        const s61f = s61[x];
        const isHole = (ucbScalarForArray(s61f) < GAP * dr)
          && (ev < GAPQ * dr)
          && (dr < 1e8)
          && (x >= g + 61)
          && (mx[x] > Math.max(3.0, s61f));
        hole[x] = isHole ? 1 : 0;
        base[x] = (s31[x] >= 2 && !isThin && !isHole) ? 1 : 0;
      }

      // ---- Rule F: flow ----
      const clow = new Float64Array(L1);
      const FaF = new Float64Array(L1);
      const own = new Float64Array(L1);
      const barF = new Float64Array(L1);
      const okF = new Uint8Array(L1);
      let curLow = 1e9, curExcMax = 0.0;
      for (let x = 0; x <= ln; x++) {
        const vLow = x >= g ? ds[x] : 1e9;
        if (vLow < curLow) curLow = vLow;
        clow[x] = curLow;
        const exc = x >= g ? (ds[x] - curLow - Fa[x] - ZR * Math.sqrt(ds[x])) : 0.0;
        if (exc > curExcMax) curExcMax = exc;
        FaF[x] = Fa[x] + curExcMax;
        own[x] = Math.min(ds[x] - FaF[x], curLow);
        barF[x] = Math.max(3.0, Z * Math.sqrt(ds[x] + (FQ * FaF[x]) * (FQ * FaF[x])));
        okF[x] = (own[x] >= barF[x] && base[x]) ? 1 : 0;
      }

      // ---- Rules J and G ----
      const tau = new Int32Array(L1);
      const pstarGroups = new Map();
      for (let x = 0; x <= ln; x++) {
        const p = pstar[x];
        if (p >= 0) {
          if (!pstarGroups.has(p)) pstarGroups.set(p, []);
          pstarGroups.get(p).push(x);
        }
      }
      for (const [p, xs] of pstarGroups.entries()) {
        const ends = sortedEndsBefore(st, en, p - dlj);
        for (const x of xs) tau[x] = ends.length - searchSortedRight(ends, x);
      }

      let minGin = Infinity;
      if (GINSIDE) {
        for (const [p0_] of came) if (p0_ <= g - 10 && p0_ < minGin) minGin = p0_;
      }
      const hasGin = minGin < Infinity;
      const gStart = hasGin
        ? Math.min(g - 10 + DELTA, minGin + DELTA - Math.max(dlj, GMARGIN))
        : (g - 10 + DELTA);
      const tgEnds = sortedEndsBefore(st, en, gStart - DELTA);
      const tg = new Int32Array(L1);
      for (let x = 0; x <= ln; x++) tg[x] = tgEnds.length - searchSortedRight(tgEnds, x);

      // ---- Rule B: budget ----
      const l0Idx = ci + 1 < lev.cuts.length ? lev.cuts[ci] : 0;
      const l1Idx = ci + 1 < lev.cuts.length ? lev.cuts[ci + 1] : 0;
      let lvRows = [];
      for (let r = l0Idx; r < l1Idx; r++) {
        const b = r * 8;
        if (lev.rows[b + 3] >= g - 20 && lev.rows[b + 1] === lev.rows[b + 2]) {
          lvRows.push([
            lev.rows[b], lev.rows[b + 1], lev.rows[b + 2], lev.rows[b + 3],
            lev.rows[b + 4], lev.rows[b + 5], lev.rows[b + 6], lev.rows[b + 7],
            lvRows.length,
          ]);
        }
      }
      let lbub = new Int32Array(0);
      if (BUB) {
        const lbPos = [];
        const kept = [];
        for (const r of lvRows) {
          const lcls = Math.floor(r[4] / 1000);
          if (lcls === 1) lbPos.push(r[3]);
          else kept.push(r);
        }
        lbub = Int32Array.from(lbPos);
        lbub.sort();
        lvRows = kept;
      }
      if (AFTERG) {
        lvRows = lvRows.filter(r => r[3] > g);
      }

      const bcaps = [];
      let Rshare = () => 0.0;
      let tratio = 1.0;
      if (st.length > 0) {
        const Lt = new Float64Array(st.length);
        for (let k = 0; k < st.length; k++) Lt[k] = en[k] - st[k];
        Lt.sort();
        const cs = new Float64Array(Lt.length + 1);
        for (let k = 0; k < Lt.length; k++) cs[k + 1] = cs[k] + Lt[k];
        const tot = cs[Lt.length];
        Rshare = (d) => {
          const k = searchSortedRight(Lt, d);
          return ((tot - cs[k]) - d * (Lt.length - k)) / Math.max(tot, 1.0);
        };
        const xg = Math.min(ln, g + 50);
        let covXg = 0;
        for (let k = 0; k < st.length; k++) if (st[k] <= xg && en[k] > xg) covXg++;
        tratio = ds[xg] / Math.max(1.0, covXg);
      }

      const Lc = new Float64Array(ln + 2);
      const scale = new Float64Array(ln + 2).fill(1.0);
      if (lvRows.length > 0) {
        const keep = new Uint8Array(lvRows.length).fill(1);
        for (const [p0, u, nraw] of islands) {
          const q = u - 5;
          const m = q - p0;
          if (m < 40 || m > rc.stretch_max) continue;
          let kCnt = 0;
          for (let idx = 0; idx < lvRows.length; idx++) {
            if (lvRows[idx][1] >= p0 - 2 && Math.abs(lvRows[idx][3] - q) <= 8) kCnt++;
          }
          if (kCnt > 0 && kCnt <= 1.5 * nraw * Math.max(0, m - 40) / rc.show + 3) {
            for (let idx = 0; idx < lvRows.length; idx++) {
              if (lvRows[idx][1] >= p0 - 2 && Math.abs(lvRows[idx][3] - q) <= 8) keep[idx] = 0;
            }
            const Sb = thruSingle(p0, Math.min(ln, q + 6));
            const d_ = (q + 6) - (p0 - DELTA);
            bcaps.push([Math.min(ln, q), lcb(Sb) / Math.max(Rshare(d_), 0.02) * tratio]);
            const lo_ = Math.max(0, q - 8), hi_ = Math.min(ln + 1, q + 9);
            const scVal = rc.show / Math.max(20.0, rc.tail - m);
            for (let x = lo_; x < hi_; x++) if (scVal > scale[x]) scale[x] = scVal;
          }
        }
        lvRows = lvRows.filter((_, idx) => keep[idx]);
      }

      const spansList = [];
      for (let k = 0; k < stAll.length; k++) {
        const sp = enAll[k] - stAll[k];
        if (sp > rl + 10) spansList.push(sp);
      }
      const spSorted = Float64Array.from(spansList);
      spSorted.sort();
      const wlaid = (p) => spSorted.length === 0 ? 1.0 : Math.max(0.05, searchSortedRight(spSorted, p) / spSorted.length);

      lvRows.forEach((r, idx) => { r._i = idx; });
      lvRows.sort((a, b) => (a[3] - b[3]) || (a._i - b._i));

      const softv = (SOFTW > 0 && !BUB) ? Float64Array.from(aSoft) : null;
      let softbg = 0.0;
      if (softv && ln - g >= 400) {
        const nWin = Math.floor((ln - g) / 200);
        const ratios = new Float64Array(nWin);
        for (let kw = 0; kw < nWin; kw++) {
          let sSum = 0.0, dSum = 0.0;
          const a0 = g + 200 * kw, a1 = g + 200 * (kw + 1);
          for (let x = a0; x < a1; x++) { sSum += softv[x]; dSum += dp[x]; }
          ratios[kw] = sSum / Math.max(1.0, dSum);
        }
        softbg = medianArray(ratios);
      }

      const clusters = [];
      let Mown = 0.0, Uprev = 0.0, cumnl = 0.0;
      for (let i = 0; i < lvRows.length; ) {
        let j = i + 1;
        while (j < lvRows.length && lvRows[j][3] - lvRows[j - 1][3] <= 3) j++;
        let nl = j - i;
        if (BUB) {
          let n2 = 0;
          for (let k = i; k < j; k++) if (Math.floor(lvRows[k][4] / 1000) === 2) n2++;
          if (n2 > 0) {
            nl = (j - i - n2) + n2 * bshare(lvRows[i][3], lvRows[j - 1][3], j - i - n2, lbub);
          }
        }
        if (nl >= LMIN) {
          const q = Math.min(ln, lvRows[i][3]);
          let frac = null;
          const ps = pstar[q];
          if (ps >= 0 && q - ps <= REACH && q + 6 <= ln) {
            let lam = 0;
            for (let k = i; k < j; k++) {
              if (lvRows[k][5] === -1 && lvRows[k][6] >= 0 && lvRows[k][6] < ps - DELTA) lam++;
            }
            const tq = thruSingle(ps, q + 5, dlj);
            if (tq + lam >= ATTMIN && lam <= Math.max(1.0, LAMFRAC * tq)) {
              frac = ucb(lam) / (ucb(lam) + tq);
            }
          }
          let Rm = 0, Xm = 0;
          for (let k = i; k < j; k++) {
            if (lvRows[k][5] === -1 && lvRows[k][6] !== -3) {
              Rm++;
              if (lvRows[k][6] >= 0 || lvRows[k][6] === -2) Xm++;
            }
          }
          const own_ = Rm === 0 ? nl : Math.min(nl, nl * Xm / (Rm * wlaid(q) * RHO));
          Mown += own_;
          cumnl += nl;
          const Unew = Math.min(cumnl, ucbf(Mown));
          let chg = Math.max(0.0, Unew - Uprev) / eff * scale[q];
          if (nl > 0) {
            let nfar = 0;
            for (let k = i; k < j; k++) {
              if (lvRows[k][1] + rl - lvRows[k][3] >= farb) nfar++;
            }
            chg *= Math.max(1.0, (lcb(nfar) * rl / Math.max(10, rl - 40 - farb)) / (nl / eff));
          }
          if (softv && nl > 0 && Fa[q] >= SOFTF * Math.max(0.0, ds[g] - Fa[g])) {
            const lo_ = Math.max(g, lvRows[i][3] - softw);
            const hi_ = Math.min(ln, lvRows[j - 1][3] + 10);
            if (hi_ >= lo_) {
              let dpSum = 0.0, tot_ = 0.0;
              for (let x = lo_; x <= hi_; x++) { dpSum += dp[x]; tot_ += softv[x]; }
              const bg_ = softbg * dpSum;
              const use_ = Math.max(0.0, tot_ - 1.5 * bg_ - 2.0 * Math.sqrt(bg_));
              if (tot_ > 0 && use_ > 0) {
                const mul = 1.0 - use_ / tot_;
                for (let x = lo_; x <= hi_; x++) softv[x] *= mul;
                chg *= 1.0 + use_ / nl;
              }
            }
          }
          Uprev = Math.max(Uprev, Unew);
          clusters.push([q, chg, frac, ps]);
        }
        i = j;
      }

      let c0 = Math.max(0.0, ds[g] - Fa[g]);
      if (hasGin) c0 = Math.max(c0, 0.75 * tg[g]);

      const cap = new Float64Array(L1);
      for (let x = 0; x <= ln; x++) cap[x] = x > g ? ds[x] : 1e9;
      cap[g] = c0;
      for (const [q_, v_] of bcaps) cap[q_] = Math.min(cap[q_], v_);

      for (let ci2 = 0; ci2 < clusters.length; ci2++) {
        let [q, chg, frac, ps_] = clusters[ci2];
        if (frac !== null) {
          let lAcc = 0.0, minCapL = Infinity;
          const targetIdx = Math.max(g, q - 1);
          for (let x = 0; x <= targetIdx; x++) {
            lAcc += Lc[x];
            if (cap[x] + lAcc < minCapL) minCapL = cap[x] + lAcc;
          }
          const Oq = minCapL - lAcc;
          let older = 0.0;
          for (const [p0, n, u, nraw, fa, , anc] of joins) {
            if (p0 <= q && q < Math.min(u, ln + 1) && anc < ps_ - DELTA) {
              const v = nraw < 0 ? (fa * eff) : (nraw / eff) * Math.min(1.0, fa / (ucb(n) / eff));
              if (v > older) older = v;
            }
          }
          if (!(older >= SDET * Math.max(Oq, 1e-9))) {
            chg = Math.min(chg, Math.max(0.0, frac * Oq));
          }
        }
        Lc[q] += chg;
      }

      const Lseen = new Float64Array(L1);
      let lcAcc = 0.0;
      for (let x = 0; x <= ln; x++) { lcAcc += Lc[x]; Lseen[x] = lcAcc; }
      const Lcum = Float64Array.from(Lseen);

      const nb_ = Math.floor(Math.max(0, ln - g) / UBLOCK) + 1;
      const beforeB = new Float64Array(nb_);
      const cumSb2 = new Float64Array(nb_ + 1);
      for (let b_ = 0; b_ < nb_; b_++) {
        const bstart = b_ === 0 ? 0 : (g + b_ * UBLOCK);
        const bend = Math.min(ln, g + (b_ + 1) * UBLOCK - 1);
        beforeB[b_] = bstart > 0 ? Lseen[Math.max(bstart - 1, 0)] : 0.0;
        const sb = Lseen[bend] - beforeB[b_];
        cumSb2[b_ + 1] = cumSb2[b_] + sb * sb;
      }
      const Uq = new Float64Array(L1);
      for (let x = 0; x <= ln; x++) {
        const bid = Math.floor(Math.max(0, x - g) / UBLOCK);
        const d = Lseen[x] - beforeB[bid];
        Uq[x] = cumSb2[bid] + d * d;
      }

      let Jc = null;
      if (BUB) {
        const jc = new Float64Array(ln + 2);
        for (const [p0_, fa_] of came) {
          if (p0_ > g) jc[Math.min(ln + 1, p0_)] += fa_;
        }
        Jc = new Float64Array(L1);
        const scaleCons = Math.min(1.0, ds[g] / Math.max(1.0, dp[g]));
        let jcRun = 0.0, maxLcum = 0.0;
        for (let x = 0; x <= ln; x++) {
          jcRun += jc[x];
          Jc[x] = jcRun + (FaF[x] - Fa[x]);
          const lcons = x > g
            ? (dp[g] + Jc[x] - dp[x] - ZC * Math.sqrt(Math.max(dp[x], 1.0) + Jc[x] / eff)) * scaleCons
            : 0.0;
          const m = Math.max(Lcum[x], lcons);
          if (m > maxLcum) maxLcum = m;
          Lcum[x] = maxLcum;
        }
      }

      const Oall = new Float64Array(L1);
      let minCapLcum = Infinity;
      for (let x = 0; x <= ln; x++) {
        if (cap[x] + Lcum[x] < minCapLcum) minCapLcum = cap[x] + Lcum[x];
        Oall[x] = minCapLcum - Lcum[x];
      }

      const okB = new Uint8Array(L1);
      const bFloor = Math.max(BMIN, ZB * Math.sqrt(c0));
      for (let x = 0; x <= ln; x++) {
        const Ox = BUB ? (Oall[x] - UPOW * UNEV * (Fa[g] + Jc[x])) : Oall[x];
        if (Ox >= bFloor && base[x] && x >= g) {
          const lcPos = Math.max(Lcum[x], 0.0);
          const extra = Math.max(0.0, lcPos - Lseen[x]);
          const barB = BSIG * Math.sqrt(lcPos / eff + UNEV * UNEV * (Uq[x] + extra * extra));
          if (Ox >= barB && (!BUB || FaF[x] <= KAPPA * Math.max(Ox, 0.0))) {
            okB[x] = 1;
          }
        }
      }

      // ---- path break check ----
      let broken = ln + 1;
      if (st.length > 0) {
        const Lt = new Float64Array(stAll.length);
        for (let k = 0; k < stAll.length; k++) Lt[k] = enAll[k] - stAll[k];
        Lt.sort();
        const csum = new Float64Array(Lt.length + 1);
        for (let k = 0; k < Lt.length; k++) csum[k + 1] = csum[k] + Lt[k];
        const tot = csum[Lt.length];
        const R = (d) => {
          const k = searchSortedRight(Lt, d);
          return ((tot - csum[k]) - d * (Lt.length - k)) / Math.max(tot, 1.0);
        };
        const r20 = Math.max(R(20), 1e-9);
        for (const [p0, , u] of joins) {
          if (p0 < g || (u < BIG && u !== Math.min(p0 + REACH, ln + 1)) || p0 + 45 > ln || p0 >= broken) continue;
          const T0 = thruAllSingle(p0, p0 + 5);
          if (T0 < BT0) continue;
          let dstar = -1;
          for (let d = 40; d < 420; d += 20) {
            if (p0 + d <= ln && (T0 * R(d + 20) / r20) >= BEXP) dstar = d;
          }
          if (dstar < 0) continue;
          if (thruAllSingle(p0, p0 + dstar) <= 1) {
            const ends = sortedEndsBefore(stAll, enAll, p0 - DELTA);
            const hiX = Math.min(ln, p0 + dstar);
            let firstBad = p0 + dstar;
            for (let xx = p0; xx <= hiX; xx++) {
              if (ends.length - searchSortedRight(ends, xx) < 2) { firstBad = xx; break; }
            }
            if (firstBad < broken) broken = firstBad;
          }
        }
      }

      const okG = new Uint8Array(L1);
      for (let x = 0; x <= ln; x++) okG[x] = (tg[x] >= 2 && base[x]) ? 1 : 0;

      let geneInEv = 0;
      if (g >= 220) {
        const a0 = Math.max(0, g - 260), a1 = Math.max(0, g - 5);
        for (let x = a0; x < a1; x++) geneInEv += aEnter[x] + aRagl[x];
      }
      if (ULEV && g >= 220 && geneInEv >= 1 && ds[Math.min(ln, g)] <= 12.0 && !hasGin) {
        if (thruSingle(Math.max(0, g - 175) + DELTA, Math.min(ln, g + 15)) < 1) {
          okG.fill(0);
        }
      }

      const okJ = new Uint8Array(L1);
      for (let x = 0; x <= ln; x++) okJ[x] = (pstar[x] >= 0 && tau[x] >= TJ && base[x]) ? 1 : 0;

      if (FCAP) {
        const jcu = new Float64Array(ln + 2);
        for (const [p0_, fa_] of cameu) {
          if (p0_ > g) jcu[Math.min(ln + 1, p0_)] += fa_;
        }
        const baseCap0 = Math.max(c0, dp[g] - Fa[g]);
        let jcuRun = 0.0;
        for (let x = 0; x <= ln; x++) {
          jcuRun += jcu[x];
          let capFx = baseCap0 + Math.max(0.0, Fa[g] + jcuRun - Fa[x]) - Lcum[x];
          if (BUB && FCAPU) {
            const lcPos = Math.max(Lcum[x], 0.0);
            const extra = Math.max(0.0, lcPos - Lseen[x]);
            capFx -= Z * UNEV * Math.sqrt(Uq[x] + extra * extra);
          }
          if (okF[x] && Math.min(own[x], capFx) < barF[x]) okF[x] = 0;
        }
      }

      // ---- Rule U: unbranched zero-join mate-bridged path ----
      const okU = new Uint8Array(L1);
      if (ULEV && ln > g) {
        const gMed = g > 0 ? medianSlice(dex, Math.max(0, g - 200), g) : 0.0;
        const fMed = (joins.length === 0 && ln > g + 80) ? medianSlice(dex, g, Math.min(L1, g + 500)) : 0.0;
        const d0U = Math.max(ds[g], gMed, Math.min(fMed, 2.0 * Math.max(ds[g], gMed, 1.5)), 2.0);
        if (d0U <= UMAXD && tg[Math.min(ln, g + 15)] >= U_TG_MIN) {
          let firstEnt = ln + 1;
          if (eRows.length > 0) {
            const eu = [];
            for (let k = 0; k < eRows.length; k++) {
              if (eRows[k][1] < g - NEAR && egl[k] === 1) continue;
              if (BUB && eamb[k] && searchSortedRight(ebub, eRows[k][1] + 3) > searchSortedLeft(ebub, eRows[k][1] - 3)) continue;
              eu.push(eRows[k]);
            }
            if (eu.length > 0) {
              if (!U_CONCORDANT_1EV) {
                firstEnt = eu[0][1];
              } else {
                for (let ei = 0; ei < eu.length; ) {
                  let ej = ei + 1;
                  while (ej < eu.length && eu[ej][1] - eu[ej - 1][1] <= 3) ej++;
                  if (ej - ei >= 2) { firstEnt = eu[ei][1]; break; }
                  const mtE = eu[ei][5], mAE = eu[ei][6], a40E = eu[ei][4] % 1000;
                  if (!(mtE === -1 && (mAE >= 0 || mAE === -2) && a40E <= 4)) { firstEnt = eu[ei][1]; break; }
                  ei = ej;
                }
              }
            }
          }

          let firstLev = ln + 1;
          if (lvRows.length > 0) {
            const lvu = [];
            for (let k = 0; k < lvRows.length; k++) {
              if (BUB && Math.floor(lvRows[k][4] / 1000) === 2
                  && searchSortedRight(lbub, lvRows[k][3] + 3) > searchSortedLeft(lbub, lvRows[k][3] - 3)) {
                continue;
              }
              lvu.push(lvRows[k]);
            }
            if (lvu.length > 0) {
              if (!U_CONCORDANT_1EV) {
                firstLev = lvu[0][3];
              } else {
                for (let li = 0; li < lvu.length; ) {
                  let lj = li + 1;
                  while (lj < lvu.length && lvu[lj][3] - lvu[lj - 1][3] <= 3) lj++;
                  if (lj - li >= 2) { firstLev = lvu[li][3]; break; }
                  const mtL = lvu[li][5], mAL = lvu[li][6], crL = lvu[li][4] % 1000;
                  if (!(mtL === -1 && (mAL >= 0 || mAL === -2) && crL <= 4)) { firstLev = lvu[li][3]; break; }
                  li = lj;
                }
              }
            }
          }

          const pspan = new Int32Array(L1);
          const pspanDeep = new Int32Array(L1);
          let nPairs = 0;
          for (let k = 0; k < st.length; k++) if (ispair[k]) nPairs++;
          if (nPairs > 0) {
            const spans = new Float64Array(nPairs);
            const pst = new Int32Array(nPairs);
            const pen = new Int32Array(nPairs);
            let w = 0;
            for (let k = 0; k < st.length; k++) {
              if (ispair[k]) {
                pst[w] = st[k];
                pen[w] = en[k];
                spans[w] = en[k] - st[k];
                w++;
              }
            }
            const medSp = medianArray(spans);
            const wUp = Math.min(145, Math.max(UMARG, Math.trunc(medSp - 135)));
            const pdiff = new Int32Array(ln + 2);
            const pdiffD = new Int32Array(ln + 2);
            for (let k = 0; k < nPairs; k++) {
              if (pen[k] - pst[k] < 2 * UMARG) continue;
              const pa = pst[k] <= 0 ? 0 : pst[k] + UMARG;
              const pb = pen[k] >= ln ? ln + 1 : pen[k] - UMARG + 1;
              if (pb > pa) {
                pdiff[Math.min(ln + 1, pa)]++;
                pdiff[Math.min(ln + 1, pb)]--;
              }
              const paD = pst[k] <= 0 ? 0 : pst[k] + wUp;
              const pbD = pen[k] >= ln ? ln + 1 : pen[k] - 25 + 1;
              if (pbD > paD) {
                pdiffD[Math.min(ln + 1, paD)]++;
                pdiffD[Math.min(ln + 1, pbD)]--;
              }
            }
            let acc = 0, accD = 0;
            for (let x = 0; x <= ln; x++) {
              acc += pdiff[x]; pspan[x] = acc;
              accD += pdiffD[x]; pspanDeep[x] = accD;
            }
          }

          if (g >= 220 && geneInEv >= 1) {
            if (thruSingle(Math.max(0, g - 175) + DELTA, Math.min(ln, g + 15)) < 1) firstEnt = g;
          }
          if (U_TG_MIN < 2 && tg[Math.min(ln, g + 15)] < 2 && pspan[g] < 1) firstEnt = g;

          const csDex = new Float64Array(ln + 2);
          const csEv = new Int32Array(ln + 2);
          for (let x = 0; x <= ln; x++) {
            csDex[x + 1] = csDex[x] + dex[x];
            csEv[x + 1] = csEv[x] + aRagr[x] + aRagl[x] + aEnter[x] + aLeave[x];
          }
          const ceil1 = 1.65 * d0U + 2.3 * Math.sqrt(d0U) + 1.8;
          const ceil2 = 1.50 * d0U + 2.0 * Math.sqrt(d0U) + 1.5;
          const forkX = fkLims[ci];
          const dpFloor = Math.max(1.0, dp[g] - 3.0 * Math.sqrt(Math.max(dp[g], 1.0)) - 1.5);
          const uCarry = new Uint8Array(L1);
          let rmaxU = 0.0, rmax200U = 0.0;
          for (let x = 0; x <= ln; x++) {
            if (x >= g && ds[x] > rmaxU) rmaxU = ds[x];
            const wHi = Math.min(ln + 1, x + 100), wLo = Math.max(0, x - 100);
            const d200 = (csDex[wHi] - csDex[wLo]) / Math.max(1.0, wHi - wLo);
            if (x >= g && d200 > rmax200U) rmax200U = d200;

            const covOk = BUB ? (aPath[x] >= 1) : (aExact[x] >= 1);
            const ragOk = BUB ? (pile[x] < 3) : (pile[x] < 2);
            const floorOk = BUB ? (dp[x] >= dpFloor) : true;
            const nearEv = (csEv[Math.min(ln + 1, x + 76)] - csEv[Math.max(0, x - 75)]) >= 2;
            const evBridgeOk = (!nearEv) || (pspanDeep[x] >= 1) || (tg[x] >= 2);
            const carry = (x >= g && x < firstEnt && x < firstLev && x < forkX
              && FaF[x] <= 0.0 && Lseen[x] <= 0.0
              && covOk && !thin[x] && !hole[x] && ragOk
              && rmaxU <= ceil1 && rmax200U <= ceil2 && floorOk && evBridgeOk
              && (pspan[x] >= 1 || tg[x] >= 2)) ? 1 : 0;
            uCarry[x] = carry;
            okU[x] = (carry && (pspan[x] >= UMIN_PSPAN || tg[x] >= 2)) ? 1 : 0;
          }

          if (UNECK > 0 && okU[g]) {
            let vu = ln - g;
            for (let k = g; k <= ln; k++) { if (!okU[k]) { vu = k - g; break; } }
            while (vu < ln - g) {
              const a_ = g + vu;
              if (!uCarry[a_]) break;
              const limU = Math.min(ln, a_ + UNECK);
              let endU = limU + 1;
              for (let k = a_; k <= limU; k++) { if (!uCarry[k]) { endU = k; break; } }
              let foundU = -1;
              for (let b_ = a_ + 1; b_ < endU; b_++) {
                const sustE = Math.min(ln + 1, b_ + USUST);
                if (okU[b_] && (sustE - b_ >= Math.min(USUST, Math.max(40, ln + 1 - b_)))) {
                  let allOk = true;
                  for (let k = b_; k < sustE; k++) { if (!okU[k]) { allOk = false; break; } }
                  if (allOk) { foundU = b_; break; }
                }
              }
              if (foundU < 0) break;
              for (let k = a_; k < foundU; k++) okU[k] = 1;
              let nextBad = ln + 1;
              for (let k = foundU; k <= ln; k++) { if (!okU[k]) { nextBad = k; break; } }
              vu = nextBad <= ln ? (nextBad - g) : (ln - g);
            }
          }
        }
      }

      const ok = new Uint8Array(L1);
      for (let x = 0; x <= ln; x++) {
        ok[x] = ((okF[x] || okG[x] || okJ[x] || okB[x] || okU[x]) && (broken > ln || x < broken)) ? 1 : 0;
      }
      let V = ln - g;
      for (let x = g; x <= ln; x++) {
        if (!ok[x]) { V = Math.min(x - g, ln - g); break; }
      }

      // ---- Bridging ----
      let nbridge = 0;
      if (BRIDGE && V < ln - g) {
        const okd = new Uint8Array(L1);
        const bb_ = new Uint8Array(L1);
        for (let x = 0; x <= ln; x++) {
          const brOk = broken > ln || x < broken;
          okd[x] = ((okF[x] || okG[x] || okB[x] || okU[x]) && brOk) ? 1 : 0;
          bb_[x] = (base[x] && brOk) ? 1 : 0;
        }
        while (V < ln - g) {
          const a_ = g + V;
          const lim = Math.min(ln, a_ + BRIDGE);
          let endb = lim + 1;
          for (let x = a_; x <= lim; x++) { if (!bb_[x]) { endb = x; break; } }
          let found = -1;
          for (let b_ = a_ + 1; b_ < endb; b_++) {
            if (okd[b_] && b_ + SUSTAIN <= ln + 1) {
              let allOk = true;
              for (let k = b_; k < b_ + SUSTAIN; k++) {
                if (!okd[k] || !bb_[k]) { allOk = false; break; }
              }
              if (allOk) { found = b_; break; }
            }
          }
          if (found < 0) break;
          const w0_ = Math.max(g, a_ - 26);
          if (Lcum[Math.min(ln, found)] - Lcum[w0_] > BRQ * Math.max(0.0, own[w0_])) break;
          let nextBad = ln + 1;
          for (let x = found; x <= ln; x++) { if (!ok[x]) { nextBad = x; break; } }
          V = Math.min(nextBad - g, ln - g);
          nbridge++;
        }
      }

      let why;
      if (V >= ln - g) {
        why = 'end_of_candidate';
      } else {
        const xv = g + V;
        if (hole[xv]) why = 'reads_do_not_cross';
        else if (s31[xv] < 2 || thin[xv]) why = 'too_few_reads';
        else if (broken <= xv) why = 'pairs_do_not_cross';
        else if (pstar[xv] >= 0) why = 'another_locus_on_the_path';
        else why = 'own_reads_spent';
      }

      const gDep = g > 0 ? pyRoundDec(medianSlice(dex, Math.max(0, g - 200), g), 1) : 0.0;
      const dBins = [];
      if (ln > g) {
        for (let pos = g; pos < ln; pos += DEPTH_BIN) {
          dBins.push(pyRoundDec(medianSlice(dex, pos, Math.min(L1, pos + DEPTH_BIN)), 1));
        }
      }
      let openJoins = 0;
      for (const [, , u, , , isopen] of joins) if (u >= BIG && isopen) openJoins++;
      const minDeep = deep.length > 0 ? Math.min(...deep) : 0;

      out.push({
        name,
        flank_len: ln - g,
        verified: V,
        joins: joins.length,
        open_joins: openJoins,
        depth: ln > g ? medianSlice(dex, g, Math.min(L1, g + 200)) : 0.0,
        gene_depth: gDep,
        depth_bins: dBins,
        stop: why,
        verified_end: V,
        stop_end: why,
        shared_end: deep.length > 0 ? (g - minDeep) : 0,
        bridged: nbridge,
      });
    }
    return out;
  }

  function verifyGeneFromBuffers(files, readLen = 150, patches = false) {
    const loaded = loadRecordsFromBuffers(files);
    const out = verifyCore(loaded, readLen, patches, INSIDE, null);
    const again = new Set();
    for (const r of out) if (r.shared_end) again.add(r.name);
    if (again.size > 0) {
      const endMap = new Map();
      for (const r of verifyCore(loaded, readLen, patches, NEAR, again)) endMap.set(r.name, r);
      for (const r of out) {
        const e_ = endMap.get(r.name);
        if (e_ && e_.verified > r.verified) {
          r.verified_end = e_.verified;
          r.stop_end = e_.stop;
        }
      }
    }
    return out;
  }

  function mergeMeasures(strictRes, tolRes) {
    const byName = new Map();
    for (const r of strictRes) {
      r.measure = 'strict';
      byName.set(r.name, r);
    }
    for (const r of tolRes) {
      r.measure = 'tolerant';
      const old = byName.get(r.name);
      if (!old) {
        byName.set(r.name, r);
      } else {
        const be = r.verified_end > old.verified_end ? r : old;
        const endVer = be.verified_end;
        const endStop = be.stop_end;
        const maxShared = Math.max(old.shared_end, r.shared_end);
        if (r.verified > old.verified) {
          r.depth = old.depth;
          r.gene_depth = old.gene_depth;
          r.depth_bins = old.depth_bins;
          byName.set(r.name, r);
        }
        const kept = byName.get(r.name);
        kept.verified_end = endVer;
        kept.stop_end = endStop;
        kept.shared_end = maxShared;
      }
    }
    return byName;
  }

  // ── cli.py: co-localized gene detection (`other_genes`) ──

  function parseOtherGenes(geneAnchorsTsv, candAnchorsTsv, names, candsByGene) {
    const idxByName = new Map();
    names.forEach((n, i) => idxByName.set(n, i));
    const where = new Map(); // hash -> [[geneIdx, st]]
    const total = new Map(); // geneIdx -> count

    for (const line of String(geneAnchorsTsv || '').split('\n')) {
      if (!line) continue;
      const [g, , h, st] = line.split('\t');
      const gi = idxByName.get(g);
      if (gi === undefined) continue;
      if (!where.has(h)) where.set(h, []);
      where.get(h).push([gi, parseInt(st, 10)]);
      total.set(gi, (total.get(gi) || 0) + 1);
    }

    const part = new Map();
    for (const [i, cs] of candsByGene.entries()) {
      for (const c of cs) part.set(`${i}|${c.side}|${c.cand}`, c.gene_part);
    }

    const hits = new Map(); // "i|side|cand" -> Map(g -> [[pos, same]])
    for (const line of String(candAnchorsTsv || '').split('\n')) {
      if (!line) continue;
      const [cname, posStr, h, stStr] = line.split('\t');
      const gHits = where.get(h);
      if (!gHits) continue;
      const [iStr, side, nStr] = cname.split('|');
      const ci = parseInt(iStr, 10);
      const key = `${ci}|${side}|${parseInt(nStr, 10)}`;
      const gp = part.get(key) || 0;
      const pos = Math.max(0, parseInt(posStr, 10) - gp);
      const st = parseInt(stStr, 10);
      for (const [g, gst] of gHits) {
        if (g !== ci) {
          const same = (st === gst) === (side === 'right');
          if (!hits.has(key)) hits.set(key, new Map());
          const per = hits.get(key);
          if (!per.has(g)) per.set(g, []);
          per.get(g).push([pos, same]);
        }
      }
    }

    const res = new Map();
    for (const [key, per] of hits.entries()) {
      const found = [];
      for (const [g, v] of per.entries()) {
        const totG = total.get(g) || 0;
        if (v.length >= 3 && v.length >= 0.2 * totG) {
          let minB = Infinity, maxB = -Infinity, sameCnt = 0;
          for (const [b, s] of v) {
            if (b < minB) minB = b;
            if (b > maxB) maxB = b;
            if (s) sameCnt++;
          }
          found.push({
            gene: names[g],
            from_bp: minB,
            to_bp: maxB,
            anchors: v.length,
            of: totG,
            strand: (2 * sameCnt >= v.length) ? '+' : '-',
          });
        }
      }
      if (found.length > 0) {
        found.sort((a, b) => a.from_bp - b.from_bp);
        res.set(key, found);
      }
    }
    return res;
  }

  // ── pair.py: single-sample certified two-sided pairing ──

  function pairZ(u, v, unev = PAIR_UNEV) {
    const u1 = Math.max(Number(u), 1.0);
    const v1 = Math.max(Number(v), 1.0);
    const sigLn = Math.sqrt(1.0 / Math.max(u1, 2.0) + 1.0 / Math.max(v1, 2.0) + unev * unev);
    return Math.abs(Math.log((u1 + 0.5) / (v1 + 0.5))) / sigLn;
  }

  function proxSeq(flank, side, W) {
    if (flank.length <= W) return flank;
    return side === 'left' ? flank.slice(flank.length - W) : flank.slice(0, W);
  }

  function outwardSeq(flank, side, W) {
    const p = proxSeq(flank, side, W);
    return side === 'right' ? p : reverseStr(p);
  }

  function seqSimFast(a, b) {
    const L = Math.min(a.length, b.length);
    if (L === 0) return 1.0;
    let same = 0;
    for (let i = 0; i < L; i++) if (a.charCodeAt(i) === b.charCodeAt(i)) same++;
    const direct = same / L;
    if (direct >= 0.97 || L < 40) return direct;
    let best = direct;
    for (const sh of [-12, -8, -4, -2, -1, 1, 2, 4, 8, 12]) {
      if (sh > 0 && L - sh > 20) {
        let m = 0;
        for (let i = 0; i < L - sh; i++) if (a.charCodeAt(i) === b.charCodeAt(i + sh)) m++;
        if (m / (L - sh) > best) best = m / (L - sh);
      } else if (sh < 0 && L + sh > 20) {
        const s = -sh;
        let m = 0;
        for (let i = 0; i < L - s; i++) if (a.charCodeAt(i + s) === b.charCodeAt(i)) m++;
        if (m / (L - s) > best) best = m / (L - s);
      }
    }
    return best;
  }

  function divergenceBp(outA, outB) {
    const L = Math.min(outA.length, outB.length);
    if (L === 0) return 0;
    const diffs = new Uint8Array(L);
    let sumDiff = 0;
    for (let i = 0; i < L; i++) {
      if (outA.charCodeAt(i) !== outB.charCodeAt(i)) { diffs[i] = 1; sumDiff++; }
    }
    if (L < 15) {
      if (sumDiff >= 4) {
        for (let i = 0; i < L; i++) if (diffs[i]) return i;
      }
      return L;
    }
    const cs = new Int32Array(L + 1);
    for (let i = 0; i < L; i++) cs[i + 1] = cs[i] + diffs[i];
    for (let i0 = 0; i0 <= L - 15; i0++) {
      if (cs[i0 + 15] - cs[i0] >= 4) {
        for (let k = i0; k < i0 + 15; k++) if (diffs[k]) return k;
      }
    }
    return L;
  }

  function extractTrunks(paths, side, W = 500, simThr = 0.97) {
    const groups = [];
    const ordered = paths.slice().sort((a, b) =>
      (b.context_len - a.context_len)
      || (b.flank_len - a.flank_len)
      || (b.depth - a.depth)
      || String(a.id).localeCompare(String(b.id))
    );
    for (const p of ordered) {
      const flk = p.flank;
      if (flk.length < 30) continue;
      const out = outwardSeq(flk, side, W);
      let placed = false;
      for (const g of groups) {
        if (seqSimFast(out, g.out) >= simThr) {
          g.members.push(p);
          placed = true;
          break;
        }
      }
      if (!placed) groups.push({ out, members: [p] });
    }

    const pref = side === 'left' ? 'L' : 'R';
    const rawTrunks = [];
    for (const g of groups) {
      const mems = g.members;
      let best = mems[0];
      for (let i = 1; i < mems.length; i++) {
        const m = mems[i];
        if (m.context_len > best.context_len || (m.context_len === best.context_len && m.flank_len > best.flank_len)) {
          best = m;
        }
      }
      const certMems = mems.filter(p => p.context_len >= W);
      const shSrc = certMems.length > 0 ? certMems : mems;
      const minSh = shSrc.length > 0 ? Math.min(...shSrc.map(p => p.shared_end || 0)) : 0;
      const maxCert = Math.max(...mems.map(p => p.context_len || 0));
      const maxEnd = Math.max(...mems.map(p => p.end_len ?? p.context_len ?? 0));
      const maxDep = Math.max(...mems.map(p => p.depth || 0));
      rawTrunks.push({
        best_cand: best,
        cand_ids: mems.map(p => p.id),
        prox: proxSeq(best.flank, side, W),
        out: g.out,
        flank_len: best.flank_len ?? best.flank.length,
        certain_bp: maxCert,
        end_bp: maxEnd,
        shared_end: minSh,
        depth: maxDep,
        boundary_depth: maxDep,
        depth_bins: best.depth_bins,
        depth_source: 'boundary',
        pruned_forks: 0,
      });
    }

    const trunks = [];
    for (const t of rawTrunks) {
      let isGhost = false;
      if (t.certain_bp < W) {
        for (const k of trunks) {
          if (k.certain_bp >= W) {
            const dv = divergenceBp(t.out, k.out);
            if (dv >= 60 && t.certain_bp <= dv) {
              k.pruned_forks++;
              isGhost = true;
              break;
            }
          }
        }
      }
      if (!isGhost) {
        t.trunk_id = `${pref}${trunks.length + 1}`;
        trunks.push(t);
      }
    }

    for (let i = 0; i < trunks.length; i++) {
      const ti = trunks[i];
      let mf = W;
      for (let j = 0; j < trunks.length; j++) {
        if (i !== j) mf = Math.min(mf, divergenceBp(ti.out, trunks[j].out));
      }
      ti.min_fork_bp = mf;
      const bins = ti.depth_bins;
      const dB1 = Math.max(1, Math.floor(W / DEPTH_BIN));
      const dB0 = Math.max(0, dB1 - 2);
      if (bins && dB0 < bins.length && dB1 <= bins.length) {
        ti.distal_depth = pyRoundDec(medianArray(bins.slice(dB0, dB1)), 1);
      } else {
        ti.distal_depth = ti.depth;
      }

      if (trunks.length === 1 || mf < 90) {
        ti.exclusive_depth_known = true;
      } else {
        let maxF = mf;
        for (let j = 0; j < trunks.length; j++) {
          if (i !== j) {
            const dv = divergenceBp(ti.out, trunks[j].out);
            if (dv < W) maxF = Math.max(maxF, dv);
          }
        }
        const b0 = Math.floor((maxF + 120) / DEPTH_BIN);
        if (bins && b0 < bins.length && (b0 + 1) * DEPTH_BIN <= ti.certain_bp) {
          const b1 = Math.min(bins.length, b0 + 2, Math.max(b0 + 1, Math.floor(ti.certain_bp / DEPTH_BIN)));
          const sl = bins.slice(b0, b1);
          if (sl.length > 0) {
            ti.depth = pyRoundDec(medianArray(sl), 1);
            ti.exclusive_depth_known = true;
            ti.depth_source = 'post_fork_bins';
          } else {
            ti.exclusive_depth_known = false;
          }
        } else {
          ti.exclusive_depth_known = false;
        }
      }
    }
    return trunks;
  }

  // Stream read pairs directly from either a Uint8Array or a chunked stream
  // reader { read(buf) => bytesRead, close?() } without materializing aw.reads.tsv in RAM.
  function* iterReadsTsvBytes(source) {
    if (!source) return;
    const dec = new TextDecoder('latin1');
    const parseSeqFromLine = (u8, start, end) => {
      const cleanEnd = (end > start && u8[end - 1] === 13) ? end - 1 : end;
      if (cleanEnd <= start || u8[start] === 35) return null; // empty or '#'
      // Find 2nd and 3rd tab (pair \t mate \t seq \t ...)
      let t1 = -1, t2 = -1, t3 = cleanEnd;
      for (let k = start; k < cleanEnd; k++) {
        if (u8[k] === 9) {
          if (t1 < 0) t1 = k;
          else if (t2 < 0) t2 = k;
          else { t3 = k; break; }
        }
      }
      if (t2 >= 0 && t3 > t2 + 1) return dec.decode(u8.subarray(t2 + 1, t3));
      return '';
    };

    if (source instanceof Uint8Array) {
      if (!source.length) return;
      const n = source.length;
      let pos = 0;
      const nextSeq = () => {
        while (pos < n) {
          let nl = pos;
          while (nl < n && source[nl] !== 10) nl++;
          const start = pos;
          pos = nl + 1;
          const seq = parseSeqFromLine(source, start, nl);
          if (seq !== null) return seq;
        }
        return null;
      };
      for (;;) {
        const s1 = nextSeq();
        if (s1 === null) break;
        const s2 = nextSeq();
        if (s2 === null) break;
        if (s1 && s2) yield [s1, s2];
      }
      return;
    }

    if (typeof source.read !== 'function') return;
    try {
      const buf = new Uint8Array(4 * 1024 * 1024);
      let carry = new Uint8Array(0);
      let pendingS1 = null;
      const emitSeq = function* (seq) {
        if (seq === null) return;
        if (pendingS1 === null) {
          pendingS1 = seq;
        } else {
          const s1 = pendingS1;
          pendingS1 = null;
          if (s1 && seq) yield [s1, seq];
        }
      };

      for (;;) {
        const n = source.read(buf);
        if (n <= 0) break;
        let scanStart = 0;
        if (carry.length > 0) {
          let firstNl = -1;
          for (let i = 0; i < n; i++) {
            if (buf[i] === 10) { firstNl = i; break; }
          }
          if (firstNl < 0) {
            const nextCarry = new Uint8Array(carry.length + n);
            nextCarry.set(carry, 0);
            nextCarry.set(buf.subarray(0, n), carry.length);
            carry = nextCarry;
            continue;
          }
          const fullLine = new Uint8Array(carry.length + firstNl);
          fullLine.set(carry, 0);
          fullLine.set(buf.subarray(0, firstNl), carry.length);
          carry = new Uint8Array(0);
          yield* emitSeq(parseSeqFromLine(fullLine, 0, fullLine.length));
          scanStart = firstNl + 1;
        }
        let lineStart = scanStart;
        for (let i = scanStart; i < n; i++) {
          if (buf[i] === 10) {
            yield* emitSeq(parseSeqFromLine(buf, lineStart, i));
            lineStart = i + 1;
          }
        }
        if (lineStart < n) {
          carry = buf.slice(lineStart, n);
        }
      }
      if (carry.length > 0) {
        yield* emitSeq(parseSeqFromLine(carry, 0, carry.length));
      }
    } finally {
      try { source.close?.(); } catch (_) {}
    }
  }

  function indexSampleReads(genesDict, docGenes, readsTsvBytes, W = 500) {
    if (!readsTsvBytes || (readsTsvBytes instanceof Uint8Array && !readsTsvBytes.length)) {
      try { readsTsvBytes?.close?.(); } catch (_) {}
      return new Map();
    }
    const K = 21, GK = 21;
    const gInfo = new Map();
    const globalSeeds = new Map();

    const sortedNames = Object.keys(docGenes).sort();
    for (const gname of sortedNames) {
      const gentry = docGenes[gname];
      const gseq = (genesDict.get(gname) || '').toUpperCase();
      if (!gseq) continue;
      const lTrunks = extractTrunks(gentry.left?.paths || [], 'left', W);
      const rTrunks = extractTrunks(gentry.right?.paths || [], 'right', W);
      if (!lTrunks.length || !rTrunks.length) continue;
      if (gseq.length > 650 && (lTrunks.length < 2 || rTrunks.length < 2)) continue;

      const lKmers = new Map();
      lTrunks.forEach((t, ti) => {
        const sq = t.prox + gseq.slice(0, K - 1);
        for (let i = Math.max(0, sq.length - W - (K - 1)); i <= sq.length - K; i++) {
          const km = sq.slice(i, i + K);
          if (!lKmers.has(km)) lKmers.set(km, new Set());
          lKmers.get(km).add(ti);
        }
      });
      const rKmers = new Map();
      rTrunks.forEach((t, ti) => {
        const sq = gseq.slice(Math.max(0, gseq.length - (K - 1))) + t.prox;
        const lim = Math.min(W + (K - 1), sq.length) - K;
        for (let i = 0; i <= lim; i++) {
          const km = sq.slice(i, i + K);
          if (!rKmers.has(km)) rKmers.set(km, new Set());
          rKmers.get(km).add(ti);
        }
      });

      const uniqL = new Map();
      for (const [km, s] of lKmers) if (s.size === 1) uniqL.set(km, s.values().next().value);
      const uniqR = new Map();
      for (const [km, s] of rKmers) if (s.size === 1) uniqR.set(km, s.values().next().value);

      const gPosRaw = new Map();
      for (let i = 0; i <= gseq.length - GK; i += 5) {
        const km = gseq.slice(i, i + GK);
        gPosRaw.set(km, gPosRaw.has(km) ? -1 : i);
      }
      const gPos = new Map();
      for (const [k, v] of gPosRaw) if (v >= 0) gPos.set(k, v);

      gInfo.set(gname, {
        seq: gseq,
        lTrunks,
        rTrunks,
        uniqL,
        uniqR,
        gPos,
        spanCounts: new Map(),
        genePairs: [],
      });

      const seedSet = new Set([...uniqL.keys(), ...uniqR.keys()]);
      for (let i = 0; i <= gseq.length - K; i += 7) seedSet.add(gseq.slice(i, i + K));
      for (const km of [...seedSet].sort()) {
        for (const key of [km, revComp(km)]) {
          let arr = globalSeeds.get(key);
          if (!arr) { arr = []; globalSeeds.set(key, arr); }
          arr.push(gname);
        }
      }
    }

    if (gInfo.size === 0) {
      try { readsTsvBytes?.close?.(); } catch (_) {}
      return new Map();
    }

    const scanReadForGene = (seq, info) => {
      const { uniqL, uniqR, gPos, seq: gseq, lTrunks, rTrunks } = info;
      for (const s of [seq, revComp(seq)]) {
        const lt = new Set();
        const rt = new Set();
        for (let i = 0; i <= s.length - K; i += 3) {
          const km = s.slice(i, i + K);
          const lv = uniqL.get(km);
          if (lv !== undefined) lt.add(lv);
          const rv = uniqR.get(km);
          if (rv !== undefined) rt.add(rv);
        }
        let gOff = null;
        if (lTrunks.length >= 2 && rTrunks.length >= 2) {
          for (let i = 0; i <= s.length - GK; i += 8) {
            const gp = gPos.get(s.slice(i, i + GK));
            if (gp !== undefined) { gOff = gp - i; break; }
          }
        }
        if (lt.size > 0 || rt.size > 0 || gOff !== null) {
          let snvs = null;
          if (gOff !== null) {
            const i0 = Math.max(0, -gOff);
            const i1 = Math.min(s.length, gseq.length - gOff);
            if (i1 - i0 >= 35) {
              snvs = new Map();
              let mism = 0;
              for (let i = i0; i < i1; i++) {
                const gb = gseq[gOff + i];
                const rb = s[i];
                if (rb !== gb && (rb === 'A' || rb === 'C' || rb === 'G' || rb === 'T')) mism++;
                snvs.set(gOff + i, rb);
              }
              if (mism > 0.12 * (i1 - i0)) snvs = null;
            }
          }
          return [lt, rt, snvs];
        }
      }
      return [new Set(), new Set(), null];
    };

    for (const [s1Raw, s2Raw] of iterReadsTsvBytes(readsTsvBytes)) {
      const s1 = s1Raw.toUpperCase(), s2 = s2Raw.toUpperCase();
      const candGenes = new Set();
      for (const s of [s1, s2]) {
        for (let i = 0; i <= s.length - K; i += 10) {
          const gs = globalSeeds.get(s.slice(i, i + K));
          if (gs) for (const g of gs) candGenes.add(g);
        }
      }
      if (candGenes.size === 0) continue;
      for (const gname of [...candGenes].sort()) {
        const info = gInfo.get(gname);
        const [lt1, rt1, g1] = scanReadForGene(s1, info);
        const [lt2, rt2, g2] = scanReadForGene(s2, info);
        const lt = new Set([...lt1, ...lt2]);
        const rt = new Set([...rt1, ...rt2]);
        if (info.seq.length <= 650 && lt.size === 1 && rt.size === 1) {
          const li = lt.values().next().value;
          const ri = rt.values().next().value;
          const key = `${li}|${ri}`;
          info.spanCounts.set(key, (info.spanCounts.get(key) || 0) + 1);
        }
        if ((lt.size || rt.size || g1 || g2) && (g1 || g2)) {
          const mergedG = new Map(g1 || []);
          if (g2) {
            for (const [pos, b] of g2.entries()) {
              if (mergedG.has(pos) && mergedG.get(pos) !== b) continue;
              mergedG.set(pos, b);
            }
          }
          if (mergedG.size > 0) info.genePairs.push([lt, rt, mergedG]);
        }
      }
    }

    const outPhased = new Map();
    for (const [gname, info] of gInfo.entries()) {
      const phasedTiers = new Map();
      const { spanCounts, lTrunks, rTrunks, genePairs, seq: gseq } = info;

      if (gseq.length <= 650) {
        const entries = [...spanCounts.entries()].map(([k, cnt]) => {
          const [li, ri] = k.split('|').map(Number);
          return [li, ri, cnt];
        }).sort((a, b) => (a[0] - b[0]) || (a[1] - b[1]));
        for (const [li, ri, cnt] of entries) {
          let otherL = 0, otherR = 0;
          for (const [l2, r2, v] of entries) {
            if (l2 === li && r2 !== ri) otherL += v;
            if (r2 === ri && l2 !== li) otherR += v;
          }
          if (cnt >= 3 && cnt >= 8 * Math.max(otherL, otherR)) {
            phasedTiers.set(`${li}|${ri}`, ['span_pair', `pairs=${cnt}`]);
          }
        }
      }

      if (lTrunks.length >= 2 && rTrunks.length >= 2 && genePairs.length >= 10) {
        const posBases = new Map();
        for (const [, , gm] of genePairs) {
          for (const [pos, b] of gm.entries()) {
            if (b === 'A' || b === 'C' || b === 'G' || b === 'T') {
              let cnts = posBases.get(pos);
              if (!cnts) { cnts = { A: 0, C: 0, G: 0, T: 0 }; posBases.set(pos, cnts); }
              cnts[b]++;
            }
          }
        }
        const polySites = [];
        for (const [pos, cnts] of posBases.entries()) {
          const sum = cnts.A + cnts.C + cnts.G + cnts.T;
          let alleles = 0;
          for (const b of ['A', 'C', 'G', 'T']) if (cnts[b] >= 4 && cnts[b] >= 0.10 * sum) alleles++;
          if (alleles >= 2) polySites.push(pos);
        }
        polySites.sort((a, b) => a - b);
        const near5 = polySites.filter(p => p <= 450);
        const near3 = polySites.filter(p => p >= gseq.length - 450);
        if (near5.length > 0 && near3.length > 0) {
          for (let li = 0; li < lTrunks.length; li++) {
            const votes5 = new Map();
            for (const [lt, , gm] of genePairs) {
              if (lt.size === 1 && lt.has(li) && gm.has(near5[0])) {
                const b = gm.get(near5[0]);
                votes5.set(b, (votes5.get(b) || 0) + 1);
              }
            }
            if (votes5.size === 0) continue;
            const sorted5 = [...votes5.entries()].sort((a, b) => (b[1] - a[1]) || a[0].localeCompare(b[0]));
            const [bCur, cBest] = sorted5[0];
            const sum5 = sorted5.reduce((s, x) => s + x[1], 0);
            if (cBest < 3 || cBest < 0.85 * sum5) continue;

            const chainSites = polySites.filter(p => p >= near5[0] && p <= near3[near3.length - 1]);
            let curP = chainSites[0], curB = bCur, valid = true;
            for (let si = 1; si < chainSites.length; si++) {
              const nxtP = chainSites[si];
              if (nxtP - curP > 420) { valid = false; break; }
              const vStep = new Map();
              for (const [, , gm] of genePairs) {
                if (gm.get(curP) === curB && gm.has(nxtP)) {
                  const b = gm.get(nxtP);
                  vStep.set(b, (vStep.get(b) || 0) + 1);
                }
              }
              if (vStep.size === 0) { valid = false; break; }
              const sStep = [...vStep.entries()].sort((a, b) => (b[1] - a[1]) || a[0].localeCompare(b[0]));
              const [nb, nc] = sStep[0];
              const sumStep = sStep.reduce((s, x) => s + x[1], 0);
              if (nc < 3 || nc < 0.85 * sumStep) { valid = false; break; }
              curP = nxtP; curB = nb;
            }
            if (!valid) continue;

            const vRight = new Map();
            for (const [, rt, gm] of genePairs) {
              if (gm.get(curP) === curB && rt.size === 1) {
                const ri = rt.values().next().value;
                vRight.set(ri, (vRight.get(ri) || 0) + 1);
              }
            }
            if (vRight.size === 0) continue;
            const sRight = [...vRight.entries()].sort((a, b) => (b[1] - a[1]) || (a[0] - b[0]));
            const [riBest, rcBest] = sRight[0];
            const sumR = sRight.reduce((s, x) => s + x[1], 0);
            if (rcBest >= 3 && rcBest >= 0.85 * sumR) {
              const key = `${li}|${riBest}`;
              if (!phasedTiers.has(key)) {
                phasedTiers.set(key, ['snv_phase', `snvs=${chainSites.length},r_links=${rcBest}`]);
              }
            }
          }
        }
      }
      if (phasedTiers.size > 0) outPhased.set(gname, phasedTiers);
    }
    return outPhased;
  }

  function permutations(n) {
    const out = [];
    const used = new Uint8Array(n);
    const cur = new Array(n);
    const dfs = (d) => {
      if (d === n) { out.push(cur.slice()); return; }
      for (let i = 0; i < n; i++) {
        if (!used[i]) { used[i] = 1; cur[d] = i; dfs(d + 1); used[i] = 0; }
      }
    };
    dfs(0);
    return out;
  }

  function pairGeneSingleSample(geneEntry, W = 500, phasedMap = null) {
    const lPaths = geneEntry.left?.paths || [];
    const rPaths = geneEntry.right?.paths || [];
    if (!lPaths.length || !rPaths.length) return [];

    const lAll = extractTrunks(lPaths, 'left', W);
    const rAll = extractTrunks(rPaths, 'right', W);
    if (!lAll.length || !rAll.length) return [];

    const isCertTrunk = (t) => t.certain_bp >= W && t.shared_end === 0;
    const lCert = lAll.filter(isCertTrunk);
    const rCert = rAll.filter(isCertTrunk);
    if (!lCert.length || !rCert.length) return [];

    const pairs = [];
    const used = new Set();
    const addPair = (lt, rt, tier, score, note = '') => {
      const key = `${lt.trunk_id}|${rt.trunk_id}`;
      if (used.has(key)) return;
      used.add(key);
      pairs.push({
        id: `p${pairs.length + 1}`,
        left_trunk: lt.trunk_id,
        right_trunk: rt.trunk_id,
        left_id: lt.best_cand.id,
        right_id: rt.best_cand.id,
        left_certain_bp: lt.certain_bp,
        right_certain_bp: rt.certain_bp,
        left_depth: lt.depth,
        right_depth: rt.depth,
        tier,
        score: pyRoundDec(Number(score), 2),
        note,
      });
    };

    if (phasedMap && phasedMap.size > 0) {
      const sortedEntries = [...phasedMap.entries()].map(([k, v]) => {
        const [li, ri] = k.split('|').map(Number);
        return [li, ri, v[0], v[1]];
      }).sort((a, b) => (a[0] - b[0]) || (a[1] - b[1]));
      for (const [li, ri, tierName, note] of sortedEntries) {
        if (li < lAll.length && ri < rAll.length) {
          const lt = lAll[li], rt = rAll[ri];
          if (isCertTrunk(lt) && isCertTrunk(rt)) addPair(lt, rt, tierName, 99.0, note);
        }
      }
    }

    const lRd = Number(geneEntry.left?.read_depth || 0);
    const rRd = Number(geneEntry.right?.read_depth || 0);
    if (Math.min(lRd, rRd) < 8.0) return pairs;

    // Tier 3a: 1 x 1 unbranched topology
    if (lAll.length === 1 && rAll.length === 1 && lCert.length === 1 && rCert.length === 1) {
      const lt = lCert[0], rt = rCert[0];
      const beamClean = lPaths.length < 12 && rPaths.length < 12;
      const uTol = beamClean ? 0.30 : 0.18;
      const zMax = beamClean ? 2.2 : 1.8;
      if (pairZ(lRd, rRd, uTol) <= zMax
          && pairZ(lt.depth, rt.depth, uTol) <= zMax
          && Math.min(lt.depth, rt.depth) >= 8.0) {
        addPair(lt, rt, 'unbranched', 30.0, '1x1');
      }
      return pairs;
    }

    const exclL = lAll.every(t => t.exclusive_depth_known);
    const exclR = rAll.every(t => t.exclusive_depth_known);
    const fL = exclL ? lAll.reduce((s, t) => s + t.depth, 0) : Math.max(lRd, ...lAll.map(t => t.depth));
    const fR = exclR ? rAll.reduce((s, t) => s + t.depth, 0) : Math.max(rRd, ...rAll.map(t => t.depth));
    if (pairZ(fL, fR, 0.18) > 1.8) return pairs;
    if (!(exclL && exclR) && pairZ(lRd, rRd, 0.18) > 1.8) return pairs;

    // Tier 3b: 1 x k / k x 1 Kirchhoff flow partitioning
    if (lAll.length === 1 && lCert.length === 1 && rAll.length >= 2 && lPaths.length < 12) {
      const lt = lCert[0];
      if (exclR && rPaths.length < 15) {
        const rSum = rAll.reduce((s, t) => s + t.depth, 0);
        if (rCert.length === rAll.length
            && (lt.pruned_forks || 0) === 0
            && pairZ(lt.depth, rSum, 0.18) <= 1.6
            && pairZ(lt.distal_depth ?? lt.depth, rSum, 0.18) <= 1.6
            && rAll.every(t => t.depth >= Math.max(8.0, 0.15 * lt.depth))
            && Math.max(...rAll.map(t => t.depth)) < 0.88 * lt.depth) {
          for (const rt of rCert) addPair(lt, rt, 'unbranched', 20.0, `1x${rAll.length}_kirchhoff`);
          return pairs;
        }
        const rSorted = rAll.slice().sort((a, b) => (b.depth - a.depth) || a.trunk_id.localeCompare(b.trunk_id));
        const rDom = rSorted[0];
        const rRest = rSorted.slice(1).reduce((s, t) => s + t.depth, 0);
        if (isCertTrunk(rDom) && pairZ(lt.depth, rDom.depth, 0.18) <= 1.5 && rRest < 0.08 * lt.depth) {
          addPair(lt, rDom, 'unbranched', 22.0, '1xDom');
          return pairs;
        }
      }
    }

    if (rAll.length === 1 && rCert.length === 1 && lAll.length >= 2 && rPaths.length < 12) {
      const rt = rCert[0];
      if (exclL && lPaths.length < 15) {
        const lSum = lAll.reduce((s, t) => s + t.depth, 0);
        if (lCert.length === lAll.length
            && (rt.pruned_forks || 0) === 0
            && pairZ(rt.depth, lSum, 0.18) <= 1.6
            && pairZ(rt.distal_depth ?? rt.depth, lSum, 0.18) <= 1.6
            && lAll.every(t => t.depth >= Math.max(8.0, 0.15 * rt.depth))
            && Math.max(...lAll.map(t => t.depth)) < 0.88 * rt.depth) {
          for (const lt of lCert) addPair(lt, rt, 'unbranched', 20.0, `${lAll.length}x1_kirchhoff`);
          return pairs;
        }
        const lSorted = lAll.slice().sort((a, b) => (b.depth - a.depth) || a.trunk_id.localeCompare(b.trunk_id));
        const lDom = lSorted[0];
        const lRest = lSorted.slice(1).reduce((s, t) => s + t.depth, 0);
        if (isCertTrunk(lDom) && pairZ(rt.depth, lDom.depth, 0.18) <= 1.5 && lRest < 0.08 * rt.depth) {
          addPair(lDom, rt, 'unbranched', 22.0, 'Domx1');
          return pairs;
        }
      }
    }

    // Tier 4: depth_match bijection
    const maxD = Math.max(...lAll.map(t => t.depth), ...rAll.map(t => t.depth));
    const lMaj = lAll.filter(t => t.depth >= 0.08 * maxD);
    const rMaj = rAll.filter(t => t.depth >= 0.08 * maxD);
    if (lMaj.length === rMaj.length && lMaj.length >= 2 && lMaj.length <= 5
        && lMaj.every(t => t.exclusive_depth_known && isCertTrunk(t))
        && rMaj.every(t => t.exclusive_depth_known && isCertTrunk(t))) {
      const P = lMaj.length;
      const u = lMaj.map(t => t.depth);
      const v = rMaj.map(t => t.depth);
      const sumU = u.reduce((a, b) => a + b, 0);
      const sumV = v.reduce((a, b) => a + b, 0);
      if (pairZ(sumU, sumV, 0.18) <= 1.8) {
        const perms = permutations(P).map(perm => {
          const zs = [];
          let cost = 0.0;
          for (let a = 0; a < P; a++) {
            const z = pairZ(u[a], v[perm[a]], 0.18);
            zs.push(z);
            cost += z * z;
          }
          return { cost, perm, zs };
        });
        perms.sort((x, y) => {
          const cx = pyRoundDec(x.cost, 9), cy = pyRoundDec(y.cost, 9);
          if (cx !== cy) return cx - cy;
          for (let k = 0; k < P; k++) if (x.perm[k] !== y.perm[k]) return x.perm[k] - y.perm[k];
          return 0;
        });
        const best = perms[0];
        for (let a = 0; a < P; a++) {
          const b = best.perm[a];
          if (best.zs[a] > 1.8 || Math.min(u[a], v[b]) < 10.0) continue;
          let minAlt = Infinity;
          for (let pi = 1; pi < perms.length; pi++) {
            if (perms[pi].perm[a] !== b && perms[pi].cost < minAlt) minAlt = perms[pi].cost;
          }
          const deltaC = minAlt < Infinity ? (minAlt - best.cost) : 0.0;
          if (deltaC >= 9.0) {
            addPair(lMaj[a], rMaj[b], 'depth_match', deltaC,
              `dL=${fmtFixed0(u[a])},dR=${fmtFixed0(v[b])},dChi2=${fmtFixed(deltaC, 1)}`);
          }
        }
      }
    }
    return pairs;
  }

  function pairSample(genesDict, docGenes, W = 500, readsTsvBytes = null) {
    const phased = readsTsvBytes ? indexSampleReads(genesDict, docGenes, readsTsvBytes, W) : new Map();
    const out = {};
    for (const gname of Object.keys(docGenes)) {
      if (!genesDict.has(gname)) continue;
      const prs = pairGeneSingleSample(docGenes[gname], W, phased.get(gname) || null);
      if (prs.length > 0) out[gname] = prs;
    }
    return out;
  }

  function formatPairsTsv(pairsByGene) {
    const lines = ['gene\tpair_id\tleft_context\tright_context\tleft_certain_bp\tright_certain_bp\tleft_depth\tright_depth\ttier\tscore\tnote'];
    for (const [gname, plist] of Object.entries(pairsByGene)) {
      for (const pr of plist) {
        lines.push([
          gname, pr.id, pr.left_id, pr.right_id,
          Math.trunc(pr.left_certain_bp), Math.trunc(pr.right_certain_bp),
          fmtFixed(pr.left_depth, 1), fmtFixed(pr.right_depth, 1),
          pr.tier, fmtFixed(pr.score, 2), pr.note || '',
        ].join('\t'));
      }
    }
    return lines.join('\n') + '\n';
  }

  // ── gfa.py: compacted gene-centered GFA v1.0 graph + UI layout metadata ──

  function sanitizeGfaId(s) {
    return String(s).replace(/[ \t,;+\-]/g, '_');
  }

  function segmentDepth(cands, d0, d1, fallbackDp) {
    const vals = [];
    const b0 = Math.floor(d0 / DEPTH_BIN);
    const b1 = Math.max(b0 + 1, Math.floor((d1 + DEPTH_BIN - 1) / DEPTH_BIN));
    for (const p of cands) {
      const bins = p.depth_bins;
      if (bins && b0 < bins.length) {
        const sl = bins.slice(b0, Math.min(bins.length, b1));
        if (sl.length > 0) vals.push(medianArray(sl));
      }
    }
    if (vals.length > 0) return pyRoundDec(Math.max(...vals), 1);
    return pyRoundDec(fallbackDp, 1);
  }

  function buildOutwardSegments(paths, side, gidPrefix) {
    if (!paths || !paths.length) return { segs: [], links: [], candSegLists: {}, rootSegIds: [] };
    const chMap = [new Map()];
    const nodeCands = [[]];
    const nodeDist = [0];
    const edgeTier = [0];
    const edgeDepth = [0.0];
    const edgeMain = [false];
    const endHere = [new Set()];
    const candEndNode = new Int32Array(paths.length);

    for (let ci = 0; ci < paths.length; ci++) {
      const p = paths[ci];
      const flk = p.flank || '';
      if (!flk) {
        endHere[0].add(ci);
        candEndNode[ci] = 0;
        continue;
      }
      const seqOut = side === 'right' ? flk : reverseStr(flk);
      const cert = Math.trunc(p.context_len || 0);
      const endc = Math.max(cert, Math.trunc(p.end_len ?? cert));
      const dp = Number(p.depth || 0);
      const isM = Boolean(p.main);
      let u = 0;
      nodeCands[0].push(ci);
      for (let d = 0; d < seqOut.length; d++) {
        const base = seqOut[d];
        const tier = d < cert ? 2 : (d < endc ? 1 : 0);
        let nxt = chMap[u].get(base);
        if (nxt === undefined) {
          nxt = chMap.length;
          chMap[u].set(base, nxt);
          chMap.push(new Map());
          nodeCands.push([]);
          nodeDist.push(d + 1);
          edgeTier.push(tier);
          edgeDepth.push(dp);
          edgeMain.push(isM);
          endHere.push(new Set());
        } else {
          if (tier > edgeTier[nxt]) edgeTier[nxt] = tier;
          if (dp > edgeDepth[nxt]) edgeDepth[nxt] = dp;
          if (isM) edgeMain[nxt] = true;
        }
        u = nxt;
        nodeCands[u].push(ci);
      }
      endHere[u].add(ci);
      candEndNode[ci] = u;
    }

    const COLORS = {
      2: ['certain', '#1b9e77'],
      1: ['end_only', '#66a61e'],
      0: ['candidate', '#b3b3b3'],
    };
    let segIdx = 0;
    const rawSegs = [];
    const nodeToOutSegs = new Map([[0, []]]);

    const sortedEntriesDesc = (mp) => [...mp.entries()].sort((a, b) => b[0].localeCompare(a[0]));
    const stack = sortedEntriesDesc(chMap[0]).map(([b, v]) => [0, b, v]);

    while (stack.length > 0) {
      const [u0, b0, v] = stack.pop();
      const chars = [b0];
      const tier = edgeTier[v];
      let dp = edgeDepth[v];
      let isM = edgeMain[v];
      const cset = nodeCands[v].slice();
      let cur = v;
      while (chMap[cur].size === 1 && endHere[cur].size === 0) {
        const [[bNext, nxt]] = chMap[cur].entries();
        if (edgeTier[nxt] !== tier) break;
        chars.push(bNext);
        if (edgeDepth[nxt] > dp) dp = edgeDepth[nxt];
        if (edgeMain[nxt]) isM = true;
        cur = nxt;
      }
      segIdx++;
      const sid = `${gidPrefix}|${side === 'left' ? 'L' : 'R'}${segIdx}`;
      const outStr = chars.join('');
      const seq5to3 = side === 'right' ? outStr : reverseStr(outStr);
      const [tp, cl] = COLORS[tier];
      const d0 = nodeDist[u0];
      const d1 = nodeDist[cur];
      const segDp = segmentDepth(cset.map(c => paths[c]), d0, d1, dp);
      const sIdx = rawSegs.length;
      rawSegs.push({
        id: sid,
        seq: seq5to3,
        ln: seq5to3.length,
        dp: segDp,
        tp,
        cl,
        main: isM,
        u0,
        u1: cur,
        d0,
        d1,
        cands: cset.map(c => paths[c].id),
      });
      if (!nodeToOutSegs.has(u0)) nodeToOutSegs.set(u0, []);
      nodeToOutSegs.get(u0).push(sIdx);
      if (!nodeToOutSegs.has(cur)) nodeToOutSegs.set(cur, []);
      for (const [bNext, nxt] of sortedEntriesDesc(chMap[cur])) {
        stack.push([cur, bNext, nxt]);
      }
    }

    const u1ToSeg = new Map();
    rawSegs.forEach((s, i) => u1ToSeg.set(s.u1, i));
    const rootSegIds = (nodeToOutSegs.get(0) || []).map(i => rawSegs[i].id);

    const links = [];
    for (const s of rawSegs) {
      for (const childI of (nodeToOutSegs.get(s.u1) || [])) {
        const cs = rawSegs[childI];
        if (side === 'right') links.push([s.id, '+', cs.id, '+', '0M']);
        else links.push([cs.id, '+', s.id, '+', '0M']);
      }
    }

    const candSegLists = {};
    for (let ci = 0; ci < paths.length; ci++) {
      const cid = paths[ci].id;
      let u = candEndNode[ci];
      const chain = [];
      while (u !== 0) {
        const si = u1ToSeg.get(u);
        chain.push(rawSegs[si].id);
        u = rawSegs[si].u0;
      }
      candSegLists[cid] = side === 'left' ? chain : chain.reverse();
    }

    return { segs: rawSegs, links, candSegLists, rootSegIds };
  }

  function buildGeneGfa(geneName, geneSeq, geneEntry, pairs, gidOverride, readLen = 150) {
    const gid = gidOverride || sanitizeGfaId(geneName);
    const rlen = Math.max(1.0, Number(readLen) || 150.0);
    const leftPaths = geneEntry.left?.paths || [];
    const rightPaths = geneEntry.right?.paths || [];
    const gDeps = [...leftPaths, ...rightPaths].map(p => Number(p.gene_depth || 0)).filter(x => x > 0);
    const gDp = gDeps.length > 0
      ? pyRoundDec(Math.max(...gDeps), 1)
      : pyRoundDec(Math.max(Number(geneEntry.left?.read_depth || 0), Number(geneEntry.right?.read_depth || 0)), 1);

    const leftOut = buildOutwardSegments(leftPaths, 'left', gid);
    const rightOut = buildOutwardSegments(rightPaths, 'right', gid);
    const gSegId = `${gid}|GENE`;
    const lines = [];
    const segSeq = new Map([[gSegId, geneSeq]]);

    for (const s of leftOut.segs) {
      segSeq.set(s.id, s.seq);
      const rc = pyRound(s.dp * s.ln / rlen);
      lines.push(`S\t${s.id}\t${s.seq}\tLN:i:${s.ln}\tDP:f:${fmtFixed(s.dp, 1)}\tRC:i:${rc}\tTP:Z:${s.tp}\tSD:Z:left\tCL:Z:${s.cl}`);
    }
    const rcG = pyRound(gDp * geneSeq.length / rlen);
    lines.push(`S\t${gSegId}\t${geneSeq}\tLN:i:${geneSeq.length}\tDP:f:${fmtFixed(gDp, 1)}\tRC:i:${rcG}\tTP:Z:gene\tSD:Z:gene\tCL:Z:#d95f02`);
    for (const s of rightOut.segs) {
      segSeq.set(s.id, s.seq);
      const rc = pyRound(s.dp * s.ln / rlen);
      lines.push(`S\t${s.id}\t${s.seq}\tLN:i:${s.ln}\tDP:f:${fmtFixed(s.dp, 1)}\tRC:i:${rc}\tTP:Z:${s.tp}\tSD:Z:right\tCL:Z:${s.cl}`);
    }

    const allLinks = [...leftOut.links];
    for (const lr of leftOut.rootSegIds) allLinks.push([lr, '+', gSegId, '+', '0M']);
    for (const rr of rightOut.rootSegIds) allLinks.push([gSegId, '+', rr, '+', '0M']);
    allLinks.push(...rightOut.links);
    for (const [u, uo, v, vo, cig] of allLinks) {
      lines.push(`L\t${u}\t${uo}\t${v}\t${vo}\t${cig}`);
    }

    for (const p of leftPaths) {
      const slist = [...leftOut.candSegLists[p.id], gSegId];
      lines.push(`P\t${gid}|left|${p.id}\t${slist.map(x => x + '+').join(',')}\t*`);
    }
    for (const p of rightPaths) {
      const slist = [gSegId, ...rightOut.candSegLists[p.id]];
      lines.push(`P\t${gid}|right|${p.id}\t${slist.map(x => x + '+').join(',')}\t*`);
    }
    if (pairs && pairs.length > 0) {
      for (const pr of pairs) {
        const lc = leftOut.candSegLists[pr.left_id];
        const rc = rightOut.candSegLists[pr.right_id];
        if (lc && rc) {
          const slist = [...lc, gSegId, ...rc];
          lines.push(`P\t${gid}|pair|${pr.id}|${pr.tier}\t${slist.map(x => x + '+').join(',')}\t*`);
        }
      }
    }

    // Lossless round-trip check
    for (const p of leftPaths) {
      const recon = leftOut.candSegLists[p.id].map(s => segSeq.get(s)).join('');
      if (recon !== p.flank) throw new Error(`Left GFA round-trip mismatch on ${geneName} ${p.id}`);
    }
    for (const p of rightPaths) {
      const recon = rightOut.candSegLists[p.id].map(s => segSeq.get(s)).join('');
      if (recon !== p.flank) throw new Error(`Right GFA round-trip mismatch on ${geneName} ${p.id}`);
    }

    // Compact graph structure (without duplicating base strings) for interactive SVG neighborhood viewer
    const uiGraph = {
      gid,
      geneLen: geneSeq.length,
      geneDepth: gDp,
      leftSegs: leftOut.segs.map(({ seq, ...rest }) => rest),
      rightSegs: rightOut.segs.map(({ seq, ...rest }) => rest),
      links: allLinks.map(([u, , v]) => [u, v]),
      leftPaths: leftOut.candSegLists,
      rightPaths: rightOut.candSegLists,
    };

    return { lines, uiGraph };
  }

  function buildSampleGfa(genesDict, docGenes, pairsByGene, readLen = 150) {
    const outLines = ['H\tVN:Z:1.0'];
    const uiGraphs = {};
    let nGenes = 0, nSegs = 0, nLinks = 0, nPaths = 0, rawBp = 0, compBp = 0;
    const usedGids = new Set();

    for (const [gname, gentry] of Object.entries(docGenes)) {
      const gseq = (genesDict.get(gname) || '').toUpperCase();
      if (!gseq) continue;
      const baseGid = sanitizeGfaId(gname);
      let gid = baseGid, suffix = 2;
      while (usedGids.has(gid)) { gid = `${baseGid}__${suffix++}`; }
      usedGids.add(gid);
      nGenes++;
      const prs = pairsByGene[gname] || gentry.pairs || [];
      const { lines, uiGraph } = buildGeneGfa(gname, gseq, gentry, prs, gid, readLen);
      uiGraphs[gname] = uiGraph;
      for (const ln of lines) {
        if (ln.startsWith('S\t')) {
          nSegs++;
          compBp += ln.split('\t')[2].length;
        } else if (ln.startsWith('L\t')) nLinks++;
        else if (ln.startsWith('P\t')) nPaths++;
      }
      rawBp += gseq.length;
      for (const sd of ['left', 'right']) {
        for (const p of (gentry[sd]?.paths || [])) rawBp += p.flank.length;
      }
      outLines.push(...lines);
    }

    return {
      gfaText: outLines.join('\n') + '\n',
      uiGraphs,
      stats: {
        genes: nGenes,
        segments: nSegs,
        links: nLinks,
        paths: nPaths,
        raw_bp: rawBp,
        compacted_bp: compBp,
        compression_ratio: pyRoundDec(rawBp / Math.max(1, compBp), 2),
      },
    };
  }

  // ── cli.py: full result assembly (TSVs, FASTA, JSON, GFA, UI model) ──

  function statusOf(paths, flank, cut) {
    if (!paths || !paths.length) return ['ended', null];
    let best = paths[0];
    for (let i = 1; i < paths.length; i++) {
      const p = paths[i];
      if (p.context_len > best.context_len || (p.context_len === best.context_len && p.flank_len > best.flank_len)) {
        best = p;
      }
    }
    if (best.context_len >= flank - cut) return ['complete', best];
    if (best.flank_len < flank && best.context_len >= best.flank_len - cut) return ['ended', best];
    return ['partial', best];
  }

  function assembleOutputs({
    genes,          // [[name, seq], ...]
    presentIndices, // [0, 2, ...]
    candsByGene,    // Map(geneIdx -> [cand, ...])
    verByGene,      // Map(geneIdx -> Map(candName -> verDict))
    failedGenes,    // Map(geneName -> errStr)
    otherGenesMap,  // Map("i|side|cand" -> [og, ...])
    awStats,        // parsed aw.stats.txt object
    readsTsvBytes,  // Uint8Array of aw.reads.tsv for pairing
    params,         // { flank, k, w, min_share, max_paths, pair_bp, no_pair, no_gfa }
  }) {
    const flank = params.flank || 10000;
    const readLen = parseInt(awStats.read_len_median || '0', 10) || 0;
    const rc = readLengthConstants(readLen || 150);
    const cut = CUT;
    const noClaims = Boolean(readLen) && readLen < 70;
    const kb = Math.min(1000, flank - cut);
    const names = genes.map(g => g[0]);
    const genesDict = new Map(genes.map(([n, s]) => [n, s.toUpperCase()]));

    const res = {};
    const counts = {};
    let nCtx = 0, nSure = 0;

    for (const i of presentIndices) {
      const sides = { left: [], right: [] };
      for (const c of (candsByGene.get(i) || [])) {
        const keyName = `${i}|${c.side}|${c.cand}|${c.gene_part}|0|0`;
        const v = verByGene.get(i)?.get(keyName) || null;
        const fl = c.seq.slice(c.gene_part);
        const termOk = (v !== null && !noClaims
          && (c.gene_end_diffs_near ?? 0) <= MAXNEAR
          && (c.gene_end_diffs_tip ?? 0) <= MAXTIP);
        const certain = termOk ? Math.max(0, Math.min(v.verified, fl.length) - cut) : 0;
        const endOk = termOk && (c.gene_end_diffs_near ?? 0) <= NEARDIFF;
        const end = endOk ? Math.max(certain, Math.max(0, Math.min(v.verified_end, fl.length) - cut)) : certain;
        const ogList = otherGenesMap.get(`${i}|${c.side}|${c.cand}`) || [];
        const p = {
          flank: c.side === 'right' ? fl : revComp(fl),
          flank_len: fl.length,
          context_len: certain,
          end_len: end,
          shared_end: v ? v.shared_end : 0,
          end_stop: v ? (!noClaims ? v.stop_end : 'reads_too_short') : 'failed',
          bridged: v ? v.bridged : 0,
          depth: v ? pyRoundDec(v.depth, 1) : 0.0,
          gene_depth: v ? pyRoundDec(v.gene_depth, 1) : 0.0,
          depth_bins: v ? v.depth_bins : [],
          stop: STOPS[c.stop] || String(c.stop).replace(/ /g, '_'),
          certain_stop: v ? (!noClaims ? v.stop : 'reads_too_short') : 'failed',
          main: c.cand === 1,
          gene_end: c.gene_end,
          gene_end_diffs: c.gene_end_diffs,
          gene_end_diffs_near: c.gene_end_diffs_near ?? 0,
          joins: v ? v.joins : 0,
          open_joins: v ? v.open_joins : 0,
          genes: ogList.map(x => ({ ...x, certain: x.to_bp <= certain })),
        };
        sides[c.side].push(p);
      }
      res[names[i]] = {};
      for (const sd of ['left', 'right']) {
        // Stable sort by (-context_len, -end_len, -flank_len)
        const paths = sides[sd].map((p, idx) => ({ p, idx }))
          .sort((a, b) =>
            (b.p.context_len - a.p.context_len)
            || (b.p.end_len - a.p.end_len)
            || (b.p.flank_len - a.p.flank_len)
            || (a.idx - b.idx)
          )
          .map(({ p }, idx) => {
            p.id = `c${idx + 1}`;
            return p;
          });
        res[names[i]][sd] = {
          paths,
          read_depth: paths.length > 0 ? Math.max(...paths.map(p => p.depth)) : 0.0,
          gene_end: paths.length > 0 ? paths[0].gene_end : '-',
        };
      }
    }

    const summaryLines = ['gene\tside\tstatus\tcontexts\tcertain_bp\tlongest_bp\tcontexts_certain_1kb\tread_depth\tgene_end\tcertain_end_bp'];
    const contextsLines = ['gene\tside\tcontext\tlength_bp\tcertain_bp\tread_depth\tstop\tcertain_stop\tother_genes\tgene_end\tmain\tcertain_end_bp\tshared_end_bp'];
    const fastaChunks = [];

    for (const [name] of genes) {
      for (const sd of ['left', 'right']) {
        let stt, best = null;
        if (failedGenes.has(name)) {
          stt = 'failed';
        } else if (!(name in res)) {
          stt = 'not_found';
        } else {
          [stt, best] = statusOf(res[name][sd].paths, flank, cut);
          res[name][sd].status = stt;
        }
        counts[stt] = (counts[stt] || 0) + 1;
        if (stt === 'failed' || stt === 'not_found' || !res[name][sd].paths.length) {
          summaryLines.push(`${name}\t${sd}\t${stt}\t0\t0\t0\t0\t0\t-\t0`);
          continue;
        }
        const side = res[name][sd];
        const paths = side.paths;
        const maxFlank = Math.max(...paths.map(p => p.flank_len));
        const nCertKb = paths.filter(p => p.context_len >= kb).length;
        const maxEnd = Math.max(...paths.map(p => p.end_len));
        summaryLines.push([
          name, sd, stt, paths.length, best.context_len, maxFlank,
          nCertKb, fmtFixed0(side.read_depth), side.gene_end, maxEnd,
        ].join('\t'));

        for (const p of paths) {
          nCtx++;
          if (p.context_len >= kb) nSure++;
          const ogs = p.genes.length > 0
            ? p.genes.map(x => `${x.gene}[${x.strand}]@${x.from_bp}-${x.to_bp}(${pyRound(100.0 * x.anchors / x.of)}%${x.certain ? '' : ',uncertain'})`).join(',')
            : '-';
          contextsLines.push([
            name, sd, p.id, p.flank_len, p.context_len, fmtFixed0(p.depth),
            p.stop, p.certain_stop, ogs, p.gene_end,
            p.main ? 'yes' : '-', p.end_len, p.shared_end,
          ].join('\t'));
          const endExtra = p.end_len > p.context_len ? ` certain_end=${p.end_len}` : '';
          const mainExtra = p.main ? ' main=yes' : '';
          fastaChunks.push(`>${name}|${sd}|${p.id} len=${p.flank_len} certain=${p.context_len} depth=${fmtFixed0(p.depth)} stop=${p.stop}${endExtra}${mainExtra}`);
          for (let j = 0; j < p.flank.length; j += 80) {
            fastaChunks.push(p.flank.slice(j, j + 80));
          }
        }
      }
    }

    const docGenes = {};
    for (const [name] of genes) {
      if (name in res && !failedGenes.has(name)) docGenes[name] = res[name];
    }

    const pairW = Math.min(params.pair_bp || 500, Math.max(100, flank - cut));
    let pairsByGene = {};
    let pairsTsv = '';
    if (!params.no_pair) {
      if (Object.keys(docGenes).length > 0 && !noClaims) {
        pairsByGene = pairSample(genesDict, docGenes, pairW, readsTsvBytes);
        for (const [gname, prs] of Object.entries(pairsByGene)) {
          docGenes[gname].pairs = prs;
        }
      }
      pairsTsv = formatPairsTsv(pairsByGene);
    }

    const flanksDoc = {
      version: VERSION,
      flank_bp: flank,
      aw_stats: awStats,
      parameters: {
        k: params.k || 21,
        w: params.w || 11,
        min_share: params.min_share ?? 0.002,
        max_paths: params.max_paths || PATHS_DEFAULT,
        read_len: readLen,
        read_len_used_by_rules: rc.L,
        certain_cut_bp: cut,
        pair_bp: pairW,
      },
      genes: docGenes,
    };

    let gfaText = '';
    let gfaStats = null;
    let uiGraphs = {};
    if (!params.no_gfa) {
      const built = buildSampleGfa(genesDict, docGenes, pairsByGene, readLen || 150);
      gfaText = built.gfaText;
      gfaStats = built.stats;
      uiGraphs = built.uiGraphs;
    }

    return {
      summaryTsv: summaryLines.join('\n') + '\n',
      contextsTsv: contextsLines.join('\n') + '\n',
      flanksFa: fastaChunks.length ? fastaChunks.join('\n') + '\n' : '',
      pairsTsv,
      flanksJson: JSON.stringify(flanksDoc, null, 1) + '\n',
      gfaText,
      gfaStats,
      uiGraphs,
      flanksDoc,
      counts,
      nContexts: nCtx,
      nCertain1kb: nSure,
      nPairs: Object.values(pairsByGene).reduce((s, v) => s + v.length, 0),
    };
  }

  const api = {
    VERSION,
    PATHS_DEFAULT,
    TOLERANT_ARGS,
    CUT,
    parseGenesFasta,
    autoBloomBits,
    parseAwStats,
    buildSeedsFasta,
    mergeAwxRuns,
    verifyGeneFromBuffers,
    mergeMeasures,
    parseOtherGenes,
    pairSample,
    buildSampleGfa,
    assembleOutputs,
  };

  root.ArgjacentVerify = api;
  if (typeof module === 'object' && module.exports) {
    module.exports = api;
  }
})(typeof globalThis !== 'undefined' ? globalThis : self);
