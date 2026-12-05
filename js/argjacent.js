/* argjacent.js — Client-side genomic context reconstruction (ARGjacent v0.6.0).
 *
 * Reconstructs certified ±10 kb flanking DNA, co-localized gene links,
 * two-sided [left + gene + right] pairs, and compacted GFA v1.0 neighborhood
 * graphs directly from paired-end short reads in an isolated Web Worker.
 *
 * Paired-end FASTQs are mounted via Emscripten WORKERFS (4 MiB gzbuffer chunks),
 * keeping 0 bytes of raw FASTQ in WASM linear memory so multi-GB isolates and
 * 10–30+ GB metagenomes stream straight from disk.
 */

import { ENGINE, threadCount } from './engine.js';
import { classifyResult } from './hits.js';
import { alnBlocksOf, parseAlnBlock } from './aln-check.js';
import { parseCardTemplate, parseVfdbTemplate, geneName } from './genes.js';
import { annotateArgjacentContext } from './flank-annotator.js';

export const ARGJACENT_VERSION = '0.6.0';
const WORKER_BUILD = 'v060c';

export const STOP_LABELS = {
  end_of_candidate: 'certified to end of assembled flank',
  another_locus_on_the_path: 'shared repeat / mobile element junction',
  own_reads_spent: 'gene-linked read budget exhausted at fork',
  too_few_reads: 'coverage dropped below 2× 31-mer support',
  reads_do_not_cross: 'coverage gap / pileup boundary',
  pairs_do_not_cross: 'paired-end templates do not bridge junction',
  reads_too_short: 'reads shorter than 70 bp',
  failed: 'verification failed',
};

export const PAIR_TIER_LABELS = {
  span_pair: 'direct read-pair span across gene',
  snv_phase: 'phased via internal gene SNVs',
  unbranched: 'unbranched / Kirchhoff flow',
  depth_match: 'post-fork depth bijection',
};

function cleanFastaId(raw) {
  return String(raw || 'gene')
    .replace(/[^!-~]/g, '_')
    .replace(/[|;,\s]+/g, '_')
    .replace(/^_+|_+$/g, '')
    .slice(0, 200) || 'gene';
}

function makeTargetId(template, db) {
  if (db === 'card_homolog') {
    const { name, aro } = parseCardTemplate(template);
    return cleanFastaId(aro ? `${name}__ARO_${aro}` : name);
  }
  if (db === 'vfdb_core') {
    const v = parseVfdbTemplate(template);
    return cleanFastaId(v ? `${v.gene}__${v.id}` : template);
  }
  return cleanFastaId(template);
}

function fsaIndexOf(result) {
  if (result._argjFsa) return result._argjFsa;
  const map = new Map();
  try {
    const info = result.files?.['.fsa'];
    if (info) {
      const text = typeof info.data === 'string' ? info.data : new TextDecoder().decode(info.data);
      let name = null, buf = [];
      for (const line of text.split('\n')) {
        if (line[0] === '>') {
          if (name) map.set(name, buf.join(''));
          name = line.slice(1).trim();
          buf = [];
        } else if (name !== null) {
          buf.push(line.trim());
        }
      }
      if (name) map.set(name, buf.join(''));
    }
  } catch (_) { /* ignore */ }
  result._argjFsa = map;
  return map;
}

function templateReferenceSequence(result, template) {
  const block = alnBlocksOf(result).get(template);
  if (block) {
    const { t } = parseAlnBlock(block);
    const ref = t.replace(/-/g, '').toUpperCase();
    if (ref.length >= 31) return ref;
  }
  const fsa = fsaIndexOf(result).get(template);
  if (fsa) {
    const cons = fsa.replace(/[^A-Za-z]/g, '').toUpperCase();
    if (cons.length >= 31) return cons;
  }
  return '';
}

// Extract unique called AMR / VF gene reference sequences from KMA outputs,
// deduplicating identical sequences when e.g. ResFinder and CARD hit the same allele.
export function extractTargetGenesFromResults(results, thresholds, { includePartial = false } = {}) {
  const targets = []; // [{ id, seq, gene, database, templates: [{db, template}] }]
  const bySeq = new Map();
  const usedIds = new Set();
  const templateToId = {};
  const idToMeta = {};

  for (const r of (results || [])) {
    if (!r || r.exitCode !== 0 || r.database === 'pointfinder') continue;
    const { called, partial } = classifyResult(r, thresholds);
    const hits = includePartial ? [...called, ...partial] : called;
    for (const h of hits) {
      const seq = templateReferenceSequence(r, h.template);
      if (seq.length < 31) continue;
      const gLabel = h.name || geneName(h.template, r.database);
      let entry = bySeq.get(seq);
      if (!entry) {
        const baseId = makeTargetId(h.template, r.database);
        let id = baseId, n = 2;
        while (usedIds.has(id)) id = `${baseId}_${n++}`;
        usedIds.add(id);
        entry = { id, seq, gene: gLabel, database: r.database, templates: [] };
        targets.push(entry);
        bySeq.set(seq, entry);
        idToMeta[id] = { id, gene: gLabel, database: r.database, length: seq.length, templates: entry.templates };
      }
      entry.templates.push({ database: r.database, template: h.template });
      templateToId[`${r.database}\0${h.template}`] = entry.id;
      for (const m of (h.members || [])) {
        templateToId[`${r.database}\0${m.template}`] = entry.id;
      }
    }
  }

  const genesFasta = targets.map(t => `>${t.id}\n${t.seq}\n`).join('');
  return { targets, genesFasta, templateToId, idToMeta };
}

export function runArgjacent(files, genesFasta, {
  flank = 10000,
  maxPaths = 16,
  pairBp = 500,
  sampleName = 'sample',
  tmpRunId = null,
  onProgress,
  log,
} = {}) {
  if (!files || files.length < 2 || !files[0] || !files[1]) {
    return Promise.reject(new Error('ARGjacent requires paired-end short reads (R1 and R2).'));
  }
  const [r1, r2] = files;
  const threads = threadCount(1);
  log?.(`$ argjacent -g genes.fa -1 ${r1.name} -2 ${r2.name} -o ${sampleName}_argjacent -D ${flank} --max-paths ${maxPaths} -t ${threads}`, 'cmd');

  const t0 = performance.now();
  return new Promise((resolve, reject) => {
    const worker = new Worker(new URL(`./argjacent-runner.worker.js?v=${WORKER_BUILD}&engine=${ENGINE}`, import.meta.url));
    const finish = () => { try { worker.terminate(); } catch (_) {} };

    worker.onmessage = (e) => {
      const m = e.data;
      if (!m) return;
      if (m.type === 'progress') {
        onProgress?.(m.text);
      } else if (m.type === 'log') {
        // Keep stderr concise: surface warnings, multi-part milestones, and fatal errors
        const txt = String(m.text || '').trim();
        if (!txt) return;
        if (txt.startsWith('aw: warning:')) {
          log?.(txt, 'warn');
        } else if (txt.startsWith('aw: part ') || txt.startsWith('aw: the map ')) {
          log?.(txt, 'info');
        } else if (/^(?:aw|awx|awv):\s+(?!redo \d|\d+ reads|\d+ gene ends|job \d)/.test(txt)) {
          log?.(txt, 'warn');
        }
      } else if (m.type === 'done') {
        finish();
        const seconds = (performance.now() - t0) / 1000;
        resolve({ ...m, seconds });
      } else if (m.type === 'error') {
        finish();
        reject(new Error(m.message || 'ARGjacent worker error'));
      }
    };
    worker.onerror = (err) => {
      finish();
      reject(new Error(err.message || 'ARGjacent worker crashed'));
    };

    worker.postMessage({
      type: 'run',
      engine: ENGINE,
      threads,
      flank,
      maxPaths,
      pairBp,
      tmpRunId,
      genesFasta,
      r1Blob: r1,
      r2Blob: r2,
      r1Name: r1.name || 'r1.fq.gz',
      r2Name: r2.name || 'r2.fq.gz',
      r1Size: r1.size || 0,
      r2Size: r2.size || 0,
    });
  });
}

export async function runArgjacentForResults(files, results, thresholds, opts = {}) {
  const { targets, genesFasta, templateToId, idToMeta } = extractTargetGenesFromResults(results, thresholds, opts);
  if (!targets.length) {
    opts.log?.('ARGjacent skipped: no called resistance or virulence genes to reconstruct flanking context around.', 'info');
    return {
      skipped: true,
      reason: 'no_genes',
      targets: [],
      templateToId,
      idToMeta,
    };
  }
  const out = await runArgjacent(files, genesFasta, opts);
  const c = out.counts || {};
  const parts = [];
  if (c.complete) parts.push(`${c.complete} complete`);
  if (c.partial) parts.push(`${c.partial} partial`);
  if (c.ended) parts.push(`${c.ended} ended`);
  opts.log?.(
    `ARGjacent reconstructed ${out.nContexts} flanking context${out.nContexts === 1 ? '' : 's'} across ${targets.length} gene${targets.length === 1 ? '' : 's'} `
    + `(${parts.join(', ') || 'done'}; ${out.nCertain1kb} ≥1 kb certified; ${out.nPairs} two-sided pair${out.nPairs === 1 ? '' : 's'}) in ${out.seconds.toFixed(1)}s.`,
    'ok',
  );
  const contextResult = {
    ...out,
    skipped: false,
    targets,
    genesFasta,
    templateToId,
    idToMeta,
  };
  if (opts.annotate !== false && (out.nContexts || 0) > 0) {
    try {
      await annotateArgjacentContext(contextResult, {
        onProgress: opts.onProgress,
        log: opts.log,
      });
    } catch (err) {
      opts.log?.(`Flank annotation skipped (${err.message}); certified flanking sequences and GFA are unaffected.`, 'warn');
    }
  }
  return contextResult;
}

export function lookupGeneContext(contextResult, database, template) {
  if (!contextResult || contextResult.skipped || !contextResult.flanksDoc?.genes) return null;
  const id = contextResult.templateToId?.[`${database}\0${template}`] || template;
  const entry = contextResult.flanksDoc.genes[id];
  if (!entry) return null;
  const uiGraph = contextResult.uiGraphs?.[id] || null;
  let gfaSlice = '';
  if (uiGraph?.gid && contextResult.gfaText) {
    const pfx = `${uiGraph.gid}|`;
    const kept = ['H\tVN:Z:1.0'];
    for (const ln of contextResult.gfaText.split('\n')) {
      if ((ln.startsWith('S\t') || ln.startsWith('L\t') || ln.startsWith('P\t')) && ln.slice(2).startsWith(pfx)) {
        kept.push(ln);
      }
    }
    if (kept.length > 1) gfaSlice = kept.join('\n') + '\n';
  }
  let gffSlice = '';
  if (contextResult.annotations?.gff3Text) {
    const seqPrefix = `${id}|`;
    const gLines = ['##gff-version 3'];
    for (const ln of contextResult.annotations.gff3Text.split('\n')) {
      if (ln.startsWith(seqPrefix)) gLines.push(ln);
    }
    if (gLines.length > 1) gffSlice = gLines.join('\n') + '\n';
  }
  const targetEntry = (contextResult.targets || []).find(t => t.id === id) || null;
  return {
    id,
    meta: contextResult.idToMeta?.[id] || { id, gene: id, length: targetEntry?.seq?.length || 0 },
    geneSeq: targetEntry?.seq || '',
    idToMeta: contextResult.idToMeta || {},
    entry,
    pairs: entry.pairs || [],
    uiGraph,
    gfaSlice,
    gffSlice,
    annotations: contextResult.annotations?.byGene?.[id] || [],
    classification: contextResult.annotations?.classifications?.[id] || null,
    flankBp: contextResult.flanksDoc.flank_bp || 10000,
  };
}

export function fmtBp(bp) {
  const n = Number(bp || 0);
  if (n >= 1000) return (n / 1000).toFixed(n % 1000 === 0 ? 0 : 1) + ' kb';
  return `${Math.round(n)} bp`;
}

// Concise one-line prose summary of a gene's certified genomic context for report.js
export function describeGeneContext(ctx, idToMeta = {}) {
  if (!ctx?.entry) return null;
  const { entry, pairs } = ctx;
  const lPaths = entry.left?.paths || [];
  const rPaths = entry.right?.paths || [];
  if (!lPaths.length && !rPaths.length) return null;

  const lBest = lPaths[0] || null;
  const rBest = rPaths[0] || null;
  const lCert = lBest ? lBest.context_len : 0;
  const rCert = rBest ? rBest.context_len : 0;

  const sidePhrase = (sdName, paths, best) => {
    if (!best) return `no ${sdName} reads`;
    const cert = best.context_len;
    const endLen = best.end_len || cert;
    const nCert500 = paths.filter(p => p.context_len >= 500).length;
    const multi = nCert500 >= 2 ? ` (${nCert500} distinct branches)` : '';
    if (cert > 0) {
      const stopNote = (entry[sdName]?.status === 'partial' && best.certain_stop === 'another_locus_on_the_path')
        ? ' to repeat boundary'
        : '';
      return `${fmtBp(cert)} ${sdName}${multi}${stopNote}`;
    }
    if (endLen > 0) return `${fmtBp(endLen)} ${sdName} (gene-end anchored)`;
    return `0 bp certified ${sdName} (${STOP_LABELS[best.certain_stop] || best.certain_stop})`;
  };

  const parts = [`Certified context: ${sidePhrase('upstream', lPaths, lBest)}, ${sidePhrase('downstream', rPaths, rBest)}`];

  if (pairs?.length > 0) {
    const tiers = [...new Set(pairs.map(p => PAIR_TIER_LABELS[p.tier] || p.tier))].join(', ');
    parts.push(`${pairs.length} two-sided locus${pairs.length === 1 ? '' : 'es'} (${tiers})`);
  }

  // Co-localized target genes across certified flanks
  const coGenes = new Map();
  for (const [sdLabel, paths] of [['upstream', lPaths], ['downstream', rPaths]]) {
    for (const p of paths) {
      for (const g of (p.genes || [])) {
        const label = idToMeta[g.gene]?.gene || g.gene;
        const key = `${label}|${sdLabel}`;
        if (!coGenes.has(key) || (g.certain && !coGenes.get(key).certain)) {
          coGenes.set(key, { label, sdLabel, dist: g.from_bp, certain: g.certain });
        }
      }
    }
  }
  if (coGenes.size > 0) {
    const coTxt = [...coGenes.values()]
      .sort((a, b) => a.dist - b.dist)
      .map(c => `${c.label} (${fmtBp(c.dist)} ${c.sdLabel}${c.certain ? '' : ', candidate'})`)
      .join(', ');
    parts.push(`co-localized with ${coTxt}`);
  }

  const cls = ctx.classification || null;
  if (cls && cls.call && cls.call !== 'Unclassified' && !cls.call.startsWith('Short certified flank')) {
    const evTxt = cls.evidence?.length ? ` [${cls.evidence.join(', ')}]` : '';
    parts.push(`${cls.call}${evTxt}`);
  } else if (ctx.annotations?.length) {
    const named = [...new Set(
      ctx.annotations
        .filter(f => f.certified && f.cat !== 'hypothetical' && f.gene && f.gene !== 'orf')
        .sort((a, b) => a.dNear - b.dNear)
        .map(f => f.gene)
    )].slice(0, 5);
    if (named.length) parts.push(`flanking features: ${named.join(', ')}`);
  }

  return {
    text: parts.join(' · ') + '.',
    leftCert: lCert,
    rightCert: rCert,
    nPairs: pairs?.length || 0,
    multiContext: (lPaths.filter(p => p.context_len >= 500).length >= 2) || (rPaths.filter(p => p.context_len >= 500).length >= 2),
    classification: cls,
  };
}
