/* gene-view.js — per-gene detail viewer built entirely from KMA's existing
 * outputs (no extra WASM): consensus sequence (.fsa), template/consensus
 * alignment (.aln), per-base depth (.mat.gz) and variant calls (.vcf.gz),
 * with what the reads say about the gene (hits.js, evidence.js): stretches
 * with no reads, reads pooled from sister alleles, the translation, the
 * closest allele.
 *
 * Everything is parsed lazily and cached on the result object the first time a
 * gene is opened, so large runs don't pay the gunzip/parse cost until needed.
 */

import { describeHit, cardAroUrl } from './genes.js';
import { indexAln, alignmentCheck, alignmentWarning } from './aln-check.js';
import { matrixOf, depthOf } from './evidence.js';
import { listedAt } from './pointfinder.js';
import { STOP_LABELS, PAIR_TIER_LABELS, fmtBp } from './argjacent.js';

// ── Public entry point ──

// row: a parsed .res row (Template, Template_Identity, …, _phenotype).
// result: the runAnalysis result (carries .files with the KMA outputs).
// gene: the gene from hits.js the row belongs to, when there is one: its
// numbers, warnings and notes, and for reads pooled from sister alleles the
// pooled depth and consensus.
// point: for a PointFinder reference gene, { rows, determined, rna,
// mutations } (app.js pointGene): how many of its listed positions were
// read, and the mutations found on it, shown instead of the alignment check
// (a reference gene of the species is not a resistance gene to check).
export function openGeneViewer(row, result, gene = null, point = null, context = null) {
  if (!row || !row.Template) return;
  const template = row.Template;
  const viz = getViz(result);

  const ev = gene?.evidence || null;
  const pooled = !!gene?.pooled && !!ev;
  const consensus = pooled ? pooledConsensusText(ev.consensus) : (viz.fsa?.get(template) || '');
  const alnBlock = viz.aln?.get(template) || '';
  const variants = viz.vcf?.get(template) || [];

  // Depth in template coordinates: matrix rows are 1:1 with template
  // positions (insertion rows are left out, so POS lines up with VCF POS).
  let depth = [];
  if (ev?.depth) depth = Array.from(ev.depth);
  else {
    try { const m = matrixOf(result, template); if (m) depth = Array.from(depthOf(m)); } catch (_) { /* no matrix */ }
  }
  const missing = ev?.missing?.map(g => g.extent) || [];

  const info = describeHit(template, result.database, row);
  buildModal({ template, row, gene, point, context, info, dbLabel: result.dbLabel, consensus, alnBlock, depth, variants, missing, pooled });
}

// The pooled consensus as a sequence (evidence.js consensusColumns shape),
// the way KMA writes its own: calls and inserted bases, no gaps.
function pooledConsensusText(cons) {
  if (!cons) return '';
  let s = cons.insert.get(-1) || '';
  for (let i = 0; i < cons.n; i++) {
    const b = cons.base[i];
    if (b && b !== '-') s += b;
    s += cons.insert.get(i) || '';
  }
  return s;
}

// ── Lazy parse + cache ──

function getViz(result) {
  if (result._viz) return result._viz;
  const files = result.files || {};
  const viz = { fsa: null, aln: null, vcf: null };
  try { if (files['.fsa']) viz.fsa = indexFasta(asText(files['.fsa'])); } catch (_) {}
  try { if (files['.aln']) viz.aln = indexAln(asText(files['.aln'])); } catch (_) {}
  try { if (files['.vcf.gz']) viz.vcf = indexVcf(gunzipText(files['.vcf.gz'])); } catch (_) {}
  result._viz = viz;
  return viz;
}

function asText(info) {
  if (typeof info.data === 'string') return info.data;
  return window.fflate.strFromU8(info.data instanceof Uint8Array ? info.data : new Uint8Array(info.data));
}

function gunzipText(info) {
  const u8 = info.data instanceof Uint8Array ? info.data : new Uint8Array(info.data);
  return window.fflate.strFromU8(window.fflate.gunzipSync(u8));
}

function indexFasta(text) {
  const map = new Map();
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
  return map;
}

// Keep only real differences (KMA writes a gVCF-style line per position).
function indexVcf(text) {
  const map = new Map();
  for (const line of text.split('\n')) {
    if (!line || line[0] === '#') continue;
    const p = line.split('\t');
    const ref = p[3] || '', alt = p[4] || '';
    if (alt === '.' || alt.toUpperCase() === ref.toUpperCase()) continue;
    const info = p[7] || '';
    const fmt = (p[8] || '').split(':');
    const smp = (p[9] || '').split(':');
    const ftIdx = fmt.indexOf('FT');
    map.has(p[0]) || map.set(p[0], []);
    map.get(p[0]).push({
      pos: +p[1] || 0,
      ref,
      alt: alt.toUpperCase(),
      dp: +((info.match(/DP=(\d+)/) || [])[1]) || 0,
      af: +((info.match(/AF=([\d.]+)/) || [])[1]) || 0,
      ft: ftIdx >= 0 ? (smp[ftIdx] || '') : '',
    });
  }
  return map;
}

function variantType(ref, alt) {
  if (alt.includes('-')) return 'del';
  if (ref.length === 1 && alt.length === 1) return 'SNP';
  return 'indel';
}

// ── Modal UI ──

let activeOverlay = null;
let lastFocus = null; // element to give focus back to when the dialog closes

function buildModal({ template, row, gene, point, context, info, dbLabel, consensus, alnBlock, depth, variants, missing = [], pooled = false }) {
  closeViewer();

  const ctxPathsCount = context?.entry
    ? ((context.entry.left?.paths?.length || 0) + (context.entry.right?.paths?.length || 0))
    : 0;
  const haveAny = consensus || alnBlock || depth.length || variants.length || ctxPathsCount > 0;
  const meanDepth = depth.length ? depth.reduce((a, b) => a + b, 0) / depth.length : 0;
  const maxDepth = arrMax(depth);
  // What the reads say about the gene (hits.js), or without it the
  // alignment check alone (aln-check.js).
  let checkLine;
  if (point) {
    checkLine = `<p class="gv-check">PointFinder reads ${point.determined} of the ${point.rows} listed position${point.rows === 1 ? '' : 's'} of this gene${point.rna ? ', on the reads of all its copies together' : ''}.</p>`
      + (point.mutations.length
        ? point.mutations.map(m => `<p class="gv-check gv-check-warn">${esc(m.protein || m.name)}${m.codon ? ` (${esc(m.codon)})` : ''}: ${m.status === 'minority' ? `in ${Math.round(100 * m.share)}% of the reads` : m.status === 'needs' ? `found without ${esc(m.requires || 'the mutation PointFinder requires with it')}` : m.status === 'caution' ? 'found, but PointFinder lists it as under development and AMRFinderPlus does not curate it' : m.status === 'other' ? `a change at this codon that the table does not hold (it lists ${esc(listedAt(m))})` : 'found'}, ${m.depth}× depth. ${esc(m.antibiotics.join(', ') || 'No antibiotic listed')}.</p>`).join('')
        : '<p class="gv-check">No mutation from PointFinder’s table is in the reads.</p>');
  } else if (gene) {
    const ws = gene.warnings || [];
    checkLine = ws.length
      ? ws.map(w => `<p class="gv-check gv-check-warn">Alignment check: ${esc(w)}</p>`).join('')
      : `<p class="gv-check">Alignment check: no stretch of the gene is missing or below 85% identity${gene.evidence?.translation?.status === 'complete' ? ', and its protein is complete' : ''}.</p>`;
    checkLine += (gene.notes || []).map(n => `<p class="gv-check">${esc(n)}</p>`).join('');
  } else {
    const check = alignmentCheck(alnBlock);
    const warning = alignmentWarning(check);
    checkLine = !check ? ''
      : warning ? `<p class="gv-check gv-check-warn">Alignment check: ${esc(warning)} The gene may be truncated or interrupted in this sample, or the reads there may come from a related sequence; see the Alignment tab.</p>`
      : `<p class="gv-check">Alignment check: no stretch of the gene is missing or below 85% identity.</p>`;
  }

  const overlay = document.createElement('div');
  overlay.className = 'gv-overlay';
  overlay.innerHTML = `
    <div class="gv-modal" role="dialog" aria-modal="true" aria-labelledby="gv-title">
      <div class="gv-head">
        <div class="gv-heading">
          <div class="gv-title" id="gv-title">${esc(info.name)}</div>
          <div class="gv-sub">${esc(dbLabel || '')} · <span class="gv-template">${esc(template)}</span></div>
        </div>
        <button class="gv-close" type="button" aria-label="Close">×</button>
      </div>
      <div class="gv-stats">${renderStats(row, gene, meanDepth)}</div>
      ${checkLine}
      ${renderAnnotation(info)}
      <div class="gv-tabs">
        <button class="gv-tab active" type="button" data-tab="cov">Coverage</button>
        <button class="gv-tab" type="button" data-tab="seq">Consensus</button>
        <button class="gv-tab" type="button" data-tab="aln">Alignment</button>
        <button class="gv-tab" type="button" data-tab="var">Variants <span class="gv-count">${variants.length}</span></button>
        ${context ? `<button class="gv-tab" type="button" data-tab="ctx">Context (GFA) <span class="gv-count">${ctxPathsCount}</span></button>` : ''}
      </div>
      <div class="gv-body">
        ${haveAny ? '' : '<p class="empty">No sequence-level data was produced for this hit.</p>'}
        <div class="gv-panel" data-panel="cov">
          ${depth.length
            ? `<div class="gv-cov-meta">Length ${depth.length} bp · mean depth ${meanDepth.toFixed(1)}× · max ${maxDepth}×${pooled ? ` · reads of ${gene.members.length} alleles together` : ''}</div>
               <canvas class="gv-cov"></canvas>
               <div class="gv-legend"><span class="gv-lg-area"></span> depth <span class="gv-lg-mean"></span> mean <span class="gv-lg-var"></span> variant${missing.length ? ' <span class="gv-lg-miss"></span> missing' : ''}</div>`
            : '<p class="empty">No depth matrix available.</p>'}
        </div>
        <div class="gv-panel" data-panel="seq" hidden>
          ${consensus
            ? `<div class="gv-seqtools"><span class="gv-hint">${pooled ? 'Consensus of the reads of all the alleles they were divided between. ' : ''}<span class="gv-lc">lowercase</span> = low-confidence base</span><button class="btn gv-copy" type="button">Copy FASTA</button></div>
               <div class="gv-seq">${renderConsensus(consensus)}</div>`
            : '<p class="empty">No consensus sequence available.</p>'}
        </div>
        <div class="gv-panel" data-panel="aln" hidden>
          ${alnBlock ? `<pre class="gv-aln">${esc(alnBlock)}</pre>` : '<p class="empty">No alignment available.</p>'}
        </div>
        <div class="gv-panel" data-panel="var" hidden>
          ${renderVariants(variants)}
        </div>
        ${context ? `<div class="gv-panel" data-panel="ctx" hidden>${renderContextPanel(context, info.name)}</div>` : ''}
      </div>
    </div>`;

  document.body.appendChild(overlay);
  activeOverlay = overlay;
  lastFocus = document.activeElement;
  overlay.querySelector('.gv-close').focus();

  // Interactions
  overlay.addEventListener('mousedown', (e) => { if (e.target === overlay) closeViewer(); });
  overlay.querySelector('.gv-close').addEventListener('click', closeViewer);
  document.addEventListener('keydown', onKey);

  overlay.querySelectorAll('.gv-tab').forEach(tab => {
    tab.addEventListener('click', () => activateTab(overlay, tab.dataset.tab));
  });

  const copyBtn = overlay.querySelector('.gv-copy');
  if (copyBtn) copyBtn.addEventListener('click', () => {
    const fasta = `>${template}\n${consensus.replace(/(.{60})/g, '$1\n')}\n`;
    navigator.clipboard?.writeText(fasta).then(() => {
      copyBtn.textContent = 'Copied';
      setTimeout(() => { copyBtn.textContent = 'Copy FASTA'; }, 1200);
    });
  });

  if (context) bindContextPanelActions(overlay, context, info.name);

  // Coverage canvas is the default tab — draw once it has layout width.
  if (depth.length) requestAnimationFrame(() => drawCoverage(overlay, depth, variants, meanDepth, missing));
}

// Identity over the aligned part (Query_Identity, what the sliders use) and
// over the whole template (Template_Identity, what ResFinder filters on),
// or for reads pooled from sister alleles the pooled numbers; and how much
// of the gene some read reaches. KMA's p-value is not shown: under -e 1.0
// it is 1.0e-26 for every real hit and says nothing about any of them.
function renderStats(row, gene, meanDepth) {
  const items = [];
  const n = gene?.numbers;
  const qid = n ? n.identity : parseFloat(row.Query_Identity);
  const tid = parseFloat(row.Template_Identity);
  const cov = n ? n.coverage : parseFloat(row.Template_Coverage);
  if (qid != null && !isNaN(qid)) items.push(['Identity (aligned part)', qid.toFixed(1) + '%']);
  if (cov != null && !isNaN(cov)) items.push(['Coverage', cov.toFixed(1) + '%']);
  if (!isNaN(tid) && !gene?.pooled) items.push(['Template identity', tid.toFixed(1) + '%']);
  if (row.Template_length) items.push(['Length', row.Template_length.trim() + ' bp']);
  const d = n?.depth ?? (row.Depth ? parseFloat(row.Depth) : meanDepth);
  if (d != null && !isNaN(d) && d) items.push(['Depth', d.toFixed(1) + '×']);
  const ev = gene?.evidence;
  if (ev) items.push(['Reads reach', `${ev.covered.toLocaleString('en-US')} of ${ev.n.toLocaleString('en-US')} bases`]);
  return items.map(([k, v]) => `<span class="gv-stat"><span class="gv-k">${esc(k)}</span><span class="gv-v">${esc(v)}</span></span>`).join('');
}

// What the gene is: ResFinder's phenotype entry (for CARD, via the ResFinder
// gene it matches), or VFDB's product, factor and category.
function renderAnnotation(info) {
  const items = [];
  if (info.vf) {
    items.push(['Product', esc(info.vf.product)]);
    items.push(['Virulence factor', esc(info.vf.factor)]);
    items.push(['Category', esc(info.vf.category)]);
    items.push(['Reference strain', `<i>${esc(info.vf.organism)}</i>`]);
  }
  if (info.db === 'card_homolog') {
    const url = cardAroUrl(info.aro);
    items.push(['CARD model', esc(info.name) + (url ? ` · <a href="${url}" target="_blank" rel="noopener">ARO:${esc(info.aro)}</a>` : '')]);
    if (info.match === 'name') items.push(['ResFinder gene', esc(info.gene)]);
    else if (info.match === 'family') items.push(['ResFinder gene', `${esc(info.gene)}: not in ResFinder; recognised as a ${esc(info.classes.join(', '))} gene by its family`]);
    else items.push(['ResFinder gene', 'No match. ResFinder has no drug class for this gene.']);
  }
  const p = info.entry;
  if (p) {
    if (p.class) items.push(['Drug class', esc(p.class)]);
    if (p.phenotype) items.push(['Resistance phenotype', esc(p.phenotype)]);
    if (p.mechanism) items.push(['Mechanism', esc(p.mechanism)]);
    const notes = (p.notes || '').split(';').map(s => s.trim()).filter(Boolean).join('; ');
    if (notes) items.push(['Notes', esc(notes)]);
    if (p.requiredGene) items.push(['Required gene', esc(p.requiredGene)]);
    const ref = renderPmid(p.pmid);
    if (ref) items.push(['Reference', ref]);
  }
  if (!items.length) return '';
  return `<dl class="gv-annot">${items.map(([k, v]) => `<dt>${esc(k)}</dt><dd>${v}</dd>`).join('')}</dl>`;
}

function renderPmid(pmid) {
  const raw = (pmid || '').trim();
  if (!raw) return '';
  return raw.split(',').map(tok => {
    const t = tok.trim();
    return /^\d+$/.test(t)
      ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${t}/" target="_blank" rel="noopener">PMID ${t}</a>`
      : esc(t);
  }).join(', ');
}

function renderConsensus(seq) {
  let html = '';
  for (let i = 0; i < seq.length; i += 60) {
    const chunk = esc(seq.slice(i, i + 60)).replace(/[a-z]+/g, m => `<span class="gv-lc">${m}</span>`);
    html += `<div class="gv-seqline"><span class="gv-pos">${i + 1}</span><span class="gv-bases">${chunk}</span></div>`;
  }
  return html;
}

function renderVariants(variants) {
  if (!variants.length) return '<p class="empty">No variants. The consensus matches the reference allele.</p>';
  let html = '<div class="table-wrap gv-vwrap"><table class="res-table gv-vtable"><thead><tr>'
    + '<th>Position</th><th>Change</th><th>Type</th><th>Depth</th><th>Allele freq</th><th>Filter</th>'
    + '</tr></thead><tbody>';
  for (const v of variants) {
    const ftCls = v.ft && v.ft !== 'PASS' ? ' class="gv-lc"' : '';
    html += `<tr><td>${v.pos}</td><td class="gv-change">${esc(v.ref)} → ${esc(v.alt)}</td>`
      + `<td>${variantType(v.ref, v.alt)}</td><td>${v.dp}×</td><td>${(v.af * 100).toFixed(0)}%</td>`
      + `<td${ftCls}>${esc(v.ft || '-')}</td></tr>`;
  }
  return html + '</tbody></table></div>';
}

function activateTab(overlay, name) {
  overlay.querySelectorAll('.gv-tab').forEach(t => t.classList.toggle('active', t.dataset.tab === name));
  overlay.querySelectorAll('.gv-panel').forEach(p => { p.hidden = (p.dataset.panel !== name); });
  // Canvas needs a (re)draw when it first becomes visible with real width.
  if (name === 'cov') {
    const canvas = overlay.querySelector('.gv-cov');
    if (canvas && canvas._draw) requestAnimationFrame(canvas._draw);
  }
}

// Escape closes; Tab cycles inside the dialog so keyboard focus cannot wander
// into the page behind the overlay.
function onKey(e) {
  if (e.key === 'Escape') { closeViewer(); return; }
  if (e.key !== 'Tab' || !activeOverlay) return;
  const focusable = [...activeOverlay.querySelectorAll('button,[href],input,select,textarea,[tabindex]:not([tabindex="-1"])')]
    .filter(el => !el.disabled && el.offsetParent !== null);
  if (!focusable.length) return;
  const first = focusable[0], last = focusable[focusable.length - 1];
  if (e.shiftKey && document.activeElement === first) { e.preventDefault(); last.focus(); }
  else if (!e.shiftKey && document.activeElement === last) { e.preventDefault(); first.focus(); }
}

function closeViewer() {
  if (!activeOverlay) return;
  document.removeEventListener('keydown', onKey);
  activeOverlay.remove();
  activeOverlay = null;
  if (lastFocus && typeof lastFocus.focus === 'function') lastFocus.focus();
  lastFocus = null;
}

// ── Coverage plot ──

function drawCoverage(overlay, depth, variants, mean, missing = []) {
  const canvas = overlay.querySelector('.gv-cov');
  if (!canvas) return;
  const draw = () => {
    const cssW = canvas.clientWidth || 600;
    const cssH = 160;
    const dpr = window.devicePixelRatio || 1;
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, cssW, cssH);

    const padL = 38, padR = 8, padT = 14, padB = 18;
    const w = cssW - padL - padR;
    const h = cssH - padT - padB;
    const n = depth.length;
    const maxD = Math.max(arrMax(depth), 1);
    const x = i => padL + (n <= 1 ? 0 : (i / (n - 1)) * w);
    const y = d => padT + h - (d / maxD) * h;

    // stretches of the gene that are missing from the reads (evidence.js)
    if (missing.length) {
      ctx.fillStyle = 'rgba(200,60,40,0.12)';
      for (const [a, b] of missing) {
        const x0 = x(Math.max(0, a - 1)), x1 = x(Math.min(n - 1, b - 1));
        ctx.fillRect(x0, padT, Math.max(1, x1 - x0), h);
      }
    }

    // baseline + frame
    ctx.strokeStyle = '#ccc';
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(padL, padT + h); ctx.lineTo(padL + w, padT + h);
    ctx.moveTo(padL, padT); ctx.lineTo(padL, padT + h);
    ctx.stroke();

    // depth area
    ctx.beginPath();
    ctx.moveTo(padL, padT + h);
    for (let i = 0; i < n; i++) ctx.lineTo(x(i), y(depth[i]));
    ctx.lineTo(padL + w, padT + h);
    ctx.closePath();
    ctx.fillStyle = 'rgba(0,0,0,0.12)';
    ctx.fill();
    ctx.beginPath();
    for (let i = 0; i < n; i++) (i === 0 ? ctx.moveTo(x(i), y(depth[i])) : ctx.lineTo(x(i), y(depth[i])));
    ctx.strokeStyle = '#666';
    ctx.lineWidth = 1;
    ctx.stroke();

    // mean line
    if (mean > 0) {
      ctx.save();
      ctx.setLineDash([4, 3]);
      ctx.strokeStyle = '#999';
      ctx.beginPath(); ctx.moveTo(padL, y(mean)); ctx.lineTo(padL + w, y(mean)); ctx.stroke();
      ctx.restore();
    }

    // variant ticks
    ctx.fillStyle = '#000';
    ctx.strokeStyle = '#000';
    for (const v of variants) {
      if (v.pos < 1 || v.pos > n) continue;
      const vx = x(v.pos - 1);
      ctx.beginPath(); ctx.moveTo(vx, padT); ctx.lineTo(vx, padT + h); ctx.globalAlpha = 0.35; ctx.stroke(); ctx.globalAlpha = 1;
      ctx.beginPath(); ctx.moveTo(vx - 3, padT - 1); ctx.lineTo(vx + 3, padT - 1); ctx.lineTo(vx, padT + 4); ctx.closePath(); ctx.fill();
    }

    // axis labels
    ctx.fillStyle = '#999';
    const mono = (getComputedStyle(document.documentElement).getPropertyValue('--mono') || '').trim() || 'ui-monospace,Menlo,monospace';
    ctx.font = `11px ${mono}`;
    ctx.textBaseline = 'middle';
    ctx.fillText(String(maxD), 4, padT);
    ctx.fillText('0', 4, padT + h);
    ctx.textBaseline = 'top';
    ctx.fillText('1', padL, padT + h + 4);
    ctx.textAlign = 'right';
    ctx.fillText(String(n), padL + w, padT + h + 4);
    ctx.textAlign = 'left';
  };
  canvas._draw = draw;
  draw();
}

// ── Genomic context & GFA neighborhood diagram ──

const FEAT_PALETTE = {
  replicon:         { color: '#7570b3', label: 'plasmid replicon', prio: 1 },
  conjugation:      { color: '#7570b3', label: 'conjugation / mob', prio: 3 },
  plasmid_backbone: { color: '#8c6bb1', label: 'plasmid backbone', prio: 4 },
  is_tn:            { color: '#e7298a', label: 'IS / transposon', prio: 2 },
  ice_scc:          { color: '#c51b7d', label: 'SCCmec / ICE', prio: 1 },
  integron:         { color: '#d99b00', label: 'integron / attC', prio: 1 },
  phage:            { color: '#a6761d', label: 'prophage', prio: 4 },
  amr_stress:       { color: '#c0392b', label: 'co-selected AMR / stress', prio: 2 },
  chromosomal_core: { color: '#1f78b4', label: 'chromosomal core', prio: 2 },
  trna_hotspot:     { color: '#1f78b4', label: 'tRNA / hotspot', prio: 3 },
  cellular:         { color: '#3b7ea1', label: 'housekeeping ORF', prio: 5 },
  other_mge:        { color: '#8c6bb1', label: 'mobile protein', prio: 4 },
  hypothetical:     { color: '#8c969e', label: 'unannotated ORF', prio: 9 },
};

function featStyle(cat) {
  return FEAT_PALETTE[cat] || FEAT_PALETTE.cellular;
}

function renderContextPanel(context, displayGene) {
  const { entry, pairs, uiGraph, id, annotations = [], classification = null } = context;
  const lPaths = entry?.left?.paths || [];
  const rPaths = entry?.right?.paths || [];
  if (!lPaths.length && !rPaths.length) {
    return '<p class="empty">No flanking reads were recruited around this gene.</p>';
  }

  let html = '<div class="gv-ctx">';
  html += `<div class="gv-seqtools">
    <span class="gv-hint">Compacted GFA v1.0 neighborhood graph · 5′ → 3′ along ${esc(displayGene)}</span>
    <div class="gv-ctx-btns">
      <button class="btn gv-copy-flanks" type="button">Copy flanks FASTA</button>
      ${context.gfaSlice ? '<button class="btn gv-dl-gfa" type="button">Download .gfa</button>' : ''}
      ${context.gffSlice ? '<button class="btn gv-dl-gff" type="button">Download .gff3</button>' : ''}
      ${annotations.length ? '<button class="btn gv-copy-feats" type="button">Copy features TSV</button>' : ''}
    </div>
  </div>`;

  if (classification && classification.call && classification.call !== 'Unclassified') {
    const toneCls = classification.tone && classification.tone !== 'muted' ? ` rep-tag-ctx-${esc(classification.tone)}` : ' rep-tag-muted';
    const badgeHtml = classification.badge
      ? `<span class="rep-tag${toneCls}">${esc(classification.badge)}</span>`
      : '';
    const confHtml = classification.confidence && classification.confidence !== 'low'
      ? `<span class="gv-ctx-conf">${esc(classification.confidence)} confidence</span>`
      : '';
    const evHtml = classification.evidence?.length
      ? `<span class="gv-ctx-ev">Markers: <code>${classification.evidence.map(esc).join('</code>, <code>')}</code></span>`
      : '';
    html += `<div class="gv-ctx-banner">
      <div class="gv-ctx-call">${badgeHtml}<b>${esc(classification.call)}</b>${confHtml}</div>
      ${evHtml}
    </div>`;
  }

  if (uiGraph) {
    html += `<div class="gv-gfa-wrap">${renderGfaSvg(uiGraph, entry, displayGene, annotations)}<div class="gv-svg-tip" hidden></div></div>`;
  }

  const presentCats = new Set(annotations.map(f => f.cat).filter(Boolean));
  let catLegend = '';
  const legendGroups = [
    [['replicon', 'conjugation', 'plasmid_backbone'], '#7570b3', 'plasmid / replicon / transfer'],
    [['is_tn', 'ice_scc'], '#e7298a', 'IS / transposon / SCCmec'],
    [['integron'], '#d99b00', 'integron / attI / attC'],
    [['amr_stress'], '#c0392b', 'co-selected AMR / stress'],
    [['phage'], '#a6761d', 'prophage'],
    [['chromosomal_core', 'trna_hotspot', 'cellular'], '#1f78b4', 'chromosomal / cellular ORF'],
    [['hypothetical'], '#8c969e', 'unannotated ORF'],
  ];
  for (const [keys, color, label] of legendGroups) {
    if (keys.some(k => presentCats.has(k))) {
      catLegend += `<span><i class="gv-dot" style="background:${color}"></i> ${esc(label)}</span>`;
    }
  }

  html += `<div class="gv-legend gv-ctx-legend">
    <span><i class="gv-dot" style="background:#d95f02"></i> focal gene</span>
    <span><i class="gv-dot" style="background:#1b9e77"></i> certified flank (<code>certain_bp</code>)</span>
    <span><i class="gv-dot" style="background:#66a61e"></i> gene-end anchored</span>
    <span><i class="gv-dot" style="background:#b3b3b3"></i> unverified candidate beyond cutoff</span>
    ${catLegend}
  </div>`;

  if (pairs?.length > 0) {
    html += `<div class="gv-ctx-sub"><h4 class="gv-ctx-h">Certified two-sided loci (${pairs.length})</h4><div class="gv-pairs">`;
    for (const pr of pairs) {
      const tierTxt = PAIR_TIER_LABELS[pr.tier] || pr.tier;
      html += `<div class="gv-pair-row">
        <b>${esc(pr.id)}</b> · <code>left:${esc(pr.left_id)}</code> (${fmtBp(pr.left_certain_bp)}, ${pr.left_depth.toFixed(0)}×)
        + <b>${esc(displayGene)}</b> +
        <code>right:${esc(pr.right_id)}</code> (${fmtBp(pr.right_certain_bp)}, ${pr.right_depth.toFixed(0)}×)
        <span class="rep-tag">${esc(tierTxt)}</span>
      </div>`;
    }
    html += '</div></div>';
  }

  if (annotations.length > 0) {
    const nNamed = annotations.filter(f => f.cat !== 'hypothetical').length;
    const nHypo = annotations.length - nNamed;
    html += `<div class="gv-ctx-sub">
      <div class="gv-ctx-subhead">
        <h4 class="gv-ctx-h">Certified flanking features (${annotations.length}${nHypo ? ` · ${nNamed} named, ${nHypo} unannotated ORF${nHypo === 1 ? '' : 's'}` : ''})</h4>
        ${nHypo > 0 && nNamed > 0 ? `<label class="gv-ctx-filter"><input type="checkbox" class="gv-toggle-hypo" checked> Show unannotated ORFs (${nHypo})</label>` : ''}
      </div>
      <div class="table-wrap gv-vwrap"><table class="res-table gv-vtable gv-feat-table"><thead><tr>
        <th>Side · Path</th><th>Distance</th><th>Strand</th><th>Feature</th><th>Category</th><th>Match</th><th>Product · Source</th>
      </tr></thead><tbody>`;
    for (const f of annotations) {
      const st = featStyle(f.cat);
      const isHypo = f.cat === 'hypothetical';
      const sideShort = f.side === 'left' ? '5′ up' : '3′ down';
      const distTxt = `${f.dNear.toLocaleString('en-US')}–${f.dFar.toLocaleString('en-US')} bp`;
      let matchTxt = '—';
      if (f.idKind === 'motif') {
        matchTxt = f.pident != null ? `${f.pident.toFixed(0)}% motif` : 'motif';
      } else if (f.pident != null) {
        const covPart = f.cov != null ? ` · ${f.cov.toFixed(0)}% cov` : '';
        matchTxt = `${f.pident.toFixed(1)}% ${f.idKind || ''}${covPart}`;
      } else if (f.bitscore != null) {
        matchTxt = `score ${f.bitscore}`;
      }
      const srcTxt = f.src ? ` <span class="gv-feat-src">(${esc(f.src)})</span>` : '';
      html += `<tr${isHypo ? ' class="gv-row-hypo"' : ''}>
        <td>${esc(sideShort)} <code>${esc(f.candId)}</code></td>
        <td>${esc(distTxt)}</td>
        <td><code>${esc(f.strand || '+')}</code></td>
        <td><b>${esc(f.gene || f.type)}</b>${f.partial ? ' <span class="rep-tag rep-tag-muted">partial</span>' : ''}</td>
        <td><span class="gv-cat-pill" style="--cat-c:${st.color}">${esc(st.label)}</span></td>
        <td>${esc(matchTxt)}</td>
        <td>${esc(f.product || '')}${srcTxt}</td>
      </tr>`;
    }
    html += '</tbody></table></div></div>';
  }

  html += `<div class="gv-ctx-sub"><h4 class="gv-ctx-h">Candidate flanking paths</h4>
    <div class="table-wrap gv-vwrap"><table class="res-table gv-vtable"><thead><tr>
      <th>Side</th><th>ID</th><th>Certified</th><th>Total length</th><th>Depth</th><th>Limit reason</th><th>Certified features / Co-localized</th><th>Sequence</th>
    </tr></thead><tbody>`;

  for (const [sd, label, paths] of [['left', 'Upstream (5′)', lPaths], ['right', 'Downstream (3′)', rPaths]]) {
    paths.forEach((p, idx) => {
      const certNote = p.end_len > p.context_len ? ` (${fmtBp(p.end_len)} end)` : '';
      const stopWhy = p.context_len >= p.flank_len - 30 && p.stop === 'reached_target'
        ? 'reached target'
        : (STOP_LABELS[p.certain_stop] || p.certain_stop);
      const coItems = (p.genes || []).map(g => `${g.gene} (${g.strand}, ${fmtBp(g.from_bp)}${g.certain ? '' : '?'})`);
      const pathFeats = annotations
        .filter(f => f.side === sd && f.candId === p.id && f.cat !== 'hypothetical' && f.gene)
        .map(f => `${f.gene} (${fmtBp(f.dNear)})`);
      const mergedSummary = [...new Set([...coItems, ...pathFeats])].slice(0, 6).join(', ') || '—';
      html += `<tr>
        <td>${esc(label)}</td>
        <td><code>${esc(p.id)}</code>${p.main ? ' <span class="rep-tag rep-tag-muted">main</span>' : ''}</td>
        <td><b>${esc(fmtBp(p.context_len))}</b>${esc(certNote)}</td>
        <td>${esc(fmtBp(p.flank_len))}</td>
        <td>${Math.round(p.depth)}×</td>
        <td>${esc(stopWhy)}</td>
        <td>${esc(mergedSummary)}</td>
        <td><button type="button" class="link-btn gv-copy-one" data-side="${sd}" data-idx="${idx}" title="Copy ${esc(id)}|${sd}|${esc(p.id)} FASTA">Copy (${p.flank_len.toLocaleString('en-US')} bp)</button></td>
      </tr>`;
    });
  }
  html += '</tbody></table></div></div></div>';
  return html;
}

function renderGfaSvg(uiGraph, entry, displayGene, annotations = []) {
  const W = 820;
  const geneW = 110;
  const padX = 24;
  const sideW = (W - geneW - 2 * padX) / 2;
  const maxLeftBp = Math.max(500, ...uiGraph.leftSegs.map(s => s.d1), 1000);
  const maxRightBp = Math.max(500, ...uiGraph.rightSegs.map(s => s.d1), 1000);
  const maxBp = Math.max(maxLeftBp, maxRightBp);

  const lPaths = entry?.left?.paths || [];
  const rPaths = entry?.right?.paths || [];
  const nRows = Math.max(1, lPaths.length, rPaths.length);
  const hasFeats = annotations.length > 0;
  const rowGap = hasFeats
    ? (nRows <= 4 ? 32 : (nRows <= 8 ? 24 : 18))
    : (nRows <= 4 ? 22 : (nRows <= 8 ? 17 : 13));
  const H = Math.max(hasFeats ? 152 : 118, (hasFeats ? 68 : 52) + (nRows - 1) * rowGap + (hasFeats ? 38 : 34));
  const midY = Math.round((H - 18) / 2);

  const assignSideLayout = (segs, paths, isLeft) => {
    const laneByCand = new Map();
    const m = paths.length;
    paths.forEach((p, idx) => {
      const offset = (idx - (m - 1) / 2) * rowGap;
      laneByCand.set(p.id, midY + offset);
    });
    const geom = new Map();
    const gLeftX = padX + sideW;
    const gRightX = gLeftX + geneW;
    for (const s of segs) {
      const ys = (s.cands || []).map(cid => laneByCand.get(cid)).filter(y => y !== undefined);
      const y = ys.length ? ys.reduce((a, b) => a + b, 0) / ys.length : midY;
      let x0, x1;
      if (isLeft) {
        // Outward d0 -> d1 goes leftward from gLeftX
        x1 = gLeftX - (s.d0 / maxBp) * sideW;
        x0 = gLeftX - (s.d1 / maxBp) * sideW;
      } else {
        // Outward d0 -> d1 goes rightward from gRightX
        x0 = gRightX + (s.d0 / maxBp) * sideW;
        x1 = gRightX + (s.d1 / maxBp) * sideW;
      }
      const sw = Math.max(3.5, Math.min(11, 2.5 + 1.8 * Math.log10(Math.max(1, s.dp || 1))));
      geom.set(s.id, { ...s, x0, x1, y, sw });
    }
    return { geom, laneByCand };
  };

  const { geom: lGeom, laneByCand: lLanes } = assignSideLayout(uiGraph.leftSegs, lPaths, true);
  const { geom: rGeom, laneByCand: rLanes } = assignSideLayout(uiGraph.rightSegs, rPaths, false);
  const gLeftX = padX + sideW;
  const gRightX = gLeftX + geneW;
  const gSegId = `${uiGraph.gid}|GENE`;

  let svg = `<svg class="gv-gfa-svg" viewBox="0 0 ${W} ${H}" role="img" aria-label="Compacted GFA neighborhood graph around ${esc(displayGene)}">`;

  // Subtle distance ruler ticks
  const stepBp = maxBp >= 6000 ? 5000 : (maxBp >= 2000 ? 1000 : 500);
  for (let d = stepBp; d <= maxBp; d += stepBp) {
    const lx = (gLeftX - (d / maxBp) * sideW).toFixed(1);
    const rx = (gRightX + (d / maxBp) * sideW).toFixed(1);
    const lbl = d >= 1000 ? `${d / 1000}kb` : `${d}bp`;
    svg += `<line x1="${lx}" y1="12" x2="${lx}" y2="${H - 22}" stroke="#eee" stroke-width="1"/>`;
    svg += `<text x="${lx}" y="${H - 7}" text-anchor="middle" fill="#888" font-size="10">−${lbl}</text>`;
    svg += `<line x1="${rx}" y1="12" x2="${rx}" y2="${H - 22}" stroke="#eee" stroke-width="1"/>`;
    svg += `<text x="${rx}" y="${H - 7}" text-anchor="middle" fill="#888" font-size="10">+${lbl}</text>`;
  }

  // 0M blunt-end links (curved Bezier connectors at forks)
  const epOf = (sid) => {
    if (sid === gSegId) return { x0: gLeftX, x1: gRightX, y: midY };
    return lGeom.get(sid) || rGeom.get(sid) || null;
  };
  for (const [u, v] of (uiGraph.links || [])) {
    const a = epOf(u), b = epOf(v);
    if (!a || !b) continue;
    const xA = a.x1, yA = a.y, xB = b.x0, yB = b.y;
    if (Math.abs(xA - xB) < 0.5 && Math.abs(yA - yB) < 0.5) continue;
    const mx = ((xA + xB) / 2).toFixed(1);
    svg += `<path d="M ${xA.toFixed(1)} ${yA.toFixed(1)} C ${mx} ${yA.toFixed(1)}, ${mx} ${yB.toFixed(1)}, ${xB.toFixed(1)} ${yB.toFixed(1)}" fill="none" stroke="#888" stroke-width="1.3" stroke-opacity="0.65"/>`;
  }

  // Flanking segments
  for (const seg of [...lGeom.values(), ...rGeom.values()]) {
    const x0 = Math.min(seg.x0, seg.x1), x1 = Math.max(seg.x0, seg.x1);
    const lenPx = Math.max(2.5, x1 - x0);
    const title = `${seg.id} · ${seg.ln.toLocaleString('en-US')} bp (${seg.d0}–${seg.d1} bp from gene) · ${seg.dp.toFixed(1)}× depth · ${seg.tp}`;
    svg += `<line x1="${x0.toFixed(1)}" y1="${seg.y.toFixed(1)}" x2="${(x0 + lenPx).toFixed(1)}" y2="${seg.y.toFixed(1)}" stroke="${seg.cl}" stroke-width="${seg.sw.toFixed(1)}" stroke-linecap="butt"><title>${esc(title)}</title></line>`;
  }

  // Certified flanking features (directional ORF/MGE/replicon arrows & structural motifs)
  if (hasFeats) {
    const plottedMap = new Map();
    for (const f of annotations) {
      if (!f.certified) continue;
      const isLeft = f.side === 'left';
      const geom = isLeft ? lGeom : rGeom;
      const lanes = isLeft ? lLanes : rLanes;

      // Locate primary GFA segment carrying this feature so shared-trunk features sit on the trunk lane
      let bestSeg = null;
      let bestOv = -1;
      for (const seg of geom.values()) {
        if (!(seg.cands || []).includes(f.candId)) continue;
        const ov = Math.min(f.dFar, seg.d1) - Math.max(f.dNear, seg.d0);
        if (ov > bestOv) {
          bestOv = ov;
          bestSeg = seg;
        }
      }
      const laneKey = bestSeg ? bestSeg.id : `${f.side}:${f.candId}`;
      const y = bestSeg ? bestSeg.y : (lanes.get(f.candId) ?? midY);
      const dedupKey = `${f.side}|${laneKey}|${f.dNear}|${f.dFar}|${f.strand}|${f.gene}|${f.cat}`;
      let item = plottedMap.get(dedupKey);
      if (!item) {
        let xStart, xEnd;
        if (isLeft) {
          xStart = gLeftX - (Math.min(f.dFar, maxBp) / maxBp) * sideW;
          xEnd = gLeftX - (Math.min(f.dNear, maxBp) / maxBp) * sideW;
        } else {
          xStart = gRightX + (Math.min(f.dNear, maxBp) / maxBp) * sideW;
          xEnd = gRightX + (Math.min(f.dFar, maxBp) / maxBp) * sideW;
        }
        item = { f, xStart, xEnd, y, cands: new Set([f.candId]) };
        plottedMap.set(dedupKey, item);
      } else {
        item.cands.add(f.candId);
      }
    }

    const plotted = [...plottedMap.values()];
    // Draw unannotated ORFs first, then named CDS/MGEs, then structural motifs on top
    plotted.sort((a, b) => {
      const rank = (x) => (x.f.layer === 'motif' ? 2 : (x.f.cat === 'hypothetical' ? 0 : 1));
      return rank(a) - rank(b) || (a.xStart - b.xStart);
    });

    for (const it of plotted) {
      const { f, xStart, xEnd, y, cands } = it;
      const st = featStyle(f.cat);
      const sideWord = f.side === 'left' ? 'upstream (5′)' : 'downstream (3′)';
      const candList = [...cands].join(', ');
      const matchBits = [];
      if (f.pident != null) matchBits.push(`${f.pident.toFixed(1)}% ${f.idKind === 'motif' ? 'motif' : (f.idKind || 'id')}`);
      if (f.cov != null && f.idKind !== 'motif') matchBits.push(`${f.cov.toFixed(0)}% cov`);
      if (f.evalue != null) matchBits.push(`E=${f.evalue.toExponential(1)}`);
      else if (f.bitscore != null && f.cat === 'hypothetical') matchBits.push(`Prodigal score ${f.bitscore}`);
      if (f.src) matchBits.push(f.src);

      const tipLines = [
        `${f.gene || f.type} (${f.strand || '+'}) · ${st.label}`,
        f.product || '',
        `${f.dNear.toLocaleString('en-US')}–${f.dFar.toLocaleString('en-US')} bp ${sideWord} · path ${candList}`,
        matchBits.join(' · '),
      ].filter(Boolean);
      const tipAttr = esc(tipLines.join('\n'));
      const clsHypo = f.cat === 'hypothetical' ? ' gv-svg-hypo' : '';

      if (f.layer === 'motif') {
        const cx = (xStart + xEnd) / 2;
        const hw = Math.max(3.5, (xEnd - xStart) / 2);
        const hh = 6.2;
        const pts = `${cx.toFixed(1)},${(y - hh).toFixed(1)} ${(cx + hw).toFixed(1)},${y.toFixed(1)} ${cx.toFixed(1)},${(y + hh).toFixed(1)} ${(cx - hw).toFixed(1)},${y.toFixed(1)}`;
        svg += `<polygon class="gv-svg-feat${clsHypo}" data-feat-tip="${tipAttr}" points="${pts}" fill="${st.color}" stroke="#fff" stroke-width="0.9"><title>${tipAttr}</title></polygon>`;
      } else {
        const w = Math.max(4.5, xEnd - xStart);
        const cx = (xStart + xEnd) / 2;
        const x0 = xEnd - xStart < 4.5 ? cx - w / 2 : xStart;
        const x1 = x0 + w;
        const hh = f.cat === 'hypothetical' ? 4.3 : 5.6;
        const headW = Math.min(6.5, w * 0.55);
        let pts;
        if (f.strand === '-') {
          const nx = x0 + headW;
          pts = `${x0.toFixed(1)},${y.toFixed(1)} ${nx.toFixed(1)},${(y - hh).toFixed(1)} ${x1.toFixed(1)},${(y - hh).toFixed(1)} ${x1.toFixed(1)},${(y + hh).toFixed(1)} ${nx.toFixed(1)},${(y + hh).toFixed(1)}`;
        } else {
          const nx = x1 - headW;
          pts = `${x0.toFixed(1)},${(y - hh).toFixed(1)} ${nx.toFixed(1)},${(y - hh).toFixed(1)} ${x1.toFixed(1)},${y.toFixed(1)} ${nx.toFixed(1)},${(y + hh).toFixed(1)} ${x0.toFixed(1)},${(y + hh).toFixed(1)}`;
        }
        svg += `<polygon class="gv-svg-feat${clsHypo}" data-feat-tip="${tipAttr}" points="${pts}" fill="${st.color}" fill-opacity="${f.cat === 'hypothetical' ? '0.78' : '0.94'}" stroke="#fff" stroke-width="0.8"><title>${tipAttr}</title></polygon>`;
      }
    }

    // Place crisp non-overlapping text labels above named features sorted by biological priority
    const labelCandidates = plotted
      .filter(it => it.f.cat !== 'hypothetical' && it.f.gene && it.f.gene !== 'orf')
      .sort((a, b) => (featStyle(a.f.cat).prio - featStyle(b.f.cat).prio) || ((b.xEnd - b.xStart) - (a.xEnd - a.xStart)));

    const occupiedByLane = new Map(); // roundedY -> [[xMin, xMax], ...]
    for (const it of labelCandidates) {
      const rawLbl = it.f.gene;
      const lbl = rawLbl.length > 13 ? rawLbl.slice(0, 12) + '…' : rawLbl;
      const estW = lbl.length * 5.6 + 6;
      const cx = (it.xStart + it.xEnd) / 2;
      const lx0 = cx - estW / 2;
      const lx1 = cx + estW / 2;
      // Avoid clipping page edges or colliding with the central focal gene box
      if (lx0 < 4 || lx1 > W - 4) continue;
      if (lx1 > gLeftX - 4 && lx0 < gRightX + 4 && Math.abs(it.y - midY) < 18) continue;

      const laneId = Math.round(it.y / 14);
      const occ = occupiedByLane.get(laneId) || [];
      if (occ.some(([a, b]) => lx0 < b && lx1 > a)) continue;
      occ.push([lx0 - 3, lx1 + 3]);
      occupiedByLane.set(laneId, occ);

      const ly = (it.y - 8.2).toFixed(1);
      svg += `<text class="gv-svg-lbl" x="${cx.toFixed(1)}" y="${ly}" text-anchor="middle" fill="#222" font-size="9.5" font-weight="600">${esc(lbl)}</text>`;
    }
  }

  // Central focal gene arrow (5' -> 3')
  const gh = 22;
  const gy0 = midY - gh / 2, gy1 = midY + gh / 2;
  const tipX = gRightX, notchX = gRightX - 10;
  const gTitle = `${displayGene} · ${uiGraph.geneLen.toLocaleString('en-US')} bp · ${uiGraph.geneDepth.toFixed(1)}× depth`;
  svg += `<polygon points="${gLeftX.toFixed(1)},${gy0.toFixed(1)} ${notchX.toFixed(1)},${gy0.toFixed(1)} ${tipX.toFixed(1)},${midY.toFixed(1)} ${notchX.toFixed(1)},${gy1.toFixed(1)} ${gLeftX.toFixed(1)},${gy1.toFixed(1)}" fill="#d95f02"><title>${esc(gTitle)}</title></polygon>`;
  const shortLbl = displayGene.length > 14 ? displayGene.slice(0, 13) + '…' : displayGene;
  svg += `<text x="${((gLeftX + notchX) / 2).toFixed(1)}" y="${(midY + 4).toFixed(1)}" text-anchor="middle" fill="#fff" font-size="11" font-weight="600">${esc(shortLbl)}</text>`;
  svg += '</svg>';
  return svg;
}

function bindContextPanelActions(overlay, context, displayGene) {
  const { entry, id, annotations = [] } = context;
  const copyAll = overlay.querySelector('.gv-copy-flanks');
  if (copyAll) {
    copyAll.addEventListener('click', () => {
      const lines = [];
      for (const sd of ['left', 'right']) {
        for (const p of (entry?.[sd]?.paths || [])) {
          lines.push(`>${id}|${sd}|${p.id} len=${p.flank_len} certain=${p.context_len} depth=${Math.round(p.depth)} stop=${p.stop}`);
          for (let i = 0; i < p.flank.length; i += 80) lines.push(p.flank.slice(i, i + 80));
        }
      }
      navigator.clipboard?.writeText(lines.join('\n') + '\n').then(() => {
        copyAll.textContent = 'Copied';
        setTimeout(() => { copyAll.textContent = 'Copy flanks FASTA'; }, 1200);
      });
    });
  }

  const dlGfa = overlay.querySelector('.gv-dl-gfa');
  if (dlGfa && context.gfaSlice) {
    dlGfa.addEventListener('click', () => {
      const a = document.createElement('a');
      a.href = URL.createObjectURL(new Blob([context.gfaSlice], { type: 'text/plain' }));
      a.download = `${displayGene.replace(/[^A-Za-z0-9._-]+/g, '_')}.gfa`;
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 10000);
    });
  }

  const dlGff = overlay.querySelector('.gv-dl-gff');
  if (dlGff && context.gffSlice) {
    dlGff.addEventListener('click', () => {
      const a = document.createElement('a');
      a.href = URL.createObjectURL(new Blob([context.gffSlice], { type: 'text/plain' }));
      a.download = `${displayGene.replace(/[^A-Za-z0-9._-]+/g, '_')}_annotations.gff3`;
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 10000);
    });
  }

  const copyFeats = overlay.querySelector('.gv-copy-feats');
  if (copyFeats && annotations.length) {
    copyFeats.addEventListener('click', () => {
      const hdr = 'gene\tside\tpath_id\tfrom_gene_bp\tto_gene_bp\tstrand\ttype\tfeature\tcategory\tidentity_pct\tcoverage_pct\tsource_db\tproduct\tcertified';
      const rows = annotations.map(f => [
        displayGene, f.side, f.candId, f.dNear, f.dFar, f.strand || '+', f.type,
        f.gene || '', f.cat || '', f.pident ?? '', f.cov ?? '', f.src || '',
        (f.product || '').replace(/[\t\r\n]+/g, ' '), 'yes',
      ].join('\t'));
      navigator.clipboard?.writeText([hdr, ...rows].join('\n') + '\n').then(() => {
        copyFeats.textContent = 'Copied';
        setTimeout(() => { copyFeats.textContent = 'Copy features TSV'; }, 1200);
      });
    });
  }

  // Toggle unannotated ORFs in both the table and the SVG
  const hypoToggle = overlay.querySelector('.gv-toggle-hypo');
  if (hypoToggle) {
    hypoToggle.addEventListener('change', () => {
      const hide = !hypoToggle.checked;
      overlay.querySelector('.gv-ctx')?.classList.toggle('gv-hide-hypo', hide);
    });
  }

  // Interactive floating hover tooltip over SVG features
  const wrap = overlay.querySelector('.gv-gfa-wrap');
  const tipEl = overlay.querySelector('.gv-svg-tip');
  if (wrap && tipEl) {
    wrap.addEventListener('pointermove', (e) => {
      const target = e.target.closest?.('[data-feat-tip]');
      if (!target) {
        tipEl.hidden = true;
        return;
      }
      const lines = (target.getAttribute('data-feat-tip') || '').split('\n');
      tipEl.innerHTML = lines.map((ln, idx) => idx === 0 ? `<b>${esc(ln)}</b>` : `<span>${esc(ln)}</span>`).join('');
      tipEl.hidden = false;
      const rect = wrap.getBoundingClientRect();
      const left = Math.min(Math.max(8, e.clientX - rect.left + 12), Math.max(8, rect.width - 260));
      const top = Math.max(6, e.clientY - rect.top - tipEl.offsetHeight - 10);
      tipEl.style.left = `${left}px`;
      tipEl.style.top = `${top}px`;
    });
    wrap.addEventListener('pointerleave', () => { tipEl.hidden = true; });
  }

  overlay.querySelectorAll('.gv-copy-one').forEach((btn) => {
    btn.addEventListener('click', () => {
      const sd = btn.dataset.side;
      const idx = Number(btn.dataset.idx);
      const p = entry?.[sd]?.paths?.[idx];
      if (!p) return;
      const lines = [`>${id}|${sd}|${p.id} len=${p.flank_len} certain=${p.context_len} depth=${Math.round(p.depth)} stop=${p.stop}`];
      for (let i = 0; i < p.flank.length; i += 80) lines.push(p.flank.slice(i, i + 80));
      const orig = btn.textContent;
      navigator.clipboard?.writeText(lines.join('\n') + '\n').then(() => {
        btn.textContent = 'Copied';
        setTimeout(() => { btn.textContent = orig; }, 1200);
      });
    });
  });
}

// ── util ──

function arrMax(arr) {
  let m = 0;
  for (let i = 0; i < arr.length; i++) if (arr[i] > m) m = arr[i];
  return m;
}

function esc(s) {
  return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}
