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

function renderContextPanel(context, displayGene) {
  const { entry, pairs, uiGraph, id } = context;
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
    </div>
  </div>`;

  if (uiGraph) {
    html += renderGfaSvg(uiGraph, entry, displayGene);
  }

  html += `<div class="gv-legend gv-ctx-legend">
    <span><i class="gv-dot" style="background:#d95f02"></i> focal gene</span>
    <span><i class="gv-dot" style="background:#1b9e77"></i> certified flank (<code>certain_bp</code>)</span>
    <span><i class="gv-dot" style="background:#66a61e"></i> gene-end anchored</span>
    <span><i class="gv-dot" style="background:#b3b3b3"></i> unverified candidate beyond cutoff</span>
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

  html += `<div class="gv-ctx-sub"><h4 class="gv-ctx-h">Candidate flanking paths</h4>
    <div class="table-wrap gv-vwrap"><table class="res-table gv-vtable"><thead><tr>
      <th>Side</th><th>ID</th><th>Certified</th><th>Total length</th><th>Depth</th><th>Limit reason</th><th>Co-localized genes</th><th>Sequence</th>
    </tr></thead><tbody>`;

  for (const [sd, label, paths] of [['left', 'Upstream (5′)', lPaths], ['right', 'Downstream (3′)', rPaths]]) {
    paths.forEach((p, idx) => {
      const certNote = p.end_len > p.context_len ? ` (${fmtBp(p.end_len)} end)` : '';
      const stopWhy = p.context_len >= p.flank_len - 30 && p.stop === 'reached_target'
        ? 'reached target'
        : (STOP_LABELS[p.certain_stop] || p.certain_stop);
      const co = (p.genes || []).map(g => `${g.gene} (${g.strand}, ${fmtBp(g.from_bp)}${g.certain ? '' : '?'})`).join(', ') || '—';
      html += `<tr>
        <td>${esc(label)}</td>
        <td><code>${esc(p.id)}</code>${p.main ? ' <span class="rep-tag rep-tag-muted">main</span>' : ''}</td>
        <td><b>${esc(fmtBp(p.context_len))}</b>${esc(certNote)}</td>
        <td>${esc(fmtBp(p.flank_len))}</td>
        <td>${Math.round(p.depth)}×</td>
        <td>${esc(stopWhy)}</td>
        <td>${esc(co)}</td>
        <td><button type="button" class="link-btn gv-copy-one" data-side="${sd}" data-idx="${idx}" title="Copy ${esc(id)}|${sd}|${esc(p.id)} FASTA">Copy (${p.flank_len.toLocaleString('en-US')} bp)</button></td>
      </tr>`;
    });
  }
  html += '</tbody></table></div></div></div>';
  return html;
}

function renderGfaSvg(uiGraph, entry, displayGene) {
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
  const rowGap = nRows <= 4 ? 22 : (nRows <= 8 ? 17 : 13);
  const H = Math.max(118, 52 + (nRows - 1) * rowGap + 34);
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
    return geom;
  };

  const lGeom = assignSideLayout(uiGraph.leftSegs, lPaths, true);
  const rGeom = assignSideLayout(uiGraph.rightSegs, rPaths, false);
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
  const { entry, id } = context;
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
