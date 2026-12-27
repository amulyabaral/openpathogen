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

// Renders the per-gene detail viewer directly inside `container` (filling the
// results card window rather than popping a modal overlay). Returns a small
// controller { setNerdMode(on), activateTab(name), destroy() }.
export function renderGeneView(container, {
  row, result, gene = null, point = null, context = null, extras = null,
  nerdMode = false, onRequestNerdTab = null,
}) {
  if (!container || !row || !row.Template) return null;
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
  return mountInWindow(container, {
    template, row, gene, point, context, extras, info, dbLabel: result.dbLabel,
    consensus, alnBlock, depth, variants, missing, pooled, nerdMode, onRequestNerdTab,
  });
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

// ── In-window Gene Detail UI ──

function ctxBadgeFromSummary(ctxSummary) {
  const cls = ctxSummary?.classification;
  if (!cls?.badge) return '';
  const toneCls = cls.tone && cls.tone !== 'muted' ? ` rep-tag-ctx-${esc(cls.tone)}` : ' rep-tag-muted';
  return `<span class="rep-tag${toneCls}">${esc(cls.badge)}</span>`;
}

function mountInWindow(container, {
  template, row, gene, point, context, extras, info, dbLabel,
  consensus, alnBlock, depth, variants, missing = [], pooled = false,
  nerdMode = false, onRequestNerdTab = null,
}) {
  const ctxSummarySpan = context ? certifiedSpanSummary(context) : null;
  const meanDepth = depth.length ? depth.reduce((a, b) => a + b, 0) / depth.length : 0;
  const maxDepth = arrMax(depth);
  const displayName = extras?.displayName || info.name;

  let checkHtml = '';
  let hasWarn = false;
  if (point) {
    checkHtml = `<p class="gv-check">PointFinder reads ${point.determined} of the ${point.rows} listed position${point.rows === 1 ? '' : 's'} of this gene${point.rna ? ', on the reads of all its copies together' : ''}.</p>`
      + (point.mutations.length
        ? point.mutations.map(m => `<p class="gv-check gv-check-warn">${esc(m.protein || m.name)}${m.codon ? ` (${esc(m.codon)})` : ''}: ${m.status === 'minority' ? `in ${Math.round(100 * m.share)}% of the reads` : m.status === 'needs' ? `found without ${esc(m.requires || 'the mutation PointFinder requires with it')}` : m.status === 'caution' ? 'found, but PointFinder lists it as under development and AMRFinderPlus does not curate it' : m.status === 'other' ? `a change at this codon that the table does not hold (it lists ${esc(listedAt(m))})` : 'found'}, ${m.depth}× depth. ${esc(m.antibiotics.join(', ') || 'No antibiotic listed')}.</p>`).join('')
        : '<p class="gv-check">No mutation from PointFinder’s table is in the reads.</p>');
  } else if (gene) {
    const ws = gene.warnings || [];
    hasWarn = ws.length > 0;
    const alnLink = alnBlock ? ' <button type="button" class="gv-check-act" data-open-aln>View alignment</button>' : '';
    checkHtml = ws.length
      ? ws.map((w, idx) => `<p class="gv-check gv-check-warn">Alignment check: ${esc(w)}${idx === ws.length - 1 ? alnLink : ''}</p>`).join('')
      : `<p class="gv-check gv-nerd-only">Alignment check: no stretch of the gene is missing or below 85% identity${gene.evidence?.translation?.status === 'complete' ? ', and its protein is complete' : ''}.</p>`;
    checkHtml += (gene.notes || []).map(n => `<p class="gv-check">${esc(n)}</p>`).join('');
  } else {
    const check = alignmentCheck(alnBlock);
    const warning = alignmentWarning(check);
    hasWarn = !!warning;
    const alnLink = alnBlock ? ' <button type="button" class="gv-check-act" data-open-aln>View alignment</button>' : '';
    checkHtml = !check ? ''
      : warning ? `<p class="gv-check gv-check-warn">Alignment check: ${esc(warning)}${alnLink}</p>`
      : '<p class="gv-check gv-nerd-only">Alignment check: no stretch of the gene is missing or below 85% identity.</p>';
  }

  const tags = [
    extras?.tag ? `<span class="rep-tag${extras.kind === 'partial' ? ' rep-tag-muted' : ''}">${esc(extras.tag)}</span>` : '',
    extras?.intrinsicNote ? '<span class="rep-tag rep-tag-muted">intrinsic</span>' : '',
    ctxBadgeFromSummary(extras?.ctxSummary),
    hasWarn ? '<span class="rep-tag rep-tag-warn">check alignment</span>' : '',
  ].filter(Boolean).join('');

  const dbsLine = extras?.mergedDbs?.length ? extras.mergedDbs.join(', ') : (dbLabel || '');

  const cabbageHtml = extras?.cabbageHtml?.length
    ? `<div class="gv-cabbage">${extras.cabbageHtml.map(p => `<p>${p}</p>`).join('')}</div>`
    : '';

  const ctxPreviewHtml = context && extras?.ctxSummary
    ? `<div class="gv-ctx-preview">
        <div class="gv-ctx-preview-text">
          <div class="gv-ctx-preview-head">${ctxBadgeFromSummary(extras.ctxSummary)}<span>${esc(extras.ctxSummary.classification?.call || 'Genomic context')}</span></div>
          <div class="gv-ctx-preview-sub">${esc(extras.ctxSummary.text)}</div>
        </div>
        <button type="button" class="btn gv-ctx-jump" data-jump-tab="ctx">Flanking map →</button>
      </div>`
    : (context && ctxSummarySpan
      ? `<div class="gv-ctx-preview">
          <div class="gv-ctx-preview-text">
            <div class="gv-ctx-preview-head">Certified flanking sequence (${esc(ctxSummarySpan.tabBadge)})</div>
            <div class="gv-ctx-preview-sub">Inspect annotated neighboring genes and mobile genetic elements.</div>
          </div>
          <button type="button" class="btn gv-ctx-jump" data-jump-tab="ctx">Flanking map →</button>
        </div>`
      : '');

  container.innerHTML = `
    <div class="gv-tabs" role="tablist">
      <button class="gv-tab active" type="button" role="tab" aria-selected="true" data-tab="overview">Overview</button>
      ${context ? `<button class="gv-tab" type="button" role="tab" aria-selected="false" data-tab="ctx">Context <span class="gv-count">${esc(ctxSummarySpan?.tabBadge || '0 bp')}</span></button>` : ''}
      <button class="gv-tab" type="button" role="tab" aria-selected="false" data-tab="cov">Coverage</button>
      <button class="gv-tab" type="button" role="tab" aria-selected="false" data-tab="var">Variants <span class="gv-count">${variants.length}</span></button>
      <button class="gv-tab gv-nerd-tab" type="button" role="tab" aria-selected="false" data-tab="seq">Consensus</button>
      <button class="gv-tab gv-nerd-tab" type="button" role="tab" aria-selected="false" data-tab="aln">Alignment</button>
    </div>
    <div class="gv-body">
      <div class="gv-panel gv-overview" data-panel="overview">
        <div class="gv-overview-head">
          <div class="gv-title-row"><h2 class="gv-title">${esc(displayName)}</h2>${tags}</div>
          <div class="gv-sub">${esc(dbsLine)}<span class="gv-nerd-only"> · <span class="gv-template">${esc(template)}</span></span></div>
        </div>
        <div class="gv-stats">${renderStats(row, gene, meanDepth, extras)}</div>
        ${checkHtml ? `<div class="gv-checks">${checkHtml}</div>` : ''}
        ${renderAnnotation(info, extras)}
        ${cabbageHtml}
        ${ctxPreviewHtml}
      </div>
      ${context ? `<div class="gv-panel" data-panel="ctx" hidden>${renderContextPanel(context, displayName, consensus, meanDepth)}</div>` : ''}
      <div class="gv-panel" data-panel="cov" hidden>
        ${depth.length
          ? `<div class="gv-cov-meta">Length ${depth.length} bp · mean depth ${meanDepth.toFixed(1)}× · max ${maxDepth}×${pooled ? ` · reads of ${gene.members.length} alleles together` : ''}</div>
             <canvas class="gv-cov"></canvas>
             <div class="gv-legend"><span class="gv-lg-area"></span> depth <span class="gv-lg-mean"></span> mean <span class="gv-lg-var"></span> variant${missing.length ? ' <span class="gv-lg-miss"></span> missing' : ''}</div>`
          : '<p class="empty">No depth matrix available.</p>'}
      </div>
      <div class="gv-panel" data-panel="var" hidden>
        ${renderVariants(variants)}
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
    </div>`;

  const bodyEl = container.querySelector('.gv-body');
  let activeTab = 'overview';
  let covDrawn = false;
  let resizeObs = null;

  const drawCovIfReady = () => {
    if (!depth.length) return;
    const canvas = container.querySelector('.gv-cov');
    if (!canvas || canvas.clientWidth === 0) return;
    if (!covDrawn) {
      drawCoverage(container, depth, variants, meanDepth, missing);
      covDrawn = true;
    } else if (canvas._draw) {
      canvas._draw();
    }
  };

  if (depth.length && typeof ResizeObserver !== 'undefined') {
    const canvas = container.querySelector('.gv-cov');
    if (canvas) {
      resizeObs = new ResizeObserver(() => {
        if (activeTab === 'cov') drawCovIfReady();
      });
      resizeObs.observe(canvas);
    }
  }

  function activateTab(name) {
    const tabBtn = container.querySelector(`.gv-tab[data-tab="${name}"]`);
    if (!tabBtn) return;
    activeTab = name;
    container.querySelectorAll('.gv-tab').forEach(t => {
      const on = t.dataset.tab === name;
      t.classList.toggle('active', on);
      t.setAttribute('aria-selected', String(on));
    });
    container.querySelectorAll('.gv-panel').forEach(p => {
      p.hidden = (p.dataset.panel !== name);
    });
    if (bodyEl) bodyEl.scrollTop = 0;
    if (name === 'cov') requestAnimationFrame(drawCovIfReady);
  }

  container.querySelectorAll('.gv-tab').forEach(tab => {
    tab.addEventListener('click', () => activateTab(tab.dataset.tab));
  });

  container.querySelectorAll('[data-jump-tab]').forEach(btn => {
    btn.addEventListener('click', () => activateTab(btn.dataset.jumpTab));
  });

  container.querySelectorAll('[data-open-aln]').forEach(btn => {
    btn.addEventListener('click', () => {
      if (onRequestNerdTab) onRequestNerdTab('aln');
      else activateTab('aln');
    });
  });

  const copyBtn = container.querySelector('.gv-copy');
  if (copyBtn) copyBtn.addEventListener('click', () => {
    const fasta = `>${template}\n${consensus.replace(/(.{60})/g, '$1\n')}\n`;
    navigator.clipboard?.writeText(fasta).then(() => {
      copyBtn.textContent = 'Copied';
      setTimeout(() => { copyBtn.textContent = 'Copy FASTA'; }, 1200);
    });
  });

  if (context) bindContextPanelActions(container, context, displayName, consensus);

  return {
    setNerdMode(on) {
      if (!on && (activeTab === 'seq' || activeTab === 'aln')) activateTab('overview');
    },
    getActiveTab() {
      return activeTab;
    },
    activateTab,
    destroy() {
      resizeObs?.disconnect();
      resizeObs = null;
    },
  };
}

// Identity over the aligned part (Query_Identity, what the sliders use) and
// over the whole template (Template_Identity, what ResFinder filters on),
// or for reads pooled from sister alleles the pooled numbers; and how much
// of the gene some read reaches. KMA's p-value is not shown: under -e 1.0
// it is 1.0e-26 for every real hit and says nothing about any of them.
function renderStats(row, gene, meanDepth, extras = null) {
  const items = [];
  const n = gene?.numbers;
  const qid = n ? n.identity : parseFloat(row.Query_Identity);
  const tid = parseFloat(row.Template_Identity);
  const cov = n ? n.coverage : parseFloat(row.Template_Coverage);
  if (qid != null && !isNaN(qid)) items.push(['Identity', qid.toFixed(1) + '%', false]);
  if (cov != null && !isNaN(cov)) items.push(['Coverage', cov.toFixed(1) + '%', false]);
  const d = n?.depth ?? (row.Depth ? parseFloat(row.Depth) : meanDepth);
  if (d != null && !isNaN(d) && d) items.push(['Depth', d.toFixed(1) + '×', false]);
  const ab = extras?.abundance;
  if (ab?.rel != null) items.push(['Rel. abund.', ab.rel < 0.1 ? '<0.1%' : ab.rel.toFixed(1) + '%', false]);
  if (ab?.fpkm != null) items.push(['FPKM', ab.fpkm >= 10000 ? (ab.fpkm / 1000).toFixed(1) + 'k' : ab.fpkm >= 100 ? Math.round(ab.fpkm).toLocaleString('en-US') : ab.fpkm.toFixed(1), false]);
  if (ab?.clr != null && !ab.clrSingleton) items.push(['CLR', (ab.clr > 0.004 ? '+' : ab.clr < -0.004 ? '−' : '') + Math.abs(ab.clr).toFixed(2), false]);
  if (row.Template_length) items.push(['Length', row.Template_length.trim() + ' bp', false]);
  if (!isNaN(tid) && !gene?.pooled) items.push(['Template identity', tid.toFixed(1) + '%', true]);
  const ev = gene?.evidence;
  if (ev) items.push(['Reads reach', `${ev.covered.toLocaleString('en-US')} / ${ev.n.toLocaleString('en-US')} bp`, true]);
  return items.map(([k, v, nerd]) => `<span class="gv-stat${nerd ? ' gv-nerd-only' : ''}"><span class="gv-k">${esc(k)}</span><span class="gv-v">${esc(v)}</span></span>`).join('');
}

// What the gene is: ResFinder's phenotype entry (for CARD, via the ResFinder
// gene it matches), or VFDB's product, factor and category.
function renderAnnotation(info, extras = null) {
  const items = [];
  if (info.vf) {
    items.push(['Product', esc(info.vf.product)]);
    items.push(['Virulence factor', esc(info.vf.factor)]);
    items.push(['Category', esc(info.vf.category)]);
    items.push(['Reference strain', `<i>${esc(info.vf.organism)}</i>`]);
  }
  if (extras?.drugGroups?.length) {
    items.push(['Drug class', esc(extras.drugGroups.map(g => g.label).join(', '))]);
    const drugsLine = extras.drugGroups.length === 1
      ? extras.drugGroups[0].drugs
      : extras.drugGroups.map(g => `${g.label}: ${g.drugs}`).join('; ');
    items.push(['Antibiotics', esc(drugsLine)]);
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
    if (!extras?.drugGroups?.length && p.class) items.push(['Drug class', esc(p.class)]);
    if (!extras?.drugGroups?.length && p.phenotype) items.push(['Resistance phenotype', esc(p.phenotype)]);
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

// ── Coverage plot ──

function drawCoverage(container, depth, variants, mean, missing = []) {
  const canvas = container.querySelector('.gv-cov');
  if (!canvas) return;
  const draw = () => {
    const cssW = canvas.clientWidth || 600;
    const cssH = canvas.clientHeight || 180;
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

// ── Certified genomic context & linear operon map ──

const MGE_CATS = new Set(['replicon', 'conjugation', 'plasmid_backbone', 'is_tn', 'ice_scc', 'integron', 'phage', 'other_mge']);

const FEAT_PALETTE = {
  replicon:         { color: '#5c54a4', text: '#433b84', label: 'plasmid replicon', shortTag: 'plasmid', isMge: true, prio: 1 },
  conjugation:      { color: '#5c54a4', text: '#433b84', label: 'conjugative transfer', shortTag: 'conjugation', isMge: true, prio: 2 },
  plasmid_backbone: { color: '#6e66b3', text: '#4a438a', label: 'plasmid maintenance', shortTag: 'plasmid', isMge: true, prio: 3 },
  is_tn:            { color: '#c2185b', text: '#9c1148', label: 'IS / transposon', shortTag: 'MGE · IS/Tn', isMge: true, prio: 1 },
  ice_scc:          { color: '#8e24aa', text: '#6a1b80', label: 'SCCmec / ICE', shortTag: 'MGE · ICE', isMge: true, prio: 1 },
  integron:         { color: '#b7791f', text: '#8c580c', label: 'integron', shortTag: 'MGE · integron', isMge: true, prio: 1 },
  phage:            { color: '#795548', text: '#5d4037', label: 'prophage', shortTag: 'MGE · phage', isMge: true, prio: 2 },
  other_mge:        { color: '#6e66b3', text: '#4a438a', label: 'mobile element', shortTag: 'MGE', isMge: true, prio: 3 },
  amr_stress:       { color: '#b83b2a', text: '#8f291b', label: 'co-selected AMR / stress', shortTag: 'AMR / stress', isMge: false, prio: 2 },
  chromosomal_core: { color: '#2b6cb0', text: '#1e4e8c', label: 'chromosomal marker', shortTag: 'chromosomal', isMge: false, prio: 3 },
  trna_hotspot:     { color: '#2b6cb0', text: '#1e4e8c', label: 'tRNA / hotspot', shortTag: 'tRNA', isMge: false, prio: 3 },
  cellular:         { color: '#64748b', text: '#334155', label: 'housekeeping gene', shortTag: 'cellular', isMge: false, prio: 5 },
  hypothetical:     { color: '#cbd5e1', text: '#64748b', label: 'predicted ORF', shortTag: 'ORF', isMge: false, prio: 9 },
};

function featStyle(cat) {
  return FEAT_PALETTE[cat] || FEAT_PALETTE.cellular;
}

function certifiedSpanSummary(context) {
  const entry = context?.entry;
  if (!entry) return null;
  const lPaths = entry.left?.paths || [];
  const rPaths = entry.right?.paths || [];
  if (!lPaths.length && !rPaths.length) return null;
  const maxL = Math.max(0, ...lPaths.map(p => p.context_len || 0));
  const maxR = Math.max(0, ...rPaths.map(p => p.context_len || 0));
  const totalCert = maxL + maxR;
  return {
    maxL,
    maxR,
    totalCert,
    tabBadge: totalCert > 0 ? `+${fmtBp(totalCert)}` : '0 bp',
  };
}

// Assemble deduplicated, strictly certified [left_certified + focal_gene + right_certified]
// linear locus tracks (ignoring unverified candidate forks beyond certain_bp).
function buildCertifiedLoci(context, geneSeq, geneLen) {
  const { entry, pairs = [], annotations = [], idToMeta = {} } = context;
  const lPaths = entry?.left?.paths || [];
  const rPaths = entry?.right?.paths || [];
  const lById = new Map(lPaths.map(p => [p.id, p]));
  const rById = new Map(rPaths.map(p => [p.id, p]));

  const certLeftSlice = (lp) => {
    const c = Math.max(0, Math.min(lp?.flank?.length || 0, Math.trunc(lp?.context_len || 0)));
    return c > 0 ? lp.flank.slice(lp.flank.length - c) : '';
  };
  const certRightSlice = (rp) => {
    const c = Math.max(0, Math.min(rp?.flank?.length || 0, Math.trunc(rp?.context_len || 0)));
    return c > 0 ? rp.flank.slice(0, c) : '';
  };

  const distinctL = new Set(lPaths.map(certLeftSlice).filter(Boolean));
  const distinctR = new Set(rPaths.map(certRightSlice).filter(Boolean));

  const rawLoci = [];
  const seenSeqKey = new Set();
  const usedLeftSeqs = new Set();
  const usedRightSeqs = new Set();

  // 1. Phased two-sided certified pairs
  for (const pr of pairs) {
    const lp = lById.get(pr.left_id) || null;
    const rp = rById.get(pr.right_id) || null;
    const lSeq = certLeftSlice(lp);
    const rSeq = certRightSlice(rp);
    if (!lSeq && !rSeq) continue;
    const key = `${lSeq}\0${rSeq}`;
    if (seenSeqKey.has(key)) continue;
    seenSeqKey.add(key);
    if (lSeq) usedLeftSeqs.add(lSeq);
    if (rSeq) usedRightSeqs.add(rSeq);
    rawLoci.push({
      lp, rp, lSeq, rSeq,
      paired: true,
      pairTier: pr.tier,
    });
  }

  // 2. Primary locus when no two-sided pair covered the main certified flanks
  if (rawLoci.length === 0) {
    const lp = lPaths.find(p => p.main && (p.context_len || 0) > 0) || lPaths.find(p => (p.context_len || 0) > 0) || lPaths[0] || null;
    const rp = rPaths.find(p => p.main && (p.context_len || 0) > 0) || rPaths.find(p => (p.context_len || 0) > 0) || rPaths[0] || null;
    const lSeq = certLeftSlice(lp);
    const rSeq = certRightSlice(rp);
    if (lSeq || rSeq) {
      seenSeqKey.add(`${lSeq}\0${rSeq}`);
      if (lSeq) usedLeftSeqs.add(lSeq);
      if (rSeq) usedRightSeqs.add(rSeq);
      const unambiguous = !lSeq || !rSeq || (distinctL.size <= 1 && distinctR.size <= 1);
      rawLoci.push({
        lp, rp, lSeq, rSeq,
        paired: unambiguous,
        pairTier: unambiguous ? 'unbranched' : null,
      });
    }
  }

  // 3. Any additional distinct certified flanks (>= 250 bp) in multi-context metagenomes (up to 3 tracks total)
  for (const lp of lPaths) {
    if (rawLoci.length >= 3) break;
    const lSeq = certLeftSlice(lp);
    if (lSeq.length >= 250 && !usedLeftSeqs.has(lSeq)) {
      usedLeftSeqs.add(lSeq);
      rawLoci.push({ lp, rp: null, lSeq, rSeq: '', paired: true, pairTier: null });
    }
  }
  for (const rp of rPaths) {
    if (rawLoci.length >= 3) break;
    const rSeq = certRightSlice(rp);
    if (rSeq.length >= 250 && !usedRightSeqs.has(rSeq)) {
      usedRightSeqs.add(rSeq);
      rawLoci.push({ lp: null, rp, lSeq: '', rSeq, paired: true, pairTier: null });
    }
  }

  // Attach certified annotations + co-localized target genes onto each locus track in 5' -> 3' order
  return rawLoci.map((loc, idx) => {
    const leftBp = loc.lSeq.length;
    const rightBp = loc.rSeq.length;
    const trackFeats = [];

    const collectSide = (side, pathObj, limitBp) => {
      if (!pathObj || limitBp <= 0) return;
      const sideAnnots = annotations.filter(
        f => f.certified && f.side === side && f.candId === pathObj.id && f.dNear < limitBp
      );
      for (const f of sideAnnots) {
        const dNear = Math.max(0, f.dNear);
        const dFar = Math.min(limitBp, f.dFar);
        if (dFar - dNear < 8 && f.layer !== 'motif') continue;
        trackFeats.push({
          ...f,
          dNear,
          dFar,
          relStart: side === 'left' ? -dFar : (geneLen + dNear),
          relEnd: side === 'left' ? -dNear : (geneLen + dFar),
        });
      }
      // Reconcile certified co-localized KMA target hits if not already covered by an annotation
      for (const g of (pathObj.genes || [])) {
        if (!g.certain || g.from_bp >= limitBp) continue;
        const dNear = Math.max(0, g.from_bp);
        const dFar = Math.min(limitBp, g.to_bp);
        if (dFar <= dNear) continue;
        const covered = sideAnnots.some((a) => {
          const inter = Math.min(dFar, a.dFar) - Math.max(dNear, a.dNear);
          return inter > 0 && inter / Math.max(1, Math.min(dFar - dNear, a.dFar - a.dNear)) >= 0.5;
        });
        if (!covered) {
          const gLabel = idToMeta[g.gene]?.gene || g.gene;
          trackFeats.push({
            side,
            candId: pathObj.id,
            dNear,
            dFar,
            relStart: side === 'left' ? -dFar : (geneLen + dNear),
            relEnd: side === 'left' ? -dNear : (geneLen + dFar),
            strand: g.strand || '+',
            type: 'CDS',
            layer: 'kma',
            gene: gLabel,
            product: 'Co-localized gene detected in this sample',
            cat: 'amr_stress',
            src: 'ARGjacent',
            pident: null,
            idKind: null,
            cov: null,
            bitscore: null,
            evalue: null,
            partial: false,
            certified: true,
          });
        }
      }
    };

    collectSide('left', loc.lp, leftBp);
    collectSide('right', loc.rp, rightBp);
    trackFeats.sort((a, b) => (a.relStart - b.relStart) || ((b.relEnd - b.relStart) - (a.relEnd - a.relStart)));

    return {
      index: idx + 1,
      leftBp,
      rightBp,
      leftStop: loc.lp?.certain_stop || null,
      rightStop: loc.rp?.certain_stop || null,
      leftDepth: loc.lp?.depth || 0,
      rightDepth: loc.rp?.depth || 0,
      paired: loc.paired,
      pairTier: loc.pairTier,
      stitchedSeq: loc.lSeq + geneSeq + loc.rSeq,
      features: trackFeats,
    };
  });
}

function boundaryStopShort(stopCode, flankBp, fullLen) {
  if (flankBp <= 0) return '0 bp certified';
  if (stopCode === 'another_locus_on_the_path') return 'repeat boundary';
  if (stopCode === 'end_of_candidate' && flankBp >= (fullLen || flankBp) - 30) return 'end of assembled flank';
  if (stopCode === 'too_few_reads') return 'coverage end';
  if (stopCode === 'own_reads_spent') return 'branching limit';
  return STOP_LABELS[stopCode] || '';
}

function renderContextPanel(context, displayGene, consensus = '', meanDepth = 0) {
  const { entry, classification = null } = context;
  const lPaths = entry?.left?.paths || [];
  const rPaths = entry?.right?.paths || [];
  if (!lPaths.length && !rPaths.length) {
    return '<p class="empty">No flanking reads were recruited around this gene.</p>';
  }

  const rawGeneSeq = (context.geneSeq || consensus || '').replace(/[^A-Za-z]/g, '').toUpperCase();
  const geneLen = rawGeneSeq.length || context.meta?.length || context.uiGraph?.geneLen || 900;
  const geneDepth = context.uiGraph?.geneDepth || meanDepth || 0;
  const loci = buildCertifiedLoci(context, rawGeneSeq, geneLen);

  if (loci.length === 0) {
    const lWhy = lPaths[0] ? (STOP_LABELS[lPaths[0].certain_stop] || lPaths[0].certain_stop) : 'no upstream reads';
    const rWhy = rPaths[0] ? (STOP_LABELS[rPaths[0].certain_stop] || rPaths[0].certain_stop) : 'no downstream reads';
    return `<div class="gv-ctx">
      <p class="empty">Reads did not certify flanking sequence beyond the boundaries of <b>${esc(displayGene)}</b> (upstream: ${esc(lWhy)}; downstream: ${esc(rWhy)}).</p>
    </div>`;
  }

  const primary = loci[0];
  const allFeatures = loci.flatMap(loc => loc.features.map(f => ({ ...f, locusIdx: loc.index })));
  const mgeFeatures = allFeatures.filter(f => MGE_CATS.has(f.cat));
  const nHypo = allFeatures.filter(f => f.cat === 'hypothetical').length;
  const nNamed = allFeatures.length - nHypo;

  let html = '<div class="gv-ctx">';
  const spanSummary = `Certified stretch: ${fmtBp(primary.leftBp)} upstream · ${esc(displayGene)} (${geneLen.toLocaleString('en-US')} bp) · ${fmtBp(primary.rightBp)} downstream`;
  html += `<div class="gv-seqtools">
    <span class="gv-hint">${spanSummary}${loci.length > 1 ? ` · ${loci.length} distinct certified contexts` : ''}</span>
    <div class="gv-ctx-btns">
      <button class="btn gv-copy-flanks" type="button">Copy certified FASTA</button>
      ${context.gffSlice ? '<button class="btn gv-dl-gff" type="button">Download .gff3</button>' : ''}
      ${allFeatures.length ? '<button class="btn gv-copy-feats" type="button">Copy genes TSV</button>' : ''}
    </div>
  </div>`;

  if (classification && classification.call && classification.call !== 'Unclassified' && !classification.call.startsWith('Short certified flank')) {
    const toneCls = classification.tone && classification.tone !== 'muted' ? ` rep-tag-ctx-${esc(classification.tone)}` : ' rep-tag-muted';
    const badgeHtml = classification.badge
      ? `<span class="rep-tag${toneCls}">${esc(classification.badge)}</span>`
      : '';
    const evHtml = classification.evidence?.length
      ? `<span class="gv-ctx-ev">Tagged elements: <code>${classification.evidence.map(esc).join('</code>, <code>')}</code></span>`
      : '';
    html += `<div class="gv-ctx-banner">
      <div class="gv-ctx-call">${badgeHtml}<b>${esc(classification.call)}</b></div>
      ${evHtml}
    </div>`;
  }

  html += `<div class="gv-gfa-wrap">${renderCertifiedLocusSvg(loci, geneLen, displayGene, geneDepth)}<div class="gv-svg-tip" hidden></div></div>`;

  // Clean, minimal legend showing only what appears in the certified stretch
  const hasCell = allFeatures.some(f => f.cat === 'cellular' || f.cat === 'chromosomal_core' || f.cat === 'trna_hotspot');
  const hasAmr = allFeatures.some(f => f.cat === 'amr_stress');
  html += `<div class="gv-legend gv-ctx-legend">
    <span><i class="gv-dot" style="background:#d95f02"></i> focal gene (${esc(displayGene)})</span>
    ${mgeFeatures.length ? '<span><i class="gv-dot" style="background:#c2185b"></i> mobile element (IS / transposon / integron / plasmid)</span>' : ''}
    ${hasAmr ? '<span><i class="gv-dot" style="background:#b83b2a"></i> co-localized resistance / stress</span>' : ''}
    ${hasCell ? '<span><i class="gv-dot" style="background:#64748b"></i> neighboring / chromosomal gene</span>' : ''}
    ${nHypo ? '<span class="gv-svg-hypo"><i class="gv-dot" style="background:#cbd5e1;border:1px solid #94a3b8"></i> unannotated ORF</span>' : ''}
  </div>`;

  // Single unified table: all genes & elements along the certified locus in 5' -> 3' order
  html += `<div class="gv-ctx-sub">
    <div class="gv-ctx-subhead">
      <h4 class="gv-ctx-h">Genes in certified context (${allFeatures.length ? `${nNamed} annotated${mgeFeatures.length ? `, ${mgeFeatures.length} mobile-element associated` : ''}${nHypo ? `, ${nHypo} unannotated ORF${nHypo === 1 ? '' : 's'}` : ''}` : 'focal gene only'})</h4>
      ${nHypo > 0 ? `<label class="gv-ctx-filter"><input type="checkbox" class="gv-toggle-hypo" checked> Show unannotated ORFs (${nHypo})</label>` : ''}
    </div>
    <div class="table-wrap gv-vwrap"><table class="res-table gv-vtable gv-feat-table"><thead><tr>
      ${loci.length > 1 ? '<th>Locus</th>' : ''}<th>Position</th><th>Strand</th><th>Gene</th><th>Tag</th><th>Annotation · Match</th>
    </tr></thead><tbody>`;

  for (const loc of loci) {
    const upFeats = loc.features.filter(f => f.side === 'left');
    const downFeats = loc.features.filter(f => f.side === 'right');

    const renderFeatRow = (f) => {
      const st = featStyle(f.cat);
      const isHypo = f.cat === 'hypothetical';
      const posTxt = f.side === 'left'
        ? `−${f.dFar.toLocaleString('en-US')}…−${f.dNear.toLocaleString('en-US')} bp`
        : `+${f.dNear.toLocaleString('en-US')}…+${f.dFar.toLocaleString('en-US')} bp`;
      const metaBits = [];
      if (f.idKind === 'motif' && f.pident != null) metaBits.push(`${f.pident.toFixed(0)}% motif`);
      else if (f.pident != null) {
        metaBits.push(`${f.pident.toFixed(1)}% ${f.idKind || 'id'}${f.cov != null ? `, ${f.cov.toFixed(0)}% cov` : ''}`);
      }
      if (f.src && f.cat !== 'hypothetical') metaBits.push(f.src);
      const metaSuffix = metaBits.length ? ` <span class="gv-feat-src">· ${esc(metaBits.join(' · '))}</span>` : '';

      const pillHtml = st.isMge
        ? `<span class="gv-mge-pill" style="--mge-c:${st.color};--mge-t:${st.text}">${esc(st.label)}</span>`
        : `<span class="gv-cat-muted">${esc(st.label)}</span>`;

      return `<tr${isHypo ? ' class="gv-row-hypo"' : ''}>
        ${loci.length > 1 ? `<td>#${loc.index}</td>` : ''}
        <td><code>${esc(posTxt)}</code></td>
        <td><code>${esc(f.strand || '+')}</code></td>
        <td><b>${esc(f.gene || f.type)}</b>${f.partial ? ' <span class="rep-tag rep-tag-muted">partial</span>' : ''}</td>
        <td>${pillHtml}</td>
        <td>${esc(f.product || '')}${metaSuffix}</td>
      </tr>`;
    };

    for (const f of upFeats) html += renderFeatRow(f);
    // Anchor row for the focal gene itself so 5' -> 3' operon order is effortless to read
    html += `<tr class="gv-row-focal">
      ${loci.length > 1 ? `<td>#${loc.index}</td>` : ''}
      <td><code>0…${geneLen.toLocaleString('en-US')} bp</code></td>
      <td><code>+</code></td>
      <td><b>${esc(displayGene)}</b></td>
      <td><span class="gv-focal-pill">focal gene</span></td>
      <td>Detected query gene (${fmtBp(loc.leftBp)} certified 5′ upstream, ${fmtBp(loc.rightBp)} certified 3′ downstream)</td>
    </tr>`;
    for (const f of downFeats) html += renderFeatRow(f);
  }

  html += '</tbody></table></div></div></div>';
  return html;
}

function renderCertifiedLocusSvg(loci, geneLen, displayGene, geneDepth = 0) {
  const W = 820;
  const padX = 34;
  const plotW = W - 2 * padX;
  const trackH = 114;
  const rulerH = 26;
  const H = loci.length * trackH + rulerH;

  // Shared bp scale across tracks so lengths are directly comparable
  const maxSpanBp = Math.max(500, ...loci.map(l => l.leftBp + geneLen + l.rightBp));

  let svg = `<svg class="gv-gfa-svg" viewBox="0 0 ${W} ${H}" role="img" aria-label="Certified genomic context around ${esc(displayGene)}">`;

  loci.forEach((loc, idx) => {
    const totalBp = Math.max(1, loc.leftBp + geneLen + loc.rightBp);
    // Center each track cleanly if multiple tracks differ in total certified length
    const trackPx = (totalBp / maxSpanBp) * plotW;
    const originX = padX + (plotW - trackPx) / 2;
    const xOf = (relBp) => originX + ((relBp + loc.leftBp) / totalBp) * trackPx;

    const midY = idx * trackH + 58;
    const xLeftEnd = xOf(-loc.leftBp);
    const xGene0 = xOf(0);
    const xGene1 = xOf(geneLen);
    const xRightEnd = xOf(geneLen + loc.rightBp);

    if (idx > 0) {
      svg += `<line x1="${padX}" y1="${idx * trackH + 4}" x2="${W - padX}" y2="${idx * trackH + 4}" stroke="#eee" stroke-width="1"/>`;
    }
    if (loci.length > 1) {
      const pairNote = !loc.paired ? ' · unphased flanks' : (loc.pairTier && PAIR_TIER_LABELS[loc.pairTier] ? ` · ${PAIR_TIER_LABELS[loc.pairTier]}` : '');
      svg += `<text x="${padX}" y="${idx * trackH + 18}" fill="#64748b" font-size="10" font-weight="600">Certified locus #${loc.index}${esc(pairNote)}</text>`;
    }

    // Certified DNA backbone (strictly within certified boundaries)
    svg += `<line x1="${xLeftEnd.toFixed(1)}" y1="${midY}" x2="${xRightEnd.toFixed(1)}" y2="${midY}" stroke="#94a3b8" stroke-width="2.4" stroke-linecap="round"/>`;

    // Left & right certified end-caps (double bar for repeat boundary, clean tick otherwise)
    if (loc.leftBp > 0) {
      const isRep = loc.leftStop === 'another_locus_on_the_path';
      svg += `<line x1="${xLeftEnd.toFixed(1)}" y1="${midY - 7}" x2="${xLeftEnd.toFixed(1)}" y2="${midY + 7}" stroke="#64748b" stroke-width="1.6"/>`;
      if (isRep) {
        svg += `<line x1="${(xLeftEnd + 3).toFixed(1)}" y1="${midY - 7}" x2="${(xLeftEnd + 3).toFixed(1)}" y2="${midY + 7}" stroke="#64748b" stroke-width="1.4"/>`;
      }
      const capLbl = `−${fmtBp(loc.leftBp)}${isRep ? ' (repeat)' : ''}`;
      svg += `<text x="${Math.max(6, xLeftEnd).toFixed(1)}" y="${midY + 21}" text-anchor="start" fill="#64748b" font-size="9.5">${esc(capLbl)}</text>`;
    }
    if (loc.rightBp > 0) {
      const isRep = loc.rightStop === 'another_locus_on_the_path';
      svg += `<line x1="${xRightEnd.toFixed(1)}" y1="${midY - 7}" x2="${xRightEnd.toFixed(1)}" y2="${midY + 7}" stroke="#64748b" stroke-width="1.6"/>`;
      if (isRep) {
        svg += `<line x1="${(xRightEnd - 3).toFixed(1)}" y1="${midY - 7}" x2="${(xRightEnd - 3).toFixed(1)}" y2="${midY + 7}" stroke="#64748b" stroke-width="1.4"/>`;
      }
      const capLbl = `+${fmtBp(loc.rightBp)}${isRep ? ' (repeat)' : ''}`;
      svg += `<text x="${Math.min(W - 6, xRightEnd).toFixed(1)}" y="${midY + 21}" text-anchor="end" fill="#64748b" font-size="9.5">${esc(capLbl)}</text>`;
    }

    // Draw certified flanking genes & structural motifs at exact linear bp scale
    const orderedDraw = [...loc.features].sort((a, b) => {
      const r = (f) => (f.layer === 'motif' ? 2 : (f.cat === 'hypothetical' ? 0 : 1));
      return r(a) - r(b) || (a.relStart - b.relStart);
    });

    const labelItems = [];
    for (const f of orderedDraw) {
      const st = featStyle(f.cat);
      const xStart = xOf(f.relStart);
      const xEnd = xOf(f.relEnd);
      const isHypo = f.cat === 'hypothetical';
      const posWord = f.side === 'left'
        ? `−${f.dFar.toLocaleString('en-US')}…−${f.dNear.toLocaleString('en-US')} bp upstream (5′)`
        : `+${f.dNear.toLocaleString('en-US')}…+${f.dFar.toLocaleString('en-US')} bp downstream (3′)`;
      const matchBits = [];
      if (f.pident != null) matchBits.push(`${f.pident.toFixed(1)}% ${f.idKind === 'motif' ? 'motif' : (f.idKind || 'id')}`);
      if (f.cov != null && f.idKind !== 'motif') matchBits.push(`${f.cov.toFixed(0)}% cov`);
      if (f.evalue != null) matchBits.push(`E=${f.evalue.toExponential(1)}`);
      if (f.src) matchBits.push(f.src);

      const tipLines = [
        `${f.gene || f.type} (${f.strand || '+'}) · ${st.label}`,
        f.product || '',
        posWord,
        matchBits.join(' · '),
      ].filter(Boolean);
      const tipAttr = esc(tipLines.join('\n'));
      const clsHypo = isHypo ? ' gv-svg-hypo' : '';

      if (f.layer === 'motif') {
        const cx = (xStart + xEnd) / 2;
        const hw = Math.max(4, (xEnd - xStart) / 2);
        const hh = 7.5;
        const pts = `${cx.toFixed(1)},${(midY - hh).toFixed(1)} ${(cx + hw).toFixed(1)},${midY.toFixed(1)} ${cx.toFixed(1)},${(midY + hh).toFixed(1)} ${(cx - hw).toFixed(1)},${midY.toFixed(1)}`;
        svg += `<polygon class="gv-svg-feat${clsHypo}" data-feat-tip="${tipAttr}" points="${pts}" fill="${st.color}" stroke="#fff" stroke-width="1"><title>${tipAttr}</title></polygon>`;
      } else {
        const rawW = xEnd - xStart;
        const w = Math.max(5.5, rawW);
        const x0 = rawW < 5.5 ? (xStart + xEnd) / 2 - w / 2 : xStart;
        const x1 = x0 + w;
        const hh = isHypo ? 5.8 : 7.8;
        const headW = Math.min(8.5, w * 0.52);
        let pts;
        if (f.strand === '-') {
          const nx = x0 + headW;
          pts = `${x0.toFixed(1)},${midY.toFixed(1)} ${nx.toFixed(1)},${(midY - hh).toFixed(1)} ${x1.toFixed(1)},${(midY - hh).toFixed(1)} ${x1.toFixed(1)},${(midY + hh).toFixed(1)} ${nx.toFixed(1)},${(midY + hh).toFixed(1)}`;
        } else {
          const nx = x1 - headW;
          pts = `${x0.toFixed(1)},${(midY - hh).toFixed(1)} ${nx.toFixed(1)},${(midY - hh).toFixed(1)} ${x1.toFixed(1)},${midY.toFixed(1)} ${nx.toFixed(1)},${(midY + hh).toFixed(1)} ${x0.toFixed(1)},${(midY + hh).toFixed(1)}`;
        }
        const strokeCol = isHypo ? '#94a3b8' : '#ffffff';
        svg += `<polygon class="gv-svg-feat${clsHypo}" data-feat-tip="${tipAttr}" points="${pts}" fill="${st.color}" stroke="${strokeCol}" stroke-width="0.95"><title>${tipAttr}</title></polygon>`;
      }

      if (!isHypo && f.gene && f.gene !== 'orf') {
        labelItems.push({ f, st, cx: (xStart + xEnd) / 2, spanW: xEnd - xStart });
      }
    }

    // Focal gene arrow at exact linear scale [xGene0, xGene1]
    const gRawW = xGene1 - xGene0;
    const gW = Math.max(16, gRawW);
    const gx0 = gRawW < 16 ? (xGene0 + xGene1) / 2 - gW / 2 : xGene0;
    const gx1 = gx0 + gW;
    const ghh = 9.5;
    const gHead = Math.min(10, gW * 0.48);
    const gnx = gx1 - gHead;
    const gTitle = `${displayGene} (focal gene) · ${geneLen.toLocaleString('en-US')} bp${geneDepth ? ` · ${geneDepth.toFixed(1)}× depth` : ''}`;
    svg += `<polygon class="gv-svg-feat" data-feat-tip="${esc(gTitle)}" points="${gx0.toFixed(1)},${(midY - ghh).toFixed(1)} ${gnx.toFixed(1)},${(midY - ghh).toFixed(1)} ${gx1.toFixed(1)},${midY.toFixed(1)} ${gnx.toFixed(1)},${(midY + ghh).toFixed(1)} ${gx0.toFixed(1)},${(midY + ghh).toFixed(1)}" fill="#d95f02" stroke="#fff" stroke-width="1.1"><title>${esc(gTitle)}</title></polygon>`;

    // Reserve label space for focal gene above the track first
    const focalCx = (gx0 + gx1) / 2;
    const focalLbl = displayGene.length > 16 ? displayGene.slice(0, 15) + '…' : displayGene;
    const focalEstW = focalLbl.length * 6.2 + 10;
    svg += `<text class="gv-svg-lbl" x="${focalCx.toFixed(1)}" y="${(midY - 14).toFixed(1)}" text-anchor="middle" fill="#b34700" font-size="10.5" font-weight="700">${esc(focalLbl)}</text>`;

    // Two-tier staggered label layout (Tier 0: above track, Tier 1: above-high, Tier 2: below track)
    // so neighboring operon genes never overlap each other or end-cap labels
    const tiers = [
      { y: midY - 14, tickY0: midY - 8.5, tickY1: midY - 12, occ: [[focalCx - focalEstW / 2 - 4, focalCx + focalEstW / 2 + 4]] },
      { y: midY - 27, tickY0: midY - 8.5, tickY1: midY - 24, occ: [] },
      { y: midY + 21, tickY0: midY + 8.5, tickY1: midY + 13, occ: [
        ...(loc.leftBp > 0 ? [[xLeftEnd - 4, xLeftEnd + 78]] : []),
        ...(loc.rightBp > 0 ? [[xRightEnd - 78, xRightEnd + 4]] : []),
      ] },
    ];

    labelItems.sort((a, b) => (a.st.prio - b.st.prio) || (b.spanW - a.spanW));
    for (const it of labelItems) {
      const rawName = it.f.gene;
      const lbl = rawName.length > 15 ? rawName.slice(0, 14) + '…' : rawName;
      const pillW = it.st.isMge ? (lbl.length * 5.7 + 12) : (lbl.length * 5.5 + 6);
      const lx0 = Math.max(6, Math.min(W - 6 - pillW, it.cx - pillW / 2));
      const lx1 = lx0 + pillW;
      const lcx = (lx0 + lx1) / 2;

      let chosen = null;
      for (const t of tiers) {
        if (!t.occ.some(([a, b]) => lx0 < b && lx1 > a)) {
          chosen = t;
          break;
        }
      }
      if (!chosen) continue;
      chosen.occ.push([lx0 - 4, lx1 + 4]);

      // Subtle leader tick when staggered onto upper or lower tier
      if (chosen !== tiers[0] || Math.abs(lcx - it.cx) > 6) {
        svg += `<line x1="${it.cx.toFixed(1)}" y1="${chosen.tickY0.toFixed(1)}" x2="${lcx.toFixed(1)}" y2="${chosen.tickY1.toFixed(1)}" stroke="#cbd5e1" stroke-width="0.9"/>`;
      }
      if (it.st.isMge) {
        // Subtle tinted tag pill around mobile-element gene labels on the map
        const boxY = chosen.y - 9.2;
        svg += `<rect x="${lx0.toFixed(1)}" y="${boxY.toFixed(1)}" width="${pillW.toFixed(1)}" height="12.2" rx="5.5" fill="#fff" stroke="${it.st.color}" stroke-width="0.9" stroke-opacity="0.75"/>`;
        svg += `<text x="${lcx.toFixed(1)}" y="${chosen.y.toFixed(1)}" text-anchor="middle" fill="${it.st.text}" font-size="9.5" font-weight="600" pointer-events="none">${esc(lbl)}</text>`;
      } else {
        svg += `<text class="gv-svg-lbl" x="${lcx.toFixed(1)}" y="${chosen.y.toFixed(1)}" text-anchor="middle" fill="${it.st.text}" font-size="9.5" font-weight="500">${esc(lbl)}</text>`;
      }
    }
  });

  // Clean bottom scale bar (100 bp / 500 bp / 1 kb / 2 kb / 5 kb)
  const barBp = maxSpanBp >= 12000 ? 2000 : maxSpanBp >= 4000 ? 1000 : maxSpanBp >= 1500 ? 500 : 200;
  const barPx = (barBp / maxSpanBp) * plotW;
  const bx0 = W - padX - barPx;
  const bx1 = W - padX;
  const by = H - 11;
  svg += `<line x1="${bx0.toFixed(1)}" y1="${by}" x2="${bx1.toFixed(1)}" y2="${by}" stroke="#64748b" stroke-width="1.5"/>`;
  svg += `<line x1="${bx0.toFixed(1)}" y1="${by - 3}" x2="${bx0.toFixed(1)}" y2="${by + 3}" stroke="#64748b" stroke-width="1.5"/>`;
  svg += `<line x1="${bx1.toFixed(1)}" y1="${by - 3}" x2="${bx1.toFixed(1)}" y2="${by + 3}" stroke="#64748b" stroke-width="1.5"/>`;
  svg += `<text x="${((bx0 + bx1) / 2).toFixed(1)}" y="${by - 4}" text-anchor="middle" fill="#64748b" font-size="9.5">${esc(fmtBp(barBp))}</text>`;
  svg += `<text x="${padX}" y="${by + 3}" fill="#94a3b8" font-size="9.5">5′ → 3′ certified DNA scale</text>`;

  svg += '</svg>';
  return svg;
}

function bindContextPanelActions(overlay, context, displayGene, consensus = '') {
  const rawGeneSeq = (context.geneSeq || consensus || '').replace(/[^A-Za-z]/g, '').toUpperCase();
  const geneLen = rawGeneSeq.length || context.meta?.length || context.uiGraph?.geneLen || 900;
  const loci = buildCertifiedLoci(context, rawGeneSeq, geneLen);

  const copyAll = overlay.querySelector('.gv-copy-flanks');
  if (copyAll && loci.length) {
    copyAll.addEventListener('click', () => {
      const lines = [];
      for (const loc of loci) {
        const hdr = `>${context.id}|certified_locus_${loc.index} len=${loc.stitchedSeq.length} upstream_certified=${loc.leftBp} gene=${geneLen} downstream_certified=${loc.rightBp}`;
        lines.push(hdr);
        for (let i = 0; i < loc.stitchedSeq.length; i += 80) lines.push(loc.stitchedSeq.slice(i, i + 80));
      }
      navigator.clipboard?.writeText(lines.join('\n') + '\n').then(() => {
        copyAll.textContent = 'Copied';
        setTimeout(() => { copyAll.textContent = 'Copy certified FASTA'; }, 1200);
      });
    });
  }

  const dlGff = overlay.querySelector('.gv-dl-gff');
  if (dlGff && context.gffSlice) {
    dlGff.addEventListener('click', () => {
      const a = document.createElement('a');
      a.href = URL.createObjectURL(new Blob([context.gffSlice], { type: 'text/plain' }));
      a.download = `${displayGene.replace(/[^A-Za-z0-9._-]+/g, '_')}_certified_context.gff3`;
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 10000);
    });
  }

  const copyFeats = overlay.querySelector('.gv-copy-feats');
  if (copyFeats) {
    copyFeats.addEventListener('click', () => {
      const hdr = 'focal_gene\tlocus\tside\tfrom_gene_bp\tto_gene_bp\tstrand\tgene\tmobile_element\tcategory\tidentity_pct\tcoverage_pct\tsource_db\tproduct';
      const rows = [];
      for (const loc of loci) {
        for (const f of loc.features) {
          rows.push([
            displayGene, loc.index, f.side === 'left' ? 'upstream' : 'downstream',
            f.dNear, f.dFar, f.strand || '+', f.gene || f.type,
            MGE_CATS.has(f.cat) ? 'yes' : 'no',
            featStyle(f.cat).label,
            f.pident ?? '', f.cov ?? '', f.src || '',
            (f.product || '').replace(/[\t\r\n]+/g, ' '),
          ].join('\t'));
        }
      }
      navigator.clipboard?.writeText([hdr, ...rows].join('\n') + '\n').then(() => {
        copyFeats.textContent = 'Copied';
        setTimeout(() => { copyFeats.textContent = 'Copy genes TSV'; }, 1200);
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
