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

import { describeHit, cardAroUrl, alleleLabel } from './genes.js';
import { indexAln, alignmentCheck, alignmentWarning } from './aln-check.js';
import { matrixOf, depthOf, mapstatOf } from './evidence.js';
import { listedAt, siteName } from './pointfinder.js';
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
  const ms = mapstatOf(result);
  return mountInWindow(container, {
    template, row, gene, point, context, extras, info, dbLabel: result.dbLabel, db: result.database,
    ms, consensus, alnBlock, depth, variants, missing, pooled, nerdMode, onRequestNerdTab,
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

const fmtInt = (n) => Number(n).toLocaleString('en-US');

const CODON_TABLE = (() => {
  const aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
  const map = new Map();
  let i = 0;
  for (const x of 'TCAG') for (const y of 'TCAG') for (const z of 'TCAG') map.set(x + y + z, aa[i++]);
  return map;
})();

function translateDna(seq) {
  const s = (seq || '').toUpperCase().replace(/[^ACGTN]/g, '');
  let aa = '';
  for (let i = 0; i + 2 < s.length; i += 3) {
    const c = s.slice(i, i + 3);
    aa += CODON_TABLE.get(c) || 'X';
  }
  return aa;
}

function gcPercent(seq) {
  let gc = 0, atgc = 0;
  for (let i = 0; i < seq.length; i++) {
    const c = seq[i].toUpperCase();
    if (c === 'G' || c === 'C') { gc++; atgc++; }
    else if (c === 'A' || c === 'T') atgc++;
  }
  return atgc ? (100 * gc / atgc) : null;
}

function depthStats(depth) {
  const n = depth.length;
  if (!n) return null;
  let sum = 0, cov1 = 0, cov10 = 0, cov30 = 0;
  for (let i = 0; i < n; i++) {
    const d = depth[i];
    sum += d;
    if (d >= 1) cov1++;
    if (d >= 10) cov10++;
    if (d >= 30) cov30++;
  }
  const mean = sum / n;
  let varSum = 0;
  for (let i = 0; i < n; i++) {
    const diff = depth[i] - mean;
    varSum += diff * diff;
  }
  const sd = Math.sqrt(varSum / n);
  const sorted = Float64Array.from(depth).sort();
  const q = (p) => sorted[Math.min(n - 1, Math.floor(p * (n - 1)))];
  return {
    n, min: sorted[0], q25: q(0.25), median: q(0.5), q75: q(0.75), max: sorted[n - 1],
    mean, sd, cv: mean > 0 ? sd / mean : null,
    breadth: (100 * cov1) / n, cov10: (100 * cov10) / n, cov30: (100 * cov30) / n,
  };
}

function orfLabel(tr) {
  if (!tr) return null;
  if (tr.status === 'complete') {
    if (tr.start) return `Alt start (${tr.start.length} aa)`;
    return `Complete (${tr.codons} aa)`;
  }
  if (tr.status === 'premature_stop') {
    return tr.cause === 'frameshift'
      ? `Frameshift · stop @ ${tr.stopCodon}/${tr.codons}`
      : `Stop @ aa ${tr.stopCodon}/${tr.codons}`;
  }
  if (tr.status === 'incomplete') return 'Incomplete ORF';
  if (tr.status === 'na' && tr.reason === 'not a coding template') return 'Non-coding';
  return null;
}

function mountInWindow(container, {
  template, row, gene, point, context, extras, info, dbLabel, db,
  ms, consensus, alnBlock, depth, variants, missing = [], pooled = false,
  nerdMode = false, onRequestNerdTab = null,
}) {
  const ctxSummarySpan = context ? certifiedSpanSummary(context) : null;
  const dStats = depthStats(depth);
  const meanDepth = dStats?.mean ?? 0;
  const maxDepth = dStats?.max ?? 0;
  const displayName = extras?.displayName || info.name;
  const mixedSites = gene?.evidence?.mixed?.sites || [];
  const varBadgeCount = variants.length + mixedSites.length;
  const pointCalls = point?.calls || [];
  const msRow = ms?.rows?.get(String(template).trim()) || null;
  const alnCheck = gene?.check || (alnBlock ? alignmentCheck(alnBlock) : null);

  let checkHtml = '';
  let hasWarn = false;
  let hasSimpleCheck = false;
  if (point) {
    hasSimpleCheck = true;
    checkHtml = `<p class="gv-check">PointFinder reads ${point.determined} of the ${point.rows} listed position${point.rows === 1 ? '' : 's'} of this gene${point.rna ? ', on the reads of all its copies together' : ''}.</p>`
      + (point.mutations.length
        ? point.mutations.map(m => `<p class="gv-check gv-check-warn">${esc(m.protein || m.name)}${m.codon ? ` (${esc(m.codon)})` : ''}: ${m.status === 'minority' ? `in ${Math.round(100 * m.share)}% of the reads` : m.status === 'needs' ? `found without ${esc(m.requires || 'the mutation PointFinder requires with it')}` : m.status === 'caution' ? 'found, but PointFinder lists it as under development and AMRFinderPlus does not curate it' : m.status === 'other' ? `a change at this codon that the table does not hold (it lists ${esc(listedAt(m))})` : 'found'}, ${m.depth}× depth. ${esc(m.antibiotics.join(', ') || 'No antibiotic listed')}.</p>`).join('')
        : '<p class="gv-check">No mutation from PointFinder’s table is in the reads.</p>');
  } else if (gene) {
    const ws = gene.warnings || [];
    hasWarn = ws.length > 0;
    hasSimpleCheck = hasWarn;
    const alnLink = alnBlock ? ' <button type="button" class="gv-check-act" data-open-aln>View alignment</button>' : '';
    checkHtml = ws.length
      ? ws.map((w, idx) => `<p class="gv-check gv-check-warn">Alignment check: ${esc(w)}${idx === ws.length - 1 ? alnLink : ''}</p>`).join('')
      : `<p class="gv-check gv-nerd-only">Alignment check: no stretch of the gene is missing or below 85% identity${gene.evidence?.translation?.status === 'complete' ? ', and its protein is complete' : ''}.</p>`;
    checkHtml += (gene.notes || []).map(n => `<p class="gv-check gv-nerd-only">${esc(n)}</p>`).join('');
  } else {
    const warning = alignmentWarning(alnCheck);
    hasWarn = !!warning;
    hasSimpleCheck = hasWarn;
    const alnLink = alnBlock ? ' <button type="button" class="gv-check-act" data-open-aln>View alignment</button>' : '';
    checkHtml = !alnCheck ? ''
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

  const nerdStatsHtml = renderNerdStats(row, gene, dStats, extras, msRow, ms?.totalFragments || 0);
  const nerdDeepHtml = renderNerdOverviewSections({ template, row, gene, db, ms, msRow, extras });
  const proteinSeq = consensus && consensus.length >= 9 && !point?.rna ? translateDna(consensus) : '';
  const dnaGc = consensus ? gcPercent(consensus) : null;
  const alnSummary = pooled
    ? `Anchor template alignment (KMA .aln; pooled reads cover ${gene?.numbers?.coverage != null ? `${gene.numbers.coverage.toFixed(1)}%` : 'full gene'} across ${gene.members.length} alleles)`
    : alnCheck
      ? `Good windows: ${Math.round(100 * alnCheck.goodFraction)}% of gene at ${(100 * alnCheck.goodIdentity).toFixed(1)}% identity`
      : 'Template vs consensus alignment (KMA .aln)';

  container.innerHTML = `
    <div class="gv-tabs" role="tablist">
      <button class="gv-tab active" type="button" role="tab" aria-selected="true" data-tab="overview">Overview</button>
      ${context ? `<button class="gv-tab" type="button" role="tab" aria-selected="false" data-tab="ctx">Context <span class="gv-count">${esc(ctxSummarySpan?.tabBadge || '0 bp')}</span></button>` : ''}
      <button class="gv-tab" type="button" role="tab" aria-selected="false" data-tab="cov">Coverage</button>
      <button class="gv-tab gv-nerd-tab" type="button" role="tab" aria-selected="false" data-tab="var">Variants <span class="gv-count">${varBadgeCount}</span></button>
      ${pointCalls.length ? `<button class="gv-tab gv-nerd-tab" type="button" role="tab" aria-selected="false" data-tab="pos">Positions <span class="gv-count">${point.determined}/${point.rows}</span></button>` : ''}
      <button class="gv-tab gv-nerd-tab" type="button" role="tab" aria-selected="false" data-tab="seq">Consensus</button>
      <button class="gv-tab gv-nerd-tab" type="button" role="tab" aria-selected="false" data-tab="aln">Alignment</button>
    </div>
    <div class="gv-body">
      <div class="gv-panel gv-overview" data-panel="overview">
        <div class="gv-overview-head">
          <div class="gv-title-row"><h2 class="gv-title">${esc(displayName)}</h2>${tags}</div>
          <div class="gv-sub">${esc(dbsLine)}<span class="gv-nerd-only"> · <span class="gv-template">${esc(template)}</span>${pooled ? ` · pooled from ${gene.members.length} sister alleles` : ''}</span></div>
        </div>
        <div class="gv-stats">${renderStats(row, gene, meanDepth, extras)}</div>
        ${nerdStatsHtml ? `<div class="gv-stats gv-stats-nerd gv-nerd-only">${nerdStatsHtml}</div>` : ''}
        ${checkHtml ? `<div class="gv-checks${hasSimpleCheck ? '' : ' gv-nerd-only'}">${checkHtml}</div>` : ''}
        ${renderAnnotation(info, extras)}
        ${cabbageHtml}
        ${ctxPreviewHtml}
        ${nerdDeepHtml}
        <p class="simple-hint gv-simple-only">Turn on Nerd mode for technical metrics, KMA output, variants, consensus, protein translation, and alignment.</p>
      </div>
      ${context ? `<div class="gv-panel" data-panel="ctx" hidden>${renderContextPanel(context, displayName, consensus, meanDepth)}</div>` : ''}
      <div class="gv-panel" data-panel="cov" hidden>
        ${depth.length
          ? `<div class="gv-cov-head">
               <div class="gv-cov-meta">Length ${fmtInt(depth.length)} bp · mean ${meanDepth.toFixed(1)}× · max ${fmtInt(maxDepth)}×${pooled ? ` · ${gene.members.length} pooled alleles` : ''}</div>
               <div class="gv-cov-hover" aria-live="polite"></div>
             </div>
             <canvas class="gv-cov"></canvas>
             <div class="gv-legend"><span class="gv-lg-area"></span> depth <span class="gv-lg-mean"></span> mean <span class="gv-lg-var"></span> variant${missing.length ? ' <span class="gv-lg-miss"></span> missing' : ''}</div>
             ${renderCovNerdStats(dStats, gene?.evidence?.gaps || [])}`
          : '<p class="empty">No depth matrix available.</p>'}
      </div>
      <div class="gv-panel" data-panel="var" hidden>
        ${renderVariants(variants, gene?.evidence?.mixed || null)}
      </div>
      ${pointCalls.length ? `<div class="gv-panel" data-panel="pos" hidden>${renderPointPositions(pointCalls)}</div>` : ''}
      <div class="gv-panel" data-panel="seq" hidden>
        ${consensus
          ? `<div class="gv-seqtools">
               <span class="gv-hint" data-seq-meta>${fmtInt(consensus.length)} bp${dnaGc != null ? ` · ${dnaGc.toFixed(1)}% GC` : ''}${pooled ? ' · pooled consensus' : ''} · <span class="gv-lc">lowercase</span> = low-confidence</span>
               <div class="gv-seq-acts">
                 ${proteinSeq ? '<div class="ab-seg" role="group" aria-label="Sequence mode"><button class="ab-seg-btn active" type="button" data-seq-mode="dna" aria-pressed="true">DNA</button><button class="ab-seg-btn" type="button" data-seq-mode="aa" aria-pressed="false">Protein</button></div>' : ''}
                 <button class="btn gv-copy" type="button">Copy FASTA</button>
               </div>
             </div>
             <div class="gv-seq" data-seq-panel="dna">${renderConsensus(consensus)}</div>
             ${proteinSeq ? `<div class="gv-seq" data-seq-panel="aa" hidden>${renderProtein(proteinSeq)}</div>` : ''}`
          : '<p class="empty">No consensus sequence available.</p>'}
      </div>
      <div class="gv-panel" data-panel="aln" hidden>
        ${alnBlock
          ? `<div class="gv-seqtools"><span class="gv-hint">${esc(alnSummary)}</span><button class="btn gv-copy-aln" type="button">Copy alignment</button></div>
             <pre class="gv-aln">${esc(alnBlock)}</pre>`
          : '<p class="empty">No alignment available.</p>'}
      </div>
    </div>`;

  const bodyEl = container.querySelector('.gv-body');
  let activeTab = 'overview';
  let seqMode = 'dna';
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

  // DNA / Protein consensus switcher
  const seqMeta = container.querySelector('[data-seq-meta]');
  container.querySelectorAll('[data-seq-mode]').forEach(btn => {
    btn.addEventListener('click', () => {
      seqMode = btn.dataset.seqMode;
      container.querySelectorAll('[data-seq-mode]').forEach(b => {
        const on = b.dataset.seqMode === seqMode;
        b.classList.toggle('active', on);
        b.setAttribute('aria-pressed', String(on));
      });
      const dnaEl = container.querySelector('[data-seq-panel="dna"]');
      const aaEl = container.querySelector('[data-seq-panel="aa"]');
      if (dnaEl) dnaEl.hidden = (seqMode !== 'dna');
      if (aaEl) aaEl.hidden = (seqMode !== 'aa');
      if (seqMeta) {
        if (seqMode === 'aa') {
          const hasTermStop = proteinSeq.endsWith('*');
          const aaLen = hasTermStop ? proteinSeq.length - 1 : proteinSeq.length;
          const internalStops = (proteinSeq.slice(0, hasTermStop ? -1 : proteinSeq.length).match(/\*/g) || []).length;
          seqMeta.innerHTML = `${fmtInt(aaLen)} aa${hasTermStop ? ' + stop' : ''} (frame +1)${internalStops ? ` · <span class="gv-stop">${internalStops} internal stop${internalStops > 1 ? 's' : ''}</span>` : ''}`;
        } else {
          seqMeta.innerHTML = `${fmtInt(consensus.length)} bp${dnaGc != null ? ` · ${dnaGc.toFixed(1)}% GC` : ''}${pooled ? ' · pooled consensus' : ''} · <span class="gv-lc">lowercase</span> = low-confidence`;
        }
      }
    });
  });

  const copyBtn = container.querySelector('.gv-copy');
  if (copyBtn) copyBtn.addEventListener('click', () => {
    const seqOut = seqMode === 'aa' && proteinSeq ? proteinSeq : consensus;
    const suffix = seqMode === 'aa' && proteinSeq ? ' [protein frame +1]' : '';
    const fasta = `>${template}${suffix}\n${seqOut.replace(/(.{60})/g, '$1\n')}\n`;
    navigator.clipboard?.writeText(fasta).then(() => {
      copyBtn.textContent = 'Copied';
      setTimeout(() => { copyBtn.textContent = 'Copy FASTA'; }, 1200);
    });
  });

  const copyAlnBtn = container.querySelector('.gv-copy-aln');
  if (copyAlnBtn) copyAlnBtn.addEventListener('click', () => {
    navigator.clipboard?.writeText(alnBlock + '\n').then(() => {
      copyAlnBtn.textContent = 'Copied';
      setTimeout(() => { copyAlnBtn.textContent = 'Copy alignment'; }, 1200);
    });
  });

  if (context) bindContextPanelActions(container, context, displayName, consensus);

  return {
    setNerdMode(on) {
      if (!on && (activeTab === 'var' || activeTab === 'pos' || activeTab === 'seq' || activeTab === 'aln')) {
        activateTab('overview');
      } else if (activeTab === 'cov') {
        requestAnimationFrame(drawCovIfReady);
      }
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

// Core stats shown in both Simple and Nerd modes.
function renderStats(row, gene, meanDepth, extras = null) {
  const items = [];
  const n = gene?.numbers;
  const qid = n ? n.identity : parseFloat(row.Query_Identity);
  const cov = n ? n.coverage : parseFloat(row.Template_Coverage);
  if (qid != null && !isNaN(qid)) items.push(['Identity', qid.toFixed(1) + '%']);
  if (cov != null && !isNaN(cov)) items.push(['Coverage', cov.toFixed(1) + '%']);
  const d = n?.depth ?? (row.Depth ? parseFloat(row.Depth) : meanDepth);
  if (d != null && !isNaN(d) && d) items.push(['Depth', d.toFixed(1) + '×']);
  const ab = extras?.abundance;
  if (ab?.rel != null) items.push(['Rel. abund.', ab.rel < 0.1 ? '<0.1%' : ab.rel.toFixed(1) + '%']);
  if (ab?.fpkm != null) items.push(['FPKM', ab.fpkm >= 10000 ? (ab.fpkm / 1000).toFixed(1) + 'k' : ab.fpkm >= 100 ? Math.round(ab.fpkm).toLocaleString('en-US') : ab.fpkm.toFixed(1)]);
  if (ab?.clr != null && !ab.clrSingleton) items.push(['CLR', (ab.clr > 0.004 ? '+' : ab.clr < -0.004 ? '−' : '') + Math.abs(ab.clr).toFixed(2)]);
  if (row.Template_length) items.push(['Length', fmtInt(parseInt(row.Template_length, 10)) + ' bp']);
  return items.map(([k, v]) => `<span class="gv-stat"><span class="gv-k">${esc(k)}</span><span class="gv-v">${esc(v)}</span></span>`).join('');
}

// Expanded technical metrics unlocked in Nerd mode directly beneath the core stats.
function renderNerdStats(row, gene, dStats, extras, msRow, totalFragments) {
  const items = [];
  const tid = parseFloat(row.Template_Identity);
  const qcov = parseFloat(row.Query_Coverage);
  const score = parseFloat(row.Score);
  const ab = extras?.abundance;
  const ev = gene?.evidence;

  if (!isNaN(tid) && !gene?.pooled) items.push(['Template id', tid.toFixed(1) + '%']);
  if (!isNaN(qcov)) items.push(['Query cov', qcov.toFixed(1) + '%']);
  const frags = ab?.frags ?? (msRow ? (Number(msRow.fragmentCountAln ?? msRow.fragmentCount) || 0) : null);
  if (frags != null && frags > 0) items.push(['Fragments', fmtInt(frags)]);
  const rpm = ab?.rpm ?? (totalFragments > 0 && frags != null ? (frags * 1e6) / totalFragments : null);
  if (rpm != null) items.push(['RPM', rpm >= 100 ? fmtInt(Math.round(rpm)) : rpm.toFixed(1)]);
  const bpTotal = ab?.bpTotal ?? (msRow ? (Number(msRow.bpTotal) || 0) : null);
  if (bpTotal != null && bpTotal > 0) items.push(['Aligned bp', fmtInt(bpTotal)]);
  if (dStats) items.push(['Med / Max', `${fmtInt(Math.round(dStats.median))}× / ${fmtInt(Math.round(dStats.max))}×`]);
  if (dStats?.cv != null) items.push(['Depth CV', dStats.cv.toFixed(2)]);
  if (ev?.readLength) items.push(['Mean read', `${Math.round(ev.readLength)} bp`]);
  if (ev) items.push(['Reads reach', `${fmtInt(ev.covered)} / ${fmtInt(ev.n)} bp`]);
  const orf = orfLabel(ev?.translation);
  if (orf) items.push(['ORF', orf]);
  if (ev?.mixed?.error != null) items.push(['Est. error', `${(ev.mixed.error * 100).toFixed(2)}%`]);
  if (!isNaN(score)) items.push(['KMA score', fmtInt(Math.round(score))]);

  return items.map(([k, v]) => `<span class="gv-stat"><span class="gv-k">${esc(k)}</span><span class="gv-v">${esc(v)}</span></span>`).join('');
}

// Nerd-only diagnostic panels unlocked inside Gene Detail Overview:
// full CABBAGE AST breakdown, pooled sister & related alleles, closest allele
// ties, uncovered gaps, and raw KMA .res / .mapstat fields.
function renderNerdOverviewSections({ template, row, gene, db, ms, msRow, extras }) {
  const parts = [];
  const label = (t) => alleleLabel(t, db);

  // 1. Full CABBAGE per-antibiotic AST breakdown (all tested antibiotics, not just top 4 prose)
  if (extras?.cabbageEntries?.length) {
    const sp = extras.species ? `<i>${esc(extras.species)}</i>` : '';
    const std = extras.cabbageStandard ? ` · ${esc(extras.cabbageStandard)}` : '';
    for (const entry of extras.cabbageEntries) {
      const rowsHtml = entry.rows.map(r => {
        const bg = r.background && r.background.n >= 20
          ? `${(100 * r.background.r / r.background.n).toFixed(1)}% (${fmtInt(r.background.n)})`
          : '—';
        return `<tr><td>${esc(r.antibiotic)}</td><td>${fmtInt(r.n)}</td><td>${fmtInt(r.r)}</td><td>${fmtInt(r.i)}</td><td>${fmtInt(r.s)}</td>`
          + `<td><b>${(100 * r.r / r.n).toFixed(1)}%</b></td><td class="muted">${bg}</td></tr>`;
      }).join('');
      parts.push(`<div class="gv-nerd-sec">
        <h3 class="gv-nerd-h">CABBAGE AST breakdown · ${esc(entry.symbol)}${sp ? ` in ${sp}` : ''}${std}</h3>
        <div class="table-wrap gv-vwrap"><table class="res-table gv-vtable"><thead><tr>
          <th>Antibiotic</th><th>n</th><th>R</th><th>I</th><th>S</th><th>Resistant</th><th>Species bg</th>
        </tr></thead><tbody>${rowsHtml}</tbody></table></div>
      </div>`);
    }
  }

  // 2. Pooled sister alleles & related second alleles
  const members = gene?.members || [];
  const related = gene?.related || [];
  if (members.length > 1 || related.length > 0) {
    let html = '';
    if (members.length > 1) {
      const mRows = members.map((m, idx) => {
        const mr = ms?.rows?.get(String(m.template).trim());
        const fr = mr ? (Number(mr.fragmentCountAln ?? mr.fragmentCount) || 0) : null;
        const role = idx === 0 ? 'anchor' : 'pooled sister';
        return `<tr><td><code>${esc(m.template)}</code></td><td>${role}</td>`
          + `<td>${esc(m.row?.Score?.trim() || '—')}</td>`
          + `<td>${esc(m.row?.Query_Identity?.trim() ? `${parseFloat(m.row.Query_Identity).toFixed(1)}%` : '—')}</td>`
          + `<td>${esc(m.row?.Template_Coverage?.trim() ? `${parseFloat(m.row.Template_Coverage).toFixed(1)}%` : '—')}</td>`
          + `<td>${esc(m.row?.Depth?.trim() ? `${parseFloat(m.row.Depth).toFixed(1)}×` : '—')}</td>`
          + `<td>${fr != null ? fmtInt(fr) : '—'}</td></tr>`;
      }).join('');
      html += `<div class="table-wrap gv-vwrap"><table class="res-table gv-vtable"><thead><tr>
        <th>Template</th><th>Role</th><th>Score</th><th>Query id</th><th>Cov</th><th>Depth</th><th>Frags</th>
      </tr></thead><tbody>${mRows}</tbody></table></div>`;
    }
    if (related.length > 0) {
      const rRows = related.map(r => {
        const t2 = r.test || {};
        const relLbl = r.relation === 'two' ? '2nd allele' : 'unclear / possible minority';
        const sites = t2.evaluable != null ? `${t2.mixed ?? 0} / ${t2.evaluable} discriminating` : '—';
        const minor = t2.minorShare != null ? `${Math.round(100 * t2.minorShare)}%` : '—';
        return `<tr><td><code>${esc(r.other?.template || '')}</code></td><td>${esc(relLbl)}</td><td>${esc(sites)}</td><td>${esc(minor)}</td></tr>`;
      }).join('');
      html += `<div class="table-wrap gv-vwrap"><table class="res-table gv-vtable"><thead><tr>
        <th>Related allele</th><th>Call</th><th>Mixed sites</th><th>Minor share</th>
      </tr></thead><tbody>${rRows}</tbody></table></div>`;
    }
    parts.push(`<div class="gv-nerd-sec"><h3 class="gv-nerd-h">Allele clustering &amp; sister reads</h3>${html}</div>`);
  }

  // 3. Closest database allele comparison & ties
  const cl = gene?.closest;
  if (cl?.compared && (cl.differences > 0 || (cl.ties && cl.ties.length > 1))) {
    const ties = (cl.ties || []).filter(t => t !== cl.template).map(t => `<code>${esc(label(t))}</code>`);
    const dlRows = [
      ['Closest allele', `<code>${esc(label(cl.template))}</code>`],
      ['Consensus diffs', `${fmtInt(cl.differences)} in ${fmtInt(cl.compared)} compared bp (${(100 * (1 - cl.differences / cl.compared)).toFixed(2)}% id)`],
    ];
    if (ties.length) dlRows.push(['Equally close', ties.join(', ')]);
    parts.push(`<div class="gv-nerd-sec"><h3 class="gv-nerd-h">Allele match detail</h3><dl class="gv-annot gv-annot-compact">${dlRows.map(([k, v]) => `<dt>${esc(k)}</dt><dd>${v}</dd>`).join('')}</dl></div>`);
  }

  // 4. Uncovered stretches / coverage gaps
  const gaps = gene?.evidence?.gaps || [];
  if (gaps.length) {
    parts.push(`<div class="gv-nerd-sec"><h3 class="gv-nerd-h">Uncovered stretches (${gaps.length})</h3>${renderGapTable(gaps)}</div>`);
  }

  // 5. Raw KMA .res & .mapstat fields (collapsible so Overview stays scannable)
  const rawEntries = [];
  for (const [k, v] of Object.entries(row || {})) {
    if (k.startsWith('_') || v == null || typeof v === 'object') continue;
    if (String(v).trim() !== '') rawEntries.push([k, String(v).trim()]);
  }
  if (msRow) {
    for (const [k, v] of Object.entries(msRow)) {
      if (k === 'refSequence' || k.startsWith('_') || v == null || typeof v === 'object') continue;
      if (String(v).trim() !== '') rawEntries.push([`mapstat.${k}`, String(v).trim()]);
    }
  }
  if (ms?.totalFragments > 0) rawEntries.push(['mapstat.totalFragments', fmtInt(ms.totalFragments)]);
  if (rawEntries.length) {
    parts.push(`<details class="gv-raw-fold">
      <summary><span class="ev-name">Raw KMA output (.res &amp; .mapstat)</span><span class="ev-meta">${rawEntries.length} fields</span></summary>
      <dl class="gv-raw-grid">${rawEntries.map(([k, v]) => `<div><dt>${esc(k)}</dt><dd>${esc(v)}</dd></div>`).join('')}</dl>
    </details>`);
  }

  if (!parts.length) return '';
  return `<div class="gv-nerd-stack gv-nerd-only">${parts.join('')}</div>`;
}

function renderGapTable(gaps) {
  const rows = gaps.map(g => {
    const loc = g.edge === 'start' ? '5′ end' : g.edge === 'end' ? '3′ end' : 'internal';
    const call = g.missing
      ? '<span class="rep-tag rep-tag-warn">missing</span>'
      : '<span class="rep-tag rep-tag-muted">thin cov</span>';
    return `<tr><td>${fmtInt(g.start)}–${fmtInt(g.end)}</td><td>${fmtInt(g.length)} bp</td><td>${loc}</td>`
      + `<td>${Number.isFinite(g.log10P) ? g.log10P.toFixed(1) : '—'}</td><td>${call}</td></tr>`;
  }).join('');
  return `<div class="table-wrap gv-vwrap"><table class="res-table gv-vtable"><thead><tr>
    <th>Range (bp)</th><th>Length</th><th>Location</th><th>log₁₀(P)</th><th>Call</th>
  </tr></thead><tbody>${rows}</tbody></table></div>`;
}

function renderCovNerdStats(dStats, gaps) {
  if (!dStats) return '';
  const items = [
    ['Min', `${fmtInt(Math.round(dStats.min))}×`],
    ['Q25', `${fmtInt(Math.round(dStats.q25))}×`],
    ['Median', `${fmtInt(Math.round(dStats.median))}×`],
    ['Mean', `${dStats.mean.toFixed(1)}×`],
    ['Q75', `${fmtInt(Math.round(dStats.q75))}×`],
    ['Max', `${fmtInt(Math.round(dStats.max))}×`],
    ['Breadth ≥1×', `${dStats.breadth.toFixed(1)}%`],
    ['≥10×', `${dStats.cov10.toFixed(1)}%`],
    ['≥30×', `${dStats.cov30.toFixed(1)}%`],
    ['CV (SD/mean)', dStats.cv != null ? dStats.cv.toFixed(2) : '—'],
  ];
  const statsHtml = `<div class="gv-stats gv-stats-nerd gv-nerd-only">${items.map(([k, v]) => `<span class="gv-stat"><span class="gv-k">${esc(k)}</span><span class="gv-v">${esc(v)}</span></span>`).join('')}</div>`;
  const gapHtml = gaps.length
    ? `<div class="gv-nerd-sec gv-nerd-only"><h3 class="gv-nerd-h">Uncovered stretches (${gaps.length})</h3>${renderGapTable(gaps)}</div>`
    : '';
  return statsHtml + gapHtml;
}

function renderProtein(aa) {
  const termIdx = aa.endsWith('*') ? aa.length - 1 : -1;
  let html = '';
  for (let i = 0; i < aa.length; i += 60) {
    let chunk = '';
    const end = Math.min(aa.length, i + 60);
    for (let j = i; j < end; j++) {
      const ch = aa[j];
      if (ch === '*') chunk += j === termIdx ? '<span class="gv-lc">*</span>' : '<span class="gv-stop">*</span>';
      else chunk += esc(ch);
    }
    html += `<div class="gv-seqline"><span class="gv-pos">${i + 1}</span><span class="gv-bases">${chunk}</span></div>`;
  }
  return html;
}

function renderPointPositions(calls) {
  const rank = (s) => (s === 'hit' || s === 'found' ? 0 : s === 'minority' || s === 'needs' || s === 'caution' || s === 'other' ? 1 : s === 'wildtype' ? 2 : 3);
  const sorted = [...calls].sort((a, b) => rank(a.status) - rank(b.status) || a.row.line - b.row.line);
  const rows = sorted.map(c => {
    const r = c.row;
    const isMut = c.status !== 'wildtype' && c.status !== 'undetermined';
    const resTxt = c.status === 'undetermined' ? (c.reason || 'undetermined') : c.status;
    return `<tr${c.status === 'undetermined' ? ' class="row-partial"' : ''}>`
      + `<td><code>${esc(siteName(r))}</code></td>`
      + `<td><code>${esc(r.ref)}</code></td>`
      + `<td><code>${esc(r.alts.join(', '))}</code></td>`
      + `<td>${esc(c.read || '—')}</td>`
      + `<td>${c.depth != null ? `${fmtInt(c.depth)}×` : '—'}</td>`
      + `<td>${c.share != null ? `${Math.round(100 * c.share)}%` : '—'}</td>`
      + `<td>${isMut ? `<span class="rep-tag rep-tag-warn">${esc(resTxt)}</span>` : esc(resTxt)}</td>`
      + `<td class="fn">${esc((r.antibiotics || []).join(', ') || '—')}</td></tr>`;
  }).join('');
  return `<div class="table-wrap gv-vwrap"><table class="res-table gv-vtable gv-feat-table"><thead><tr>
    <th>Site</th><th>Ref</th><th>Resistant</th><th>Reads show</th><th>Depth</th><th>Share</th><th>Result</th><th>Antibiotics</th>
  </tr></thead><tbody>${rows}</tbody></table></div>`;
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

function renderVariants(variants, mixed = null) {
  let html = '<div class="gv-var-stack">';
  html += `<div class="gv-var-sec"><h3 class="gv-nerd-h">Consensus variants vs reference (${variants.length})</h3>`;
  if (!variants.length) {
    html += '<p class="gv-var-empty">No consensus variants. The consensus matches the reference allele.</p>';
  } else {
    html += '<div class="table-wrap gv-vwrap"><table class="res-table gv-vtable"><thead><tr>'
      + '<th>Position</th><th>Change</th><th>Type</th><th>Depth</th><th>Allele freq</th><th>Filter</th>'
      + '</tr></thead><tbody>';
    for (const v of variants) {
      const ftCls = v.ft && v.ft !== 'PASS' ? ' class="gv-lc"' : '';
      html += `<tr><td>${v.pos}</td><td class="gv-change">${esc(v.ref)} → ${esc(v.alt)}</td>`
        + `<td>${variantType(v.ref, v.alt)}</td><td>${v.dp}×</td><td>${(v.af * 100).toFixed(0)}%</td>`
        + `<td${ftCls}>${esc(v.ft || '-')}</td></tr>`;
    }
    html += '</tbody></table></div>';
  }
  html += '</div>';

  if (mixed) {
    const sites = mixed.sites || [];
    const errTxt = mixed.error != null ? ` · est. error ${(mixed.error * 100).toFixed(2)}%` : '';
    html += `<div class="gv-nerd-sec"><h3 class="gv-nerd-h">Intra-sample mixed sites (${sites.length})${esc(errTxt)}</h3>`;
    if (!sites.length) {
      html += '<p class="gv-var-empty">No positions carry a minor base above the estimated sequencing error rate.</p>';
    } else {
      html += '<div class="table-wrap gv-vwrap"><table class="res-table gv-vtable"><thead><tr>'
        + '<th>Position</th><th>Major</th><th>Minor</th><th>Minor %</th><th>Depth</th>'
        + '</tr></thead><tbody>';
      for (const s of sites) {
        html += `<tr><td>${s.pos}</td><td><code>${esc(s.top)}</code> (${fmtInt(s.topN)})</td>`
          + `<td><code>${esc(s.second)}</code> (${fmtInt(s.secondN)})</td>`
          + `<td>${(100 * s.share).toFixed(1)}%</td><td>${fmtInt(s.depth)}×</td></tr>`;
      }
      html += '</tbody></table></div>';
    }
    html += '</div>';
  }
  return html + '</div>';
}

// ── Coverage plot ──

function drawCoverage(container, depth, variants, mean, missing = []) {
  const canvas = container.querySelector('.gv-cov');
  const hoverEl = container.querySelector('.gv-cov-hover');
  if (!canvas) return;
  const padL = 38, padR = 8, padT = 14, padB = 18;
  let hoverIdx = -1;

  const draw = () => {
    const cssW = canvas.clientWidth || 600;
    const cssH = canvas.clientHeight || 180;
    const dpr = window.devicePixelRatio || 1;
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, cssW, cssH);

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

    // interactive pointer crosshair
    if (hoverIdx >= 0 && hoverIdx < n) {
      const hx = x(hoverIdx), hy = y(depth[hoverIdx]);
      ctx.strokeStyle = 'rgba(0,0,0,0.4)';
      ctx.beginPath(); ctx.moveTo(hx, padT); ctx.lineTo(hx, padT + h); ctx.stroke();
      ctx.fillStyle = '#000';
      ctx.beginPath(); ctx.arc(hx, hy, 3, 0, Math.PI * 2); ctx.fill();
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

  if (depth.length > 1) {
    canvas.addEventListener('pointermove', (e) => {
      const rect = canvas.getBoundingClientRect();
      const w = rect.width - padL - padR;
      if (w <= 0) return;
      const rel = Math.max(0, Math.min(1, (e.clientX - rect.left - padL) / w));
      const idx = Math.round(rel * (depth.length - 1));
      if (idx === hoverIdx) return;
      hoverIdx = idx;
      if (hoverEl) hoverEl.textContent = `Pos ${fmtInt(idx + 1)} bp · ${fmtInt(depth[idx])}×`;
      draw();
    });
    canvas.addEventListener('pointerleave', () => {
      if (hoverIdx < 0) return;
      hoverIdx = -1;
      if (hoverEl) hoverEl.textContent = '';
      draw();
    });
  }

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

  html += '</tbody></table></div></div>';

  // Nerd-only locus certification boundaries & flank depth diagnostics
  const locRows = loci.map(loc => {
    const lStop = loc.leftBp > 0 ? (STOP_LABELS[loc.leftStop] || loc.leftStop || '—') : '0 bp';
    const rStop = loc.rightBp > 0 ? (STOP_LABELS[loc.rightStop] || loc.rightStop || '—') : '0 bp';
    const pairLbl = !loc.paired ? 'unphased' : (PAIR_TIER_LABELS[loc.pairTier] || loc.pairTier || 'unbranched');
    const depths = `${loc.leftDepth ? `${loc.leftDepth.toFixed(1)}×` : '—'} / ${loc.rightDepth ? `${loc.rightDepth.toFixed(1)}×` : '—'}`;
    return `<tr><td>#${loc.index}</td><td>${esc(fmtBp(loc.leftBp))} · ${esc(lStop)}</td><td>${esc(fmtBp(loc.rightBp))} · ${esc(rStop)}</td><td>${esc(depths)}</td><td>${esc(pairLbl)}</td></tr>`;
  }).join('');
  html += `<div class="gv-nerd-sec gv-nerd-only">
    <h4 class="gv-ctx-h">Locus certification &amp; flank boundaries</h4>
    <div class="table-wrap gv-vwrap"><table class="res-table gv-vtable"><thead><tr>
      <th>Locus</th><th>Upstream (5′)</th><th>Downstream (3′)</th><th>Flank depth (L / R)</th><th>Pairing</th>
    </tr></thead><tbody>${locRows}</tbody></table></div>
  </div></div>`;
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
