/* report.js — the results report, read top to bottom:
 *
 *   Resistance genes found, grouped by drug class, each with the antibiotics
 *   it affects (ResFinder's phenotype table) and, when the species is known,
 *   how often isolates of that species carrying the gene tested resistant
 *   (CABBAGE), next to the rate among all sequenced isolates of the species.
 *   Then the classes with no acquired gene, the genes ResFinder lists as
 *   natural to the species, partial genes, CARD matches that have no drug
 *   class, and virulence factors grouped by VFDB category. Point mutations
 *   from PointFinder's table for the species follow the genes, with the
 *   rates of isolates carrying the same mutation.
 *
 * Which hits count is decided from the sliders (hits.js): a gene is called
 * when it passes both, partial when it passes identity but not coverage,
 * when only its well-aligned part would pass, or when a stop codon or a
 * frameshift cuts its protein short. The reads behind each gene are checked
 * (evidence.js): stretches with no reads against the gene's depth, reads
 * KMA divided between sister alleles, a second allele, the closest allele
 * when the sample's is not in the database. Those findings are the
 * warnings ("check alignment") and notes under each gene.
 *
 * Everything is derived from the KMA results already in memory. Changing the
 * species or the breakpoint standard re-renders the body; nothing about the
 * sample leaves the browser.
 */

import { describeHit, classGroup, CLASS_GROUPS, antibioticPhrase, sameVariantFamily, intrinsicNote } from './genes.js';
import { loadAssociations, getManifest, linkedEvidence, pointEvidence, resolveSpecies, STANDARDS, DEFAULT_STANDARD } from './cabbage.js';
import { describeThresholds, normaliseThresholds, num } from './thresholds.js';
import { classifyResult, partialPhrase } from './hits.js';
import { mapstatOf } from './evidence.js';
import { pointfinderSpecies, mutationLabel, listedAt, POINTFINDER_COVERS, POINT_CALL } from './pointfinder.js';
import { lookupGeneContext, describeGeneContext, ARGJACENT_VERSION } from './argjacent.js';
import { buildAiDossier } from './dossier.js';

const AMR_DBS = new Set(['resfinder', 'card_homolog']);
export const DB_NAMES = { resfinder: 'ResFinder 2.7.0', card_homolog: 'CARD 4.0.1', vfdb_core: 'VFDB set A' };
const READ_TYPES = { paired: 'Illumina paired-end', single: 'single-end', nanopore: 'Oxford Nanopore' };

// VFDB categories, most clinically telling first; others follow alphabetically.
const VF_ORDER = ['Exotoxin', 'Exoenzyme', 'Adherence', 'Invasion', 'Immune modulation', 'Effector delivery system',
  'Biofilm', 'Nutritional/Metabolic factor', 'Motility', 'Stress survival', 'Regulation',
  'Antimicrobial activity/Competitive advantage', 'Post-translational modification', 'Others'];

const esc = (s) => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;')
  .replace(/>/g, '&gt;').replace(/"/g, '&quot;');
const fmtN = (n) => Number(n).toLocaleString('en-US');
const pct = (num, den) => (100 * num / den).toFixed(1) + '%';
const cap1 = (s) => s.charAt(0).toUpperCase() + s.slice(1);
const andWords = (a) => (a.length > 1 ? `${a.slice(0, -1).join(', ')} and ${a[a.length - 1]}` : a[0] || '');

// "Staphylococcus aureus" → "S. aureus"
const shortSpecies = (s) => s.replace(/^([A-Z])[a-z]+ /, '$1. ');

// ── Model (species-independent) ──

// The same beta-lactamase family or van cluster, whose alleles the two
// databases name differently (blaTEM-1B / TEM-219, VanHAX / vanA).
function familyKey(gene) {
  const g = gene.toLowerCase();
  let m = g.match(/^bla([a-z]+(?:-[a-z]+)?)-?\d/);
  if (m) return 'bla:' + m[1];
  m = g.match(/^van(?:h)?([a-z])/);
  return m ? 'van:' + m[1] : null;
}

function buildModel(results, thresholds) {
  const m = {
    amrRan: [], vfRan: false, failed: [], amrFailed: false, vfFailed: false,
    genes: new Map(), otherCard: [], vf: [], partial: [], point: null,
  };
  const cardHits = [];
  results.forEach((r, section) => {
    // PointFinder's mutations, read in comprehensive.js; its gene hits are
    // reference genes of the species, not resistance genes.
    if (r.database === 'pointfinder') {
      const failed = r.exitCode !== 0 || !r.pointfinder;
      m.point = { section, ev: r.pointfinder || null, failed, error: r.pointfinderError || null, version: r.pointfinderVersion || '' };
      if (failed) m.failed.push('PointFinder');
      return;
    }
    const label = DB_NAMES[r.database] || r.dbLabel || r.database;
    if (r.exitCode !== 0) {
      m.failed.push(label);
      if (AMR_DBS.has(r.database)) m.amrFailed = true; else m.vfFailed = true;
      return;
    }
    if (AMR_DBS.has(r.database)) m.amrRan.push(label); else m.vfRan = true;
    if (!r.resTable) return;
    const ms = mapstatOf(r);
    const sorted = classifyResult(r, thresholds);
    for (const h of [...sorted.called, ...sorted.partial]) {
      const row = h.row;
      const hit = describeHit(row.Template, r.database, row);
      const members = h.members?.length ? h.members.map(x => x.template) : [row.Template];
      let frags = 0, bpTotal = 0, readCount = 0;
      for (const t of members) {
        const mr = ms.rows.get(String(t).trim());
        if (!mr) continue;
        frags += Number(mr.fragmentCountAln ?? mr.fragmentCount) || 0;
        bpTotal += Number(mr.bpTotal) || 0;
        readCount += Number(mr.readCount) || 0;
      }
      const len = num(row.Template_length) || h.evidence?.n || 0;
      const totalFragments = ms.totalFragments || 0;
      const fpkm = (totalFragments > 0 && len > 0) ? (frags * 1e9) / (len * totalFragments) : null;
      const rpm = totalFragments > 0 ? (frags * 1e6) / totalFragments : null;
      Object.assign(hit, {
        section, dbLabel: label, status: h.status, by: h.by, check: h.check, warning: h.warning,
        warnings: h.warnings || [], evidenceNotes: h.notes || [], call: h,
        identity: h.numbers.identity, templateIdentity: num(row.Template_Identity),
        coverage: h.numbers.coverage, depth: h.numbers.depth,
        fpkm, rpm, frags, bpTotal, readCount, totalFragments,
      });
      if (h.status === 'partial') { m.partial.push(hit); continue; }
      if (r.database === 'vfdb_core') m.vf.push(hit);
      else if (!hit.classes.length) m.otherCard.push(hit);
      else if (r.database === 'card_homolog') cardHits.push(hit);
      else addGene(m, hit);
    }
  });
  // CARD calls with the same name as a ResFinder call merge first, so a
  // variant-name merge can never take a CARD call that has its own match.
  const rest = cardHits.filter(hit => {
    const e = m.genes.get(hit.gene.toLowerCase());
    if (e) e.hits.push(hit);
    return !e;
  });
  for (const hit of rest) addGene(m, hit);
  for (const e of m.genes.values()) {
    // Annotation from a hit with a ResFinder entry when there is one.
    const a = e.hits.find(h => h.entry) || e.hits[0];
    Object.assign(e, {
      classes: a.classes, byClass: a.byClass, antibiotics: a.antibiotics,
      spectrumKnown: a.spectrumKnown, mechanism: a.mechanism || null, notes: a.notes, tag: a.tag,
    });
    e.best = e.hits.slice().sort((x, y) =>
      (y.depth ?? 0) - (x.depth ?? 0)
      || (y.frags ?? 0) - (x.frags ?? 0)
      || (y.identity ?? 0) - (x.identity ?? 0)
      || (y.coverage ?? 0) - (x.coverage ?? 0)
    )[0];
    // Every hit's warnings, not only the best one's: with two databases,
    // each names the database it comes from.
    const dbs = new Set(e.hits.map(h => h.dbLabel));
    e.warnings = [];
    for (const h of [e.best, ...e.hits.filter(x => x !== e.best)]) {
      for (const w of h.warnings) {
        const text = dbs.size > 1 ? `${h.dbLabel.split(' ')[0]}: ${w}` : w;
        if (!e.warnings.includes(text)) e.warnings.push(text);
      }
    }
    e.warning = e.warnings[0] || null;
    // Notes from the ResFinder hit when there is one, so alleles are named
    // the way the report names the gene.
    e.evidenceNotes = (e.hits.find(h => h.db === 'resfinder') || e.best).evidenceNotes;
  }
  return m;
}

// One entry per gene: ResFinder and CARD calls of the same gene merge. A
// CARD allele that only shares a family with a ResFinder call (TEM-219 next
// to blaTEM-1B, aph(3')-IIIa next to aph(3')-III) joins that entry if it has
// no CARD call yet: the two databases named the same locus differently.
function addGene(m, hit) {
  const key = hit.gene.toLowerCase();
  let e = m.genes.get(key);
  if (!e && hit.db === 'card_homolog') {
    const fam = familyKey(hit.gene);
    for (const f of m.genes.values()) {
      if (f.hits.some(h => h.db === 'card_homolog')) continue;
      if ((fam && familyKey(f.gene) === fam) || sameVariantFamily(f.gene, hit.gene)) { e = f; break; }
    }
  }
  if (!e) {
    e = { gene: hit.gene, hits: [] };
    m.genes.set(key, e);
  }
  e.hits.push(hit);
}

// Class groups with their genes; a gene with several classes appears in
// each, with that class's antibiotics. Identity and sources are shown once,
// where the gene first appears; main marks the gene's own (first) class.
// Entries in exclude (the species' intrinsic genes) are left out.
function groupGenes(m, exclude = new Set()) {
  const groups = new Map();
  for (const e of m.genes.values()) {
    if (exclude.has(e)) continue;
    const seen = new Map();
    for (const token of e.classes) {
      const g = classGroup(token);
      if (!groups.has(g.key)) groups.set(g.key, { g, items: [] });
      if (seen.has(g.key)) { seen.get(g.key).abs.push(...(e.byClass.get(token) || [])); continue; }
      const item = { e, abs: (e.byClass.get(token) || []).slice(), main: token === e.classes[0] };
      seen.set(g.key, item);
      groups.get(g.key).items.push(item);
    }
  }
  const order = (key) => { const i = CLASS_GROUPS.findIndex(g => g.key === key); return i < 0 ? CLASS_GROUPS.length : i; };
  const list = [...groups.values()].sort((a, b) => order(a.g.key) - order(b.g.key) || a.g.label.localeCompare(b.g.label));
  const shown = new Set();
  for (const grp of list) {
    grp.items.sort((a, b) => a.e.gene.localeCompare(b.e.gene, 'en', { sensitivity: 'base' }));
    for (const item of grp.items) {
      item.first = !shown.has(item.e);
      shown.add(item.e);
    }
  }
  return list;
}

// ── Rendering ──

// "In CABBAGE, S. aureus with mecA tested resistant to methicillin in 97.7%
// of 1,792 isolates, …, and to ceftaroline in 1.0% of 208. Across all
// sequenced S. aureus with a test result, 55.2% of 12,345 were resistant to
// methicillin, …" The four antibiotics with the most isolates tested; the
// CSV and Nerd Gene Detail have all of them.
function evidenceText(species, ev, rows) {
  const top = rows.slice(0, 4);
  const parts = top.map((r, i) => {
    const iTxt = r.i / r.n >= 0.05 ? ` (${pct(r.i, r.n)} intermediate)` : '';
    return i === 0
      ? `to ${r.antibiotic} in ${pct(r.r, r.n)} of ${fmtN(r.n)} isolates${iTxt}`
      : `to ${r.antibiotic} in ${pct(r.r, r.n)} of ${fmtN(r.n)}${iTxt}`;
  });
  const join = (items) => items.length > 1 ? items.slice(0, -1).join(', ') + ', and ' + items[items.length - 1] : items[0];
  const sp = esc(shortSpecies(species));
  let text = `In CABBAGE, <i>${sp}</i> with ${esc(ev.symbol)} tested resistant ${esc(join(parts))}.`;
  const bg = top.filter(r => r.background && r.background.n >= 20)
    .map((r, i) => `${pct(r.background.r, r.background.n)} of ${fmtN(r.background.n)}${i === 0 ? ' were resistant' : ''} to ${r.antibiotic}`);
  if (bg.length) text += ` Across all sequenced <i>${sp}</i> with a test result, ${esc(join(bg))}.`;
  return text;
}

// "73.7% of the gene at 97.6% identity; the first 270 bases are missing ·
// 41× depth · ResFinder". A hit partial by its alignment gives its
// well-aligned part; one whose protein is cut short says so.
const fmtPartial = (h) => {
  const depth = h.depth != null ? `${h.depth.toFixed(h.depth < 10 ? 1 : 0)}× depth` : null;
  const db = h.dbLabel.split(' ')[0];
  const phrase = h.call ? partialPhrase(h.call) : null;
  if (h.by === 'alignment' && h.check) {
    return [`${Math.round(100 * h.check.goodFraction)}% of the gene at ${(100 * h.check.goodIdentity).toFixed(1)}% identity${phrase ? `; ${phrase}` : ''}`, depth, db]
      .filter(Boolean).join(' · ');
  }
  if (h.by === 'stop' || h.by === 'frameshift') {
    return [`the whole gene at ${h.identity.toFixed(1)}% identity, but ${phrase}`, depth, db].filter(Boolean).join(' · ');
  }
  return [
    h.coverage != null ? `${h.coverage.toFixed(1)}% of the gene` + (h.identity != null ? ` at ${h.identity.toFixed(1)}% identity` : '') + (phrase ? `; ${phrase}` : '') : null,
    depth, db,
  ].filter(Boolean).join(' · ');
};

const ROW_CHEV = '<svg class="simple-chev" viewBox="0 0 16 16" aria-hidden="true"><path d="M6 3.5L10.5 8 6 12.5" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round"/></svg>';

const AB_METRICS = [
  { key: 'depth', label: 'Depth', col: 'Depth', tip: 'Sequencing depth (×): aligned bases divided by gene length' },
  { key: 'rel', label: 'Rel. %', col: 'Rel. %', tip: 'Gene-length-adjusted relative abundance (% within resistance or virulence genes, TPM-equivalent)' },
  { key: 'fpkm', label: 'FPKM', col: 'FPKM', tip: 'Fragments per kilobase per million input fragments (normalized for gene length and sequencing depth)' },
  { key: 'clr', label: 'CLR', col: 'CLR', tip: 'Centered log-ratio: ln(depth / geometric mean within resistance or virulence genes). Depth-invariant for metagenomes.' },
];

// Gene-length-adjusted abundance metrics for one set of detected genes.
// KMA Depth (= bpTotal / Template_length) is already normalized for gene length,
// so Depth_i / sum(Depth) is the exact TPM-equivalent compositional share and
// ln(Depth_i) - mean(ln(Depth)) is the scale-invariant centered log-ratio (CLR).
export function computeAbundance(items, getHit) {
  const byItem = new Map();
  let sumDepth = 0, posCount = 0, sumLog = 0, maxDepth = 0, maxFpkm = 0, hasFpkm = false;
  const raw = items.map((item) => {
    const h = getHit(item);
    const depth = (h?.depth != null && h.depth > 0) ? h.depth : null;
    const fpkm = (h?.fpkm != null && Number.isFinite(h.fpkm)) ? h.fpkm : null;
    if (depth != null) {
      sumDepth += depth;
      posCount++;
      sumLog += Math.log(depth);
      if (depth > maxDepth) maxDepth = depth;
    }
    if (fpkm != null) {
      hasFpkm = true;
      if (fpkm > maxFpkm) maxFpkm = fpkm;
    }
    return { item, h, depth, fpkm };
  });
  const meanLog = posCount >= 2 ? sumLog / posCount : null;
  let maxAbsClr = 1;
  for (const r of raw) {
    const rel = (sumDepth > 0 && r.depth != null) ? (100 * r.depth / sumDepth) : null;
    const clr = (meanLog != null && r.depth != null) ? (Math.log(r.depth) - meanLog) : null;
    if (clr != null && Math.abs(clr) > maxAbsClr) maxAbsClr = Math.abs(clr);
    byItem.set(r.item, {
      depth: r.depth, rel, fpkm: r.fpkm, clr, clrSingleton: posCount === 1, nGenes: posCount,
      rpm: r.h?.rpm ?? null, frags: r.h?.frags ?? null, bpTotal: r.h?.bpTotal ?? null,
      readCount: r.h?.readCount ?? null, totalFragments: r.h?.totalFragments ?? null,
    });
  }
  return { byItem, hasFpkm, maxDepth, maxFpkm, maxAbsClr, count: posCount };
}

export const fmtDepth = (d) => (d < 10 ? d.toFixed(1) : fmtN(Math.round(d))) + '×';
export const fmtRel = (r) => (r < 0.1 ? '<0.1%' : r >= 99.95 ? '100%' : r.toFixed(1) + '%');
export const fmtFpkm = (f) => (f >= 10000 ? (f / 1000).toFixed(1) + 'k' : f >= 100 ? fmtN(Math.round(f)) : f.toFixed(1));
export const fmtClr = (c) => (c > 0.004 ? '+' : c < -0.004 ? '−' : '') + Math.abs(c).toFixed(2);

function abTooltip(ab) {
  if (!ab) return '';
  const bits = [];
  if (ab.depth != null) bits.push(`${fmtDepth(ab.depth)} depth`);
  if (ab.rel != null) bits.push(`${fmtRel(ab.rel)} rel. abundance`);
  if (ab.fpkm != null) bits.push(`${fmtFpkm(ab.fpkm)} FPKM`);
  if (ab.clr != null && !ab.clrSingleton) bits.push(`CLR ${fmtClr(ab.clr)}`);
  else if (ab.clrSingleton) bits.push('CLR n/a (requires ≥2 genes)');
  return bits.join(' · ');
}

function renderAbundanceCell(ab, metric) {
  if (!ab) return '<span class="simple-ab"><span class="ab-val muted">—</span></span>';
  const tip = abTooltip(ab);
  let val = '—', unit = '';
  if (metric === 'clr') {
    if (ab.clr != null && !ab.clrSingleton) { val = fmtClr(ab.clr); unit = ' CLR'; }
  } else if (metric === 'rel') {
    if (ab.rel != null) { val = fmtRel(ab.rel); unit = ' rel'; }
  } else if (metric === 'fpkm') {
    if (ab.fpkm != null) { val = fmtFpkm(ab.fpkm); unit = ' FPKM'; }
  } else if (ab.depth != null) {
    val = fmtDepth(ab.depth);
  }
  return `<span class="simple-ab" title="${esc(tip)}"><span class="ab-val${val === '—' ? ' muted' : ''}">${esc(val)}${unit ? `<span class="ab-unit">${esc(unit)}</span>` : ''}</span></span>`;
}

function renderPctBarCell(val, kind, { warn = false, tip = '' } = {}) {
  if (val == null) return '<span class="simple-pct"><span class="pct-val muted">—</span></span>';
  const clamped = Math.max(0, Math.min(100, val));
  const txt = clamped >= 99.95 ? '100%' : `${clamped.toFixed(1)}%`;
  const w = Math.max(2, Math.round(clamped * 10) / 10);
  return `<span class="simple-pct${warn ? ' is-warn' : ''}" title="${esc(tip)}">`
    + `<span class="pct-val">${txt}<span class="pct-unit"> ${kind}</span></span>`
    + `<span class="pct-bar"><i style="width:${w}%"></i></span></span>`;
}

function renderIdCell(hit) {
  const id = hit?.identity;
  const cov = hit?.coverage;
  const tip = id != null ? `${id.toFixed(1)}% identity` + (cov != null ? ` · ${cov.toFixed(1)}% coverage` : '') : '';
  return renderPctBarCell(id, 'id', { warn: id != null && id < 95, tip });
}

function renderCovCell(hit, hasWarn = false) {
  const cov = hit?.coverage;
  const id = hit?.identity;
  const tip = cov != null ? `${cov.toFixed(1)}% coverage` + (id != null ? ` · ${id.toFixed(1)}% identity` : '') : '';
  return renderPctBarCell(cov, 'cov', { warn: hasWarn || (cov != null && cov < 95), tip });
}

function renderMetricToggle(activeMetric, hasFpkm) {
  const opts = AB_METRICS.filter(m => m.key !== 'fpkm' || hasFpkm);
  return `<div class="ab-seg" role="group" aria-label="Abundance metric">`
    + opts.map(m => `<button class="ab-seg-btn${m.key === activeMetric ? ' active' : ''}" type="button" data-metric="${m.key}" aria-pressed="${m.key === activeMetric}" title="${esc(m.tip)}">${esc(m.label)}</button>`).join('')
    + `</div>`;
}

export function mountReport(el, ctx) {
  // ctx: { results, readType, inputNames, sampleName, thresholds,
  //        qc: {tone, text} | null, host: {stats, error} | null (human read
  //        removal), species, nerdMode, pointRun: { selected, species } (PointFinder
  //        at the run), onSpeciesChange, onCsv, onCabbageLoaded, openHit, log }
  const model = buildModel(ctx.results, ctx.thresholds);
  const analyzedWhen = new Date().toLocaleString('en-GB', { dateStyle: 'medium', timeStyle: 'short' });
  const st = {
    species: ctx.species || '',
    standard: ctx.standard && STANDARDS[ctx.standard] ? ctx.standard : DEFAULT_STANDARD,
    assoc: null,
    assocErr: null,
    release: null,
    loading: true,
    context: ctx.context || null,
    nerd: !!ctx.nerdMode,
    metric: 'depth',
  };
  let lastAbSpecies = Symbol();

  el.addEventListener('click', (e) => {
    const mBtn = e.target.closest('.ab-seg-btn');
    if (mBtn && mBtn.dataset.metric && mBtn.dataset.metric !== st.metric) {
      st.metric = mBtn.dataset.metric;
      render();
      return;
    }
    const b = e.target.closest('.gene-btn');
    if (b) ctx.openHit?.(Number(b.dataset.sec), b.dataset.template);
  });

  render();
  loadAssociations()
    .then(async (a) => {
      st.assoc = a;
      if (!a.standards.includes(st.standard)) st.standard = a.defaultStandard;
      try { st.release = (await getManifest()).release; } catch (_) {}
    })
    .catch((err) => { st.assocErr = err; ctx.log?.('CABBAGE data unavailable: ' + err.message, 'warn'); })
    .finally(() => {
      st.loading = false;
      render();
      ctx.onCabbageLoaded?.();
    });

  function resolved() {
    return st.assoc && st.species ? resolveSpecies(st.assoc.species, st.species) : null;
  }

  function computeDerived() {
    const species = resolved();
    // Genes ResFinder lists as natural to the sample's species are set
    // apart and not counted as acquired resistance. This needs only the
    // species as typed, not CABBAGE.
    const intrinsic = new Map();
    if (st.species) {
      for (const e of model.genes.values()) {
        const note = intrinsicNote(e.notes, st.species);
        if (note) intrinsic.set(e, note);
      }
    }
    const acquired = [...model.genes.values()].filter(e => !intrinsic.has(e));
    const groups = groupGenes(model, new Set(intrinsic.keys()));

    const evByGene = new Map();
    if (species) {
      for (const e of acquired) {
        const ev = linkedEvidence(st.assoc, species, [e.gene, ...e.hits.map(h => h.name)], e.antibiotics, st.standard);
        if (ev && ev.rows.length) evByGene.set(e, ev);
      }
    }
    const evByMut = new Map();
    const pointEv = model.point?.ev;
    if (species && pointEv) {
      for (const m of [...pointEv.found, ...(pointEv.otherChanges || [])]) {
        const ev = pointEvidence(st.assoc, species, m.symbols, m.antibiotics, st.standard);
        if (ev && ev.rows.length) evByMut.set(m, ev);
      }
    }
    const amrAb = computeAbundance(acquired, e => e.best);
    const vfAb = computeAbundance(model.vfRan ? model.vf : [], h => h);
    const tableAbundance = new Map();
    for (const e of acquired) {
      const ab = amrAb.byItem.get(e);
      if (!ab) continue;
      for (const h of e.hits) tableAbundance.set(`${h.section}\0${h.template}`, { ab, pool: 'amr' });
    }
    for (const e of intrinsic.keys()) {
      for (const h of e.hits) tableAbundance.set(`${h.section}\0${h.template}`, { ab: null, reason: 'intrinsic' });
    }
    for (const h of model.otherCard) {
      tableAbundance.set(`${h.section}\0${h.template}`, { ab: null, reason: 'otherCard' });
    }
    for (const h of (model.vfRan ? model.vf : [])) {
      const ab = vfAb.byItem.get(h);
      if (ab) tableAbundance.set(`${h.section}\0${h.template}`, { ab, pool: 'vf' });
    }
    for (const h of model.partial) {
      tableAbundance.set(`${h.section}\0${h.template}`, { ab: null, reason: 'partial' });
    }
    return { species, intrinsic, acquired, groups, evByGene, evByMut, pointEv, amrAb, vfAb, tableAbundance };
  }

  function bindInteractiveControls() {
    const input = el.querySelector('#rep-species');
    if (input) {
      input.addEventListener('change', () => {
        st.species = input.value.trim();
        ctx.onSpeciesChange?.(st.species);
        render();
      });
    }
    const std = el.querySelector('#rep-standard');
    if (std) {
      std.addEventListener('change', (e) => {
        st.standard = e.target.value;
        ctx.onStandardChange?.(st.standard);
        render();
      });
    }
  }

  function setSpecies(text) {
    st.species = text || '';
    render();
  }

  function setContext(newContext) {
    st.context = newContext || null;
    render();
  }

  function setNerdMode(on) {
    st.nerd = !!on;
  }

  function groupPointFound(found) {
    const entries = [];
    const sets = new Map();
    for (const m of found) {
      const k = m.together ? `${m.template}|${m.together.note}` : null;
      if (k && sets.has(k)) { sets.get(k).push(m); continue; }
      const e = [m];
      if (k) sets.set(k, e);
      entries.push(e);
    }
    return entries;
  }

  function render() {
    const d = computeDerived();
    renderReport(d);
    bindInteractiveControls();
    emitCsv(d.species, d.evByGene, d.evByMut);
    if (st.species !== lastAbSpecies) {
      lastAbSpecies = st.species;
      ctx.onAbundanceChange?.(d.tableAbundance);
    }
  }

  function renderReportHeader(d) {
    const { species } = d;
    const sample = ctx.sampleName || 'sample';
    const dbs = ctx.results.map(r => DB_NAMES[r.database] || r.dbLabel).join(', ');
    const th = ctx.thresholds;
    const standardOptions = Object.entries(STANDARDS)
      .map(([k, s]) => `<option value="${k}" title="${esc(s.detail)}"${k === st.standard ? ' selected' : ''}>${esc(s.label)}</option>`).join('');
    const showStd = !!(st.assoc && st.assoc.standards.length > 1 && species);
    const facts = [
      ['Species', `<input type="text" class="rep-species-input" id="rep-species" list="species-list" autocomplete="off" spellcheck="false" placeholder="Enter species (optional)" value="${esc(st.species)}" aria-label="Species"><span class="print-only rep-species-print">${esc(st.species || 'not given')}</span><span class="rep-species-status">${esc(st.species && st.assoc && !species ? 'not in CABBAGE' : '')}</span>`],
      ['Reads', esc([READ_TYPES[ctx.readType], (ctx.inputNames || []).join(', ')].filter(Boolean).join(' · '))],
      ['Databases', esc(dbs) + (th ? ` · ${esc(describeThresholds(th))}` : '')],
      ['Breakpoints', `<select id="rep-standard" class="rep-standard" aria-label="Breakpoint standard for the CABBAGE rates">${standardOptions}</select><span class="print-only rep-standard-print">${esc(STANDARDS[st.standard]?.label || st.standard)}</span>`, 'rep-fact-standard', !showStd],
    ];
    if (ctx.qc) facts.push(['Read quality', `<span class="qc-${esc(ctx.qc.tone)}">${esc(ctx.qc.text)}</span>`]);
    if (ctx.host) facts.push(['Human reads', hostFact(ctx.host)]);
    facts.push(['Genomic context', contextFact(st.context), 'rep-fact-context', !st.context]);
    facts.push(['Analyzed', esc(analyzedWhen)]);

    const alertHint = '<span class="res-nerd-only">Open the Run log below for details.</span><span class="res-simple-only">Turn on Nerd mode to inspect the run log.</span>';
    return `<header class="report-head">
      <h2 class="report-title" id="rep-title">Results for ${esc(sample)}</h2>
      ${model.failed.length ? `<p class="rep-alert">${esc(model.failed.join(' and '))} failed. ${alertHint}</p>` : ''}
      <dl class="report-facts">${facts.map(([k, v, id, hidden]) => `<div${id ? ` id="${id}"` : ''}${hidden ? ' hidden' : ''}><dt>${k}</dt><dd>${v}</dd></div>`).join('')}</dl>
    </header>`;
  }

  function renderReport(d) {
    const { species, intrinsic, acquired, groups, evByGene, evByMut, pointEv, amrAb, vfAb } = d;
    const foundMuts = pointEv?.found || [];
    const mutEntries = groupPointFound(foundMuts);
    const vfHits = model.vfRan ? model.vf : [];
    const hasFpkm = amrAb.hasFpkm || vfAb.hasFpkm;
    const metric = (st.metric === 'fpkm' && !hasFpkm) ? 'depth' : st.metric;
    const metricMeta = AB_METRICS.find(m => m.key === metric) || AB_METRICS[0];
    let toggleShown = false;

    let bodyHtml = '';
    if (pointEv?.speciesMatch?.total && pointEv.speciesMatch.matched < pointEv.speciesMatch.total / 2) {
      bodyHtml += `<p class="rep-note rep-warn">Only ${pointEv.speciesMatch.matched} of ${pointEv.speciesMatch.total} ${esc(shortSpecies(pointEv.label))} PointFinder genes matched — check the species.</p>`;
    }

    const hasPrimary = acquired.length > 0 || mutEntries.length > 0 || vfHits.length > 0;

    if (acquired.length) {
      const toggle = !toggleShown ? (toggleShown = true, renderMetricToggle(metric, hasFpkm)) : '';
      const clrHint = metric === 'clr' && amrAb.count < 2 ? '<p class="simple-metric-note">CLR compares abundance against the geometric mean and requires at least 2 detected resistance genes.</p>' : '';
      bodyHtml += `<section class="simple-sec"><div class="simple-sec-head"><h3 class="simple-sec-title">Resistance genes (${acquired.length})</h3>${toggle}</div>${clrHint}`;
      groups.forEach((grp, gi) => {
        const colHeads = gi === 0
          ? `<span class="simple-col-heads"><span class="col-pct" title="Sequence identity over the aligned part of the gene">Id</span><span class="col-pct" title="Coverage across the full gene length">Cov</span><span class="col-ab" title="${esc(metricMeta.tip)}">${esc(metricMeta.col)}</span><span class="col-chev" aria-hidden="true"></span></span>`
          : '';
        bodyHtml += `<div class="simple-group"><div class="simple-group-head"><span class="simple-group-name">${esc(grp.g.label)}</span>${colHeads}</div><div class="simple-list">`;
        for (const item of grp.items) {
          const e = item.e;
          const drugs = antibioticPhrase(grp.g.key, item.abs);
          const drugTxt = drugs ? cap1(drugs) : 'Antibiotics not listed';
          const mechTxt = e.mechanism ? `<span class="simple-mech">${esc(e.mechanism)}</span> · ` : '';
          const gCtx = lookupGeneContext(st.context, e.best.db, e.best.template);
          const ctxSummary = gCtx ? describeGeneContext(gCtx, st.context?.idToMeta) : null;
          const ctxBadge = ctxSummary?.classification?.badge && ctxSummary.classification.badge !== 'unclassified'
            ? ctxBadgeHtml(ctxSummary)
            : '';
          const tags = [
            e.tag ? `<span class="rep-tag">${esc(e.tag)}</span>` : '',
            ctxBadge,
            e.warnings.length ? '<span class="rep-tag rep-tag-warn">check alignment</span>' : '',
          ].filter(Boolean).join('');
          const idCell = renderIdCell(e.best);
          const covCell = renderCovCell(e.best, e.warnings.length > 0);
          const abCell = renderAbundanceCell(amrAb.byItem.get(e), metric);
          bodyHtml += `<button type="button" class="simple-row gene-btn" data-sec="${e.best.section}" data-template="${esc(e.best.template)}">`
            + `<span class="simple-row-main"><span class="simple-row-top"><span class="simple-gene">${esc(e.gene)}</span>${tags}</span>`
            + `<span class="simple-sub">${mechTxt}${esc(drugTxt)}</span></span>`
            + `<span class="simple-metrics">${idCell}${covCell}${abCell}</span>${ROW_CHEV}</button>`;
        }
        bodyHtml += '</div></div>';
      });
      bodyHtml += '</section>';
    }

    if (mutEntries.length) {
      bodyHtml += `<section class="simple-sec"><div class="simple-sec-head"><h3 class="simple-sec-title">Point mutations (${foundMuts.length})</h3></div><div class="simple-list">`;
      for (const e of mutEntries) {
        const m = e[0];
        const label = e.length > 1 ? `${m.gene} (${e.length} mutations)` : mutationLabel(m);
        const depthStr = e.length > 1
          ? `${fmtN(Math.min(...e.map(x => x.depth)))}–${fmtN(Math.max(...e.map(x => x.depth)))}×`
          : `${fmtN(m.depth)}×`;
        const shareTag = m.share != null && m.share < 0.95 ? `<span class="rep-tag rep-tag-muted">${Math.round(100 * m.share)}% reads</span>` : '';
        bodyHtml += `<button type="button" class="simple-row gene-btn" data-sec="${model.point.section}" data-template="${esc(m.template)}">`
          + `<span class="simple-row-main"><span class="simple-row-top"><span class="simple-gene">${esc(label)}</span>${shareTag}</span>`
          + `<span class="simple-sub"><span class="simple-mech">Chromosomal mutation</span> · ${esc(mutationDrugs(m))}</span></span>`
          + `<span class="simple-metrics simple-metrics-point"><span class="ab-val" title="Read depth at mutation">${esc(depthStr)}</span></span>${ROW_CHEV}</button>`;
      }
      bodyHtml += '</div></section>';
    }

    if (vfHits.length) {
      const cats = new Map();
      for (const h of vfHits) {
        const cat = h.vf?.category || 'Other';
        if (!cats.has(cat)) cats.set(cat, []);
        if (!cats.get(cat).some(x => x.name === h.name)) cats.get(cat).push(h);
      }
      const rank = (c) => { const i = VF_ORDER.indexOf(c); return i < 0 ? VF_ORDER.length : i; };
      const ordered = [...cats.entries()].sort((a, b) => rank(a[0]) - rank(b[0]) || a[0].localeCompare(b[0]));
      const toggle = !toggleShown ? (toggleShown = true, renderMetricToggle(metric, hasFpkm)) : '';
      const vfClrHint = metric === 'clr' && vfAb.count < 2 ? '<p class="simple-metric-note">CLR compares abundance against the geometric mean and requires at least 2 detected virulence factors.</p>' : '';
      bodyHtml += `<section class="simple-sec"><div class="simple-sec-head"><h3 class="simple-sec-title">Virulence factors (${vfHits.length})</h3>${toggle}</div>${vfClrHint}`;
      ordered.forEach(([cat, hits], ci) => {
        const colHeads = ci === 0
          ? `<span class="simple-col-heads"><span class="col-pct" title="Sequence identity over the aligned part of the gene">Id</span><span class="col-pct" title="Coverage across the full gene length">Cov</span><span class="col-ab" title="${esc(metricMeta.tip)}">${esc(metricMeta.col)}</span><span class="col-chev" aria-hidden="true"></span></span>`
          : '';
        bodyHtml += `<div class="simple-group"><div class="simple-group-head"><span class="simple-group-name">${esc(cat)}</span>${colHeads}</div><div class="simple-list">`;
        for (const h of hits) {
          const factor = h.vf?.factor && h.vf.factor !== h.name ? `<span class="simple-mech">${esc(h.vf.factor)}</span>` : '';
          const prod = h.vf?.product ? (factor ? ` · ${esc(h.vf.product)}` : esc(h.vf.product)) : '';
          const idCell = renderIdCell(h);
          const covCell = renderCovCell(h, (h.warnings || []).length > 0);
          const abCell = renderAbundanceCell(vfAb.byItem.get(h), metric);
          bodyHtml += `<button type="button" class="simple-row gene-btn" data-sec="${h.section}" data-template="${esc(h.template)}">`
            + `<span class="simple-row-main"><span class="simple-row-top"><span class="simple-gene">${esc(h.name)}</span></span>`
            + `${(factor || prod) ? `<span class="simple-sub">${factor}${prod}</span>` : ''}</span>`
            + `<span class="simple-metrics">${idCell}${covCell}${abCell}</span>${ROW_CHEV}</button>`;
        }
        bodyHtml += '</div></div>';
      });
      bodyHtml += '</section>';
    }

    if (!hasPrimary && !model.failed.length) {
      const emptyMsg = model.amrRan.length
        ? 'No acquired resistance genes or mutations were detected.'
        : 'No virulence factors were detected.';
      bodyHtml += `<p class="simple-empty">${esc(emptyMsg)}</p>`;
    }

    // Secondary findings stay collapsed unless there are no primary hits.
    const openSecondary = !hasPrimary ? ' open' : '';

    if (intrinsic.size) {
      const entries = [...intrinsic.keys()].sort((a, b) => a.gene.localeCompare(b.gene, 'en', { sensitivity: 'base' }));
      bodyHtml += `<details class="simple-fold"${openSecondary}><summary><span class="ev-name">Intrinsic genes (${entries.length})</span><span class="ev-meta">natural to ${esc(shortSpecies(species || st.species))}</span></summary><div class="simple-list">`;
      for (const e of entries) {
        const groupsOf = [...new Set(e.classes.map(t => classGroup(t).key))];
        const drugs = groupsOf.map(key => antibioticPhrase(key, e.antibiotics)).filter(Boolean).join('; ');
        const mechTxt = e.mechanism ? `<span class="simple-mech">${esc(e.mechanism)}</span> · ` : '';
        const dTxt = e.best.depth != null ? fmtDepth(e.best.depth) : '—';
        bodyHtml += `<button type="button" class="simple-row gene-btn" data-sec="${e.best.section}" data-template="${esc(e.best.template)}">`
          + `<span class="simple-row-main"><span class="simple-row-top"><span class="simple-gene">${esc(e.gene)}</span><span class="rep-tag rep-tag-muted">intrinsic</span></span>`
          + `<span class="simple-sub">${mechTxt}${esc(drugs ? cap1(drugs) : 'Antibiotics not listed')}</span></span>`
          + `<span class="simple-metrics">${renderIdCell(e.best)}${renderCovCell(e.best)}<span class="simple-ab"><span class="ab-val">${esc(dTxt)}</span></span></span>${ROW_CHEV}</button>`;
      }
      bodyHtml += '</div></details>';
    }

    if (model.partial.length) {
      const hits = model.partial.slice().sort((a, b) => (b.coverage ?? 0) - (a.coverage ?? 0) || a.name.localeCompare(b.name));
      const tag = (h) => (h.by === 'stop' ? 'stop codon' : h.by === 'frameshift' ? 'frameshift' : 'partial');
      bodyHtml += `<details class="simple-fold"${openSecondary}><summary><span class="ev-name">Partial genes (${hits.length})</span><span class="ev-meta">incomplete or truncated</span></summary><div class="simple-list">`;
      for (const h of hits.slice(0, 15)) {
        const mechTxt = h.mechanism ? `<span class="simple-mech">${esc(h.mechanism)}</span> · ` : '';
        const clsTxt = h.classes.length ? `${classGroup(h.classes[0]).label}` : '';
        const phrase = h.call ? partialPhrase(h.call) : null;
        const sub = clsTxt
          ? `${mechTxt}${esc(clsTxt)}`
          : esc(phrase ? cap1(phrase) : fmtPartial(h));
        const dTxt = h.depth != null ? fmtDepth(h.depth) : '—';
        bodyHtml += `<button type="button" class="simple-row gene-btn" data-sec="${h.section}" data-template="${esc(h.template)}">`
          + `<span class="simple-row-main"><span class="simple-row-top"><span class="simple-gene">${esc(h.name)}</span><span class="rep-tag rep-tag-muted">${tag(h)}</span></span>`
          + `<span class="simple-sub">${sub}</span></span>`
          + `<span class="simple-metrics">${renderIdCell(h)}${renderCovCell(h, true)}<span class="simple-ab"><span class="ab-val">${esc(dTxt)}</span></span></span>${ROW_CHEV}</button>`;
      }
      bodyHtml += '</div></details>';
    }

    if (model.otherCard.length) {
      const hits = model.otherCard.slice().sort((a, b) => a.name.localeCompare(b.name));
      bodyHtml += `<details class="simple-fold"${openSecondary}><summary><span class="ev-name">Other CARD matches (${hits.length})</span><span class="ev-meta">efflux &amp; regulators</span></summary><div class="simple-fold-body"><div class="simple-vf-grid">`;
      for (const h of hits.slice(0, 20)) {
        bodyHtml += `<button type="button" class="simple-vf-btn gene-btn" data-sec="${h.section}" data-template="${esc(h.template)}"><span>${esc(h.name)}</span></button>`;
      }
      bodyHtml += '</div></div></details>';
    }

    bodyHtml += '<p class="simple-hint res-simple-only">Click any gene for details, or turn on Nerd mode for gene tables, diagnostics, alignments, and logs.</p>';
    bodyHtml += renderNerdExtras(d);
    el.innerHTML = `<article class="report" aria-labelledby="rep-title">${renderReportHeader(d)}<div class="report-body simple-report">${bodyHtml}</div></article>`;
  }

  // Nerd-only diagnostics below the compact overview (revealed immediately when
  // Nerd mode is toggled on, keeping the top overview identical and in place).
  function renderNerdExtras(d) {
    const { species, acquired, groups, evByGene, evByMut, pointEv } = d;
    let html = '';

    const cabNote = cabbageStatus(species, evByGene, acquired.length > 0);
    if (cabNote) html += cabNote;

    if (pointEv) {
      const extraMuts = [
        ...(pointEv.otherChanges || []).map(m => ({ m, tag: 'not in table', note: `PointFinder lists ${listedAt(m)} here` })),
        ...(pointEv.needs || []).map(m => ({ m, tag: 'alone', note: `counted only with ${m.requires}` })),
        ...(pointEv.minority || []).map(m => ({ m, tag: `${Math.round(100 * m.share)}% of reads`, note: mutationDrugs(m) })),
        ...(pointEv.caution || []).map(m => ({ m, tag: 'use with caution', note: mutationDrugs(m) })),
      ];
      let pfBody = '';
      const now = st.species ? pointfinderSpecies(st.species) : pointEv.species;
      if (now !== pointEv.species) {
        pfBody += `<p class="rep-note rep-warn">PointFinder ran for <i>${esc(shortSpecies(pointEv.label))}</i>.${now ? ` Run again to check <i>${esc(st.species)}</i>.` : ''}</p>`;
      }
      if (extraMuts.length) {
        pfBody += '<div class="simple-list">' + extraMuts.map(({ m, tag, note }) =>
          `<button type="button" class="simple-row gene-btn" data-sec="${model.point.section}" data-template="${esc(m.template)}">`
          + `<span class="simple-row-main"><span class="simple-row-top"><span class="simple-gene">${esc(mutationLabel(m))}</span><span class="rep-tag rep-tag-muted">${esc(tag)}</span></span>`
          + `<span class="simple-sub">${esc(note)}</span></span>`
          + `<span class="simple-metrics simple-metrics-point"><span class="ab-val">${esc(fmtN(m.depth))}×</span></span>${ROW_CHEV}</button>`
        ).join('') + '</div>';
      }
      pfBody += `<p class="rep-caveat">${unreadText(pointEv)}</p>`;
      html += `<section class="rep-sec"><h3 class="rep-sec-title">PointFinder coverage &amp; notes</h3>${pfBody}</section>`;
    }

    if (model.amrRan.length) {
      const found = new Set(groups.map(g => g.g.key));
      const missing = CLASS_GROUPS.filter(g => !found.has(g.key));
      const byMutation = [...new Set((pointEv?.found || []).flatMap(m => m.classes.map(t => classGroup(t))).filter(g => missing.includes(g)))];
      html += `<section class="rep-sec"><h3 class="rep-sec-title">${acquired.length ? 'No acquired resistance gene found for' : 'Classes checked'}</h3>`
        + `<p class="rep-none">${missing.map(g => esc(g.hint ? `${g.label} (${g.hint})` : g.label)).join(' · ')}</p>`
        + `${byMutation.length ? `<p class="rep-caveat">${esc(cap1(andWords(byMutation.map(g => g.label.toLowerCase()))))} ${byMutation.length === 1 ? 'has' : 'have'} point mutations, above.</p>` : ''}`
        + `<p class="rep-caveat">${esc(chromosomalCaveat())}</p></section>`;
    }

    html += footer(evByGene.size > 0 || evByMut.size > 0);
    return `<div class="rep-nerd-extra res-nerd-only">${html}</div>`;
  }

  // Gene-level summary for the in-window gene detail view (display name,
  // drug classes, CABBAGE tested-resistance text + full rows, and genomic context).
  function getGeneInfo(section, template) {
    const d = computeDerived();
    const stdLabel = STANDARDS[st.standard]?.label || st.standard;
    const hitAbundance = (h) => (h && (h.fpkm != null || h.frags != null || h.depth != null)
      ? { depth: h.depth, fpkm: h.fpkm, rpm: h.rpm, frags: h.frags, bpTotal: h.bpTotal, readCount: h.readCount, totalFragments: h.totalFragments, rel: null, clr: null }
      : null);
    if (model.point && model.point.section === section && model.point.ev) {
      const ev = model.point.ev;
      const g = ev.genes.find(x => x.template === template);
      const on = (m) => (g?.rna ? m.locus === g.locus : m.template === template);
      const foundOn = ev.found.filter(on);
      const otherOn = (ev.otherChanges || []).filter(on);
      const cabbageHtml = [];
      const cabbageEntries = [];
      if (d.species) {
        const seen = new Set();
        for (const m of [...foundOn, ...otherOn]) {
          const cab = d.evByMut.get(m);
          if (cab && cab.rows.length && !seen.has(cab.symbol)) {
            seen.add(cab.symbol);
            cabbageHtml.push(evidenceText(d.species, cab, cab.rows));
            cabbageEntries.push({ symbol: cab.symbol, rows: cab.rows });
          }
        }
      }
      const displayName = foundOn.length === 1 ? mutationLabel(foundOn[0]) : (g?.gene || template);
      return { kind: 'point', displayName, species: d.species, cabbageStandard: stdLabel, cabbageHtml, cabbageEntries };
    }
    for (const e of model.genes.values()) {
      const hit = e.hits.find(h => h.section === section && h.template === template)
        || e.hits.find(h => h.template === template);
      if (!hit) continue;
      const ev = d.evByGene.get(e);
      const cabbageHtml = (d.species && ev && ev.rows.length) ? [evidenceText(d.species, ev, ev.rows)] : [];
      const cabbageEntries = (d.species && ev && ev.rows.length) ? [{ symbol: ev.symbol, rows: ev.rows }] : [];
      const gCtx = lookupGeneContext(st.context, e.best.db, e.best.template);
      const ctxSummary = gCtx ? describeGeneContext(gCtx, st.context?.idToMeta) : null;
      const seenCls = new Map();
      for (const tok of e.classes) {
        const cg = classGroup(tok);
        if (!seenCls.has(cg.key)) seenCls.set(cg.key, { label: cg.label, abs: [] });
        seenCls.get(cg.key).abs.push(...(e.byClass.get(tok) || []));
      }
      const drugGroups = [...seenCls.entries()].map(([key, v]) => ({
        label: v.label,
        drugs: cap1(antibioticPhrase(key, v.abs) || 'Antibiotics not listed'),
      }));
      return {
        kind: 'gene',
        displayName: e.gene,
        species: d.species,
        cabbageStandard: stdLabel,
        tag: e.tag || null,
        intrinsicNote: d.intrinsic.get(e) || null,
        drugGroups,
        cabbageHtml,
        cabbageEntries,
        ctxSummary,
        abundance: d.amrAb.byItem.get(e) || hitAbundance(e.best),
        mergedDbs: [...new Set(e.hits.map(h => h.dbLabel))],
      };
    }
    const partialHit = model.partial.find(h => h.section === section && h.template === template);
    if (partialHit) {
      return {
        kind: 'partial',
        displayName: partialHit.name,
        tag: partialHit.by === 'stop' ? 'stop codon' : partialHit.by === 'frameshift' ? 'frameshift' : 'partial',
        partialSummary: fmtPartial(partialHit),
        abundance: hitAbundance(partialHit),
      };
    }
    const otherHit = [...model.vf, ...model.otherCard].find(h => h.section === section && h.template === template);
    return {
      kind: 'hit',
      displayName: otherHit?.name || template,
      abundance: (otherHit && d.vfAb.byItem.get(otherHit)) || hitAbundance(otherHit),
    };
  }

  // Whether resistance from the chromosome was checked, for the classes
  // with no acquired gene.
  function chromosomalCaveat() {
    const p = model.point;
    const run = ctx.pointRun || {};
    const now = pointfinderSpecies(st.species);
    if (p && !p.failed) {
      return 'Resistance can still come from mutations outside PointFinder’s table, from genes made in larger amounts, or be intrinsic to the species.';
    }
    if (p?.failed) return 'Chromosomal mutations could not be checked: the PointFinder run failed. Resistance can also be intrinsic to the species.';
    const again = now ? ` Run again with ${st.species} as the species to check them.` : '';
    if (run.selected) {
      return run.species
        ? `Chromosomal mutations were not checked: PointFinder has no table for ${run.species}; it covers ${POINTFINDER_COVERS}.${again} Resistance can also be intrinsic to the species.`
        : `Chromosomal mutations were not checked: PointFinder needs the species before the run starts.${again} Resistance can also be intrinsic to the species.`;
    }
    return `Resistance can still come from chromosomal mutations, which were not checked${now ? ' (select PointFinder on the input page)' : ''}, or be intrinsic to the species.`;
  }

  // "Quinolones: nalidixic acid, ciprofloxacin", from PointFinder's row.
  function mutationDrugs(m) {
    const labels = [...new Set(m.classes.map(t => classGroup(t).label))];
    const key = m.classes.length === 1 ? classGroup(m.classes[0]).key : '';
    const drugs = antibioticPhrase(key, m.antibiotics);
    const cls = labels.length ? andWords(labels.map((l, i) => (i ? l.toLowerCase() : l))) : '';
    if (drugs) return cls ? `${cls}: ${drugs}` : cap1(drugs);
    return cls ? `${cls}: no antibiotic listed for this mutation` : 'No antibiotic listed for this mutation';
  }

  // "62 of the 70 positions … could be read. Not read: gyrB (the gene is not
  // in the reads), parE (3 positions, too few reads)."
  function unreadText(ev) {
    const sp = `<i>${esc(shortSpecies(ev.label))}</i>`;
    const genes = new Set(ev.genes.map(g => (g.rna ? g.locus : g.gene)));
    const head = `PointFinder ${esc(model.point.version)} lists ${fmtN(ev.screened)} positions in ${genes.size} genes for ${sp}`;
    if (!ev.undetermined.length) return `${head}; the reads cover all of them. Mutations that are not in the table, in these genes or others, are not reported.`;
    const why = (r) => (r === 'gene not found' ? 'the gene is not in the reads' : r === 'mixed' ? 'mixed bases' : r === 'indel in the codon' ? 'an indel in the codon' : 'too few reads');
    const by = new Map();
    for (const u of ev.undetermined) {
      const t = ev.genes.find(g => g.template === u.row.template);
      const name = (t?.rna ? t.locus : u.row.gene).replace(/-promoter$/, ' promoter');
      if (!by.has(name)) by.set(name, { n: 0, reasons: new Set() });
      const e = by.get(name);
      e.n++;
      e.reasons.add(why(u.reason));
    }
    const parts = [...by].map(([name, e]) => {
      const reasons = [...e.reasons].join(', ');
      return e.reasons.has('the gene is not in the reads') && e.reasons.size === 1 ? `${esc(name)} (${reasons})` : `${esc(name)} (${e.n} position${e.n === 1 ? '' : 's'}, ${reasons})`;
    });
    return `${head}; ${fmtN(ev.read)} could be read. Not read: ${parts.join('; ')}. A mutation there would not be seen. Mutations that are not in the table are not reported.`;
  }

  function ctxBadgeHtml(ctxSummary) {
    const cls = ctxSummary?.classification;
    if (!cls?.badge) return '';
    const toneCls = cls.tone && cls.tone !== 'muted' ? ` rep-tag-ctx-${esc(cls.tone)}` : ' rep-tag-muted';
    const tip = cls.evidence?.length ? `${cls.call} (${cls.evidence.join(', ')})` : cls.call;
    return `<span class="rep-tag${toneCls}" title="${esc(tip)}">${esc(cls.badge)}</span>`;
  }

  function cabbageStatus(species, evByGene, anyAcquired) {
    if (!anyAcquired) return '';
    let text = '';
    if (!st.species) text = 'Enter the species above to add tested-resistance rates from CABBAGE.';
    else if (st.loading) text = 'Loading CABBAGE data…';
    else if (st.assocErr) text = `CABBAGE data could not be loaded (${st.assocErr.message}).`;
    else if (!species) text = `CABBAGE has no data for “${st.species}”. It covers ${st.assoc.species.length} species, listed in the species box.`;
    else if (!evByGene.size) text = `CABBAGE has fewer than ${st.assoc.minN} tested ${species} isolates carrying these genes.`;
    return text ? `<p class="rep-cabbage-note">${esc(text)}</p>` : '';
  }

  function footer(withCabbage) {
    const th = ctx.thresholds ? normaliseThresholds(ctx.thresholds) : null;
    const idPct = th ? Math.round(th.identity * 100) : null;
    const covPct = th ? Math.round(th.coverage * 100) : null;
    const lines = [
      `Genes were detected by mapping reads with KMA using ResFinder's alignment settings.${th ? ` A gene is called when it meets at least ${idPct}% sequence identity across the aligned region and ${covPct}% gene coverage. Hits that meet the identity cutoff but fall below the coverage cutoff, or carry a premature stop codon or frameshift, are reported separately as partial genes.` : ''} When KMA splits reads across closely related variants of the same gene, they are combined into a single call. Drug classes and antibiotic annotations come from the ResFinder phenotype table. These results are genotype-based predictions rather than antimicrobial susceptibility tests; any finding used to guide treatment should be confirmed in the laboratory.`,
    ];
    if (ctx.host?.stats) {
      lines.push('Human reads were removed before gene detection with Deacon 0.18.0 and its panhuman-1 index (k=31, w=61), on this device.');
    }
    if (st.context && !st.context.skipped && !st.context.error) {
      lines.push(`Flanking genomic contexts around detected genes were reconstructed directly from paired-end reads without whole-sample assembly using ARGjacent ${esc(ARGJACENT_VERSION)} (two-pass minimizer anchor walk, base-level branching extension, strict and tolerant read-level certification with a 30 bp terminal margin, four-tier two-sided flank pairing, and lossless GFA v1.0 graph compaction).`);
    }
    const pev = model.point?.ev;
    if (pev) {
      const depth = pev.nanopore ? POINT_CALL.minDepth.nanopore : POINT_CALL.minDepth.illumina;
      lines.push(`Point mutations are from PointFinder ${esc(model.point.version)} (Zankari et al., J Antimicrob Chemother 2017) and its table for ${esc(pev.label)}: the reads were mapped to its reference genes with KMA, and each listed position read from the reads' bases there, when at least ${depth} reads cover it. A gene is read when over 80% of it matches, as in ResFinder; the copies of an rRNA gene are read together.`);
    }
    if (withCabbage) {
      const s = STANDARDS[st.standard] || { label: st.standard, detail: '' };
      lines.push(`Tested-resistance rates are from CABBAGE (Dickens et al., NAR 2026${st.release ? `, release ${esc(st.release)}` : ''}): isolates of the same species that carry the gene or mutation, tested against antibiotics it is known to affect, read with ${esc(s.detail || s.label)}, shown when at least ${st.assoc.minN} were tested. The rate across all sequenced isolates of the species is given for comparison. They describe other isolates, not this sample, and include the effect of any other genes those isolates carry. To explore the data, use the <a href="https://www.ebi.ac.uk/amr" target="_blank" rel="noopener">EMBL-EBI AMR portal</a>.`);
    }
    lines.push('Generated by openpathogen, openpathogen.org.');
    return `<footer class="rep-foot">${lines.map(l => `<p>${l}</p>`).join('')}</footer>`;
  }

  // cabbage_predictions.csv in the ZIP: every linked rate behind the report,
  // with the species background and the breakpoint standard.
  function emitCsv(species, evByGene, evByMut = new Map()) {
    if (!ctx.onCsv) return;
    if (!species || (!evByGene.size && !evByMut.size)) { ctx.onCsv('cabbage_predictions.csv', null); return; }
    const lines = ['species,gene,cabbage_symbol,gene_database,antibiotic,resistant,intermediate,susceptible,n,resistant_rate,non_susceptible_rate,background_n,background_resistant_rate,breakpoints'];
    for (const [e, ev] of evByGene) {
      const dbs = [...new Set(e.hits.map(h => h.dbLabel.split(' ')[0]))].join('+');
      for (const r of ev.rows) {
        const bg = r.background;
        lines.push([species, e.gene, ev.symbol, dbs, r.antibiotic, r.r, r.i, r.s, r.n,
          (r.r / r.n).toFixed(4), ((r.r + r.i) / r.n).toFixed(4),
          bg ? bg.n : '', bg ? (bg.r / bg.n).toFixed(4) : '', st.standard].map(csvCell).join(','));
      }
    }
    for (const [m, ev] of evByMut) {
      for (const r of ev.rows) {
        const bg = r.background;
        lines.push([species, mutationLabel(m), ev.symbol, 'PointFinder', r.antibiotic, r.r, r.i, r.s, r.n,
          (r.r / r.n).toFixed(4), ((r.r + r.i) / r.n).toFixed(4),
          bg ? bg.n : '', bg ? (bg.r / bg.n).toFixed(4) : '', st.standard].map(csvCell).join(','));
      }
    }
    ctx.onCsv('cabbage_predictions.csv', lines.join('\n') + '\n');
  }

  function getDossier() {
    return buildAiDossier({
      results: ctx.results,
      readType: ctx.readType,
      inputNames: ctx.inputNames,
      sampleName: ctx.sampleName,
      thresholds: ctx.thresholds,
      species: st.species,
      standard: st.standard,
      assoc: st.assoc,
      cabbageRelease: st.release,
      qc: ctx.qcRaw || null,
      qcSummary: ctx.qcSummary || null,
      qcVerdict: ctx.qc || null,
      host: ctx.host || null,
      context: st.context,
      pointRun: ctx.pointRun || null,
      version: ctx.version || 'dev',
      reproducibleUrl: typeof ctx.getReproducibleUrl === 'function' ? ctx.getReproducibleUrl() : (ctx.reproducibleUrl || null),
    });
  }

  return { setSpecies, setContext, setNerdMode, getGeneInfo, getDossier, getTableAbundance: () => computeDerived().tableAbundance };
}

function contextFact(c) {
  if (!c) return '';
  if (c.error) return `<span class="qc-warn">Reconstruction failed (${esc(c.error)}).</span>`;
  if (c.skipped) return esc('Skipped (no called genes to extend)');
  const nGenes = c.targets?.length || 0;
  const bits = [
    `${fmtN(c.nContexts || 0)} context${c.nContexts === 1 ? '' : 's'} across ${fmtN(nGenes)} gene${nGenes === 1 ? '' : 's'}`,
    `${fmtN(c.nCertain1kb || 0)} ≥1 kb certified`,
  ];
  if (c.nPairs) bits.push(`${fmtN(c.nPairs)} two-sided pair${c.nPairs === 1 ? '' : 's'}`);
  bits.push(`ARGjacent ${ARGJACENT_VERSION}`);
  return esc(bits.join(' · '));
}

// "504,504 of 512,196 reads removed (98.5%)", or the failure.
function hostFact({ stats, error }) {
  if (!stats) return `<span class="qc-warn">Removal failed${error ? ` (${esc(error)})` : ''}. Results are from all reads.</span>`;
  const removed = stats.readsIn - stats.readsOut;
  const p = stats.readsIn ? removed / stats.readsIn : 0;
  const share = p > 0 && p < 0.001 ? '<0.1%' : (100 * p).toFixed(1) + '%';
  return esc(`${fmtN(removed)} of ${fmtN(stats.readsIn)} reads removed (${share}) with Deacon`);
}

function csvCell(v) {
  const s = String(v);
  return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
}
