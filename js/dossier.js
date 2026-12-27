/* dossier.js — De-identified, evidence-audited structured dossier for AI agents
 * and LLMs. Shared verbatim across the browser UI ("Copy for AI" / ZIP export),
 * the headless Node.js CLI (`openpathogen`), and the local MCP server.
 *
 * Pure ES module (no DOM, IndexedDB, or Worker access): takes in-memory run
 * results and produces a compact (~5–25 KB) JSON + Markdown brief containing:
 *   - Provenance & SHA-256 database integrity pins
 *   - Epistemic guardrails so downstream LLMs do not hallucinate phenotype calls
 *   - QC (fastp) and local human read depletion (Deacon) summaries
 *   - Acquired AMR genes with read-level audit flags, abundance metrics,
 *     CABBAGE empirical AST rates, and ARGjacent ±10 kb MGE/plasmid context
 *   - Intrinsic genes and partial/truncated/frameshifted genes separated clearly
 *   - Chromosomal PointFinder mutations AND explicit undetermined/uncovered loci
 *   - Virulence factors (VFDB) and other CARD matches
 *
 * Zero raw sequencing reads and zero full local filesystem paths are emitted.
 */

import { describeHit, classGroup, CLASS_GROUPS, antibioticPhrase, sameVariantFamily, intrinsicNote } from './genes.js';
import { linkedEvidence, pointEvidence, resolveSpecies, STANDARDS, DEFAULT_STANDARD } from './cabbage.js';
import { normaliseThresholds, num } from './thresholds.js';
import { classifyResult, partialPhrase } from './hits.js';
import { mapstatOf, geneEvidence } from './evidence.js';
import { pointfinderSpecies, mutationLabel, listedAt, POINTFINDER_COVERS } from './pointfinder.js';
import { lookupGeneContext, describeGeneContext, ARGJACENT_VERSION, STOP_LABELS, PAIR_TIER_LABELS } from './argjacent.js';
import { getPinnedHash } from './integrity.js';

export const DOSSIER_SCHEMA_VERSION = '1.0.0';

const AMR_DBS = new Set(['resfinder', 'card_homolog']);
const DB_META = {
  resfinder: {
    label: 'ResFinder 2.7.0',
    prefix: 'databases/kma_index_resfinder_2_7_0',
    exts: ['.comp.b', '.length.b', '.name', '.seq.b'],
  },
  card_homolog: {
    label: 'CARD 4.0.1',
    prefix: 'databases/kma_index_card_4_0_1_homolog',
    exts: ['.comp.b', '.length.b', '.name', '.seq.b'],
  },
  vfdb_core: {
    label: 'VFDB set A',
    prefix: 'databases/VFDB_setA_nt.fas.gz',
    exts: ['.comp.b', '.length.b', '.name', '.seq.b'],
  },
};

const VF_ORDER = [
  'Exotoxin', 'Exoenzyme', 'Adherence', 'Invasion', 'Immune modulation', 'Effector delivery system',
  'Biofilm', 'Nutritional/Metabolic factor', 'Motility', 'Stress survival', 'Regulation',
  'Antimicrobial activity/Competitive advantage', 'Post-translational modification', 'Others',
];

const EPISTEMIC_GUARDRAILS = [
  'Genotype calls are not antimicrobial susceptibility tests (AST); clinical treatment decisions require laboratory confirmation.',
  'Partial, truncated, premature-stop, or frameshifted genes are listed separately and must NOT be assumed to confer functional resistance.',
  'PointFinder undetermined loci (too few reads, mixed bases, or missing gene) mean resistance at those positions CANNOT be ruled out—do not treat uncovered sites as susceptible/wildtype.',
  'CABBAGE percentages reflect empirical lab-tested resistance rates among previously sequenced isolates carrying the same determinant (with sample size n and species background), not direct phenotypic measurement of this sample.',
  'Low-depth warnings or mixed-base / heteroresistance notes indicate possible cross-contamination, minor subpopulations, or multiple alleles; inspect before calling high-confidence resistance.',
  'This dossier contains zero raw FASTQ reads and zero human DNA sequences; all profiling ran locally on the user device.',
];

const round = (v, digits = 2) => {
  if (v == null || !Number.isFinite(v)) return null;
  const f = 10 ** digits;
  return Math.round(v * f) / f;
};

const basename = (p) => String(p || '').split(/[\\/]/).pop() || String(p || '');

function familyKey(gene) {
  const g = String(gene || '').toLowerCase();
  let m = g.match(/^bla([a-z]+(?:-[a-z]+)?)-?\d/);
  if (m) return 'bla:' + m[1];
  m = g.match(/^van(?:h)?([a-z])/);
  return m ? 'van:' + m[1] : null;
}

function addGene(genesMap, hit) {
  const key = hit.gene.toLowerCase();
  let e = genesMap.get(key);
  if (!e && hit.db === 'card_homolog') {
    const fam = familyKey(hit.gene);
    for (const f of genesMap.values()) {
      if (f.hits.some(h => h.db === 'card_homolog')) continue;
      if ((fam && familyKey(f.gene) === fam) || sameVariantFamily(f.gene, hit.gene)) {
        e = f;
        break;
      }
    }
  }
  if (!e) {
    e = { gene: hit.gene, hits: [] };
    genesMap.set(key, e);
  }
  e.hits.push(hit);
}

function buildUnifiedModel(results, thresholds) {
  const m = {
    amrRan: [], vfRan: false, failed: [], amrFailed: false, vfFailed: false,
    genes: new Map(), otherCard: [], vf: [], partial: [], point: null,
  };
  const cardHits = [];
  (results || []).forEach((r, section) => {
    if (!r) return;
    if (r.database === 'pointfinder') {
      const failed = r.exitCode !== 0 || !r.pointfinder;
      m.point = {
        section,
        ev: r.pointfinder || null,
        failed,
        error: r.pointfinderError || null,
        version: r.pointfinderVersion || '',
      };
      if (failed) m.failed.push('PointFinder');
      return;
    }
    const label = DB_META[r.database]?.label || r.dbLabel || r.database;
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
      else addGene(m.genes, hit);
    }
  });

  const rest = cardHits.filter(hit => {
    const e = m.genes.get(hit.gene.toLowerCase());
    if (e) e.hits.push(hit);
    return !e;
  });
  for (const hit of rest) addGene(m.genes, hit);

  for (const e of m.genes.values()) {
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
    const dbs = new Set(e.hits.map(h => h.dbLabel));
    e.warnings = [];
    for (const h of [e.best, ...e.hits.filter(x => x !== e.best)]) {
      for (const w of h.warnings) {
        const text = dbs.size > 1 ? `${h.dbLabel.split(' ')[0]}: ${w}` : w;
        if (!e.warnings.includes(text)) e.warnings.push(text);
      }
    }
    e.warning = e.warnings[0] || null;
    e.evidenceNotes = (e.hits.find(h => h.db === 'resfinder') || e.best).evidenceNotes;
  }
  return m;
}

function computeAbundancePool(items, getHit) {
  const byItem = new Map();
  let sumDepth = 0, posCount = 0, sumLog = 0;
  const raw = items.map((item) => {
    const h = getHit(item);
    const depth = (h?.depth != null && h.depth > 0) ? h.depth : null;
    const fpkm = (h?.fpkm != null && Number.isFinite(h.fpkm)) ? h.fpkm : null;
    if (depth != null) {
      sumDepth += depth;
      posCount++;
      sumLog += Math.log(depth);
    }
    return { item, h, depth, fpkm };
  });
  const meanLog = posCount >= 2 ? sumLog / posCount : null;
  for (const r of raw) {
    const rel = (sumDepth > 0 && r.depth != null) ? (100 * r.depth / sumDepth) : null;
    const clr = (meanLog != null && r.depth != null) ? (Math.log(r.depth) - meanLog) : null;
    byItem.set(r.item, {
      depth: round(r.depth, 1),
      relative_abundance_pct: round(rel, 2),
      fpkm: round(r.fpkm, 1),
      clr: round(clr, 3),
      aligned_fragments: r.h?.frags || null,
    });
  }
  return byItem;
}

function serializeCabbageRows(ev) {
  if (!ev || !ev.rows?.length) return null;
  return {
    cabbage_symbol: ev.symbol,
    rates: ev.rows.map(r => ({
      antibiotic: r.antibiotic,
      resistant: r.r,
      intermediate: r.i,
      susceptible: r.s,
      n_tested: r.n,
      resistant_pct: round(100 * r.r / r.n, 1),
      non_susceptible_pct: round(100 * (r.r + r.i) / r.n, 1),
      background_resistant_pct: r.background && r.background.n >= 20 ? round(100 * r.background.r / r.background.n, 1) : null,
      background_n: r.background && r.background.n >= 20 ? r.background.n : null,
    })),
  };
}

function serializeContext(contextResult, db, template) {
  const ctx = lookupGeneContext(contextResult, db, template);
  if (!ctx?.entry) return null;
  const summary = describeGeneContext(ctx, contextResult?.idToMeta);
  const lPaths = ctx.entry.left?.paths || [];
  const rPaths = ctx.entry.right?.paths || [];
  const lBest = lPaths[0] || null;
  const rBest = rPaths[0] || null;

  const coLocalized = [];
  const seenCo = new Set();
  for (const [side, paths] of [['upstream', lPaths], ['downstream', rPaths]]) {
    for (const p of paths) {
      for (const g of (p.genes || [])) {
        const label = contextResult?.idToMeta?.[g.gene]?.gene || g.gene;
        const key = `${side}:${label}:${g.from_bp}`;
        if (seenCo.has(key)) continue;
        seenCo.add(key);
        coLocalized.push({
          gene: label,
          side,
          distance_bp: g.from_bp,
          certified: !!g.certain,
        });
      }
    }
  }
  coLocalized.sort((a, b) => a.distance_bp - b.distance_bp);

  const features = (ctx.annotations || [])
    .filter(f => f.certified && f.cat !== 'hypothetical')
    .sort((a, b) => (a.dNear ?? 0) - (b.dNear ?? 0))
    .slice(0, 12)
    .map(f => ({
      gene: f.gene || f.product || f.id,
      product: f.product || null,
      category: f.cat || null,
      family: f.family || null,
      side: f.side || null,
      distance_bp: f.dNear ?? null,
      identity_pct: f.pident ?? null,
      coverage_pct: f.cov ?? f.qcov ?? null,
      source: f.src || null,
    }));

  return {
    summary: summary?.text || null,
    classification: ctx.classification ? {
      call: ctx.classification.call,
      badge: ctx.classification.badge || null,
      evidence: ctx.classification.evidence || [],
    } : null,
    upstream_certified_bp: lBest?.context_len || 0,
    upstream_stop_reason: lBest ? (STOP_LABELS[lBest.certain_stop] || lBest.certain_stop) : null,
    downstream_certified_bp: rBest?.context_len || 0,
    downstream_stop_reason: rBest ? (STOP_LABELS[rBest.certain_stop] || rBest.certain_stop) : null,
    upstream_branches_ge_500bp: lPaths.filter(p => p.context_len >= 500).length,
    downstream_branches_ge_500bp: rPaths.filter(p => p.context_len >= 500).length,
    two_sided_pairs: (ctx.pairs || []).map(p => ({
      tier: p.tier,
      tier_label: PAIR_TIER_LABELS[p.tier] || p.tier,
      left_path: p.left,
      right_path: p.right,
    })),
    co_localized_target_genes: coLocalized,
    annotated_flank_features: features,
  };
}

function collectPins(results, { hasHost, hasCabbage, hasContext, pointFolder }) {
  const pins = {};
  const addPin = (path) => {
    const h = getPinnedHash(path);
    if (h) pins[path] = h;
  };
  for (const r of (results || [])) {
    const meta = DB_META[r.database];
    if (meta) {
      for (const ext of meta.exts) addPin(meta.prefix + ext);
    }
  }
  if (pointFolder) {
    addPin('databases/pointfinder/manifest.json');
    addPin(`databases/pointfinder/${pointFolder}/catalogue.json.gz`);
    for (const ext of ['.comp.b.gz', '.length.b', '.name', '.seq.b']) {
      addPin(`databases/pointfinder/${pointFolder}/${pointFolder}${ext}`);
    }
  }
  if (hasHost) addPin('databases/deacon/panhuman-1.k31w61.b16.pidx');
  if (hasCabbage) {
    addPin('databases/cabbage/manifest.json');
    addPin('databases/cabbage/associations.json.gz');
  }
  if (hasContext) {
    addPin('databases/flank_annot/manifest.json');
    for (const f of ['prodigal_meta.bin.gz', 'nt_mge.fa.gz', 'prot_annot.pdb.gz', 'catalog.json.gz']) {
      addPin(`databases/flank_annot/${f}`);
    }
  }
  return pins;
}

function summarizeReadEvidence(call) {
  if (!call) return null;
  const ev = call.evidence;
  const out = {
    source: call.numbers?.source || 'kma',
    warnings: call.warnings || [],
    notes: call.notes || [],
    merged_sister_templates: (call.members?.length || 1) > 1 ? call.members.map(m => m.template) : [],
    low_depth_flag: Boolean(call.lowDepth),
  };
  if (ev) {
    out.effective_coverage_pct = round(100 * (ev.covered / Math.max(1, ev.n)), 1);
    out.missing_regions = (ev.missing || []).map(g => ({
      start_bp: g.start,
      end_bp: g.end,
      length_bp: g.length,
      log10_p: g.log10P != null ? round(g.log10P, 2) : null,
    }));
    const mixedList = Array.isArray(ev.mixed) ? ev.mixed : (ev.mixed?.sites || []);
    out.mixed_sites_count = mixedList.length;
    if (ev.translation) {
      out.translation_status = {
        status: ev.translation.status || 'na',
        premature_stop: ev.translation.status === 'premature_stop',
        frameshift: ev.translation.cause === 'frameshift',
        protein_fraction: ev.translation.fraction != null ? round(ev.translation.fraction, 3) : null,
        reason: ev.translation.reason || null,
      };
    }
  }
  return out;
}

export function buildAiDossier({
  results = [],
  readType = 'paired',
  inputNames = [],
  sampleName = 'sample',
  thresholds = null,
  species = '',
  standard = DEFAULT_STANDARD,
  assoc = null,
  cabbageRelease = null,
  qc = null,
  qcSummary = null,
  qcVerdict = null,
  host = null,
  context = null,
  pointRun = null,
  version = 'dev',
  analyzedAt = null,
  reproducibleUrl = null,
} = {}) {
  const th = normaliseThresholds(thresholds);
  const model = buildUnifiedModel(results, th);
  const resolvedSpecies = assoc && species ? resolveSpecies(assoc.species, species) : null;
  const effectiveStandard = assoc?.standards?.includes(standard)
    ? standard
    : (assoc?.defaultStandard || standard || DEFAULT_STANDARD);

  const intrinsicMap = new Map();
  if (species) {
    for (const e of model.genes.values()) {
      const note = intrinsicNote(e.notes, species);
      if (note) intrinsicMap.set(e, note);
    }
  }
  const acquiredEntries = [...model.genes.values()].filter(e => !intrinsicMap.has(e));
  const amrAb = computeAbundancePool(acquiredEntries, e => e.best);
  const vfAb = computeAbundancePool(model.vfRan ? model.vf : [], h => h);

  // Acquired resistance genes
  const foundGroupKeys = new Set();
  const acquiredGenes = acquiredEntries
    .slice()
    .sort((a, b) => a.gene.localeCompare(b.gene, 'en', { sensitivity: 'base' }))
    .map((e) => {
      const drugClasses = [];
      const seenCls = new Set();
      for (const tok of e.classes) {
        const cg = classGroup(tok);
        foundGroupKeys.add(cg.key);
        if (!seenCls.has(cg.key)) {
          seenCls.add(cg.key);
          drugClasses.push({
            key: cg.key,
            label: cg.label,
            antibiotics: [...new Set(e.byClass.get(tok) || [])].sort(),
          });
        } else {
          const existing = drugClasses.find(x => x.key === cg.key);
          if (existing) {
            existing.antibiotics = [...new Set([...existing.antibiotics, ...(e.byClass.get(tok) || [])])].sort();
          }
        }
      }
      const cab = resolvedSpecies
        ? linkedEvidence(assoc, resolvedSpecies, [e.gene, ...e.hits.map(h => h.name)], e.antibiotics, effectiveStandard)
        : null;
      return {
        gene: e.gene,
        tag: e.tag || null,
        mechanism: e.mechanism || null,
        drug_classes: drugClasses,
        antibiotics: [...new Set(e.antibiotics || [])].sort(),
        databases: [...new Set(e.hits.map(h => h.dbLabel))],
        best_template: e.best.template,
        identity_pct: round(e.best.identity, 2),
        coverage_pct: round(e.best.coverage, 2),
        abundance: amrAb.get(e) || { depth: round(e.best.depth, 1) },
        read_evidence: {
          warnings: e.warnings,
          notes: e.evidenceNotes || [],
          details: summarizeReadEvidence(e.best.call),
        },
        cabbage_phenotype_evidence: serializeCabbageRows(cab),
        genomic_context: serializeContext(context, e.best.db, e.best.template),
      };
    });

  // Intrinsic resistance genes
  const intrinsicGenes = [...intrinsicMap.entries()]
    .sort((a, b) => a[0].gene.localeCompare(b[0].gene, 'en', { sensitivity: 'base' }))
    .map(([e, note]) => ({
      gene: e.gene,
      intrinsic_note: note,
      mechanism: e.mechanism || null,
      drug_classes: [...new Set(e.classes.map(t => classGroup(t).label))],
      antibiotics: [...new Set(e.antibiotics || [])].sort(),
      databases: [...new Set(e.hits.map(h => h.dbLabel))],
      identity_pct: round(e.best.identity, 2),
      coverage_pct: round(e.best.coverage, 2),
      depth: round(e.best.depth, 1),
    }));

  // Partial / truncated / frameshifted genes
  const partialGenes = model.partial
    .slice()
    .sort((a, b) => (b.coverage ?? 0) - (a.coverage ?? 0) || a.name.localeCompare(b.name))
    .map(h => ({
      gene: h.name,
      template: h.template,
      database: h.dbLabel,
      reason: h.by || 'coverage',
      summary: h.call ? partialPhrase(h.call) : null,
      mechanism: h.mechanism || null,
      drug_classes: [...new Set((h.classes || []).map(t => classGroup(t).label))],
      identity_pct: round(h.identity, 2),
      coverage_pct: round(h.coverage, 2),
      depth: round(h.depth, 1),
      warnings: h.warnings || [],
    }));

  // Point mutations
  let pointMutations = null;
  if (model.point) {
    const pev = model.point.ev;
    if (pev) {
      const formatMut = (m) => {
        const cab = resolvedSpecies
          ? pointEvidence(assoc, resolvedSpecies, m.symbols, m.antibiotics, effectiveStandard)
          : null;
        return {
          label: mutationLabel(m),
          gene: m.gene,
          template: m.template,
          mutation: m.mutation || null,
          drug_classes: [...new Set((m.classes || []).map(t => classGroup(t).label))],
          antibiotics: [...new Set(m.antibiotics || [])].sort(),
          depth: m.depth ?? null,
          read_share: m.share != null ? round(m.share, 3) : null,
          notes: m.notes || null,
          requires: m.requires || null,
          cabbage_phenotype_evidence: serializeCabbageRows(cab),
        };
      };
      const undetByGene = new Map();
      for (const u of pev.undetermined || []) {
        const t = pev.genes.find(g => g.template === u.row.template);
        const name = (t?.rna ? t.locus : u.row.gene).replace(/-promoter$/, ' promoter');
        if (!undetByGene.has(name)) undetByGene.set(name, { gene: name, positions_not_read: 0, reasons: new Set() });
        const entry = undetByGene.get(name);
        entry.positions_not_read++;
        entry.reasons.add(u.reason);
      }
      pointMutations = {
        status: 'completed',
        version: model.point.version || null,
        species: pev.label,
        species_folder: pev.species,
        species_gene_match: pev.speciesMatch || null,
        screened_positions: pev.screened,
        read_positions: pev.read,
        undetermined_positions: pev.undetermined?.length || 0,
        detected: (pev.found || []).map(formatMut),
        minority_variants: (pev.minority || []).map(formatMut),
        caution_variants: (pev.caution || []).map(formatMut),
        incomplete_required_partners: (pev.needs || []).map(formatMut),
        other_changes_at_curated_sites: (pev.otherChanges || []).map(m => ({
          ...formatMut(m),
          curated_mutations_at_site: listedAt(m),
        })),
        undetermined_loci: [...undetByGene.values()].map(u => ({
          gene: u.gene,
          positions_not_read: u.positions_not_read,
          reasons: [...u.reasons],
        })),
      };
    } else {
      pointMutations = {
        status: 'failed',
        error: model.point.error || 'PointFinder failed',
      };
    }
  } else {
    const pfFolder = pointfinderSpecies(species);
    pointMutations = {
      status: 'not_run',
      reason: pointRun?.selected
        ? (pointRun.species
          ? `No PointFinder table for ${pointRun.species} (covers: ${POINTFINDER_COVERS})`
          : 'No species specified before run')
        : (pfFolder
          ? `PointFinder was not selected (table available for ${species})`
          : 'PointFinder was not selected'),
    };
  }

  // Virulence factors
  const vfRank = (c) => { const i = VF_ORDER.indexOf(c); return i < 0 ? VF_ORDER.length : i; };
  const virulenceFactors = (model.vfRan ? model.vf : [])
    .slice()
    .sort((a, b) => vfRank(a.vf?.category || 'Other') - vfRank(b.vf?.category || 'Other') || a.name.localeCompare(b.name))
    .map(h => ({
      gene: h.name,
      vf_id: h.vf?.id || null,
      factor: h.vf?.factor || null,
      category: h.vf?.category || 'Other',
      product: h.vf?.product || null,
      identity_pct: round(h.identity, 2),
      coverage_pct: round(h.coverage, 2),
      abundance: vfAb.get(h) || { depth: round(h.depth, 1) },
      warnings: h.warnings || [],
      genomic_context: serializeContext(context, h.db, h.template),
    }));

  // Other CARD hits (efflux, regulators without explicit drug class)
  const otherCardMatches = model.otherCard
    .slice()
    .sort((a, b) => a.name.localeCompare(b.name))
    .map(h => ({
      gene: h.name,
      aro: h.aro ? `ARO:${h.aro}` : null,
      identity_pct: round(h.identity, 2),
      coverage_pct: round(h.coverage, 2),
      depth: round(h.depth, 1),
      warnings: h.warnings || [],
    }));

  // Drug classes with no acquired genes
  const drugClassesWithoutAcquired = model.amrRan.length
    ? CLASS_GROUPS.filter(g => !foundGroupKeys.has(g.key)).map(g => g.label)
    : [];

  // Host depletion block
  let hostBlock = null;
  if (host) {
    if (host.stats) {
      const removed = host.stats.readsIn - host.stats.readsOut;
      hostBlock = {
        status: 'completed',
        tool: 'Deacon 0.18.0',
        index: 'panhuman-1 (k=31, w=61)',
        reads_in: host.stats.readsIn,
        reads_out: host.stats.readsOut,
        reads_removed: removed,
        removed_pct: host.stats.readsIn ? round(100 * removed / host.stats.readsIn, 2) : 0,
        seconds: host.seconds != null ? round(host.seconds, 2) : null,
      };
    } else if (host.error) {
      hostBlock = { status: 'failed', error: host.error };
    }
  }

  // QC block
  let qcBlock = null;
  if (qc || qcSummary || qcVerdict) {
    const s = qcSummary || (qc?.summary ? {
      rawReads: qc.summary.before_filtering?.total_reads ?? null,
      rawBases: qc.summary.before_filtering?.total_bases ?? null,
      afterReads: qc.summary.after_filtering?.total_reads ?? null,
      afterBases: qc.summary.after_filtering?.total_bases ?? null,
      q30Before: qc.summary.before_filtering?.q30_rate ?? null,
      q30After: qc.summary.after_filtering?.q30_rate ?? null,
      gcBefore: qc.summary.before_filtering?.gc_content ?? null,
      retained: qc.summary.before_filtering?.total_reads
        ? (qc.summary.after_filtering?.total_reads || 0) / qc.summary.before_filtering.total_reads
        : null,
      duplication: qc.duplication?.rate ?? null,
    } : null);
    qcBlock = {
      status: s ? 'completed' : 'summary_only',
      tool: 'fastp',
      verdict: qcVerdict || null,
      reads_before: s?.rawReads ?? null,
      reads_after: s?.afterReads ?? (s?.rawReads != null && s?.retained != null ? Math.round(s.rawReads * s.retained) : null),
      retained_pct: s?.retained != null ? round(100 * s.retained, 1) : null,
      q30_before_pct: s?.q30Before != null ? round(100 * s.q30Before, 1) : null,
      q30_after_pct: s?.q30After != null ? round(100 * s.q30After, 1) : null,
      gc_pct: s?.gcBefore != null ? round(100 * s.gcBefore, 1) : null,
      duplication_pct: s?.duplication != null ? round(100 * s.duplication, 1) : null,
    };
  }

  // ARGjacent overall summary
  let contextSummaryBlock = null;
  if (context) {
    if (context.error) {
      contextSummaryBlock = { status: 'failed', error: context.error };
    } else if (context.skipped) {
      contextSummaryBlock = { status: 'skipped', reason: context.reason || 'no_genes' };
    } else {
      contextSummaryBlock = {
        status: 'completed',
        tool: `ARGjacent ${ARGJACENT_VERSION}`,
        flank_bp: context.flanksDoc?.flank_bp || 10000,
        target_genes: context.targets?.length || 0,
        contexts_reconstructed: context.nContexts || 0,
        contexts_ge_1kb_certified: context.nCertain1kb || 0,
        two_sided_pairs: context.nPairs || 0,
        annotation_stats: context.annotations?.stats || null,
      };
    }
  }

  const pointFolder = model.point?.ev?.species || null;
  const hasContextRun = Boolean(context && !context.skipped && !context.error);
  const pins = collectPins(results, {
    hasHost: Boolean(host?.stats),
    hasCabbage: Boolean(assoc),
    hasContext: hasContextRun,
    pointFolder,
  });

  return {
    schema_version: DOSSIER_SCHEMA_VERSION,
    tool: {
      name: 'openpathogen',
      version,
      url: 'https://openpathogen.org',
      repository: 'https://github.com/amulyabaral/openpathogen',
    },
    privacy: {
      raw_reads_included: false,
      local_execution: true,
      host_depletion_performed: Boolean(host?.stats),
      host_reads_removed: host?.stats ? (host.stats.readsIn - host.stats.readsOut) : null,
      note: 'De-identified structured summary containing zero raw sequencing reads and zero local directory paths.',
    },
    epistemic_guardrails: EPISTEMIC_GUARDRAILS,
    sample: {
      name: sampleName || 'sample',
      species_input: species || null,
      species_resolved: resolvedSpecies || null,
      read_type: readType,
      input_files: (inputNames || []).map(basename),
      analyzed_at: analyzedAt || new Date().toISOString(),
      reproducible_url: reproducibleUrl || null,
      thresholds: {
        min_identity_pct: Math.round(th.identity * 100),
        min_coverage_pct: Math.round(th.coverage * 100),
      },
    },
    provenance: {
      databases_run: (results || []).map(r => r.database === 'pointfinder'
        ? `PointFinder ${r.pointfinderVersion || ''}`.trim()
        : (DB_META[r.database]?.label || r.dbLabel || r.database)),
      databases_failed: model.failed,
      cabbage_release: cabbageRelease || null,
      cabbage_standard: assoc ? (STANDARDS[effectiveStandard]?.label || effectiveStandard) : null,
      argjacent_version: hasContextRun ? ARGJACENT_VERSION : null,
      sha256_pins: pins,
    },
    qc: qcBlock,
    host_depletion: hostBlock,
    genomic_context_summary: contextSummaryBlock,
    summary_counts: {
      acquired_resistance_genes: acquiredGenes.length,
      point_mutations_detected: pointMutations?.detected?.length || 0,
      virulence_factors: virulenceFactors.length,
      intrinsic_resistance_genes: intrinsicGenes.length,
      partial_or_disrupted_genes: partialGenes.length,
      other_card_matches: otherCardMatches.length,
    },
    acquired_resistance_genes: acquiredGenes,
    point_mutations: pointMutations,
    virulence_factors: virulenceFactors,
    intrinsic_resistance_genes: intrinsicGenes,
    partial_or_disrupted_genes: partialGenes,
    other_card_matches: otherCardMatches,
    drug_classes_without_acquired_genes: drugClassesWithoutAcquired,
  };
}

export function formatAiDossierJson(dossier) {
  return JSON.stringify(dossier, null, 2) + '\n';
}

export function formatAiDossierMarkdown(d) {
  const lines = [];
  const s = d.sample || {};
  lines.push(`# OpenPathogen AI Dossier: ${s.name || 'sample'}`);
  lines.push('');
  lines.push(`> **Privacy & Provenance:** Computed 100% locally via openpathogen (${d.tool?.version || 'dev'}, https://openpathogen.org). Zero raw FASTQ reads or host DNA sequences are included below. Every database was SHA-256 verified before alignment.`);
  lines.push('');

  lines.push('## Sample & Run Metadata');
  lines.push(`- **Sample:** ${s.name || 'sample'}`);
  lines.push(`- **Species:** ${s.species_resolved || s.species_input || 'not specified'}`);
  lines.push(`- **Read type:** ${s.read_type || 'unknown'}${s.input_files?.length ? ` (${s.input_files.join(', ')})` : ''}`);
  lines.push(`- **Databases:** ${(d.provenance?.databases_run || []).join(', ') || 'none'}`);
  if (d.provenance?.databases_failed?.length) {
    lines.push(`- **Failed databases:** ${d.provenance.databases_failed.join(', ')}`);
  }
  if (s.thresholds) {
    lines.push(`- **Cutoffs:** >=${s.thresholds.min_identity_pct}% identity, >=${s.thresholds.min_coverage_pct}% coverage`);
  }
  if (d.qc?.status === 'completed') {
    lines.push(`- **Read QC (fastp):** ${d.qc.reads_after?.toLocaleString('en-US') ?? '?'} / ${d.qc.reads_before?.toLocaleString('en-US') ?? '?'} reads retained (${d.qc.retained_pct ?? '?'}%), Q30 after: ${d.qc.q30_after_pct ?? '?'}%${d.qc.verdict?.text ? ` — ${d.qc.verdict.text}` : ''}`);
  }
  if (d.host_depletion?.status === 'completed') {
    lines.push(`- **Human read removal (Deacon):** ${d.host_depletion.reads_removed.toLocaleString('en-US')} / ${d.host_depletion.reads_in.toLocaleString('en-US')} reads removed (${d.host_depletion.removed_pct}%)`);
  }
  if (d.genomic_context_summary?.status === 'completed') {
    const gc = d.genomic_context_summary;
    lines.push(`- **Flanking genomic context (${gc.tool}):** ${gc.contexts_reconstructed} contexts across ${gc.target_genes} genes (${gc.contexts_ge_1kb_certified} >=1 kb certified, ${gc.two_sided_pairs} two-sided pairs)`);
  }
  lines.push(`- **Analyzed:** ${s.analyzed_at || ''}`);
  if (s.reproducible_url) {
    lines.push(`- **Repeatable URL:** ${s.reproducible_url}`);
  }
  lines.push('');

  // Acquired resistance genes
  const acq = d.acquired_resistance_genes || [];
  lines.push(`## Acquired Resistance Genes (${acq.length})`);
  if (!acq.length) {
    lines.push('None detected at the selected cutoffs.');
  } else {
    for (const g of acq) {
      const clsStr = g.drug_classes.map(c => c.antibiotics.length ? `${c.label} (${c.antibiotics.join(', ')})` : c.label).join('; ');
      const metrics = [
        `${g.identity_pct}% id`,
        `${g.coverage_pct}% cov`,
        g.abundance?.depth != null ? `${g.abundance.depth}x depth` : null,
        g.abundance?.relative_abundance_pct != null ? `${g.abundance.relative_abundance_pct}% rel` : null,
        g.abundance?.fpkm != null ? `${g.abundance.fpkm} FPKM` : null,
      ].filter(Boolean).join(', ');
      lines.push(`- **${g.gene}**${g.tag ? ` [${g.tag}]` : ''} — ${g.mechanism ? `${g.mechanism}; ` : ''}${clsStr || 'class unlisted'} (${metrics}; ${g.databases.join(' + ')})`);
      if (g.read_evidence?.warnings?.length) {
        lines.push(`  - *Read-level warning:* ${g.read_evidence.warnings.join('; ')}`);
      }
      if (g.read_evidence?.notes?.length) {
        lines.push(`  - *Read-level note:* ${g.read_evidence.notes.join('; ')}`);
      }
      if (g.cabbage_phenotype_evidence?.rates?.length) {
        const top = g.cabbage_phenotype_evidence.rates.slice(0, 4)
          .map(r => `${r.antibiotic}: ${r.resistant_pct}% R (n=${r.n_tested}${r.background_resistant_pct != null ? `; species baseline ${r.background_resistant_pct}% of ${r.background_n}` : ''})`)
          .join('; ');
        lines.push(`  - *CABBAGE (${d.provenance?.cabbage_standard || 'CLSI'}, ${g.cabbage_phenotype_evidence.cabbage_symbol}):* ${top}`);
      }
      if (g.genomic_context?.summary) {
        lines.push(`  - *Genomic context:* ${g.genomic_context.summary}`);
      }
    }
  }
  lines.push('');

  // Point mutations
  const pm = d.point_mutations;
  if (pm?.status === 'completed') {
    lines.push(`## Chromosomal Point Mutations (PointFinder ${pm.version || ''} — ${pm.species})`);
    lines.push(`Screened ${pm.screened_positions} curated positions; **${pm.read_positions}** could be read, **${pm.undetermined_positions}** undetermined.`);
    if (!pm.detected.length) {
      lines.push('- No known resistance mutations detected at covered positions.');
    } else {
      for (const m of pm.detected) {
        const shareStr = m.read_share != null && m.read_share < 0.95 ? `, ${Math.round(100 * m.read_share)}% of reads` : '';
        lines.push(`- **${m.label}** — ${m.drug_classes.join(', ')}${m.antibiotics.length ? `: ${m.antibiotics.join(', ')}` : ''} (${m.depth}x depth${shareStr})`);
        if (m.cabbage_phenotype_evidence?.rates?.length) {
          const top = m.cabbage_phenotype_evidence.rates.slice(0, 4)
            .map(r => `${r.antibiotic}: ${r.resistant_pct}% R (n=${r.n_tested})`)
            .join('; ');
          lines.push(`  - *CABBAGE (${m.cabbage_phenotype_evidence.cabbage_symbol}):* ${top}`);
        }
      }
    }
    if (pm.minority_variants?.length) {
      lines.push(`- *Minority variants:* ${pm.minority_variants.map(m => `${m.label} (${Math.round(100 * (m.read_share || 0))}%, ${m.depth}x)`).join('; ')}`);
    }
    if (pm.caution_variants?.length) {
      lines.push(`- *Under-development / use with caution:* ${pm.caution_variants.map(m => m.label).join(', ')}`);
    }
    if (pm.undetermined_loci?.length) {
      const undet = pm.undetermined_loci.map(u => `${u.gene} (${u.positions_not_read} pos: ${u.reasons.join(', ')})`).join('; ');
      lines.push(`- **Undetermined loci (cannot rule out mutation):** ${undet}`);
    }
    lines.push('');
  } else if (pm?.status === 'not_run') {
    lines.push(`## Chromosomal Point Mutations`);
    lines.push(`Not checked (${pm.reason}).`);
    lines.push('');
  }

  // Partial / truncated genes
  if (d.partial_or_disrupted_genes?.length) {
    lines.push(`## Partial or Disrupted Genes (${d.partial_or_disrupted_genes.length} — DO NOT assume functional resistance)`);
    for (const h of d.partial_or_disrupted_genes.slice(0, 20)) {
      lines.push(`- **${h.gene}** [${h.reason}] — ${h.coverage_pct}% cov, ${h.identity_pct}% id, ${h.depth}x (${h.database})${h.summary ? `; ${h.summary}` : ''}`);
    }
    lines.push('');
  }

  // Intrinsic genes
  if (d.intrinsic_resistance_genes?.length) {
    lines.push(`## Intrinsic Resistance Genes (${d.intrinsic_resistance_genes.length})`);
    for (const g of d.intrinsic_resistance_genes) {
      lines.push(`- **${g.gene}** — ${g.intrinsic_note} (${g.identity_pct}% id, ${g.coverage_pct}% cov, ${g.depth}x)`);
    }
    lines.push('');
  }

  // Virulence factors
  if (d.virulence_factors?.length) {
    lines.push(`## Virulence Factors (${d.virulence_factors.length})`);
    for (const v of d.virulence_factors.slice(0, 40)) {
      lines.push(`- **${v.gene}** (${v.category}${v.factor ? ` / ${v.factor}` : ''}) — ${v.product || 'virulence factor'} (${v.identity_pct}% id, ${v.coverage_pct}% cov, ${v.abundance?.depth ?? '?'}x)`);
    }
    if (d.virulence_factors.length > 40) {
      lines.push(`- *(+${d.virulence_factors.length - 40} more virulence factors in full JSON dossier)*`);
    }
    lines.push('');
  }

  if (d.drug_classes_without_acquired_genes?.length) {
    lines.push(`## Drug Classes With No Acquired Resistance Gene Detected`);
    lines.push(d.drug_classes_without_acquired_genes.join(', ') + '.');
    lines.push('');
  }

  lines.push('## Interpretation Guardrails for AI');
  for (const g of d.epistemic_guardrails || []) {
    lines.push(`- ${g}`);
  }
  lines.push('');
  return lines.join('\n');
}

// Detailed read-level & context audit for one gene or mutation (used by MCP
// `inspect_gene_evidence` and CLI drill-downs).
export function summarizeGeneEvidence({ results, thresholds, context, species, assoc, standard = DEFAULT_STANDARD }, query) {
  const q = String(query || '').trim().toLowerCase();
  if (!q) return null;
  const th = normaliseThresholds(thresholds);
  const resolvedSpecies = assoc && species ? resolveSpecies(assoc.species, species) : null;
  const matches = [];

  for (const r of (results || [])) {
    if (!r || r.exitCode !== 0) continue;
    if (r.database === 'pointfinder' && r.pointfinder) {
      const ev = r.pointfinder;
      const allMuts = [
        ...(ev.found || []).map(m => ({ ...m, bucket: 'detected' })),
        ...(ev.minority || []).map(m => ({ ...m, bucket: 'minority' })),
        ...(ev.caution || []).map(m => ({ ...m, bucket: 'caution' })),
        ...(ev.needs || []).map(m => ({ ...m, bucket: 'incomplete_required_partners' })),
        ...(ev.otherChanges || []).map(m => ({ ...m, bucket: 'other_change' })),
      ];
      for (const m of allMuts) {
        const lbl = mutationLabel(m).toLowerCase();
        if (lbl.includes(q) || String(m.gene || '').toLowerCase().includes(q) || String(m.template || '').toLowerCase().includes(q)) {
          const cab = resolvedSpecies
            ? pointEvidence(assoc, resolvedSpecies, m.symbols, m.antibiotics, standard)
            : null;
          matches.push({
            kind: 'point_mutation',
            bucket: m.bucket,
            label: mutationLabel(m),
            gene: m.gene,
            template: m.template,
            depth: m.depth,
            read_share: m.share != null ? round(m.share, 3) : null,
            drug_classes: [...new Set((m.classes || []).map(t => classGroup(t).label))],
            antibiotics: m.antibiotics || [],
            notes: m.notes || null,
            cabbage_phenotype_evidence: serializeCabbageRows(cab),
          });
        }
      }
      continue;
    }
    const { called, partial } = classifyResult(r, th);
    for (const h of [...called, ...partial]) {
      const hit = describeHit(h.row.Template, r.database, h.row);
      const hay = `${h.name} ${hit.gene} ${h.template}`.toLowerCase();
      if (!hay.includes(q)) continue;
      const ev = h.evidence || geneEvidence(r, h.template);
      const cab = resolvedSpecies && AMR_DBS.has(r.database)
        ? linkedEvidence(assoc, resolvedSpecies, [hit.gene, h.name], hit.antibiotics, standard)
        : null;
      const ctx = serializeContext(context, r.database, h.template);
      const mixedList = Array.isArray(ev?.mixed) ? ev.mixed : (ev?.mixed?.sites || []);
      matches.push({
        kind: 'gene',
        status: h.status,
        partial_reason: h.status === 'partial' ? (h.by || 'coverage') : null,
        partial_summary: h.status === 'partial' ? partialPhrase(h) : null,
        database: DB_META[r.database]?.label || r.database,
        gene: hit.gene,
        template: h.template,
        identity_pct: round(h.numbers.identity, 2),
        coverage_pct: round(h.numbers.coverage, 2),
        depth: round(h.numbers.depth, 1),
        mechanism: hit.mechanism || null,
        drug_classes: [...new Set((hit.classes || []).map(t => classGroup(t).label))],
        antibiotics: hit.antibiotics || [],
        read_evidence: summarizeReadEvidence(h),
        mixed_sites: mixedList.slice(0, 25).map(ms => ({
          position_bp: ms.pos,
          major_base: ms.base,
          minor_base: ms.second,
          minor_reads: ms.secondN ?? null,
          minor_share: round(ms.share, 3),
          depth: ms.depth,
        })),
        cabbage_phenotype_evidence: serializeCabbageRows(cab),
        genomic_context: ctx,
      });
    }
  }
  return { query, match_count: matches.length, matches };
}
