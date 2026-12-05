/* flank-annotator.worker.js — Classic Web Worker running the 3-layer certified
 * genomic context annotator:
 *   Layer 1: minimap2.wasm (-x asm20 -k 13 -w 5 -c) against PlasmidFinder +
 *            MGEdb (ISfinder, Tn Registry, MITEs, IMEs) + AMRFinderPlus CDS
 *   Layer 2: prodigal.wasm (-p meta) de novo ORF prediction + protsearch
 *            (dual-spaced-seed reduced-alphabet + BLOSUM62 affine Smith-Waterman)
 *            against ISfinder + AMRFinderPlus + mobileOG-db 1.6 + Swiss-Prot
 *   Layer 3: Structural mobility motifs (attI1, attC hairpins, TIRs & TSDs)
 */
'use strict';

importScripts('../js/vendor/fflate.min.js');
importScripts('../prodigal/prodigal.js');
importScripts('../annotator/annotator.js');
importScripts('./flank-motifs.js');

const FM = self.FlankMotifs;

let prodigalMod = null;
let annotMod = null;
let catalog = null; // { cats, srcs, fams, nt, prot }
let dbReady = false;

function safeUnlink(FS, path) {
  try { FS.unlink(path); } catch (_) {}
}

function ensureDir(FS, dir) {
  try { FS.mkdir(dir); } catch (_) {}
}

function decodeCatalogEntry(table, listObj, id) {
  const row = table?.[id];
  if (!row) return null;
  const [gene, product, catIdx, famIdx, srcIdx, acc] = row;
  return {
    id,
    gene: gene || id,
    product: product || gene || id,
    cat: listObj.cats[catIdx] || 'cellular',
    family: listObj.fams[famIdx] || '',
    src: listObj.srcs[srcIdx] || '',
    acc: acc || id,
  };
}

async function initDatabases(buffers, onProgress) {
  if (dbReady) return;
  onProgress?.('Loading Prodigal & Minimap2+ProtSearch WASM engines…');
  if (!prodigalMod) {
    prodigalMod = await self.createProdigalModule({
      locateFile: (p) => (p.endsWith('.wasm') ? '../prodigal/' + p : p),
    });
    ensureDir(prodigalMod.FS, '/db');
    ensureDir(prodigalMod.FS, '/work');
  }
  if (!annotMod) {
    annotMod = await self.createAnnotatorModule({
      locateFile: (p) => (p.endsWith('.wasm') ? '../annotator/' + p : p),
    });
    ensureDir(annotMod.FS, '/db');
    ensureDir(annotMod.FS, '/work');
  }

  onProgress?.('Initializing 50 metagenomic ORF models (Prodigal)…');
  prodigalMod.FS.writeFile('/db/prodigal_meta.bin.gz', new Uint8Array(buffers.prodigalMetaGz));
  const rcPmb = prodigalMod.ccall('prodigal_load_meta', 'number', ['string'], ['/db/prodigal_meta.bin.gz']);
  safeUnlink(prodigalMod.FS, '/db/prodigal_meta.bin.gz');
  if (rcPmb !== 50) throw new Error(`Failed to initialize Prodigal metagenomic models (code ${rcPmb})`);

  onProgress?.('Indexing nucleotide MGE, replicon & integron templates (minimap2)…');
  annotMod.FS.writeFile('/db/nt_mge.fa.gz', new Uint8Array(buffers.ntMgeFaGz));
  const nNt = annotMod.ccall('annot_mm2_load_db', 'number', ['string', 'number', 'number'], ['/db/nt_mge.fa.gz', 15, 7]);
  safeUnlink(annotMod.FS, '/db/nt_mge.fa.gz');
  if (nNt <= 0) throw new Error(`Failed to build minimap2 MGE index (code ${nNt})`);

  onProgress?.('Indexing curated MGE & bacterial Swiss-Prot protein families…');
  const pdbRaw = self.fflate.gunzipSync(new Uint8Array(buffers.protPdbGz));
  annotMod.FS.writeFile('/db/prot_annot.pdb', pdbRaw);
  const rcProt = annotMod.ccall('annot_prot_load_db', 'number', ['string'], ['/db/prot_annot.pdb']);
  safeUnlink(annotMod.FS, '/db/prot_annot.pdb');
  if (rcProt !== 0) throw new Error(`Failed to load PDB1 protein index (code ${rcProt})`);

  const catRaw = self.fflate.gunzipSync(new Uint8Array(buffers.catalogJsonGz));
  catalog = JSON.parse(new TextDecoder('utf-8').decode(catRaw));
  dbReady = true;
}

function overlapFrac(a0, a1, b0, b1) {
  const inter = Math.min(a1, b1) - Math.max(a0, b0);
  if (inter <= 0) return 0;
  const minLen = Math.max(1, Math.min(a1 - a0, b1 - b0));
  return inter / minLen;
}

function reciprocalOverlap(a0, a1, b0, b1) {
  const inter = Math.min(a1, b1) - Math.max(a0, b0);
  if (inter <= 0) return 0;
  const maxLen = Math.max(1, Math.max(a1 - a0, b1 - b0));
  return inter / maxLen;
}

// Parse minimap2 PAF lines and collapse redundant allelic hits over the same interval
// while preserving distinct nested elements (e.g. ISKpn7 inside Tn4401).
function parseMm2Hits(pafText) {
  const byQuery = new Map();
  for (const line of String(pafText || '').split('\n')) {
    if (!line) continue;
    const c = line.split('\t');
    if (c.length < 15) continue;
    const qname = c[0];
    const qs = parseInt(c[2], 10);
    const qe = parseInt(c[3], 10);
    const strand = c[4];
    const tid = c[5];
    const tlen = parseInt(c[6], 10) || 1;
    const ts = parseInt(c[7], 10);
    const te = parseInt(c[8], 10);
    const blen = parseInt(c[10], 10) || 1;
    const pident = parseFloat(c[12]) || 0;
    const dpScore = parseInt(c[14], 10) || 0;

    const meta = decodeCatalogEntry(catalog.nt, catalog, tid);
    if (!meta) continue;
    const tcov = Number(((100.0 * (te - ts)) / tlen).toFixed(1));
    // Multi-kb unit transposons / IMEs (tlen > 2600 bp) require >= 65% template coverage so a single
    // cargo gene (like sul1 inside a 25 kb Tn21 derivative) never mislabels the locus as the whole Tn.
    // Single-element IS / replicon / AMR templates (tlen <= 2600 bp) allow truncated remnants (>= 220 bp at >= 90% id).
    const minCovOk = (meta.cat === 'replicon') ? (tcov >= 50 || blen >= 90)
      : (tlen > 2600) ? (tcov >= 65.0)
        : (tcov >= 50.0 || (blen >= 220 && pident >= 90.0));
    if (!minCovOk) continue;

    if (!byQuery.has(qname)) byQuery.set(qname, []);
    byQuery.get(qname).push({
      start: qs,
      end: qe,
      strand,
      tid,
      tlen,
      ts,
      te,
      blen,
      pident: Number(pident.toFixed(1)),
      cov: Math.min(100.0, tcov),
      score: dpScore,
      partial: tcov < 85.0,
      ...meta,
    });
  }

  // Deduplicate competing alleles at the same interval: sort by (score * pident) desc
  const deduped = new Map();
  for (const [qname, list] of byQuery.entries()) {
    list.sort((a, b) => (b.score * b.pident - a.score * a.pident) || (b.cov - a.cov));
    const kept = [];
    for (const h of list) {
      // Suppress if an already-kept hit has >= 0.70 reciprocal overlap (same scale element)
      // OR >= 0.80 overlap of the smaller interval AND same category when lengths are within 2x
      const redundant = kept.some((k) => {
        const ro = reciprocalOverlap(k.start, k.end, h.start, h.end);
        if (ro >= 0.68) return true;
        const ov = overlapFrac(k.start, k.end, h.start, h.end);
        const lenRatio = Math.max(k.end - k.start, h.end - h.start) / Math.max(1, Math.min(k.end - k.start, h.end - h.start));
        return ov >= 0.80 && lenRatio <= 2.2 && k.cat === h.cat;
      });
      if (!redundant) kept.push(h);
    }
    kept.sort((a, b) => a.start - b.start);
    deduped.set(qname, kept);
  }
  return deduped;
}

function parseProdigalGff(gffText) {
  const byQuery = new Map();
  const seqCounters = new Map();
  for (const line of String(gffText || '').split('\n')) {
    if (!line || line[0] === '#') continue;
    const c = line.split('\t');
    if (c.length < 9 || c[2] !== 'CDS') continue;
    const qname = c[0];
    const idx = (seqCounters.get(qname) || 0) + 1;
    seqCounters.set(qname, idx);
    const orfId = `${qname}_${idx}`;
    const start = Math.max(0, parseInt(c[3], 10) - 1);
    const end = parseInt(c[4], 10);
    const orfScore = parseFloat(c[5]) || 0;
    const strand = c[6] === '-' ? '-' : '+';
    const attrs = {};
    for (const part of c[8].split(';')) {
      const eq = part.indexOf('=');
      if (eq > 0) attrs[part.slice(0, eq)] = part.slice(eq + 1);
    }
    if (!byQuery.has(qname)) byQuery.set(qname, []);
    byQuery.get(qname).push({
      orfId,
      start,
      end,
      strand,
      orfScore,
      partial: attrs.partial && attrs.partial !== '00',
      partialCode: attrs.partial || '00',
      startType: attrs.start_type || '',
      rbsMotif: attrs.rbs_motif && attrs.rbs_motif !== 'None' ? attrs.rbs_motif : '',
    });
  }
  return byQuery;
}

function parseProtHits(tsvText) {
  const bestByOrf = new Map();
  for (const line of String(tsvText || '').split('\n')) {
    if (!line) continue;
    const c = line.split('\t');
    if (c.length < 15) continue;
    const orfId = c[0];
    const pid = c[1];
    const pident = parseFloat(c[2]) || 0;
    const ppos = parseFloat(c[3]) || 0;
    const qcov = parseFloat(c[11]) || 0;
    const tcov = parseFloat(c[12]) || 0;
    const evalue = parseFloat(c[13]);
    const bitscore = parseFloat(c[14]) || 0;
    if (qcov < 40 && tcov < 40) continue;

    const meta = decodeCatalogEntry(catalog.prot, catalog, pid);
    if (!meta) continue;

    // Score weighting: slightly favor curated specific MGE/IS/AMR entries when bitscores are tied within 3%
    const specificityBonus = (meta.cat !== 'cellular' && meta.src !== 'UniProtKB/Swiss-Prot') ? 1.03 : 1.0;
    const rankScore = bitscore * specificityBonus;

    const prev = bestByOrf.get(orfId);
    if (!prev || rankScore > prev.rankScore) {
      bestByOrf.set(orfId, {
        pid,
        pident: Number(pident.toFixed(1)),
        ppos: Number(ppos.toFixed(1)),
        qcov: Number(qcov.toFixed(1)),
        tcov: Number(tcov.toFixed(1)),
        evalue,
        bitscore: Number(bitscore.toFixed(1)),
        rankScore,
        ...meta,
      });
    }
  }
  return bestByOrf;
}

// Reconcile Layer 1 (DNA MGE/replicon/CDS), Layer 2 (Prodigal ORF + ProtSearch),
// and Layer 3 (structural motifs) on a single stitched locus `u`.
function reconcileUnitFeatures(u, ntHits, orfs, protByOrf) {
  const features = [];
  const consumedNt = new Set();

  for (const orf of orfs) {
    const phit = protByOrf.get(orf.orfId) || null;
    // Check if a high-identity nucleotide hit matches this exact ORF (reciprocal overlap >= 0.58)
    let matchedNtIdx = -1;
    for (let ni = 0; ni < ntHits.length; ni++) {
      if (consumedNt.has(ni)) continue;
      const nh = ntHits[ni];
      const lenRatio = (nh.end - nh.start) / Math.max(1, orf.end - orf.start);
      // Do not swallow overarching multi-gene transposons (e.g. 5-10 kb Tn4401) into a single 1 kb ORF
      if (lenRatio > 1.85) continue;
      const ro = reciprocalOverlap(orf.start, orf.end, nh.start, nh.end);
      if (ro >= 0.58 && (nh.cat === 'amr_stress' || nh.cat === 'integron' || nh.strand === orf.strand || nh.cat === 'is_tn')) {
        matchedNtIdx = ni;
        break;
      }
    }

    if (matchedNtIdx >= 0) {
      consumedNt.add(matchedNtIdx);
      const nh = ntHits[matchedNtIdx];
      // For whole IS elements (whose DNA template includes terminal repeats slightly wider than the transposase CDS),
      // use the full IS element bounds if it's an IS/Tn element; otherwise keep exact ORF bounds.
      const useNtBounds = nh.cat === 'is_tn' && (nh.end - nh.start) >= (orf.end - orf.start);
      features.push({
        type: nh.cat === 'is_tn' ? 'mobile_element' : 'CDS',
        layer: phit ? 'nt+orf+prot' : 'nt+orf',
        start: useNtBounds ? nh.start : orf.start,
        end: useNtBounds ? nh.end : orf.end,
        strand: useNtBounds ? nh.strand : orf.strand,
        gene: nh.gene,
        product: nh.product,
        cat: nh.cat,
        family: nh.family,
        src: nh.src,
        acc: nh.acc,
        pident: nh.pident,
        idKind: 'nt',
        cov: nh.cov,
        bitscore: phit ? phit.bitscore : null,
        evalue: phit ? phit.evalue : null,
        partial: Boolean(orf.partial || nh.partial),
        rbsMotif: orf.rbsMotif,
      });
    } else if (phit) {
      features.push({
        type: 'CDS',
        layer: 'orf+prot',
        start: orf.start,
        end: orf.end,
        strand: orf.strand,
        gene: phit.gene,
        product: phit.product,
        cat: phit.cat,
        family: phit.family,
        src: phit.src,
        acc: phit.acc,
        pident: phit.pident,
        idKind: 'aa',
        cov: phit.tcov,
        bitscore: phit.bitscore,
        evalue: phit.evalue,
        partial: Boolean(orf.partial),
        rbsMotif: orf.rbsMotif,
      });
    } else {
      features.push({
        type: 'CDS',
        layer: 'orf',
        start: orf.start,
        end: orf.end,
        strand: orf.strand,
        gene: 'orf',
        product: 'Unannotated open reading frame (Prodigal -p meta)',
        cat: 'hypothetical',
        family: 'Predicted ORF',
        src: 'Prodigal 2.6.3',
        acc: '',
        pident: null,
        idKind: null,
        cov: null,
        bitscore: Number(orf.orfScore.toFixed(1)),
        evalue: null,
        partial: Boolean(orf.partial),
        rbsMotif: orf.rbsMotif,
      });
    }
  }

  // Add remaining unconsumed Layer 1 DNA hits (non-coding replicons like ColRNAI/IncFII,
  // overarching multi-gene transposons like Tn4401, or truncated pseudogenes like ΔmecR1 / qacEΔ1)
  for (let ni = 0; ni < ntHits.length; ni++) {
    if (consumedNt.has(ni)) continue;
    const nh = ntHits[ni];
    const ftype = nh.cat === 'replicon' ? 'rep_origin'
      : (nh.cat === 'is_tn' || nh.cat === 'ice_scc') ? 'mobile_element'
        : 'CDS_fragment';
    features.push({
      type: ftype,
      layer: 'nt',
      start: nh.start,
      end: nh.end,
      strand: nh.strand,
      gene: nh.partial && nh.cov < 75 ? `Δ${nh.gene}` : nh.gene,
      product: nh.partial && nh.cov < 75 ? `${nh.product} (truncated, ${nh.cov.toFixed(0)}% of reference)` : nh.product,
      cat: nh.cat,
      family: nh.family,
      src: nh.src,
      acc: nh.acc,
      pident: nh.pident,
      idKind: 'nt',
      cov: nh.cov,
      bitscore: null,
      evalue: null,
      partial: nh.partial,
      rbsMotif: '',
    });
  }

  // Layer 3: Structural mobility motifs (attI1, attC, TIRs, TSDs)
  const motifs = FM.scanStructuralMotifs(u.seq, features);
  for (const m of motifs) {
    features.push({
      type: m.type,
      layer: 'motif',
      start: m.start,
      end: m.end,
      mateStart: m.mateStart ?? null,
      mateEnd: m.mateEnd ?? null,
      strand: m.strand,
      gene: m.gene,
      product: m.product,
      cat: m.cat,
      family: m.family,
      src: m.src,
      acc: '',
      pident: m.pident,
      idKind: 'motif',
      cov: m.cov,
      bitscore: m.score,
      evalue: null,
      partial: false,
      rbsMotif: '',
    });
  }

  features.sort((a, b) => (a.start - b.start) || ((b.end - b.start) - (a.end - a.start)));
  return features;
}

function gffEscape(s) {
  return String(s || '')
    .replace(/%/g, '%25')
    .replace(/;/g, '%3B')
    .replace(/=/g, '%3D')
    .replace(/&/g, '%26')
    .replace(/\t/g, ' ')
    .replace(/\r?\n/g, ' ');
}

function runAnnotationJob(job, onProgress) {
  const t0 = performance.now();
  const { targets, flanksDoc } = job;
  const docGenes = flanksDoc?.genes || {};
  const targetById = new Map((targets || []).map(t => [t.id, t]));

  // Build deduplicated stitched certified loci across all genes
  const units = []; // [{ uid, geneId, geneLabel, L_left, L_gene, L_right, leftId, rightId, pairId, emitLeft, emitRight, seq }]
  const cloneLeftQueue = [];  // [{ geneId, fromCand, toCand, flankLen }]
  const cloneRightQueue = []; // [{ geneId, fromCand, toCand, flankLen }]

  let uIdx = 0;
  for (const [geneId, entry] of Object.entries(docGenes)) {
    const tInfo = targetById.get(geneId);
    const geneSeq = (tInfo?.seq || '').toUpperCase();
    if (!geneSeq) continue;
    const geneLabel = tInfo?.gene || geneId;
    const L_gene = geneSeq.length;

    const lPaths = entry.left?.paths || [];
    const rPaths = entry.right?.paths || [];
    const lById = new Map(lPaths.map(p => [p.id, p]));
    const rById = new Map(rPaths.map(p => [p.id, p]));

    // Deduplicate identical certified flank slices across candidate branches on the same side
    const lCanonBySeq = new Map();
    const lCovered = new Set();
    for (const lp of lPaths) {
      const cLen = Math.max(0, Math.min(lp.flank.length, Math.trunc(lp.context_len || 0)));
      if (cLen < 45) { lCovered.add(lp.id); continue; }
      const certSeq = lp.flank.slice(lp.flank.length - cLen).toUpperCase();
      lp._certSeq = certSeq;
      lp._certLen = cLen;
      if (lCanonBySeq.has(certSeq)) {
        cloneLeftQueue.push({ geneId, fromCand: lCanonBySeq.get(certSeq), toCand: lp.id, flankLen: lp.flank.length });
        lCovered.add(lp.id);
      } else {
        lCanonBySeq.set(certSeq, lp.id);
      }
    }

    const rCanonBySeq = new Map();
    const rCovered = new Set();
    for (const rp of rPaths) {
      const cLen = Math.max(0, Math.min(rp.flank.length, Math.trunc(rp.context_len || 0)));
      if (cLen < 45) { rCovered.add(rp.id); continue; }
      const certSeq = rp.flank.slice(0, cLen).toUpperCase();
      rp._certSeq = certSeq;
      rp._certLen = cLen;
      if (rCanonBySeq.has(certSeq)) {
        cloneRightQueue.push({ geneId, fromCand: rCanonBySeq.get(certSeq), toCand: rp.id, flankLen: rp.flank.length });
        rCovered.add(rp.id);
      } else {
        rCanonBySeq.set(certSeq, rp.id);
      }
    }

    // 1. Stitched two-sided certified pairs [leftCert + geneSeq + rightCert]
    for (const pr of (entry.pairs || [])) {
      const lp = lById.get(pr.left_id);
      const rp = rById.get(pr.right_id);
      const lSeq = lp?._certSeq || '';
      const rSeq = rp?._certSeq || '';
      if (!lSeq && !rSeq) continue;
      const emitLeft = Boolean(lSeq && !lCovered.has(lp.id));
      const emitRight = Boolean(rSeq && !rCovered.has(rp.id));
      if (!emitLeft && !emitRight) continue;
      if (emitLeft) lCovered.add(lp.id);
      if (emitRight) rCovered.add(rp.id);
      units.push({
        uid: `U${uIdx++}`,
        geneId,
        geneLabel,
        L_left: lSeq.length,
        L_gene,
        L_right: rSeq.length,
        leftId: lp?.id || null,
        leftFlankLen: lp?.flank?.length || 0,
        rightId: rp?.id || null,
        rightFlankLen: rp?.flank?.length || 0,
        pairId: pr.id,
        emitLeft,
        emitRight,
        seq: lSeq + geneSeq + rSeq,
      });
    }

    // 2. Remaining unpaired certified left flanks [leftCert + geneSeq]
    for (const lp of lPaths) {
      if (lCovered.has(lp.id) || !lp._certSeq) continue;
      lCovered.add(lp.id);
      units.push({
        uid: `U${uIdx++}`,
        geneId,
        geneLabel,
        L_left: lp._certSeq.length,
        L_gene,
        L_right: 0,
        leftId: lp.id,
        leftFlankLen: lp.flank.length,
        rightId: null,
        rightFlankLen: 0,
        pairId: null,
        emitLeft: true,
        emitRight: false,
        seq: lp._certSeq + geneSeq,
      });
    }

    // 3. Remaining unpaired certified right flanks [geneSeq + rightCert]
    for (const rp of rPaths) {
      if (rCovered.has(rp.id) || !rp._certSeq) continue;
      rCovered.add(rp.id);
      units.push({
        uid: `U${uIdx++}`,
        geneId,
        geneLabel,
        L_left: 0,
        L_gene,
        L_right: rp._certSeq.length,
        leftId: null,
        leftFlankLen: 0,
        rightId: rp.id,
        rightFlankLen: rp.flank.length,
        pairId: null,
        emitLeft: false,
        emitRight: true,
        seq: geneSeq + rp._certSeq,
      });
    }
  }

  if (units.length === 0) {
    const classifications = {};
    for (const [geneId, entry] of Object.entries(docGenes)) {
      classifications[geneId] = FM.classifyGeneContext([], entry, entry.pairs || []);
    }
    return {
      byGene: {},
      classifications,
      gff3Text: '##gff-version 3\n',
      tsvText: 'gene\ttarget_id\tside\tcontext_id\tfrom_gene_bp\tto_gene_bp\tflank_start\tflank_end\tstrand\ttype\tfeature_gene\tcategory\tfamily\tidentity_pct\tidentity_kind\tcoverage_pct\tbitscore\tevalue\tsource_db\tproduct\tcertified\n',
      stats: { loci: 0, features: 0, orfs: 0, mgeHits: 0, motifs: 0, ms: Math.round(performance.now() - t0) },
    };
  }

  const lociFasta = units.map(u => `>${u.uid}\n${u.seq}\n`).join('');

  // Layer 1: minimap2 nucleotide MGE/replicon/integron/stress mapping
  onProgress?.(`Mapping ${units.length} certified flank ${units.length === 1 ? 'locus' : 'loci'} against MGE & replicon databases…`);
  annotMod.FS.writeFile('/work/loci.fa', lociFasta);
  const nMm2 = annotMod.ccall('annot_mm2_map', 'number', ['string', 'string', 'number', 'number'],
    ['/work/loci.fa', '/work/mm2.paf', 80.0, 55]);
  const pafText = nMm2 > 0 ? annotMod.FS.readFile('/work/mm2.paf', { encoding: 'utf8' }) : '';
  safeUnlink(annotMod.FS, '/work/loci.fa');
  safeUnlink(annotMod.FS, '/work/mm2.paf');
  const mm2ByUnit = parseMm2Hits(pafText);

  // Layer 2A: Prodigal -p meta de novo ORF prediction
  onProgress?.('Calling de novo flanking ORFs (Prodigal -p meta)…');
  prodigalMod.FS.writeFile('/work/loci.fa', lociFasta);
  const nOrfsTotal = prodigalMod.ccall('prodigal_meta_run', 'number', ['string', 'string', 'string', 'number'],
    ['/work/loci.fa', '/work/orfs.gff', '/work/orfs.faa', 0]);
  const gffText = prodigalMod.FS.readFile('/work/orfs.gff', { encoding: 'utf8' });
  const faaBytes = nOrfsTotal > 0 ? prodigalMod.FS.readFile('/work/orfs.faa') : new Uint8Array(0);
  safeUnlink(prodigalMod.FS, '/work/loci.fa');
  safeUnlink(prodigalMod.FS, '/work/orfs.gff');
  safeUnlink(prodigalMod.FS, '/work/orfs.faa');
  const orfsByUnit = parseProdigalGff(gffText);

  // Layer 2B: Dual-spaced-seed + BLOSUM62 Smith-Waterman protein homology search
  let protByOrf = new Map();
  if (nOrfsTotal > 0 && faaBytes.byteLength > 0) {
    onProgress?.(`Searching ${nOrfsTotal} predicted ORFs against mobileOG-db & Swiss-Prot…`);
    annotMod.FS.writeFile('/work/orfs.faa', faaBytes);
    const rcPs = annotMod.ccall('annot_prot_search', 'number', ['string', 'string', 'number', 'number', 'number'],
      ['/work/orfs.faa', '/work/prot.tsv', 1e-5, 40.0, 4]);
    if (rcPs === 0) {
      const protTsv = annotMod.FS.readFile('/work/prot.tsv', { encoding: 'utf8' });
      protByOrf = parseProtHits(protTsv);
    }
    safeUnlink(annotMod.FS, '/work/orfs.faa');
    safeUnlink(annotMod.FS, '/work/prot.tsv');
  }

  // Reconcile & project unit coordinates back onto each gene's left/right candidate flanks
  const byGene = {};
  let totalFeatures = 0, totalMgeHits = 0, totalMotifs = 0;

  const pushGeneFeat = (geneId, feat) => {
    if (!byGene[geneId]) byGene[geneId] = [];
    byGene[geneId].push(feat);
  };

  for (const u of units) {
    const ntHits = mm2ByUnit.get(u.uid) || [];
    const orfs = orfsByUnit.get(u.uid) || [];
    const merged = reconcileUnitFeatures(u, ntHits, orfs, protByOrf);
    const geneStart = u.L_left;
    const geneEnd = u.L_left + u.L_gene;

    for (const f of merged) {
      // Skip the focal gene itself if >= 65% of the feature overlaps [geneStart, geneEnd)
      const interGene = Math.min(f.end, geneEnd) - Math.max(f.start, geneStart);
      if (interGene > 0 && interGene / Math.max(1, f.end - f.start) >= 0.65) {
        continue;
      }

      // Project one interval [s0, e0) onto either left or right certified flank
      const projectSpan = (s0, e0, extraRole = '') => {
        if (u.emitLeft && u.leftId && s0 < geneStart - 12) {
          const clipEnd = Math.min(e0, geneStart);
          if (clipEnd - s0 >= 10 || f.layer === 'motif') {
            const dFar = geneStart - s0;
            const dNear = Math.max(0, geneStart - clipEnd);
            const flankStart = u.leftFlankLen - dFar;
            const flankEnd = u.leftFlankLen - dNear;
            pushGeneFeat(u.geneId, {
              ...f,
              geneLabel: u.geneLabel,
              side: 'left',
              candId: u.leftId,
              pairId: u.pairId,
              dNear,
              dFar,
              flankStart,
              flankEnd,
              role: extraRole,
              certified: true,
            });
          }
        } else if (u.emitRight && u.rightId && e0 > geneEnd + 12) {
          const clipStart = Math.max(s0, geneEnd);
          if (e0 - clipStart >= 10 || f.layer === 'motif') {
            const dNear = Math.max(0, clipStart - geneEnd);
            const dFar = e0 - geneEnd;
            const flankStart = dNear;
            const flankEnd = dFar;
            pushGeneFeat(u.geneId, {
              ...f,
              geneLabel: u.geneLabel,
              side: 'right',
              candId: u.rightId,
              pairId: u.pairId,
              dNear,
              dFar,
              flankStart,
              flankEnd,
              role: extraRole,
              certified: true,
            });
          }
        }
      };

      projectSpan(f.start, f.end, '');
      if (f.mateStart != null && f.mateEnd != null) {
        projectSpan(f.mateStart, f.mateEnd, 'mate');
      }
    }
  }

  // Clone features onto candidate branches that had identical certified slices
  for (const cl of cloneLeftQueue) {
    const srcFeats = (byGene[cl.geneId] || []).filter(f => f.side === 'left' && f.candId === cl.fromCand);
    for (const sf of srcFeats) {
      pushGeneFeat(cl.geneId, {
        ...sf,
        candId: cl.toCand,
        pairId: null,
        flankStart: cl.flankLen - sf.dFar,
        flankEnd: cl.flankLen - sf.dNear,
      });
    }
  }
  for (const cr of cloneRightQueue) {
    const srcFeats = (byGene[cr.geneId] || []).filter(f => f.side === 'right' && f.candId === cr.fromCand);
    for (const sf of srcFeats) {
      pushGeneFeat(cr.geneId, {
        ...sf,
        candId: cr.toCand,
        pairId: null,
        flankStart: sf.dNear,
        flankEnd: sf.dFar,
      });
    }
  }

  // Sort each gene's features, compute context classifications, and format GFF3 + TSV
  const classifications = {};
  const gffLines = ['##gff-version 3'];
  const tsvLines = [
    'gene\ttarget_id\tside\tcontext_id\tfrom_gene_bp\tto_gene_bp\tflank_start_1based\tflank_end_1based\tstrand\ttype\tfeature_gene\tcategory\tfamily\tidentity_pct\tidentity_kind\tcoverage_pct\tbitscore\tevalue\tsource_db\tproduct\tcertified',
  ];

  let featSeqId = 1;
  for (const [geneId, entry] of Object.entries(docGenes)) {
    const feats = byGene[geneId] || [];
    feats.sort((a, b) =>
      a.side.localeCompare(b.side)
      || String(a.candId).localeCompare(String(b.candId))
      || (a.dNear - b.dNear)
      || (a.dFar - b.dFar)
    );
    byGene[geneId] = feats;
    classifications[geneId] = FM.classifyGeneContext(feats, entry, entry.pairs || []);

    for (const f of feats) {
      totalFeatures++;
      if (f.layer === 'motif') totalMotifs++;
      if (['replicon', 'conjugation', 'plasmid_backbone', 'is_tn', 'integron', 'ice_scc', 'phage'].includes(f.cat)) {
        totalMgeHits++;
      }
      const seqid = `${geneId}|${f.side}|${f.candId}`;
      const s1 = Math.max(1, f.flankStart + 1);
      const e1 = Math.max(s1, f.flankEnd);
      const scStr = f.bitscore != null ? String(f.bitscore) : (f.pident != null ? String(f.pident) : '.');
      const attrs = [
        `ID=flank_feat_${featSeqId++}`,
        `Name=${gffEscape(f.gene)}`,
        `product=${gffEscape(f.product)}`,
        `category=${gffEscape(f.cat)}`,
        f.family ? `family=${gffEscape(f.family)}` : '',
        f.pident != null ? `identity=${f.pident}` : '',
        f.cov != null ? `coverage=${f.cov}` : '',
        f.evalue != null ? `evalue=${f.evalue.toExponential(2)}` : '',
        `dist_bp=${f.dNear}..${f.dFar}`,
        'certified=true',
      ].filter(Boolean).join(';');
      gffLines.push([
        seqid,
        gffEscape(f.src || 'openpathogen'),
        f.type === 'CDS_fragment' ? 'pseudogene' : f.type,
        s1,
        e1,
        scStr,
        f.strand || '+',
        f.type === 'CDS' ? '0' : '.',
        attrs,
      ].join('\t'));

      tsvLines.push([
        f.geneLabel || geneId,
        geneId,
        f.side,
        f.candId,
        f.dNear,
        f.dFar,
        s1,
        e1,
        f.strand || '+',
        f.type,
        f.gene,
        f.cat,
        f.family || '',
        f.pident != null ? f.pident : '',
        f.idKind || '',
        f.cov != null ? f.cov : '',
        f.bitscore != null ? f.bitscore : '',
        f.evalue != null ? f.evalue.toExponential(2) : '',
        f.src || '',
        (f.product || '').replace(/[\t\r\n]+/g, ' '),
        'yes',
      ].join('\t'));
    }
  }

  const ms = Math.round(performance.now() - t0);
  return {
    byGene,
    classifications,
    gff3Text: gffLines.join('\n') + '\n',
    tsvText: tsvLines.join('\n') + '\n',
    stats: {
      loci: units.length,
      orfs: nOrfsTotal,
      features: totalFeatures,
      mgeHits: totalMgeHits,
      motifs: totalMotifs,
      ms,
    },
  };
}

self.onmessage = async (e) => {
  const m = e.data;
  if (!m) return;
  try {
    if (m.type === 'init') {
      await initDatabases(m.buffers, (text) => self.postMessage({ type: 'progress', reqId: m.reqId, text }));
      self.postMessage({ type: 'init-done', reqId: m.reqId });
    } else if (m.type === 'annotate') {
      if (!dbReady && m.buffers) {
        await initDatabases(m.buffers, (text) => self.postMessage({ type: 'progress', reqId: m.reqId, text }));
      }
      if (!dbReady) throw new Error('Flank annotation databases are not initialized in worker.');
      const res = runAnnotationJob(m, (text) => self.postMessage({ type: 'progress', reqId: m.reqId, text }));
      self.postMessage({ type: 'done', reqId: m.reqId, ...res });
    }
  } catch (err) {
    self.postMessage({ type: 'error', reqId: m.reqId, message: (err && err.message) || String(err) });
  }
};
