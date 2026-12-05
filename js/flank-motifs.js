/* flank-motifs.js — Layer 3 structural mobility motif scanner & genomic context
 * classifier for certified ARGjacent flanks:
 *   1. Integron attC recombination sites (conserved 1L RYYYAAC / 2L ... stem-loop ...
 *      2R / 1R GTTRRRY inverse-core palindrome + extrahelical bulge structure,
 *      57–141 bp; Stokes et al. 1997 / Cury et al. 2016)
 *   2. Class 1 integron attI1 primary recombination site + Pc promoter variants
 *   3. Terminal Inverted Repeats (TIRs, 12–45 bp) & flanking Target Site
 *      Duplications (TSDs, 4–14 bp direct repeats) across transposable units
 *   4. Multi-layer feature reconciliation (merging redundant DNA + Prodigal ORF +
 *      protein homology intervals) & evidence-scored locus classification
 *      (Plasmid, Integron, SCCmec/ICE, Transposon/IS, Prophage, Chromosomal).
 *
 * Works in classic Web Workers via importScripts(), browser globals, and Node.js.
 */
(function (root) {
  'use strict';

  const COMP = {
    A: 'T', T: 'A', C: 'G', G: 'C', N: 'N',
    a: 't', t: 'a', c: 'g', g: 'c', n: 'n',
  };

  function revComp(seq) {
    const n = seq.length;
    const out = new Array(n);
    for (let i = 0; i < n; i++) {
      const c = seq[n - 1 - i];
      out[i] = COMP[c] || 'N';
    }
    return out.join('');
  }

  function isPurine(c) { return c === 'A' || c === 'G'; }
  function isPyrimidine(c) { return c === 'C' || c === 'T'; }

  function isComplement(a, b) {
    return (a === 'A' && b === 'T') || (a === 'T' && b === 'A')
      || (a === 'C' && b === 'G') || (a === 'G' && b === 'C');
  }

  // Score 7-bp 1L box against RYYYAAC (e.g. GCCTAAC, GTTTAAC, GGCTAAC, ATCTAAC)
  // Returns mismatches (0..7); core 'AAC' at [4..6] must have <= 1 mismatch and 'AA' at [4..5] or 'AC' at [5..6]
  function score1L(s, pos) {
    if (pos + 7 > s.length) return 99;
    // Strict conservation of the AAC cleavage/binding motif (at least 2 of 3 exact, position 5 == 'A')
    let aacMm = 0;
    if (s[pos + 4] !== 'A') aacMm++;
    if (s[pos + 5] !== 'A') aacMm++;
    if (s[pos + 6] !== 'C') aacMm++;
    if (aacMm > 1 || s[pos + 5] !== 'A') return 99;

    let mm = aacMm;
    if (!isPurine(s[pos])) mm++;
    if (!isPyrimidine(s[pos + 1])) mm++;
    if (!isPyrimidine(s[pos + 2])) mm++;
    if (!isPyrimidine(s[pos + 3])) mm++;
    return mm;
  }

  // Score 7-bp 1R box against GTTRRRY (e.g. GTTAGGC, GTTAAAC, GTTAGCC, GTTAGAC)
  function score1R(s, pos) {
    if (pos + 7 > s.length) return 99;
    // Strict conservation of the GTT crossover core (GTT at [0..2], position 0 == 'G' and position 1 == 'T')
    if (s[pos] !== 'G' || s[pos + 1] !== 'T') return 99;
    let mm = 0;
    if (s[pos + 2] !== 'T') mm++;
    if (!isPurine(s[pos + 3])) mm++;
    if (!isPurine(s[pos + 4])) mm++;
    if (!isPurine(s[pos + 5])) mm++;
    if (!isPyrimidine(s[pos + 6])) mm++;
    return mm;
  }

  // Evaluate stem-loop pairing between left arm (from pos1L rightward ~20 bp) and
  // right arm (from pos1R+6 leftward ~20 bp), allowing the 1-nt extrahelical bulge
  // between 1L-2L / 2R-1R characteristic of integron attC sites.
  function scoreAttcStem(s, pos1L, end1R) {
    // Outer 7 bp (1L vs 1R) pairing
    let outerPairs = 0;
    for (let k = 0; k < 7; k++) {
      if (isComplement(s[pos1L + k], s[end1R - 1 - k])) outerPairs++;
    }
    if (outerPairs < 5) return 0;

    // Inner 2L vs 2R stem (offsets 8..20 from ends, allowing bulge shift -1, 0, +1 on either arm)
    let bestInner = 0;
    for (const shiftL of [0, 1, 2]) {
      for (const shiftR of [0, 1, 2]) {
        let pairs = 0;
        const span = 11;
        if (pos1L + 7 + shiftL + span >= end1R - 7 - shiftR - span) continue;
        for (let k = 0; k < span; k++) {
          const a = s[pos1L + 7 + shiftL + k];
          const b = s[end1R - 8 - shiftR - k];
          if (isComplement(a, b)) pairs++;
        }
        if (pairs > bestInner) bestInner = pairs;
      }
    }
    return outerPairs + bestInner; // out of 18
  }

  function scanAttcStrand(seqUpper, strand) {
    const hits = [];
    const n = seqUpper.length;
    if (n < 57) return hits;

    // Pre-find candidate 1L and 1R positions
    const c1L = [];
    const c1R = [];
    for (let i = 0; i <= n - 7; i++) {
      const mL = score1L(seqUpper, i);
      if (mL <= 1) c1L.push([i, mL]);
      const mR = score1R(seqUpper, i);
      if (mR <= 1) c1R.push([i, mR]);
    }
    if (!c1L.length || !c1R.length) return hits;

    let rStart = 0;
    for (let li = 0; li < c1L.length; li++) {
      const [pL, mL] = c1L[li];
      while (rStart < c1R.length && (c1R[rStart][0] + 7) - pL < 57) rStart++;
      for (let ri = rStart; ri < c1R.length; ri++) {
        const [pR, mR] = c1R[ri];
        const len = (pR + 7) - pL;
        if (len > 141) break;
        if (mL + mR > 1) continue;
        const paired = scoreAttcStem(seqUpper, pL, pR + 7);
        // Require strong hairpin pairing (>= 13/18 paired bases across 1L-2L / 2R-1R)
        if (paired >= 13) {
          const score = paired * 5 - (mL + mR) * 6;
          hits.push({
            start: strand === '+' ? pL : (n - (pR + 7)),
            end: strand === '+' ? (pR + 7) : (n - pL),
            strand,
            length: len,
            paired,
            score,
            motif1L: seqUpper.slice(pL, pL + 7),
            motif1R: seqUpper.slice(pR, pR + 7),
          });
        }
      }
    }
    return hits;
  }

  // Canonical 65-bp Class 1 integron attI1 recombination site (5'->3' sense toward cassette array, ending at GTTAGGC/GTT crossover)
  const ATTI1_REF = 'ACGCCGTGGGTCGATGTTTGATGTTATGGAGCAGCAACGATGTTACGCAGCAGGGCAGTCGCCCTAAAACAAAGTT';

  function scanAttI1(seqUpper) {
    const out = [];
    const refLen = ATTI1_REF.length;
    if (seqUpper.length < refLen) return out;
    for (const [strand, s] of [['+', seqUpper], ['-', revComp(seqUpper)]]) {
      let bestPos = -1, bestMatch = 0;
      for (let i = 0; i <= s.length - refLen; i++) {
        // Quick seed check on conserved 'GTTATGGAGCAGCAACGATGTTACGCAG' core (offset 18..46)
        let coreMm = 0;
        for (let k = 18; k < 46; k++) {
          if (s[i + k] !== ATTI1_REF[k] && ++coreMm > 4) break;
        }
        if (coreMm > 4) continue;
        let matches = 0;
        for (let k = 0; k < refLen; k++) {
          if (s[i + k] === ATTI1_REF[k]) matches++;
        }
        if (matches >= 56 && matches > bestMatch) { // >= 86% identity
          bestMatch = matches;
          bestPos = i;
        }
      }
      if (bestPos >= 0) {
        const start = strand === '+' ? bestPos : (seqUpper.length - (bestPos + refLen));
        const end = strand === '+' ? (bestPos + refLen) : (seqUpper.length - bestPos);
        out.push({
          type: 'attI',
          gene: 'attI1',
          product: 'Class 1 integron primary recombination site attI1',
          cat: 'integron',
          family: 'Class 1 integron',
          src: 'MotifScan',
          start, // 0-based [start, end)
          end,
          strand,
          pident: Number(((100 * bestMatch) / refLen).toFixed(1)),
          cov: 100.0,
          score: bestMatch,
        });
      }
    }
    return out;
  }

  function scanAttC(seqUpper) {
    const raw = [
      ...scanAttcStrand(seqUpper, '+'),
      ...scanAttcStrand(revComp(seqUpper), '-'),
    ];
    if (!raw.length) return [];
    // Greedy non-overlapping selection by highest stem-pairing score
    raw.sort((a, b) => (b.score - a.score) || (a.length - b.length));
    const kept = [];
    for (const h of raw) {
      const ov = kept.some(k => Math.min(k.end, h.end) - Math.max(k.start, h.start) > 15);
      if (!ov) {
        kept.push({
          type: 'attC',
          gene: 'attC',
          product: `Integron cassette recombination site attC (${h.length} bp; 1L:${h.motif1L} / 1R:${h.motif1R})`,
          cat: 'integron',
          family: 'Integron attC',
          src: 'MotifScan',
          start: h.start,
          end: h.end,
          strand: h.strand,
          pident: Number(((100 * h.paired) / 18).toFixed(1)),
          cov: 100.0,
          score: h.score,
        });
      }
    }
    return kept.sort((a, b) => a.start - b.start);
  }

  // Check for Terminal Inverted Repeats (12–38 bp) and flanking Target Site Duplications
  // (4–14 bp direct repeats) around detected IS/Tn intervals `[elStart, elEnd)` on a locus.
  function scanElementBoundaryRepeats(seqUpper, elements) {
    const motifs = [];
    const n = seqUpper.length;
    if (n < 60 || !elements?.length) return motifs;

    const seenSpan = new Set();

    // Also evaluate composite spans when 2 IS elements of the same gene/family sit on the same locus
    const intervals = [];
    for (const el of elements) {
      if (el.cat === 'is_tn' && el.cov >= 80 && el.end - el.start >= 400) {
        intervals.push({ start: el.start, end: el.end, label: el.gene || 'IS' });
      }
    }
    for (let i = 0; i < intervals.length; i++) {
      for (let j = i + 1; j < intervals.length; j++) {
        if (intervals[j].start > intervals[i].end && intervals[j].end - intervals[i].start <= 25000) {
          if (intervals[i].label === intervals[j].label) {
            intervals.push({
              start: intervals[i].start,
              end: intervals[j].end,
              label: `composite ${intervals[i].label}`,
              composite: true,
            });
          }
        }
      }
    }

    for (const iv of intervals) {
      const key = `${iv.start}:${iv.end}`;
      if (seenSpan.has(key)) continue;
      seenSpan.add(key);

      // Search ±18 bp around iv.start and iv.end for an inverted repeat (12..28 bp, >= 85% match)
      let bestIr = null;
      const lMin = Math.max(0, iv.start - 18), lMax = Math.min(n - 14, iv.start + 12);
      const rMin = Math.max(14, iv.end - 12), rMax = Math.min(n, iv.end + 18);

      for (let lPos = lMin; lPos <= lMax; lPos++) {
        for (let rEnd = rMin; rEnd <= rMax; rEnd++) {
          if (rEnd - lPos < 300) continue;
          for (const irLen of [28, 23, 18, 16, 14, 12]) {
            if (lPos + irLen >= rEnd - irLen) continue;
            let m = 0;
            for (let k = 0; k < irLen; k++) {
              if (isComplement(seqUpper[lPos + k], seqUpper[rEnd - 1 - k])) m++;
            }
            if (m >= Math.ceil(irLen * 0.85) && (irLen >= 14 || m === irLen)) {
              const sc = m * 2 - (irLen - m) * 3;
              if (!bestIr || sc > bestIr.sc) {
                bestIr = { lPos, rEnd, irLen, matches: m, sc };
              }
            }
          }
        }
      }

      const outerL = bestIr ? bestIr.lPos : iv.start;
      const outerR = bestIr ? bestIr.rEnd : iv.end;

      if (bestIr && !iv.composite) {
        motifs.push({
          type: 'TIR',
          gene: `${iv.label}_IRL/IRR`,
          product: `Terminal inverted repeats of ${iv.label} (${bestIr.matches}/${bestIr.irLen} bp paired)`,
          cat: 'is_tn',
          family: 'Inverted repeat',
          src: 'MotifScan',
          start: bestIr.lPos,
          end: bestIr.lPos + bestIr.irLen,
          mateStart: bestIr.rEnd - bestIr.irLen,
          mateEnd: bestIr.rEnd,
          strand: '+',
          pident: Number(((100 * bestIr.matches) / bestIr.irLen).toFixed(1)),
          cov: 100.0,
          score: bestIr.sc,
        });
      }

      // Check immediately outside [outerL, outerR) for exact direct repeat Target Site Duplication (5..12 bp)
      for (let tsdLen = 12; tsdLen >= 5; tsdLen--) {
        if (outerL < tsdLen || outerR + tsdLen > n) continue;
        const leftDr = seqUpper.slice(outerL - tsdLen, outerL);
        const rightDr = seqUpper.slice(outerR, outerR + tsdLen);
        if (leftDr === rightDr && !/^(A+|T+|C+|G+|(AT)+|(TA)+)$/.test(leftDr)) {
          motifs.push({
            type: 'TSD',
            gene: `TSD_${tsdLen}bp`,
            product: `${tsdLen}-bp target site duplication (${leftDr}) flanking ${iv.label}`,
            cat: 'is_tn',
            family: 'Target site duplication',
            src: 'MotifScan',
            start: outerL - tsdLen,
            end: outerL,
            mateStart: outerR,
            mateEnd: outerR + tsdLen,
            tsdSeq: leftDr,
            strand: '+',
            pident: 100.0,
            cov: 100.0,
            score: tsdLen * 4,
          });
          break;
        }
      }
    }

    return motifs;
  }

  function scanStructuralMotifs(seq, elements = []) {
    const upper = String(seq || '').toUpperCase();
    return [
      ...scanAttI1(upper),
      ...scanAttC(upper),
      ...scanElementBoundaryRepeats(upper, elements),
    ];
  }

  // Holistic evidence-based genomic context classifier for a gene's certified flanks.
  const CATEGORY_LABELS = {
    replicon: 'Plasmid replicon',
    conjugation: 'Conjugative transfer',
    plasmid_backbone: 'Plasmid maintenance',
    is_tn: 'IS / Transposon',
    integron: 'Integron',
    ice_scc: 'SCCmec / Integrative element',
    phage: 'Bacteriophage / Prophage',
    amr_stress: 'Co-selected AMR / Stress',
    trna_hotspot: 'tRNA / Integration hotspot',
    chromosomal_core: 'Chromosomal core marker',
    cellular: 'Cellular / Housekeeping ORF',
    other_mge: 'Mobile element protein',
    hypothetical: 'Unannotated ORF',
  };

  function classifyGeneContext(geneAnnotations, entry, pairs) {
    // Only count certified features (`certified === true`) toward classification claims!
    const certFeats = (geneAnnotations || []).filter(f => f.certified && !f.isFocalGene);
    const byCat = {};
    for (const f of certFeats) {
      if (!byCat[f.cat]) byCat[f.cat] = [];
      byCat[f.cat].push(f);
    }
    const uniqNames = (arr) => [...new Set((arr || []).map(x => x.gene).filter(Boolean))];

    const replicons = uniqNames(byCat.replicon);
    const conj = uniqNames(byCat.conjugation);
    const pBack = uniqNames(byCat.plasmid_backbone);
    const integron = uniqNames(byCat.integron);
    const iceScc = uniqNames(byCat.ice_scc);
    const isTn = uniqNames(byCat.is_tn);
    const phage = uniqNames(byCat.phage);
    const stress = uniqNames(byCat.amr_stress);
    const core = uniqNames(byCat.chromosomal_core);
    const cellular = uniqNames(byCat.cellular);
    const hotspots = uniqNames(byCat.trna_hotspot);

    const maxLeftCert = Math.max(0, ...(entry?.left?.paths || []).map(p => p.context_len || 0));
    const maxRightCert = Math.max(0, ...(entry?.right?.paths || []).map(p => p.context_len || 0));
    const totalBestCert = maxLeftCert + maxRightCert;

    // Check if IS elements bracket both left and right sides on a certified pair (composite transposon signature)
    let pairedIsBracket = null;
    if (pairs?.length) {
      for (const pr of pairs) {
        const lIs = certFeats.filter(f => f.side === 'left' && f.candId === pr.left_id && f.cat === 'is_tn' && f.type !== 'TIR' && f.type !== 'TSD');
        const rIs = certFeats.filter(f => f.side === 'right' && f.candId === pr.right_id && f.cat === 'is_tn' && f.type !== 'TIR' && f.type !== 'TSD');
        if (lIs.length && rIs.length) {
          pairedIsBracket = `${lIs[0].gene}–…–${rIs[0].gene}`;
          break;
        }
      }
    }

    // Check if walk halted at a shared repeat junction on either main path
    const repeatStop = ['left', 'right'].some(sd =>
      (entry?.[sd]?.paths || []).some(p => p.main && p.certain_stop === 'another_locus_on_the_path')
    );

    const evidence = [];
    let call = 'Unclassified';
    let badge = 'unclassified';
    let tone = 'muted'; // 'plasmid' | 'mge' | 'chromosomal' | 'phage' | 'muted'
    let confidence = 'low';

    const hasMgeAny = replicons.length + conj.length + pBack.length + integron.length + iceScc.length + isTn.length + phage.length > 0;

    // 1. SCCmec / Chromosomal cassette or ICE (e.g. mecA + ccrA/B + rlmH/IS431)
    if (iceScc.some(g => /^ccr[ABC]/i.test(g)) || (iceScc.length > 0 && (core.includes('rlmH') || hotspots.length > 0))) {
      const isScc = iceScc.some(g => /^ccr[ABC]/i.test(g)) || core.includes('rlmH');
      call = isScc ? 'SCCmec cassette (chromosomal island)' : 'Integrative mobile element (ICE / GI)';
      badge = isScc ? 'SCCmec' : 'ICE / GI';
      tone = 'mge';
      confidence = 'high';
      evidence.push(...iceScc.slice(0, 3));
      if (isTn.length) evidence.push(...isTn.slice(0, 2));
      if (core.includes('rlmH')) evidence.push('rlmH');
    }
    // 2. Typed Plasmid Replicon or Conjugative Plasmid Backbone
    else if (replicons.length > 0 || conj.length >= 2 || (conj.length === 1 && pBack.length >= 1)) {
      const sub = [];
      if (replicons.length) sub.push(replicons.slice(0, 2).join('/'));
      if (integron.length) sub.push('integron');
      else if (pairedIsBracket) sub.push(pairedIsBracket);
      else if (isTn.length) sub.push(isTn[0]);
      call = replicons.length
        ? `Plasmid (${replicons.slice(0, 2).join(', ')})`
        : 'Conjugative / Mobilizable plasmid';
      badge = replicons.length ? `plasmid (${replicons[0]})` : 'plasmid (conjugative)';
      tone = 'plasmid';
      confidence = replicons.length ? 'high' : 'moderate';
      evidence.push(...replicons.slice(0, 2), ...conj.slice(0, 2), ...pBack.slice(0, 2));
      if (integron.length) evidence.push(...integron.slice(0, 2));
      if (isTn.length) evidence.push(...isTn.slice(0, 2));
    }
    // 3. Plasmid maintenance backbone (ParA/B, RepA, Toxin-Antitoxin) without chromosomal core
    else if ((pBack.length >= 2 || (pBack.length === 1 && conj.length + isTn.length >= 1)) && core.length === 0) {
      call = 'Plasmid-associated context';
      badge = 'plasmid-associated';
      tone = 'plasmid';
      confidence = 'moderate';
      evidence.push(...pBack.slice(0, 3), ...conj.slice(0, 2), ...isTn.slice(0, 2));
    }
    // 4. Integron cassette context (intI1/2/3, attI1, attC, qacEdelta1+sul1)
    else if (integron.length > 0) {
      const hasInt1 = integron.some(g => /intI1|attI1/i.test(g));
      call = hasInt1 ? 'Class 1 integron cassette context' : 'Integron cassette context';
      badge = hasInt1 ? 'Class 1 integron' : 'integron';
      tone = 'mge';
      confidence = 'high';
      evidence.push(...integron.slice(0, 3));
      if (isTn.length) evidence.push(...isTn.slice(0, 2));
    }
    // 5. Composite Transposon or IS-flanked / Transposon context
    else if (pairedIsBracket || isTn.length > 0) {
      if (pairedIsBracket) {
        call = `IS-bracketed transposon (${pairedIsBracket})`;
        badge = `transposon (${isTn[0] || 'IS'})`;
        confidence = 'high';
      } else {
        const tn = isTn.find(g => /^Tn\d/i.test(g));
        call = tn ? `Transposon context (${tn})` : `IS-associated mobile context (${isTn.slice(0, 2).join(', ')})`;
        badge = tn ? tn : `${isTn[0]}-associated`;
        confidence = 'high';
      }
      tone = 'mge';
      evidence.push(...isTn.slice(0, 3));
      if (core.length > 0) {
        call += ' · chromosomally integrated';
        evidence.push(...core.slice(0, 2));
      }
    }
    // 6. Bacteriophage / Prophage context
    else if (phage.length >= 2) {
      call = core.length > 0 ? 'Chromosomal prophage context' : 'Bacteriophage / prophage context';
      badge = 'prophage';
      tone = 'phage';
      confidence = phage.length >= 3 ? 'high' : 'moderate';
      evidence.push(...phage.slice(0, 3));
    }
    // 7. Conserved Chromosomal Neighborhood (universal chromosomal core genes, zero MGEs)
    else if (!hasMgeAny && (core.length >= 1 || (cellular.length >= 3 && totalBestCert >= 1500))) {
      call = 'Chromosomal neighborhood';
      badge = 'chromosomal';
      tone = 'chromosomal';
      confidence = core.length >= 2 || (core.length >= 1 && totalBestCert >= 1500) ? 'high' : 'moderate';
      evidence.push(...core.slice(0, 3), ...cellular.slice(0, Math.max(0, 3 - core.length)));
    }
    // 8. Repeat-truncated short flank without internal MGE ORF inside certified cut
    else if (repeatStop && totalBestCert < 600) {
      call = 'Repeat-bounded junction (certified walk stops at multi-copy repeat)';
      badge = 'repeat junction';
      tone = 'muted';
      confidence = 'low';
    } else if (totalBestCert < 180) {
      call = 'Short certified flank (<180 bp)';
      badge = '';
      tone = 'muted';
      confidence = 'low';
    } else if (cellular.length > 0 || stress.length > 0) {
      call = 'Annotated flanking operon (location ambiguous without replicon or core marker)';
      badge = '';
      tone = 'muted';
      confidence = 'low';
      evidence.push(...stress.slice(0, 2), ...cellular.slice(0, 2));
    }

    return {
      call,
      badge,
      tone,
      confidence,
      evidence: [...new Set(evidence)].slice(0, 6),
      counts: {
        totalCertifiedFeatures: certFeats.length,
        replicon: replicons.length,
        conjugation: conj.length,
        plasmidBackbone: pBack.length,
        integron: integron.length,
        isTn: isTn.length,
        iceScc: iceScc.length,
        phage: phage.length,
        amrStress: stress.length,
        chromosomalCore: core.length,
        cellular: cellular.length,
      },
    };
  }

  const api = {
    CATEGORY_LABELS,
    revComp,
    scanAttI1,
    scanAttC,
    scanElementBoundaryRepeats,
    scanStructuralMotifs,
    classifyGeneContext,
  };

  root.FlankMotifs = api;
  if (typeof module === 'object' && module.exports) {
    module.exports = api;
  }
})(typeof globalThis !== 'undefined' ? globalThis : self);
