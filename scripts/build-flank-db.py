#!/usr/bin/env python3
"""build-flank-db.py — Build openpathogen's compact 3-layer certified-flank
annotation database bundle under databases/flank_annot/:

  1. nt_mge.fa.gz       — Curated nucleotide MGEs, plasmid replicons, integron
                          markers, heavy-metal/biocide/AMR genes (PlasmidFinder
                          2.2.0, MGEdb/MobileElementFinder 1.1.1, NCBI
                          AMRFinderPlus) for Layer 1 minimap2 contig mapping.
  2. prot_annot.pdb.gz  — Binary PDB1 protein sequence database combining
                          curated ISfinder transposases, NCBI AMRFinderPlus
                          proteins, mobileOG-db beatrix-1.6 (all manually
                          curated entries + cluster representatives across all
                          5 MGE life-cycle categories), and curated Bacterial
                          UniProtKB/Swiss-Prot proteins (typed into universal
                          chromosomal core markers vs general cellular ORFs vs
                          MGE/phage proteins) for Layer 2 protsearch.
  3. catalog.json.gz    — Dictionary-encoded metadata table mapping every N* and
                          P* template ID to (gene, product, category, family,
                          source, accession).
  4. prodigal_meta.bin.gz — Pre-built lossless PMB1 50-bin Prodigal 2.6.3
                          metagenomic training models (verified present).
  5. manifest.json      — Deterministic release manifest with exact byte sizes.

All gzip outputs are written with mtime=0 for bit-reproducible SHA-256 hashes.
"""

import argparse
import collections
import csv
import gzip
import hashlib
import json
import os
import re
import struct
import sys

AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
AA_MAP = {ch: i for i, ch in enumerate(AA_ORDER)}

# Universal bacterial single-copy chromosomal core housekeeping genes (Bac120 / core set).
# Note: 'parE' requires length >= 400 aa / 'topoisomerase' check so plasmid ParE toxin (~100 aa) is excluded.
CHROMOSOMAL_CORE_GENES = {
    # Replication & repair
    "dnaA", "dnaG", "dnaN", "dnaX", "gyrA", "gyrB", "ligA", "mfd", "mutL", "mutS",
    "polA", "recA", "recF", "recG", "recN", "ruvA", "ruvB", "uvrA", "uvrB", "uvrC",
    "rlmH",
    # Transcription & RNA processing
    "rpoA", "rpoB", "rpoC", "rpoD", "nusA", "nusB", "nusG", "rho", "greA",
    "rnpA", "smpB", "trmD", "truB", "rsmA",
    # Translation & ribosomal subunits
    "infA", "infB", "infC", "fusA", "tsf", "lepA", "efp", "prfA", "prfB", "frr",
    "rpsA", "rpsB", "rpsC", "rpsD", "rpsE", "rpsF", "rpsG", "rpsH", "rpsI", "rpsJ",
    "rpsK", "rpsL", "rpsM", "rpsN", "rpsO", "rpsP", "rpsQ", "rpsR", "rpsS", "rpsT", "rpsU",
    "rplA", "rplB", "rplC", "rplD", "rplE", "rplF", "rplI", "rplJ", "rplK", "rplL",
    "rplM", "rplN", "rplO", "rplP", "rplQ", "rplR", "rplS", "rplT", "rplU", "rplV",
    "rplW", "rplX", "rplY",
    "rpmA", "rpmB", "rpmC", "rpmD", "rpmE", "rpmF", "rpmG", "rpmH", "rpmI", "rpmJ",
    # Aminoacyl-tRNA synthetases
    "alaS", "argS", "asnS", "aspS", "cysS", "glnS", "gltX", "glyQ", "glyS", "hisS",
    "ileS", "leuS", "lysS", "metG", "pheS", "pheT", "proS", "serS", "thrS", "trpS",
    "tyrS", "valS",
    # Cell division, secretion & peptidoglycan synthesis
    "ftsA", "ftsK", "ftsY", "ftsZ", "ffh", "secA", "secE", "secG", "secY", "yidC", "lepB",
    "murA", "murB", "murC", "murD", "murE", "murF", "murG", "mraY", "glmM", "glmS", "glmU",
    # Core central metabolism & ATP synthase / chaperones
    "eno", "pgk", "pyrG", "pyrH", "adk", "gmk", "cmk", "tmk",
    "atpA", "atpB", "atpD", "atpF", "atpG", "groL", "dnaK", "grpE", "tig",
}

MGE_PRODUCT_PATTERNS = [
    (re.compile(r"\b(?:integron\s+integrase|intI[123]\b)", re.I), "integron", "Integron integrase"),
    (re.compile(r"\bcassette\s+chromosome\s+recombinase|\bccr[ABC]\d*\b", re.I), "ice_scc", "SCCmec recombinase"),
    (re.compile(r"\b(?:relaxase|mobilization\s+protein|conjugal\s+transfer|type\s+IV\s+secretion|tra[A-Z]\b|trb[A-Z]\b|virB\d+\b|virD4\b|mob[ABCDE]\b|mbe[AC]\b|nik[AB]\b)", re.I), "conjugation", "Conjugative transfer"),
    (re.compile(r"\b(?:plasmid\s+partition|plasmid\s+replication|replication\s+initiation\s+protein|replication\s+protein\s+rep|\bpi\s+protein\b|\bpir\b|\btrfA\b|\bkor[AB]\b|\bsop[AB]\b|\bstb[AB]\b|\bfinO\b|\bpsiB\b|\bardA\b|toxin-antitoxin|antitoxin\s+|addiction\s+module)", re.I), "plasmid_backbone", "Plasmid maintenance"),
    (re.compile(r"\b(?:transposase|insertion\s+element|insertion\s+sequence|tnp[AR]\b|resolvase)", re.I), "is_tn", "Transposase / IS"),
    (re.compile(r"\b(?:bacteriophage|prophage|phage\s+(?:tail|capsid|portal|head|terminase|baseplate|holin|lysin|integrase))", re.I), "phage", "Bacteriophage"),
]


def write_gz_deterministic(path, raw_bytes):
    with gzip.GzipFile(path, "wb", compresslevel=9, mtime=0) as f:
        f.write(raw_bytes)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def iter_fasta(path):
    hdr = None
    seq = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(seq)
                hdr = line[1:].strip()
                seq = []
            else:
                seq.append(line)
    if hdr is not None:
        yield hdr, "".join(seq)


def kmer_set(seq, k=5):
    return {seq[i:i + k] for i in range(0, max(0, len(seq) - k + 1), 2)}


def is_redundant_aa(seq, kept_sets, thr=0.72):
    if len(seq) < 25 or not kept_sets:
        return False
    ks = kmer_set(seq, 5)
    if not ks:
        return False
    for prev_len, prev_ks in kept_sets:
        if min(len(seq), prev_len) < 0.82 * max(len(seq), prev_len):
            continue
        inter = len(ks & prev_ks)
        if inter / max(1, min(len(ks), len(prev_ks))) >= thr:
            return True
    return False


def is_redundant_nt(seq, kept_sets, thr=0.90):
    if len(seq) < 60 or not kept_sets:
        return False
    ks = {seq[i:i + 13] for i in range(0, max(0, len(seq) - 12), 4)}
    if not ks:
        return False
    for prev_len, prev_ks in kept_sets:
        if min(len(seq), prev_len) < 0.90 * max(len(seq), prev_len):
            continue
        inter = len(ks & prev_ks)
        if inter / max(1, min(len(ks), len(prev_ks))) >= thr:
            return True
    return False


def encode_pdb1(prot_records):
    """Encode list of (id_str, aa_seq_str) into little-endian PDB1 binary format."""
    n_seqs = len(prot_records)
    seq_offsets = [0]
    id_offsets = [0]
    aa_chunks = bytearray()
    id_chunks = bytearray()

    for pid, seq in prot_records:
        encoded = bytes(AA_MAP.get(ch, 20) for ch in seq)
        aa_chunks.extend(encoded)
        seq_offsets.append(len(aa_chunks))

        ib = pid.encode("ascii", "replace") + b"\x00"
        id_chunks.extend(ib)
        id_offsets.append(len(id_chunks))

    total_aa = len(aa_chunks)
    id_bytes = len(id_chunks)

    out = bytearray()
    out.extend(b"PDB1")
    out.extend(struct.pack("<IIII", 1, n_seqs, total_aa, id_bytes))
    out.extend(struct.pack(f"<{n_seqs + 1}I", *seq_offsets))
    out.extend(struct.pack(f"<{n_seqs + 1}I", *id_offsets))
    out.extend(aa_chunks)
    out.extend(id_chunks)
    return bytes(out), total_aa


def load_amrfinder_catalog(cat_path):
    by_prot = {}
    by_nt = {}
    with open(cat_path, "r", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            cols = line.rstrip("\n").split("\t")
            d = dict(zip(hdr, cols))
            sym = (d.get("allele") or d.get("gene_family") or "").strip()
            fam = (d.get("gene_family") or sym).strip()
            prod = (d.get("product_name") or "").strip()
            typ = (d.get("type") or "").strip()
            sub = (d.get("subtype") or "").strip()
            cls = (d.get("subclass") or d.get("class") or sub or typ).strip()
            info = {
                "gene": sym,
                "family_gene": fam,
                "product": prod,
                "type": typ,
                "subtype": sub,
                "subclass": cls,
            }
            for k in ("refseq_protein_accession", "genbank_protein_accession"):
                acc = (d.get(k) or "").strip()
                if acc:
                    by_prot[acc] = info
            for k in ("refseq_nucleotide_accession", "genbank_nucleotide_accession"):
                acc = (d.get(k) or "").strip()
                if acc:
                    by_nt[acc] = info
    return by_prot, by_nt


def classify_mobileog(name, annot, major, minor):
    txt = f"{name} {annot} {minor}".lower()
    if re.search(r"\bccr[abc]\d*\b|cassette chromosome recombinase", txt):
        return "ice_scc", "SCCmec recombinase"
    if re.search(r"\binti[123]?\b|integron integrase", txt):
        return "integron", "Integron"
    if major == "transfer" or re.search(r"relaxase|conjugat|mobiliz|\bmob_[a-z]|\btra[a-z]\b|\btrb[a-z]\b|\bvirb\d|\bvird4", txt):
        return "conjugation", minor or "Conjugative transfer"
    if major == "phage":
        return "phage", minor or "Bacteriophage"
    if major == "replication/recombination/repair":
        if re.search(r"plasmid|rep[abc]\b|trfa|\bpar[ab]\b|\bsop[ab]\b|\bstb[ab]\b|replicon|partition", txt):
            return "plasmid_backbone", minor or "Plasmid replication/partition"
        return "other_mge", minor or "MGE replication/recombination"
    if major == "stability/transfer/defense":
        if re.search(r"toxin|addiction|ccd[ab]|pem[ik]|rel[be]|vag[cd]|hok|sok|psib|arda|fino|plasmid", txt):
            return "plasmid_backbone", minor or "Plasmid stability/maintenance"
        return "other_mge", minor or "MGE stability/defense"
    if major == "integration/excision":
        if re.search(r"excisionase|\bxis\b|integrative conjugative", txt):
            return "ice_scc", minor or "ICE integration/excision"
        return "is_tn", minor or "Integration/excision"
    return "other_mge", minor or major or "Mobile element"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", required=True, help="Directory with plasmidfinder_db, mgedb_unpacked, AMR*, prokka_db, mobileog_curated.tsv.gz")
    ap.add_argument("--out", default="databases/flank_annot", help="Output directory")
    args = ap.parse_args()

    src = args.sources
    out_dir = args.out
    os.makedirs(out_dir, exist_ok=True)

    amr_by_prot, amr_by_nt = load_amrfinder_catalog(os.path.join(src, "ReferenceGeneCatalog.txt"))
    amr_ver = open(os.path.join(src, "version.txt")).read().strip()
    pf_ver = open(os.path.join(src, "plasmidfinder_db", "VERSION")).read().strip()

    # ── 1. Build Nucleotide MGE + Replicon + Integron + Stress/AMR FASTA ──
    nt_seqs = []     # [(nid, seq)]
    nt_meta = {}     # nid -> (gene, product, cat, family, src_db, acc)
    seen_nt_exact = set()

    def add_nt(gene, product, cat, family, src_db, acc, seq):
        s = re.sub(r"[^ACGTNacgtn]", "", seq).upper()
        if len(s) < 55 or s in seen_nt_exact:
            return False
        seen_nt_exact.add(s)
        nid = f"N{len(nt_seqs)}"
        nt_seqs.append((nid, s))
        nt_meta[nid] = (gene[:60], product[:180], cat, family[:60], src_db, acc[:50])
        return True

    # 1A. PlasmidFinder replicons
    pf_dir = os.path.join(src, "plasmidfinder_db")
    pf_cnt = 0
    for fn in sorted(os.listdir(pf_dir)):
        if not fn.endswith(".fsa"):
            continue
        group_lbl = fn[:-4]
        for hdr, seq in iter_fasta(os.path.join(pf_dir, fn)):
            # Header e.g. IncX3_1__JN247852 or ColRNAI_1__DQ298019
            tok = hdr.split()[0]
            parts = tok.split("_")
            rep_name = parts[0]
            acc = parts[-1] if len(parts) >= 2 else tok
            prod = f"Plasmid replicon {rep_name} ({group_lbl})"
            if add_nt(rep_name, prod, "replicon", rep_name, f"PlasmidFinder {pf_ver}", acc, seq):
                pf_cnt += 1

    # 1B. MGEdb (IS, Tn, cn, MITE, IME, CIME <= 30 kb, deduplicated per element name at 99% k-mer sim)
    mge_recs = json.load(open(os.path.join(src, "mgedb_unpacked", "mgedb", "data", "mge_records.json")))
    mge_kept_by_name = collections.defaultdict(list)
    mge_cnt = 0
    MGE_TYPE_LABELS = {
        "is": ("is_tn", "Insertion sequence"),
        "tn": ("is_tn", "Unit transposon"),
        "cn": ("is_tn", "Composite transposon"),
        "mite": ("is_tn", "MITE"),
        "mic": ("is_tn", "Mobile insertion cassette"),
        "ime": ("ice_scc", "Integrative mobilizable element"),
        "cime": ("ice_scc", "Cis-mobilizable element"),
    }
    mge_fna = os.path.join(src, "mgedb_unpacked", "mgedb", "data", "sequences.d", "mge_records.fna")
    for hdr, seq in iter_fasta(mge_fna):
        parts = hdr.split("|")
        mname = parts[0]
        acc = parts[2] if len(parts) > 2 else parts[-1]
        rec = mge_recs.get(mname, {})
        mtype = (rec.get("type") or "").lower()
        if mtype not in MGE_TYPE_LABELS:
            continue
        if len(seq) > 30000:
            continue
        s_up = seq.upper()
        if is_redundant_nt(s_up, mge_kept_by_name[mname], thr=0.92):
            continue
        cat, type_lbl = MGE_TYPE_LABELS[mtype]
        fam = rec.get("family") or type_lbl
        if fam == "None":
            fam = type_lbl
        syns = rec.get("synonyms") or []
        syn_txt = f" (syn: {', '.join(syns[:2])})" if syns else ""
        prod = f"{type_lbl} {mname} [{fam}]{syn_txt}"
        if add_nt(mname, prod, cat, fam, "MGEdb 1.1.1", acc, s_up):
            ks = {s_up[i:i + 13] for i in range(0, max(0, len(s_up) - 12), 4)}
            mge_kept_by_name[mname].append((len(s_up), ks))
            mge_cnt += 1

    # 1C. NCBI AMRFinderPlus nucleotide CDS: ALL STRESS (biocide/metal/heat/acid) + 1 rep per AMR/VIRULENCE family
    amr_nt_seen_fam = collections.defaultdict(list)
    amr_nt_cnt = 0
    for hdr, seq in iter_fasta(os.path.join(src, "AMR_CDS.fa")):
        # Header format in AMR_CDS.fa: >prot_acc|nt_acc|...|allele|gene_family|product...
        toks = hdr.split()[0].split("|")
        # Try matching accession or fallback fields
        info = None
        acc_used = ""
        for t in toks[:4]:
            if t in amr_by_prot:
                info = amr_by_prot[t]
                acc_used = t
                break
            if t in amr_by_nt:
                info = amr_by_nt[t]
                acc_used = t
                break
        if not info:
            gene = toks[5] if len(toks) > 5 else toks[-1]
            fam = toks[6] if len(toks) > 6 else gene
            prod = " ".join(hdr.split()[1:]) or gene
            typ = "AMR"
            sub = "AMR"
            subclass = "AMR"
            acc_used = toks[1] if len(toks) > 1 else toks[0]
        else:
            gene = info["gene"]
            fam = info["family_gene"]
            prod = info["product"]
            typ = info["type"]
            sub = info["subtype"]
            subclass = info["subclass"]

        s_up = seq.upper()
        is_stress = (typ == "STRESS")
        thr = 0.94 if is_stress else 0.80
        if is_redundant_nt(s_up, amr_nt_seen_fam[fam], thr=thr):
            continue
        cat = "integron" if re.match(r"^(?:qacE|intI)", gene, re.I) else "amr_stress"
        fam_lbl = f"{sub}:{subclass}" if subclass and subclass != sub else (subclass or typ)
        if add_nt(gene, prod, cat, fam_lbl, f"AMRFinderPlus {amr_ver}", acc_used, s_up):
            ks = {s_up[i:i + 13] for i in range(0, max(0, len(s_up) - 12), 4)}
            amr_nt_seen_fam[fam].append((len(s_up), ks))
            amr_nt_cnt += 1

    print(f"Nucleotide DB: {len(nt_seqs)} templates (PlasmidFinder={pf_cnt}, MGEdb={mge_cnt}, AMRFinderPlus={amr_nt_cnt})")

    # ── 2. Build Curated Protein Database (PDB1) ──
    prot_seqs = []   # [(pid, seq)]
    prot_meta = {}   # pid -> (gene, product, cat, family, src_db, acc)
    seen_aa_exact = set()

    def add_prot(gene, product, cat, family, src_db, acc, seq):
        s = re.sub(r"[^A-Za-z]", "", seq).upper()
        if len(s) < 30 or s in seen_aa_exact:
            return False
        seen_aa_exact.add(s)
        pid = f"P{len(prot_seqs)}"
        prot_seqs.append((pid, s))
        prot_meta[pid] = (gene[:60], product[:180], cat, family[:60], src_db, acc[:50])
        return True

    # 2A. Priority 1: Prokka curated ISfinder transposases (Bacteria/IS)
    is_prot_kept = collections.defaultdict(list)
    is_prot_cnt = 0
    for hdr, seq in iter_fasta(os.path.join(src, "prokka_db", "db", "kingdom", "Bacteria", "IS")):
        # >IS1000A ~~~~~~IS110 family transposase IS1000A~~~
        sp = hdr.split(" ", 1)
        acc = sp[0].strip()
        rest = sp[1] if len(sp) > 1 else ""
        fields = rest.split("~~~")
        gene = (fields[1].strip() if len(fields) > 1 and fields[1].strip() else acc)
        prod = (fields[2].strip() if len(fields) > 2 and fields[2].strip() else f"Transposase {gene}")
        m_fam = re.match(r"^(IS\S+|Tn\S+)\s+family", prod)
        fam = m_fam.group(1) if m_fam else "ISfinder"
        s_up = seq.upper().rstrip("*")
        if is_redundant_aa(s_up, is_prot_kept[gene], thr=0.88):
            continue
        if add_prot(gene, prod, "is_tn", fam, "ISfinder", acc, s_up):
            is_prot_kept[gene].append((len(s_up), kmer_set(s_up)))
            is_prot_cnt += 1

    # 2B. Priority 2: NCBI AMRFinderPlus AMRProt (AMR + METAL + BIOCIDE + STRESS + VIRULENCE)
    amr_prot_kept = collections.defaultdict(list)
    amr_prot_cnt = 0
    for hdr, seq in iter_fasta(os.path.join(src, "AMRProt.fa")):
        toks = hdr.split()[0].split("|")
        info = None
        acc_used = ""
        for t in toks[:4]:
            if t in amr_by_prot:
                info = amr_by_prot[t]
                acc_used = t
                break
        if info:
            gene = info["gene"]
            fam = info["family_gene"]
            prod = info["product"]
            typ = info["type"]
            sub = info["subtype"]
            subclass = info["subclass"]
        else:
            acc_used = toks[1] if len(toks) > 1 else toks[0]
            gene = toks[4] if len(toks) > 4 else acc_used
            fam = toks[5] if len(toks) > 5 else gene
            prod = " ".join(hdr.split()[1:]) or gene
            typ = "AMR"
            sub = "AMR"
            subclass = "AMR"

        s_up = seq.upper().rstrip("*")
        if is_redundant_aa(s_up, amr_prot_kept[fam], thr=0.82):
            continue
        cat = "integron" if re.match(r"^(?:qacE|intI)", gene, re.I) else "amr_stress"
        fam_lbl = f"{sub}:{subclass}" if subclass and subclass != sub else (subclass or typ)
        if add_prot(gene, prod, cat, fam_lbl, f"AMRFinderPlus {amr_ver}", acc_used, s_up):
            amr_prot_kept[fam].append((len(s_up), kmer_set(s_up)))
            amr_prot_cnt += 1

    # 2C. Priority 3: mobileOG-db beatrix-1.6 curated proteins
    mog_path = os.path.join(src, "mobileog_curated.tsv.gz")
    mog_kept = collections.defaultdict(list)
    mog_cnt = 0
    if os.path.exists(mog_path):
        with gzip.open(mog_path, "rt", encoding="utf-8") as f:
            rdr = csv.DictReader(f, delimiter="\t")
            for row in rdr:
                s_up = (row.get("seq") or "").strip().upper().rstrip("*")
                if len(s_up) < 35:
                    continue
                ev = row.get("evidence") or ""
                major = row.get("major_cat") or ""
                minor = row.get("minor_cat") or ""
                raw_name = (row.get("name") or "").strip()
                annot = (row.get("annotation") or "").strip()
                eid = (row.get("entry_id") or "").strip()

                cat, fam_lbl = classify_mobileog(raw_name, annot, major, minor)
                # Clean gene symbol (strip trailing _1, _2 numeric suffixes from mobileOG names like cII_1 -> cII)
                gene = re.sub(r"_\d+$", "", raw_name) if raw_name else ""
                if not gene or len(gene) > 28 or gene.startswith("mobileOG"):
                    gene = cat.split("_")[0]
                prod = annot if annot else f"Mobile element {fam_lbl} protein ({gene})"

                bucket_key = f"{cat}:{gene.lower()}"
                thr = 0.68 if ev == "Manual" else 0.55
                if is_redundant_aa(s_up, mog_kept[bucket_key], thr=thr):
                    continue
                max_mog_bucket = 12 if ev == "Manual" else 4
                if len(mog_kept[bucket_key]) >= max_mog_bucket:
                    continue
                if add_prot(gene, prod, cat, fam_lbl, "mobileOG-db 1.6", eid, s_up):
                    mog_kept[bucket_key].append((len(s_up), kmer_set(s_up)))
                    mog_cnt += 1

    # 2D. Priority 4: Curated Bacterial UniProtKB/Swiss-Prot (Prokka Bacteria/sprot)
    # Deduplicated at ~88% identity per gene family to preserve wide phylum diversity
    # across Gram-, Gram+, Actinobacteria, Bacteroidota, Campylobacterota, Spirochaetota.
    sprot_kept = collections.defaultdict(list)
    sprot_core_cnt = 0
    sprot_cell_cnt = 0
    sprot_mge_cnt = 0
    for hdr, seq in iter_fasta(os.path.join(src, "prokka_db", "db", "kingdom", "Bacteria", "sprot")):
        sp = hdr.split(" ", 1)
        acc = sp[0].strip()
        rest = sp[1] if len(sp) > 1 else ""
        fields = rest.split("~~~")
        ec = fields[0].strip() if len(fields) > 0 else ""
        gene = fields[1].strip() if len(fields) > 1 else ""
        prod = fields[2].strip() if len(fields) > 2 else ""
        cog = fields[3].strip() if len(fields) > 3 else ""
        if not prod:
            prod = gene or acc

        s_up = seq.upper().rstrip("*")
        if len(s_up) < 35:
            continue

        # Check if Swiss-Prot entry is actually an MGE/phage/plasmid protein
        cat = None
        fam = cog or (f"EC:{ec}" if ec else "Swiss-Prot")
        for rx, mcat, mfam in MGE_PRODUCT_PATTERNS:
            if rx.search(prod) or (gene and rx.search(gene)):
                cat = mcat
                fam = mfam
                break

        if cat is None:
            # Check universal single-copy chromosomal core gene set
            g_clean = re.sub(r"_\d+$", "", gene)
            if g_clean in CHROMOSOMAL_CORE_GENES:
                cat = "chromosomal_core"
                fam = "Chromosomal core"
            elif g_clean in ("parC", "parE") and len(s_up) >= 450 and "topoisomerase" in prod.lower():
                cat = "chromosomal_core"
                fam = "Chromosomal core"
            else:
                cat = "cellular"

        bucket = gene.lower() if gene else prod[:24].lower()
        # Keep higher diversity for chromosomal_core markers (thr=0.75), leaner for general cellular (thr=0.58)
        thr = 0.75 if cat == "chromosomal_core" else 0.58
        max_per_bucket = 16 if cat == "chromosomal_core" else 5
        if len(sprot_kept[bucket]) >= max_per_bucket:
            continue
        if is_redundant_aa(s_up, sprot_kept[bucket], thr=thr):
            continue

        disp_gene = gene if gene else (cog if cog else acc)
        if add_prot(disp_gene, prod, cat, fam, "UniProtKB/Swiss-Prot", acc, s_up):
            sprot_kept[bucket].append((len(s_up), kmer_set(s_up)))
            if cat == "chromosomal_core":
                sprot_core_cnt += 1
            elif cat == "cellular":
                sprot_cell_cnt += 1
            else:
                sprot_mge_cnt += 1

    print(
        f"Protein DB: {len(prot_seqs)} sequences "
        f"(ISfinder={is_prot_cnt}, AMRFinder={amr_prot_cnt}, mobileOG={mog_cnt}, "
        f"SwissProt_core={sprot_core_cnt}, SwissProt_cellular={sprot_cell_cnt}, SwissProt_mge={sprot_mge_cnt})"
    )

    # ── 3. Write nt_mge.fa.gz ──
    nt_fasta_lines = []
    for nid, s in nt_seqs:
        nt_fasta_lines.append(f">{nid}\n{s}\n")
    nt_fa_gz_path = os.path.join(out_dir, "nt_mge.fa.gz")
    write_gz_deterministic(nt_fa_gz_path, "".join(nt_fasta_lines).encode("ascii"))

    # ── 4. Write prot_annot.pdb.gz ──
    pdb_bytes, total_aa = encode_pdb1(prot_seqs)
    prot_pdb_gz_path = os.path.join(out_dir, "prot_annot.pdb.gz")
    write_gz_deterministic(prot_pdb_gz_path, pdb_bytes)

    # ── 5. Write dictionary-encoded catalog.json.gz ──
    cats_list = sorted({v[2] for v in nt_meta.values()} | {v[2] for v in prot_meta.values()})
    srcs_list = sorted({v[4] for v in nt_meta.values()} | {v[4] for v in prot_meta.values()})
    fams_list = sorted({v[3] for v in nt_meta.values()} | {v[3] for v in prot_meta.values()})
    cat_idx = {c: i for i, c in enumerate(cats_list)}
    src_idx = {s: i for i, s in enumerate(srcs_list)}
    fam_idx = {f: i for i, f in enumerate(fams_list)}

    catalog_obj = {
        "version": 1,
        "cats": cats_list,
        "srcs": srcs_list,
        "fams": fams_list,
        "nt": {
            nid: [g, p, cat_idx[c], fam_idx[fm], src_idx[sr], ac]
            for nid, (g, p, c, fm, sr, ac) in nt_meta.items()
        },
        "prot": {
            pid: [g, p, cat_idx[c], fam_idx[fm], src_idx[sr], ac]
            for pid, (g, p, c, fm, sr, ac) in prot_meta.items()
        },
    }
    cat_json_bytes = json.dumps(catalog_obj, separators=(",", ":"), sort_keys=True).encode("utf-8")
    cat_gz_path = os.path.join(out_dir, "catalog.json.gz")
    write_gz_deterministic(cat_gz_path, cat_json_bytes)

    # ── 6. Verify prodigal_meta.bin.gz & write manifest.json ──
    pmb_gz_path = os.path.join(out_dir, "prodigal_meta.bin.gz")
    if not os.path.exists(pmb_gz_path):
        raise RuntimeError(f"Missing {pmb_gz_path} — build PMB1 training models first.")

    files_manifest = {}
    total_compressed = 0
    for fn in ["prodigal_meta.bin.gz", "nt_mge.fa.gz", "prot_annot.pdb.gz", "catalog.json.gz"]:
        fp = os.path.join(out_dir, fn)
        sz = os.path.getsize(fp)
        total_compressed += sz
        files_manifest[fn] = {
            "bytes": sz,
            "sha256": sha256_file(fp),
        }

    manifest = {
        "version": "1.0.0",
        "sources": {
            "plasmidfinder": pf_ver,
            "mgedb": "1.1.1",
            "amrfinderplus": amr_ver,
            "mobileog_db": "beatrix-1.6",
            "uniprot_sprot_bacteria": "Prokka-curated",
            "prodigal": "2.6.3",
        },
        "counts": {
            "nt_templates": len(nt_seqs),
            "prot_sequences": len(prot_seqs),
            "prot_total_aa": total_aa,
        },
        "total_bytes": total_compressed,
        "files": files_manifest,
    }
    manifest_path = os.path.join(out_dir, "manifest.json")
    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
        f.write("\n")

    print(f"Total compressed bundle size: {total_compressed / 1048576:.2f} MiB across 4 data files:")
    for fn, info in files_manifest.items():
        print(f"  {fn:24s}: {info['bytes'] / 1048576:6.2f} MiB  ({info['sha256'][:16]}...)")


if __name__ == "__main__":
    main()
