/* annotator_wrapper.c — Unified WebAssembly wrapper for:
 *   1. minimap2 v2.28 (MIT, Heng Li) — exact base-level nucleotide MGE,
 *      plasmid replicon, integron, biocide/metal, and tRNA contig alignment.
 *   2. protsearch (MIT, openpathogen) — dual-spaced-seed reduced-alphabet +
 *      affine-gap BLOSUM62 Smith-Waterman protein homology search.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>
#include "minimap.h"
#include "kseq.h"
#include "protsearch.h"

KSEQ_INIT(gzFile, gzread)

static mm_idxopt_t g_iopt;
static mm_mapopt_t g_mopt;
static mm_idx_t   *g_mi = NULL;

static char *xmemdup_str(const char *s, size_t len) {
    char *p = (char *)malloc(len + 1);
    if (p) {
        memcpy(p, s, len);
        p[len] = '\0';
    }
    return p;
}

void annot_mm2_free_db(void) {
    if (g_mi) {
        mm_idx_destroy(g_mi);
        g_mi = NULL;
    }
}

int annot_mm2_db_loaded(void) {
    return g_mi != NULL ? 1 : 0;
}

int annot_mm2_load_db(const char *ref_fa_path, int k, int w) {
    annot_mm2_free_db();
    mm_verbose = 1; /* errors only */
    mm_set_opt(0, &g_iopt, &g_mopt);
    mm_set_opt("asm20", &g_iopt, &g_mopt);
    g_iopt.k = (short)(k > 0 ? k : 15);
    g_iopt.w = (short)(w > 0 ? w : 7);
    g_iopt.batch_size = 0x7fffffffULL; /* single-part index */

    g_mopt.flag |= MM_F_CIGAR;
    g_mopt.best_n = 10;
    g_mopt.pri_ratio = 0.25f;   /* retain nested IS elements while avoiding 50x redundant Tncargo alignments */
    g_mopt.mask_level = 0.50f;
    g_mopt.min_cnt = 2;
    g_mopt.min_chain_score = 28;
    g_mopt.min_dp_max = 40;     /* catches short ColRNAI / oriT / tRNA / partial IS ends */

    /* Read FASTA / FASTA.GZ via kseq + build index via single-threaded mm_idx_str
     * (mm_idx_reader_read uses kt_pipeline which spawns pthreads even for n_threads=1). */
    gzFile fp = gzopen(ref_fa_path, "r");
    if (!fp) return -1;
    kseq_t *ks = kseq_init(fp);
    int cap = 1024, n = 0;
    char **seqs = (char **)malloc((size_t)cap * sizeof(char *));
    char **names = (char **)malloc((size_t)cap * sizeof(char *));
    if (!seqs || !names) {
        free(seqs); free(names);
        kseq_destroy(ks); gzclose(fp);
        return -2;
    }
    while (kseq_read(ks) >= 0) {
        if (ks->seq.l == 0) continue;
        if (n >= cap) {
            cap *= 2;
            char **ns = (char **)realloc(seqs, (size_t)cap * sizeof(char *));
            char **nn = (char **)realloc(names, (size_t)cap * sizeof(char *));
            if (!ns || !nn) break;
            seqs = ns; names = nn;
        }
        seqs[n] = xmemdup_str(ks->seq.s, ks->seq.l);
        names[n] = xmemdup_str(ks->name.s, ks->name.l);
        n++;
    }
    kseq_destroy(ks);
    gzclose(fp);

    if (n > 0) {
        g_mi = mm_idx_str(g_iopt.w, g_iopt.k, 0, 14, n, (const char **)seqs, (const char **)names);
    }
    for (int i = 0; i < n; i++) {
        free(seqs[i]);
        free(names[i]);
    }
    free(seqs);
    free(names);
    if (!g_mi) return -3;

    mm_mapopt_update(&g_mopt, g_mi);
    /* Prevent multi-allele pan-MGE families (e.g. IS26, IncFII, Tn3) from losing minimizers */
    if (g_mopt.mid_occ < 600)  g_mopt.mid_occ = 600;
    if (g_mopt.max_occ < 2500) g_mopt.max_occ = 2500;
    return (int)g_mi->n_seq;
}

int annot_mm2_map(
    const char *query_fa_path,
    const char *paf_out_path,
    double min_pident,
    int min_aln_bp
) {
    if (!g_mi) return -1;
    gzFile fq = gzopen(query_fa_path, "r");
    if (!fq) return -2;
    FILE *fout = fopen(paf_out_path, "w");
    if (!fout) {
        gzclose(fq);
        return -3;
    }

    kseq_t *ks = kseq_init(fq);
    mm_tbuf_t *tbuf = mm_tbuf_init();
    int total_written = 0;

    while (kseq_read(ks) >= 0) {
        int n_reg = 0;
        mm_reg1_t *reg = mm_map(g_mi, (int)ks->seq.l, ks->seq.s, &n_reg, tbuf, &g_mopt, ks->name.s);
        for (int j = 0; j < n_reg; j++) {
            mm_reg1_t *r = &reg[j];
            if (r->p && r->blen >= min_aln_bp) {
                double pident = 100.0 * (double)r->mlen / (double)r->blen;
                if (pident >= min_pident) {
                    uint32_t tlen = g_mi->seq[r->rid].len;
                    const char *tname = g_mi->seq[r->rid].name;
                    char tp = (r->id == r->parent) ? 'P' : 'S';
                    int dp_score = r->p->dp_max;
                    fprintf(fout, "%s\t%d\t%d\t%d\t%c\t%s\t%u\t%d\t%d\t%d\t%d\t%d\t%.2f\t%c\t%d\t",
                            ks->name.s, (int)ks->seq.l, r->qs, r->qe, "+-"[r->rev],
                            tname, tlen, r->rs, r->re, r->mlen, r->blen, r->mapq,
                            pident, tp, dp_score);
                    for (uint32_t ci = 0; ci < r->p->n_cigar; ci++) {
                        fprintf(fout, "%u%c", r->p->cigar[ci] >> 4, MM_CIGAR_STR[r->p->cigar[ci] & 0xf]);
                    }
                    fputc('\n', fout);
                    total_written++;
                }
            }
            free(r->p);
        }
        free(reg);
    }

    mm_tbuf_destroy(tbuf);
    kseq_destroy(ks);
    gzclose(fq);
    fclose(fout);
    return total_written;
}

const char *annot_get_version(void) {
    return MM_VERSION "+protsearch-1.0";
}
