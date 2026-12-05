/*******************************************************************************
 * prodigal_wasm.c — Standalone WebAssembly entrypoints for Prodigal 2.6.3
 * metagenomic ORF prediction (-p meta).
 *
 * GPL-3.0 License (matching upstream Prodigal, Copyright (C) 2007-2016
 * University of Tennessee / UT-Battelle, Doug Hyatt).
 *******************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <zlib.h>
#include "sequence.h"
#include "metagenomic.h"
#include "node.h"
#include "dprog.h"
#include "gene.h"
#include "fptr.h"

#define PRODIGAL_VERSION "2.6.3"

static struct _metagenomic_bin *g_meta = NULL;
static struct _training *g_bins = NULL;
static int g_meta_loaded = 0;

void prodigal_free_meta(void) {
    free(g_meta);
    free(g_bins);
    g_meta = NULL;
    g_bins = NULL;
    g_meta_loaded = 0;
}

int prodigal_meta_loaded(void) {
    return g_meta_loaded;
}

/* Load ABI-independent lossless PMB1 metagenomic training table (plain or .gz) */
int prodigal_load_meta(const char *path) {
    prodigal_free_meta();
    g_meta = (struct _metagenomic_bin *)calloc(NUM_META, sizeof(struct _metagenomic_bin));
    g_bins = (struct _training *)calloc(NUM_META, sizeof(struct _training));
    if (!g_meta || !g_bins) {
        prodigal_free_meta();
        return -10;
    }
    gzFile fp = gzopen(path, "rb");
    if (!fp) {
        prodigal_free_meta();
        return -1;
    }

    char magic[4];
    uint32_t ver = 0, n_bins = 0;
    if (gzread(fp, magic, 4) != 4 || memcmp(magic, "PMB1", 4) != 0 ||
        gzread(fp, &ver, 4) != 4 || gzread(fp, &n_bins, 4) != 4 ||
        ver != 1 || n_bins != NUM_META) {
        gzclose(fp);
        return -2;
    }

    for (int b = 0; b < NUM_META; b++) {
        struct _training *t = &g_bins[b];
        memset(t, 0, sizeof(*t));
        g_meta[b].tinf = t;
        g_meta[b].index = b;
        g_meta[b].weight = 0.0;

        uint16_t desc_len = 0;
        if (gzread(fp, &desc_len, 2) != 2 || desc_len >= sizeof(g_meta[b].desc)) {
            gzclose(fp);
            prodigal_free_meta();
            return -3;
        }
        if (gzread(fp, g_meta[b].desc, desc_len) != desc_len) {
            gzclose(fp);
            prodigal_free_meta();
            return -4;
        }
        g_meta[b].desc[desc_len] = '\0';

        int32_t tt = 11, uses_sd = 1;
        uint8_t has_mot = 0;
        if (gzread(fp, &t->gc, 8) != 8 ||
            gzread(fp, &tt, 4) != 4 ||
            gzread(fp, &uses_sd, 4) != 4 ||
            gzread(fp, &has_mot, 1) != 1 ||
            gzread(fp, &t->st_wt, 8) != 8 ||
            gzread(fp, t->bias, 3 * 8) != 3 * 8 ||
            gzread(fp, t->type_wt, 3 * 8) != 3 * 8 ||
            gzread(fp, t->rbs_wt, 28 * 8) != 28 * 8 ||
            gzread(fp, t->ups_comp, 32 * 4 * 8) != 32 * 4 * 8 ||
            gzread(fp, &t->no_mot, 8) != 8 ||
            gzread(fp, t->gene_dc, 4096 * 8) != 4096 * 8) {
            gzclose(fp);
            prodigal_free_meta();
            return -5;
        }
        t->trans_table = (int)tt;
        t->uses_sd = (int)uses_sd;
        if (has_mot) {
            size_t mot_bytes = (size_t)4 * 4 * 4096 * 8;
            if (gzread(fp, t->mot_wt, (unsigned)mot_bytes) != (int)mot_bytes) {
                gzclose(fp);
                prodigal_free_meta();
                return -6;
            }
        }
    }

    gzclose(fp);
    g_meta_loaded = 1;
    return NUM_META;
}

/* Run Prodigal 2.6.3 metagenomic gene prediction (-p meta -f gff -q) */
int prodigal_meta_run(
    const char *fasta_in_path,
    const char *gff_out_path,
    const char *faa_out_path,
    int closed_ends
) {
    if (!g_meta_loaded) return -1;

    fptr input_ptr = INPUT_OPEN(fasta_in_path, "r");
    if (!input_ptr) return -2;

    FILE *gff_ptr = fopen(gff_out_path, "w");
    if (!gff_ptr) {
        INPUT_CLOSE(input_ptr);
        return -3;
    }
    FILE *faa_ptr = NULL;
    if (faa_out_path && faa_out_path[0] != '\0') {
        faa_ptr = fopen(faa_out_path, "w");
        if (!faa_ptr) {
            fclose(gff_ptr);
            INPUT_CLOSE(input_ptr);
            return -4;
        }
    }

    /* Size sequence buffers cleanly for contigs up to MAX_SEQ (32 Mbp; 8 MB bitmaps) */
    unsigned char *seq  = (unsigned char *)calloc(MAX_SEQ / 4, sizeof(unsigned char));
    unsigned char *rseq = (unsigned char *)calloc(MAX_SEQ / 4, sizeof(unsigned char));
    unsigned char *useq = (unsigned char *)calloc(MAX_SEQ / 8, sizeof(unsigned char));
    struct _node  *nodes = (struct _node *)calloc(STT_NOD, sizeof(struct _node));
    struct _gene  *genes = (struct _gene *)calloc(MAX_GENES, sizeof(struct _gene));
    mask *mlist = (mask *)calloc(MAX_MASKS, sizeof(mask));

    if (!seq || !rseq || !useq || !nodes || !genes || !mlist) {
        free(seq); free(rseq); free(useq); free(nodes); free(genes); free(mlist);
        if (faa_ptr) fclose(faa_ptr);
        fclose(gff_ptr);
        INPUT_CLOSE(input_ptr);
        return -5;
    }

    int slen = 0, nn = 0, ng = 0, ipath = 0, max_phase = 0;
    int closed = closed_ends ? 1 : 0;
    int do_mask = 1; /* mask runs of N >= 50 bp (-m default behavior when desired; wait: default Prodigal CLI has do_mask=0 unless -m! Keep 0 for exact CLI parity) */
    do_mask = 0;
    int nmask = 0, num_seq = 0, max_slen = 0;
    double gc = 0.0, low = 0.0, high = 0.0, max_score = -100.0;
    int total_genes = 0;

    char cur_header[MAX_LINE];
    char new_header[MAX_LINE];
    char short_header[MAX_LINE];
    sprintf(cur_header, "Prodigal_Seq_1");
    sprintf(new_header, "Prodigal_Seq_2");

    while ((slen = next_seq_multi(input_ptr, seq, useq, &num_seq, &gc,
                                  do_mask, mlist, &nmask, cur_header, new_header)) != -1) {
        if (slen <= 0) break;
        rcom_seq(seq, rseq, useq, slen);

        if (slen > max_slen && slen > STT_NOD * 8) {
            struct _node *nnodes = (struct _node *)realloc(nodes, (size_t)(slen / 8) * sizeof(struct _node));
            if (!nnodes) break;
            nodes = nnodes;
            max_slen = slen;
        }

        calc_short_header(cur_header, short_header, num_seq);

        low = 0.88495 * gc - 0.0102337;
        if (low > 0.65) low = 0.65;
        high = 0.86596 * gc + 0.1131991;
        if (high < 0.35) high = 0.35;

        max_score = -100.0;
        max_phase = 0;
        ng = 0;
        nn = 0;

        for (int i = 0; i < NUM_META; i++) {
            if (i == 0 || g_meta[i].tinf->trans_table != g_meta[i - 1].tinf->trans_table) {
                memset(nodes, 0, (size_t)nn * sizeof(struct _node));
                nn = add_nodes(seq, rseq, slen, nodes, closed, mlist, nmask, g_meta[i].tinf);
                if (nn > 1) qsort(nodes, (size_t)nn, sizeof(struct _node), &compare_nodes);
            }
            if (g_meta[i].tinf->gc < low || g_meta[i].tinf->gc > high) continue;
            if (nn == 0) continue;
            reset_node_scores(nodes, nn);
            score_nodes(seq, rseq, slen, nodes, nn, g_meta[i].tinf, closed, 1);
            record_overlapping_starts(nodes, nn, g_meta[i].tinf, 1);
            ipath = dprog(nodes, nn, g_meta[i].tinf, 1);
            if (ipath >= 0 && nodes[ipath].score > max_score) {
                max_phase = i;
                max_score = nodes[ipath].score;
                eliminate_bad_genes(nodes, ipath, g_meta[i].tinf);
                ng = add_genes(genes, nodes, ipath);
                tweak_final_starts(genes, ng, nodes, nn, g_meta[i].tinf);
                record_gene_data(genes, ng, nodes, g_meta[i].tinf, num_seq);
            }
        }

        memset(nodes, 0, (size_t)nn * sizeof(struct _node));
        nn = add_nodes(seq, rseq, slen, nodes, closed, mlist, nmask, g_meta[max_phase].tinf);
        if (nn > 1) qsort(nodes, (size_t)nn, sizeof(struct _node), &compare_nodes);
        if (nn > 0) {
            score_nodes(seq, rseq, slen, nodes, nn, g_meta[max_phase].tinf, closed, 1);
        }

        print_genes(gff_ptr, genes, ng, nodes, slen, 3 /* GFF3 */, num_seq, 1,
                    g_meta[max_phase].desc, g_meta[max_phase].tinf,
                    cur_header, short_header, PRODIGAL_VERSION);
        if (faa_ptr && ng > 0) {
            write_translations(faa_ptr, genes, ng, nodes, seq, rseq, useq, slen,
                               g_meta[max_phase].tinf, num_seq, short_header);
        }
        total_genes += ng;

        memset(seq, 0, (size_t)(slen / 4 + 1) * sizeof(unsigned char));
        memset(rseq, 0, (size_t)(slen / 4 + 1) * sizeof(unsigned char));
        memset(useq, 0, (size_t)(slen / 8 + 1) * sizeof(unsigned char));
        memset(nodes, 0, (size_t)nn * sizeof(struct _node));
        nn = 0; slen = 0; ipath = 0; nmask = 0;
        strcpy(cur_header, new_header);
        sprintf(new_header, "Prodigal_Seq_%d\n", num_seq + 1);
    }

    free(seq);
    free(rseq);
    free(useq);
    free(nodes);
    free(genes);
    free(mlist);
    if (faa_ptr) fclose(faa_ptr);
    fclose(gff_ptr);
    INPUT_CLOSE(input_ptr);
    return total_genes;
}
