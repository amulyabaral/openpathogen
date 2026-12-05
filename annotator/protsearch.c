/* protsearch.c — Fast reduced-alphabet dual-spaced-seed + affine-gap BLOSUM62
 * Smith-Waterman protein homology search engine for client-side WebAssembly.
 *
 * Binary database format ("PDB1", little-endian):
 *   char     magic[4]          = "PDB1"
 *   uint32_t version           = 1
 *   uint32_t n_seqs
 *   uint32_t total_aa
 *   uint32_t id_blob_bytes
 *   uint32_t seq_offsets[n_seqs + 1]   // byte offsets into aa_seqs (0..20 encoded)
 *   uint32_t id_offsets[n_seqs + 1]    // byte offsets into id_blob (null-terminated strings)
 *   uint8_t  aa_seqs[total_aa]         // 0..19 canonical AA, 20 = X/ambiguous
 *   char     id_blob[id_blob_bytes]
 *
 * Indexing & search algorithm:
 *   1. Dual complementary weight-6 spaced seeds over an 11-letter Murphy/DIAMOND
 *      reduced amino-acid alphabet (11^6 = 1,771,561 direct CSR buckets):
 *        Seed 0 (span 8): offsets {0, 1, 2, 4, 6, 7}  (target even positions)
 *        Seed 1 (span 9): offsets {0, 1, 3, 5, 7, 8}  (target odd positions)
 *      Query sequences probe EVERY position against both CSR tables, testing
 *      every alignment diagonal across alternating Seed 0 / Seed 1 phases.
 *   2. Fast ungapped BLOSUM62 bidirectional X-drop extension along hit diagonals
 *      (deduplicated per (target_id, diagonal >> 3) bin).
 *   3. Affine-gap Smith-Waterman (BLOSUM62, gap existence = 11, extension = 1;
 *      Karlin-Altschul lambda = 0.267, K = 0.041, H = 0.140) with banded scoring
 *      (+-64 around best ungapped diagonal, auto-widening if band boundary is hit)
 *      and exact traceback for top hits per query ORF.
 *
 * MIT License — part of openpathogen.
 */

#include "protsearch.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>

#define N_BUCKETS 1771561U /* 11^6 */
#define BLOCK_SHIFT 6
#define BLOCK_SIZE (1U << BLOCK_SHIFT)

#define GAP_OPEN 11
#define GAP_EXT  1
#define KA_LAMBDA 0.267
#define KA_K      0.041
#define KA_H      0.140

/* Canonical AA order: A R N D C Q E G H I L K M F P S T W Y V X */
static const int8_t BLOSUM62[21][21] = {
/* A */ {  4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0,  0 },
/* R */ { -1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1 },
/* N */ { -2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3, -1 },
/* D */ { -2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3, -1 },
/* C */ {  0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -2 },
/* Q */ { -1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2, -1 },
/* E */ { -1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2, -1 },
/* G */ {  0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1 },
/* H */ { -2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3, -1 },
/* I */ { -1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -1 },
/* L */ { -1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -1 },
/* K */ { -1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2, -1 },
/* M */ { -1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -1 },
/* F */ { -2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -1 },
/* P */ { -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -2 },
/* S */ {  1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0 },
/* T */ {  0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0,  0 },
/* W */ { -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -2 },
/* Y */ { -2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -1 },
/* V */ {  0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -1 },
/* X */ {  0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2,  0,  0, -2, -1, -1, -1 }
};

/* 11-letter Murphy/DIAMOND reduced alphabet for 0..20 encoded AAs:
 * 0:{A,S,T} 1:{C} 2:{D,N} 3:{E,Q} 4:{F,Y} 5:{G} 6:{H} 7:{I,L,M,V} 8:{K,R} 9:{P} 10:{W} 255:{X}
 */
static const uint8_t AA_TO_RED11[21] = {
    0,   /* A */
    8,   /* R */
    2,   /* N */
    2,   /* D */
    1,   /* C */
    3,   /* Q */
    3,   /* E */
    5,   /* G */
    6,   /* H */
    7,   /* I */
    7,   /* L */
    8,   /* K */
    7,   /* M */
    4,   /* F */
    9,   /* P */
    0,   /* S */
    0,   /* T */
    10,  /* W */
    4,   /* Y */
    7,   /* V */
    255  /* X */
};

static uint8_t char_to_aa(unsigned char c) {
    switch (toupper(c)) {
        case 'A': return 0;
        case 'R': return 1;
        case 'N': return 2;
        case 'D': return 3;
        case 'C': return 4;
        case 'Q': return 5;
        case 'E': return 6;
        case 'G': return 7;
        case 'H': return 8;
        case 'I': return 9;
        case 'L': return 10;
        case 'K': return 11;
        case 'M': return 12;
        case 'F': return 13;
        case 'P': return 14;
        case 'S': return 15;
        case 'T': return 16;
        case 'W': return 17;
        case 'Y': return 18;
        case 'V': return 19;
        default:  return 20;
    }
}

static const int SEED0_OFF[6] = { 0, 1, 2, 4, 6, 7 }; /* span 8 */
static const int SEED1_OFF[6] = { 0, 1, 3, 5, 7, 8 }; /* span 9 */

static inline int32_t encode_seed(const uint8_t *seq, int len, int pos, const int off[6]) {
    if (pos + off[5] >= len) return -1;
    uint32_t code = 0;
    for (int k = 0; k < 6; k++) {
        uint8_t r = AA_TO_RED11[seq[pos + off[k]]];
        if (r > 10) return -1;
        code = code * 11U + r;
    }
    return (int32_t)code;
}

typedef struct {
    uint32_t n_seqs;
    uint32_t total_aa;
    uint32_t id_blob_bytes;
    uint32_t *seq_offsets;  /* [n_seqs + 1] */
    uint32_t *id_offsets;   /* [n_seqs + 1] */
    uint8_t  *aa_seqs;      /* [total_aa] */
    char     *id_blob;      /* [id_blob_bytes] */
    uint32_t *block_to_seq; /* [(total_aa >> BLOCK_SHIFT) + 2] fast global_pos -> seq_id */

    uint32_t *off0;         /* [N_BUCKETS + 1] */
    uint32_t *post0;        /* global_pos entries for Seed 0 (even positions) */
    uint32_t  n_post0;

    uint32_t *off1;         /* [N_BUCKETS + 1] */
    uint32_t *post1;        /* global_pos entries for Seed 1 (odd positions) */
    uint32_t  n_post1;
} prot_db_t;

static prot_db_t g_db = {0};

static inline uint32_t lookup_seq_id(const prot_db_t *db, uint32_t global_pos) {
    uint32_t lo = db->block_to_seq[global_pos >> BLOCK_SHIFT];
    uint32_t hi = db->block_to_seq[(global_pos >> BLOCK_SHIFT) + 1] + 1;
    if (hi > db->n_seqs) hi = db->n_seqs;
    while (lo + 1 < hi) {
        uint32_t mid = (lo + hi) >> 1;
        if (db->seq_offsets[mid] <= global_pos) lo = mid;
        else hi = mid;
    }
    return lo;
}

void annot_prot_free_db(void) {
    free(g_db.seq_offsets);
    free(g_db.id_offsets);
    free(g_db.aa_seqs);
    free(g_db.id_blob);
    free(g_db.block_to_seq);
    free(g_db.off0);
    free(g_db.post0);
    free(g_db.off1);
    free(g_db.post1);
    memset(&g_db, 0, sizeof(g_db));
}

int annot_prot_db_loaded(void) {
    return g_db.n_seqs > 0 ? 1 : 0;
}

static uint32_t read_u32_le(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

int annot_prot_load_db(const char *pdb_path) {
    annot_prot_free_db();
    FILE *fp = fopen(pdb_path, "rb");
    if (!fp) return -1;

    uint8_t hdr[20];
    if (fread(hdr, 1, 20, fp) != 20 || memcmp(hdr, "PDB1", 4) != 0) {
        fclose(fp);
        return -2;
    }
    uint32_t ver = read_u32_le(hdr + 4);
    uint32_t n_seqs = read_u32_le(hdr + 8);
    uint32_t total_aa = read_u32_le(hdr + 12);
    uint32_t id_bytes = read_u32_le(hdr + 16);
    if (ver != 1 || n_seqs == 0 || total_aa == 0 || id_bytes == 0) {
        fclose(fp);
        return -3;
    }

    g_db.n_seqs = n_seqs;
    g_db.total_aa = total_aa;
    g_db.id_blob_bytes = id_bytes;
    g_db.seq_offsets = (uint32_t *)malloc((size_t)(n_seqs + 1) * sizeof(uint32_t));
    g_db.id_offsets  = (uint32_t *)malloc((size_t)(n_seqs + 1) * sizeof(uint32_t));
    g_db.aa_seqs     = (uint8_t *)malloc((size_t)total_aa);
    g_db.id_blob     = (char *)malloc((size_t)id_bytes + 1);
    if (!g_db.seq_offsets || !g_db.id_offsets || !g_db.aa_seqs || !g_db.id_blob) {
        fclose(fp);
        annot_prot_free_db();
        return -4;
    }

    if (fread(g_db.seq_offsets, sizeof(uint32_t), n_seqs + 1, fp) != n_seqs + 1 ||
        fread(g_db.id_offsets, sizeof(uint32_t), n_seqs + 1, fp) != n_seqs + 1 ||
        fread(g_db.aa_seqs, 1, total_aa, fp) != total_aa ||
        fread(g_db.id_blob, 1, id_bytes, fp) != id_bytes) {
        fclose(fp);
        annot_prot_free_db();
        return -5;
    }
    g_db.id_blob[id_bytes] = '\0';
    fclose(fp);

    /* Sanitize AA codes to 0..20 */
    for (uint32_t i = 0; i < total_aa; i++) {
        if (g_db.aa_seqs[i] > 20) g_db.aa_seqs[i] = 20;
    }

    /* Build O(1) block -> seq_id accelerator */
    uint32_t n_blocks = (total_aa >> BLOCK_SHIFT) + 2;
    g_db.block_to_seq = (uint32_t *)malloc((size_t)n_blocks * sizeof(uint32_t));
    if (!g_db.block_to_seq) {
        annot_prot_free_db();
        return -6;
    }
    uint32_t cur_s = 0;
    for (uint32_t b = 0; b < n_blocks; b++) {
        uint32_t gpos = b << BLOCK_SHIFT;
        if (gpos >= total_aa) gpos = total_aa - 1;
        while (cur_s + 1 < n_seqs && g_db.seq_offsets[cur_s + 1] <= gpos) cur_s++;
        g_db.block_to_seq[b] = cur_s;
    }

    /* Build dual CSR spaced-seed indexes in 2 linear counting-sort passes */
    g_db.off0 = (uint32_t *)calloc(N_BUCKETS + 1, sizeof(uint32_t));
    g_db.off1 = (uint32_t *)calloc(N_BUCKETS + 1, sizeof(uint32_t));
    if (!g_db.off0 || !g_db.off1) {
        annot_prot_free_db();
        return -7;
    }

    for (uint32_t s = 0; s < n_seqs; s++) {
        uint32_t st = g_db.seq_offsets[s];
        int len = (int)(g_db.seq_offsets[s + 1] - st);
        const uint8_t *seq = g_db.aa_seqs + st;
        for (int p = 0; p < len; p += 2) {
            int32_t c0 = encode_seed(seq, len, p, SEED0_OFF);
            if (c0 >= 0) g_db.off0[c0 + 1]++;
        }
        for (int p = 1; p < len; p += 2) {
            int32_t c1 = encode_seed(seq, len, p, SEED1_OFF);
            if (c1 >= 0) g_db.off1[c1 + 1]++;
        }
    }

    for (uint32_t i = 0; i < N_BUCKETS; i++) {
        g_db.off0[i + 1] += g_db.off0[i];
        g_db.off1[i + 1] += g_db.off1[i];
    }
    g_db.n_post0 = g_db.off0[N_BUCKETS];
    g_db.n_post1 = g_db.off1[N_BUCKETS];

    g_db.post0 = (uint32_t *)malloc((size_t)(g_db.n_post0 ? g_db.n_post0 : 1) * sizeof(uint32_t));
    g_db.post1 = (uint32_t *)malloc((size_t)(g_db.n_post1 ? g_db.n_post1 : 1) * sizeof(uint32_t));
    uint32_t *cur0 = (uint32_t *)malloc((size_t)N_BUCKETS * sizeof(uint32_t));
    uint32_t *cur1 = (uint32_t *)malloc((size_t)N_BUCKETS * sizeof(uint32_t));
    if (!g_db.post0 || !g_db.post1 || !cur0 || !cur1) {
        free(cur0); free(cur1);
        annot_prot_free_db();
        return -8;
    }
    memcpy(cur0, g_db.off0, (size_t)N_BUCKETS * sizeof(uint32_t));
    memcpy(cur1, g_db.off1, (size_t)N_BUCKETS * sizeof(uint32_t));

    for (uint32_t s = 0; s < n_seqs; s++) {
        uint32_t st = g_db.seq_offsets[s];
        int len = (int)(g_db.seq_offsets[s + 1] - st);
        const uint8_t *seq = g_db.aa_seqs + st;
        for (int p = 0; p < len; p += 2) {
            int32_t c0 = encode_seed(seq, len, p, SEED0_OFF);
            if (c0 >= 0) g_db.post0[cur0[c0]++] = st + (uint32_t)p;
        }
        for (int p = 1; p < len; p += 2) {
            int32_t c1 = encode_seed(seq, len, p, SEED1_OFF);
            if (c1 >= 0) g_db.post1[cur1[c1]++] = st + (uint32_t)p;
        }
    }
    free(cur0);
    free(cur1);
    return 0;
}

/* Ungapped bidirectional BLOSUM62 X-drop extension around (q_pos, t_pos) */
static inline int ungapped_xdrop(
    const uint8_t *q, int qlen, int q_pos,
    const uint8_t *t, int tlen, int t_pos,
    int xdrop
) {
    int score = 0, best = 0;
    /* Extend right from (q_pos, t_pos) */
    int qi = q_pos, ti = t_pos;
    while (qi < qlen && ti < tlen) {
        score += BLOSUM62[q[qi]][t[ti]];
        if (score > best) best = score;
        else if (best - score >= xdrop) break;
        qi++; ti++;
    }
    /* Extend left from (q_pos - 1, t_pos - 1) starting from best */
    score = best;
    qi = q_pos - 1; ti = t_pos - 1;
    while (qi >= 0 && ti >= 0) {
        score += BLOSUM62[q[qi]][t[ti]];
        if (score > best) best = score;
        else if (best - score >= xdrop) break;
        qi--; ti--;
    }
    return best;
}

typedef struct {
    int score;
    int q_start, q_end; /* 0-based inclusive [q_start, q_end] */
    int t_start, t_end; /* 0-based inclusive [t_start, t_end] */
    int n_ident;
    int n_pos;
    int aln_len;
    int touched_band;
} sw_res_t;

/* Banded (or full when band <= 0) affine-gap local Smith-Waterman with optional traceback.
 * Diagonal convention: d = qi - ti, so ti = qi - d; band constrains | (qi - ti) - center_diag | <= band.
 */
static void affine_sw(
    const uint8_t *q, int qlen,
    const uint8_t *t, int tlen,
    int center_diag, int band,
    int do_trace,
    int32_t **H_buf, int32_t **E_buf, size_t *dp_cap,
    uint8_t **tb_buf, size_t *tb_cap,
    sw_res_t *out
) {
    memset(out, 0, sizeof(*out));
    if (qlen <= 0 || tlen <= 0) return;

    const int q_open_ext = GAP_OPEN + GAP_EXT;
    const int neg_inf = -100000000;
    size_t need_cols = (size_t)(tlen + 2);
    if (*dp_cap < need_cols) {
        *dp_cap = need_cols * 2 + 256;
        *H_buf = (int32_t *)realloc(*H_buf, *dp_cap * sizeof(int32_t));
        *E_buf = (int32_t *)realloc(*E_buf, *dp_cap * sizeof(int32_t));
    }
    int32_t *H = *H_buf;
    int32_t *E = *E_buf;
    for (int j = 0; j <= tlen; j++) {
        H[j] = 0;
        E[j] = neg_inf;
    }

    int use_band = (band > 0 && (2 * band + 1) < tlen);
    int stride = use_band ? (2 * band + 3) : (tlen + 1);
    uint8_t *tb = NULL;
    if (do_trace) {
        size_t need_tb = (size_t)qlen * (size_t)stride + 16;
        if (*tb_cap < need_tb) {
            *tb_cap = need_tb + (need_tb >> 1) + 4096;
            *tb_buf = (uint8_t *)realloc(*tb_buf, *tb_cap);
        }
        tb = *tb_buf;
    }

    int best_sc = 0, best_i = -1, best_j = -1;
    int max_border_sc = 0;

    for (int i = 1; i <= qlen; i++) {
        int j_lo = 1, j_hi = tlen;
        if (use_band) {
            j_lo = i - center_diag - band;
            j_hi = i - center_diag + band;
            if (j_lo < 1) j_lo = 1;
            if (j_hi > tlen) j_hi = tlen;
            if (j_lo > j_hi) continue;
        }
        const int8_t *mat_row = BLOSUM62[q[i - 1]];
        int32_t h_diag = (j_lo == 1) ? 0 : H[j_lo - 1];
        int32_t F = neg_inf;
        uint8_t *tb_row = do_trace ? (tb + (size_t)(i - 1) * (size_t)stride) : NULL;
        int j_base = use_band ? (i - center_diag - band) : 1;

        int prev_j_hi = use_band ? ((i - 1) - center_diag + band) : tlen;
        for (int j = j_lo; j <= j_hi; j++) {
            int32_t h_up = (use_band && j > prev_j_hi) ? neg_inf : H[j];
            int32_t e_extend = (use_band && j > prev_j_hi) ? neg_inf : (E[j] - GAP_EXT);
            int32_t e_open   = h_up - q_open_ext;
            int e_from_ext = (e_extend >= e_open);
            int32_t e_val = e_from_ext ? e_extend : e_open;
            E[j] = e_val;

            int32_t f_extend = F - GAP_EXT;
            int32_t f_open   = H[j - 1] - q_open_ext;
            if (use_band && j == j_lo && j > 1) {
                f_open = neg_inf;
            }
            int f_from_ext = (f_extend >= f_open);
            F = f_from_ext ? f_extend : f_open;

            int32_t h_match = h_diag + mat_row[t[j - 1]];
            h_diag = h_up;

            int32_t h_cur = 0;
            uint8_t dir = 0; /* 0=stop(0), 1=diag, 2=up(E: gap in target), 3=left(F: gap in query) */
            if (h_match > h_cur) { h_cur = h_match; dir = 1; }
            if (e_val > h_cur)   { h_cur = e_val;   dir = 2; }
            if (F > h_cur)       { h_cur = F;       dir = 3; }

            H[j] = h_cur;
            if (tb_row) {
                uint8_t flags = dir;
                if (e_from_ext) flags |= 4;
                if (f_from_ext) flags |= 8;
                tb_row[j - j_base] = flags;
            }
            if (h_cur > best_sc) {
                best_sc = h_cur;
                best_i = i;
                best_j = j;
            }
            if (use_band && h_cur > max_border_sc && ((j == j_lo && j_lo > 1) || (j == j_hi && j_hi < tlen))) {
                max_border_sc = h_cur;
            }
        }
        if (use_band && j_hi < tlen) {
            H[j_hi + 1] = 0;
            E[j_hi + 1] = neg_inf;
        }
    }

    out->score = best_sc;
    out->touched_band = (use_band && best_sc >= 45 && max_border_sc >= best_sc - 15) ? 1 : 0;
    if (!do_trace || best_sc <= 0 || best_i < 1 || best_j < 1) {
        out->q_end = best_i - 1;
        out->t_end = best_j - 1;
        return;
    }

    int ci = best_i, cj = best_j;
    int state = 0; /* 0 = H, 2 = E (vertical/deletion in target), 3 = F (horizontal/insertion in target) */
    int n_id = 0, n_ps = 0, alen = 0;

    while (ci >= 1 && cj >= 1) {
        int j_base = use_band ? (ci - center_diag - band) : 1;
        int off = cj - j_base;
        if (off < 0 || off >= stride) break;
        uint8_t flags = tb[(size_t)(ci - 1) * (size_t)stride + (size_t)off];
        if (state == 0) {
            uint8_t dir = flags & 3;
            if (dir == 0) break;
            if (dir == 1) {
                uint8_t qa = q[ci - 1], ta = t[cj - 1];
                if (qa == ta && qa < 20) n_id++;
                if (BLOSUM62[qa][ta] > 0) n_ps++;
                alen++;
                ci--; cj--;
            } else if (dir == 2) {
                state = (flags & 4) ? 2 : 0;
                alen++;
                ci--;
            } else {
                state = (flags & 8) ? 3 : 0;
                alen++;
                cj--;
            }
        } else if (state == 2) {
            state = (flags & 4) ? 2 : 0;
            alen++;
            ci--;
        } else {
            state = (flags & 8) ? 3 : 0;
            alen++;
            cj--;
        }
    }

    out->q_start = ci;
    out->q_end   = best_i - 1;
    out->t_start = cj;
    out->t_end   = best_j - 1;
    out->n_ident = n_id;
    out->n_pos   = n_ps;
    out->aln_len = alen;
}

typedef struct {
    uint32_t seq_id;
    int      best_ungapped;
    int      best_diag;
    int      sw_score;
    double   bitscore;
    double   evalue;
} cand_hit_t;

static int cmp_cand_ungapped_desc(const void *a, const void *b) {
    const cand_hit_t *x = (const cand_hit_t *)a;
    const cand_hit_t *y = (const cand_hit_t *)b;
    if (y->best_ungapped != x->best_ungapped) return y->best_ungapped - x->best_ungapped;
    return (x->seq_id > y->seq_id) - (x->seq_id < y->seq_id);
}

static int cmp_cand_sw_desc(const void *a, const void *b) {
    const cand_hit_t *x = (const cand_hit_t *)a;
    const cand_hit_t *y = (const cand_hit_t *)b;
    if (y->sw_score != x->sw_score) return y->sw_score - x->sw_score;
    return (x->seq_id > y->seq_id) - (x->seq_id < y->seq_id);
}

/* Open-addressed hash table for two-hit diagonal filtering on (seq_id, diag>>3) */
#define DIAG_HASH_BITS 14
#define DIAG_HASH_SIZE (1U << DIAG_HASH_BITS)
#define DIAG_HASH_MASK (DIAG_HASH_SIZE - 1U)

typedef struct {
    uint64_t key;
    uint32_t stamp;
    int16_t  first_qp;
    uint8_t  ext_done;
} diag_slot_t;

int annot_prot_search(
    const char *query_faa_path,
    const char *out_tsv_path,
    double max_evalue,
    double min_bitscore,
    int max_targets
) {
    if (g_db.n_seqs == 0) return -1;
    if (max_targets < 1) max_targets = 5;

    FILE *fin = fopen(query_faa_path, "r");
    if (!fin) return -2;
    FILE *fout = fopen(out_tsv_path, "w");
    if (!fout) { fclose(fin); return -3; }

    /* Workspace reused across all query ORFs */
    uint32_t n_seqs = g_db.n_seqs;
    uint32_t *seen_stamp = (uint32_t *)calloc(n_seqs, sizeof(uint32_t));
    int32_t  *best_ung   = (int32_t *)malloc((size_t)n_seqs * sizeof(int32_t));
    int32_t  *best_dg    = (int32_t *)malloc((size_t)n_seqs * sizeof(int32_t));
    uint32_t *touched_ids = (uint32_t *)malloc((size_t)n_seqs * sizeof(uint32_t));
    diag_slot_t *dtable  = (diag_slot_t *)calloc(DIAG_HASH_SIZE, sizeof(diag_slot_t));

    int32_t *H_buf = NULL, *E_buf = NULL;
    size_t dp_cap = 0;
    uint8_t *tb_buf = NULL;
    size_t tb_cap = 0;

    size_t q_cap = 4096;
    uint8_t *q_aa = (uint8_t *)malloc(q_cap);
    char q_name[512];
    q_name[0] = '\0';
    size_t q_len = 0;
    uint32_t cur_stamp = 1;

    char line[8192];

    if (!seen_stamp || !best_ung || !best_dg || !touched_ids || !dtable || !q_aa) {
        free(seen_stamp); free(best_ung); free(best_dg); free(touched_ids); free(dtable); free(q_aa);
        fclose(fin); fclose(fout);
        return -4;
    }

    const double ln2 = log(2.0);
    const double lnK = log(KA_K);

    for (;;) {
        char *got = fgets(line, sizeof(line), fin);
        int is_header = (got && line[0] == '>');
        if (!got || is_header) {
            if (q_name[0] != '\0' && q_len >= 12) {
                /* Process current query protein */
                cur_stamp++;
                if (cur_stamp == 0) {
                    memset(seen_stamp, 0, (size_t)n_seqs * sizeof(uint32_t));
                    memset(dtable, 0, DIAG_HASH_SIZE * sizeof(diag_slot_t));
                    cur_stamp = 1;
                }
                uint32_t n_touched = 0;
                int qlen = (int)q_len;
                int need_two_hits = (qlen >= 75) ? 1 : 0;

                for (int qp = 0; qp < qlen; qp++) {
                    for (int which = 0; which < 2; which++) {
                        int32_t code = encode_seed(q_aa, qlen, qp, which == 0 ? SEED0_OFF : SEED1_OFF);
                        if (code < 0) continue;
                        const uint32_t *off_arr = (which == 0) ? g_db.off0 : g_db.off1;
                        const uint32_t *post_arr = (which == 0) ? g_db.post0 : g_db.post1;
                        uint32_t p_beg = off_arr[code], p_end = off_arr[code + 1];
                        if (p_end - p_beg > 350) continue; /* skip low-complexity hydrophobic repeats */
                        for (uint32_t pi = p_beg; pi < p_end; pi++) {
                            uint32_t gpos = post_arr[pi];
                            uint32_t sid = lookup_seq_id(&g_db, gpos);
                            uint32_t t_st = g_db.seq_offsets[sid];
                            int tp = (int)(gpos - t_st);
                            int diag = qp - tp;
                            int d_bin = (diag + 65536) >> 3;
                            uint64_t dkey = ((uint64_t)sid << 24) | (uint64_t)(d_bin & 0xFFFFFF);
                            uint32_t h = (uint32_t)((dkey * 11400714819323198485ULL) >> (64 - DIAG_HASH_BITS));
                            int do_ext = 0;
                            for (int probe = 0; probe < 4; probe++) {
                                uint32_t idx = (h + (uint32_t)probe) & DIAG_HASH_MASK;
                                if (dtable[idx].stamp != cur_stamp) {
                                    dtable[idx].stamp = cur_stamp;
                                    dtable[idx].key = dkey;
                                    dtable[idx].first_qp = (int16_t)qp;
                                    dtable[idx].ext_done = need_two_hits ? 0 : 1;
                                    do_ext = !need_two_hits;
                                    break;
                                }
                                if (dtable[idx].key == dkey) {
                                    if (!dtable[idx].ext_done && qp >= (int)dtable[idx].first_qp + 2) {
                                        dtable[idx].ext_done = 1;
                                        do_ext = 1;
                                    }
                                    break;
                                }
                            }
                            if (!do_ext) continue;

                            int tlen = (int)(g_db.seq_offsets[sid + 1] - t_st);
                            int usc = ungapped_xdrop(q_aa, qlen, qp, g_db.aa_seqs + t_st, tlen, tp, 15);
                            if (usc < 36) continue;

                            if (seen_stamp[sid] != cur_stamp) {
                                seen_stamp[sid] = cur_stamp;
                                best_ung[sid] = usc;
                                best_dg[sid] = diag;
                                touched_ids[n_touched++] = sid;
                            } else if (usc > best_ung[sid]) {
                                best_ung[sid] = usc;
                                best_dg[sid] = diag;
                            }
                        }
                    }
                }

                if (n_touched > 0) {
                    cand_hit_t *cands = (cand_hit_t *)malloc((size_t)n_touched * sizeof(cand_hit_t));
                    if (cands) {
                        for (uint32_t ci = 0; ci < n_touched; ci++) {
                            uint32_t sid = touched_ids[ci];
                            cands[ci].seq_id = sid;
                            cands[ci].best_ungapped = best_ung[sid];
                            cands[ci].best_diag = best_dg[sid];
                            cands[ci].sw_score = 0;
                            cands[ci].bitscore = 0.0;
                            cands[ci].evalue = 1e99;
                        }
                        if (n_touched > 1) {
                            qsort(cands, n_touched, sizeof(cand_hit_t), cmp_cand_ungapped_desc);
                        }
                        uint32_t n_eval = n_touched > 16 ? 16 : n_touched;

                        /* Karlin-Altschul effective search space */
                        double l_eff = log(KA_K * (double)qlen * (double)g_db.total_aa) / KA_H;
                        if (l_eff < 0.0) l_eff = 0.0;
                        if (l_eff > (double)(qlen - 1)) l_eff = (double)(qlen - 1);
                        double m_eff = (double)qlen - l_eff;
                        if (m_eff < 1.0) m_eff = 1.0;
                        double n_eff = (double)g_db.total_aa - (double)g_db.n_seqs * l_eff;
                        if (n_eff < (double)g_db.n_seqs) n_eff = (double)g_db.n_seqs;
                        double space = m_eff * n_eff;

                        uint32_t n_pass = 0;
                        sw_res_t sw;
                        for (uint32_t ci = 0; ci < n_eval; ci++) {
                            uint32_t sid = cands[ci].seq_id;
                            uint32_t t_st = g_db.seq_offsets[sid];
                            int tlen = (int)(g_db.seq_offsets[sid + 1] - t_st);
                            affine_sw(q_aa, qlen, g_db.aa_seqs + t_st, tlen,
                                      cands[ci].best_diag, 64, 0,
                                      &H_buf, &E_buf, &dp_cap, &tb_buf, &tb_cap, &sw);
                            if (sw.touched_band) {
                                affine_sw(q_aa, qlen, g_db.aa_seqs + t_st, tlen,
                                          0, 0, 0,
                                          &H_buf, &E_buf, &dp_cap, &tb_buf, &tb_cap, &sw);
                            }
                            double bits = (KA_LAMBDA * (double)sw.score - lnK) / ln2;
                            double eval = space * pow(2.0, -bits);
                            if (bits >= min_bitscore && eval <= max_evalue) {
                                cands[n_pass] = cands[ci];
                                cands[n_pass].sw_score = sw.score;
                                cands[n_pass].bitscore = bits;
                                cands[n_pass].evalue = eval;
                                n_pass++;
                            }
                        }

                        if (n_pass > 1) {
                            qsort(cands, n_pass, sizeof(cand_hit_t), cmp_cand_sw_desc);
                        }
                        uint32_t n_out = n_pass > (uint32_t)max_targets ? (uint32_t)max_targets : n_pass;
                        for (uint32_t ci = 0; ci < n_out; ci++) {
                            uint32_t sid = cands[ci].seq_id;
                            uint32_t t_st = g_db.seq_offsets[sid];
                            int tlen = (int)(g_db.seq_offsets[sid + 1] - t_st);
                            affine_sw(q_aa, qlen, g_db.aa_seqs + t_st, tlen,
                                      cands[ci].best_diag, 64, 1,
                                      &H_buf, &E_buf, &dp_cap, &tb_buf, &tb_cap, &sw);
                            if (sw.touched_band) {
                                affine_sw(q_aa, qlen, g_db.aa_seqs + t_st, tlen,
                                          0, 0, 1,
                                          &H_buf, &E_buf, &dp_cap, &tb_buf, &tb_cap, &sw);
                            }
                            if (sw.aln_len <= 0) continue;
                            double pident = 100.0 * (double)sw.n_ident / (double)sw.aln_len;
                            double ppos   = 100.0 * (double)sw.n_pos   / (double)sw.aln_len;
                            double qcov   = 100.0 * (double)(sw.q_end - sw.q_start + 1) / (double)qlen;
                            double tcov   = 100.0 * (double)(sw.t_end - sw.t_start + 1) / (double)tlen;
                            const char *tid = g_db.id_blob + g_db.id_offsets[sid];
                            fprintf(fout, "%s\t%s\t%.1f\t%.1f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.1f\t%.1f\t%.2e\t%.1f\n",
                                    q_name, tid, pident, ppos, sw.aln_len,
                                    sw.q_start + 1, sw.q_end + 1, qlen,
                                    sw.t_start + 1, sw.t_end + 1, tlen,
                                    qcov, tcov, cands[ci].evalue, cands[ci].bitscore);
                        }
                        free(cands);
                    }
                }
            }
            if (!got) break;
            /* Parse new FASTA header up to first whitespace */
            char *p = line + 1;
            while (*p && isspace((unsigned char)*p)) p++;
            size_t k = 0;
            while (*p && !isspace((unsigned char)*p) && k + 1 < sizeof(q_name)) {
                q_name[k++] = *p++;
            }
            q_name[k] = '\0';
            q_len = 0;
        } else {
            for (char *p = line; *p; p++) {
                unsigned char c = (unsigned char)*p;
                if (isspace(c) || c == '*') continue; /* Prodigal appends '*' for stop codon */
                if (q_len + 1 >= q_cap) {
                    q_cap *= 2;
                    uint8_t *nq = (uint8_t *)realloc(q_aa, q_cap);
                    if (!nq) break;
                    q_aa = nq;
                }
                q_aa[q_len++] = char_to_aa(c);
            }
        }
    }

    free(seen_stamp);
    free(best_ung);
    free(best_dg);
    free(touched_ids);
    free(dtable);
    free(H_buf);
    free(E_buf);
    free(tb_buf);
    free(q_aa);
    fclose(fin);
    fclose(fout);
    return 0;
}
