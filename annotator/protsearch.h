/* protsearch.h — Fast reduced-alphabet dual-spaced-seed + affine-gap BLOSUM62
 * Smith-Waterman protein homology search engine for client-side WebAssembly.
 *
 * MIT License — part of openpathogen.
 */
#ifndef PROTSEARCH_H
#define PROTSEARCH_H

#include <stdint.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

int annot_prot_load_db(const char *pdb_path);
void annot_prot_free_db(void);
int annot_prot_db_loaded(void);

int annot_prot_search(
    const char *query_faa_path,
    const char *out_tsv_path,
    double max_evalue,
    double min_bitscore,
    int max_targets
);

#ifdef __cplusplus
}
#endif

#endif /* PROTSEARCH_H */
