/* C interfaces of the CPU side: the CPU engine (library `cpu_engine`, python/cuda_smarts/cpu.py; cpu_*) and the native packer (library
 * `pack_native`, python/cuda_smarts/pack_native.py; cs_pk_*). All other symbols are internal.
 * Arguments are as before the restructuring; handles are opaque pointers. Arrays are caller-owned and must outlive the catalog
 * (the engine keeps pointers into them, it does not copy). */
#ifndef CUDA_SMARTS_CPU_C_API_H
#define CUDA_SMARTS_CPU_C_API_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/** Create a catalog over caller-owned arrays (P patterns, K predicates, R environments, `nsched` schedule entries). */
void* cpu_catalog_create(int P, int K, int R, const uint32_t* pred_off, const void* code,
                         const void* steps, const void* back, const uint32_t* pat_step_off,
                         const uint8_t* supported, const void* rsteps, const void* rback,
                         const uint32_t* rec_step_off, int nsched, const uint16_t* sched);
/** Attach the count filter (arms c2, d2). */
void cpu_set_filter(void* h, const uint8_t* natoms, const uint8_t* nrb, const uint32_t* cf_off,
                    const uint16_t* cf_pred, const uint8_t* cf_cnt);
/** Attach the pattern trie (arm d2). */
void cpu_set_trie(void* h, const void* tn_step, const void* tn_back, const uint32_t* first,
                  const uint16_t* nch, const uint32_t* child, const uint32_t* end_off,
                  const uint16_t* end_pat, const uint32_t* lo, const uint32_t* hi,
                  const uint16_t* order, const uint16_t* pos, uint32_t root_first, uint32_t root_n);
/** Debug phase (0 = full, 1 = predicates and environments only, 2 = predicates only); process-wide. */
void cpu_set_debug(int d);
/** No leaf-bitset sharing across predicate columns (no-dedup bound). */
void cpu_leaves_per_occurrence(void* h);
/** Free a catalog created by cpu_catalog_create. */
void cpu_catalog_free(void* h);
/** Match n_mols molecules of word width W (1, 2 or 4); mode 0..4 (cpu-a, cpu-b2, cpu-c2, cpu-d2, cpu-d2-nofilter).
 *  hits: n_mols x ceil(P/64) words. esc: (molecule, pattern) pairs, at most esc_cap; *esc_n their number; stats[4]. Returns 0, or -1 for a bad W. */
int cpu_match(void* h, int W, int mode, long budget, int nthreads, int n_mols,
              const uint32_t* atom_off, const void* atoms, const unsigned long long* adj,
              unsigned long long* hits, long* esc, long esc_cap, long* esc_n, long* stats);

/** Decoding of hit bits (n_rows rows of hw 64-bit words, the first n_cols columns), OpenMP on nthreads threads; the result does not depend on the thread count.
 *  cpu_decode_count: number of hits; cpu_decode_fill: (row_offset + row, column) of every hit, ordered by (row, column), into rows[total], cols[total];
 *  cpu_decode_dense: out[row_map[i] * stride + column] = 1 (row_map nullptr: row i), out zeroed by the caller. */
int64_t cpu_decode_count(const unsigned long long* hits, int n_rows, int hw, int n_cols,
                         int nthreads);
int64_t cpu_decode_fill(const unsigned long long* hits, int n_rows, int hw, int n_cols,
                        int64_t row_offset, int nthreads, int64_t* rows, int32_t* cols);
void cpu_decode_dense(const unsigned long long* hits, int n_rows, int hw, int n_cols,
                      const int64_t* row_map, unsigned char* out, int64_t stride, int nthreads);

/* ---- native packer (library pack_native). Functions return < 0 (or nullptr) on error; cs_pk_error() gives the message. */
const char* cs_pk_error(void);
const char* cs_pk_build_rdkit_version(void);
const char* cs_pk_linked_rdkit_version(void);
/** Parse n SMILES (NUL-separated in buf; oversized != 0 also gives the classes W = 8 for 257-512 atoms and W = 16 for 513-1024); cls[i] and n_atoms[i] (0 for invalid) are filled; returns a handle, nullptr on error. */
void* cs_pk_parse(const char* buf, int64_t len, int64_t n, int threads, int8_t* cls,
                  uint32_t* n_atoms, int oversized);
/** Fill the packed arrays of the molecules `ids` of word width W (W = 0: basic atom records only, adj unused). */
int cs_pk_fill(void* h, int W, const uint32_t* ids, int64_t n, const uint32_t* atom_off,
               void* atoms, uint64_t* adj, int threads);
/** Mol.ToBinary() of every molecule (empty for invalid ones): lens[i] filled, returns the total length; cs_pk_blobs_copy copies the bytes into out. */
int64_t cs_pk_blobs(void* h, int64_t* lens, int threads);
void cs_pk_blobs_copy(void* h, uint8_t* out);
/** Parse m query SMARTS ('\0'-joined in buf) into a query set; free with cs_pk_queries_free. */
void* cs_pk_queries(const char* buf, int64_t len, int64_t m);
void cs_pk_queries_free(void* q);
/** RDKit matches on the parsed molecules: patterns `rest` on every packed molecule, all patterns on molecules of class 0. Returns the number of
 * (row, pattern) hits (fetch with cs_pk_hits); *n_pairs: pairs tested. */
int64_t cs_pk_match(void* h, void* qs, const int32_t* rest, int64_t n_rest, int threads,
                    int64_t* n_pairs);
void cs_pk_hits(void* h, int64_t* rows, int32_t* pats);
/** Free a parse handle. */
void cs_pk_free(void* h, int threads);
/** RDKit match of listed (molecule, pattern) pairs: n molecules (SMILES, '\0'-joined); the pairs of molecule i are pats[off[i] .. off[i+1]); hit[pair] = 0/1. */
int cs_pk_match_pairs(void* qs, const char* buf, int64_t len, int64_t n, const int64_t* off,
                      const int32_t* pats, uint8_t* hit, int threads);

/* ---- native fallback (library pack_native, fallback_native.cpp). fmt: 0 = SMILES strings joined by NUL in buf (off unused), 1 = RDKit binaries
 * (Mol.ToBinary() of our own packed corpus; never load them from an untrusted source) with item i in buf[off[i], off[i+1]). `qs` is a query set from
 * cs_pk_queries; one call at a time per query set. On an error the functions return nullptr / -1: cs_fb_error() has the message and
 * cs_fb_error_item() the index of the molecule (-1 when none). cpu_s (may be nullptr) receives the busy seconds summed over the threads. */
const char* cs_fb_error(void);
int64_t cs_fb_error_item(void);
/** Whole molecules x patterns pats[0..n_pats) (pats == nullptr: all patterns of the query set). Returns a result handle (hits sorted by (row, pattern)),
 *  nullptr on error; *tested = molecules x patterns. Read it with cs_fb_result_n / cs_fb_result_copy and free it with cs_fb_result_free. */
void* cs_fb_whole(void* qs, int fmt, const char* buf, int64_t len, const int64_t* off, int64_t n,
                  const int32_t* pats, int64_t n_pats, int threads, int64_t* tested, double* cpu_s);
int64_t cs_fb_result_n(void* r);
void cs_fb_result_copy(void* r, int64_t* rows, int32_t* pats);
void cs_fb_result_free(void* r);
/** Listed pairs: the pairs of molecule i are pats[pair_off[i] .. pair_off[i+1]); hit[pair] = 0/1. Returns 0, or -1 on error. */
int cs_fb_pairs(void* qs, int fmt, const char* buf, int64_t len, const int64_t* off, int64_t n,
                const int64_t* pair_off, const int32_t* pats, uint8_t* hit, int threads,
                double* cpu_s);

#ifdef __cplusplus
}
#endif
#endif
