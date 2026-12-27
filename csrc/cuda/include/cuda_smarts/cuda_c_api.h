/*
 * C interface of the CUDA matcher (library "arm_a"), used through ctypes by python/cuda_smarts/gpu.py.
 *
 * Handles are opaque pointers. Functions that return a status return 0 on success and a negative value on
 * failure (-1: error, -2: the launch needs more dynamic shared memory than the device allows); the message of
 * the last failure on the calling thread is returned by cs_last_error(). Counts are numbers of elements; the
 * array layouts are in experiments/exp-002/INTERFACE.md.
 */
#ifndef CUDA_SMARTS_CUDA_C_API_H
#define CUDA_SMARTS_CUDA_C_API_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/** Message of the last failed call on this thread; "" if none. Valid until the next call on this thread. */
const char* cs_last_error(void);

/** Selects the CUDA device used by the calling thread. */
int cs_set_device(int device);

/** Uploads a compiled catalog; returns NULL on failure. */
void* cs_catalog_create(int M, int K, int n_code, const int* pred_off, const void* pred_code,
                        int n_steps, const void* steps, int n_back, const void* back,
                        const int* pat_step_off, const uint8_t* pat_ok, int R, int n_rsteps,
                        const void* rec_steps, int n_rback, const void* rec_back,
                        const int* rec_step_off, int n_prec, const int* pat_rec_off,
                        const int* pat_rec);
void cs_catalog_destroy(void* catalog);

int cs_set_filter(void* catalog, const int* cf_off, int n_cf, const uint16_t* cf_pred,
                  const uint8_t* cf_cnt, const uint8_t* natoms, const uint8_t* nring);
int cs_set_trie(void* catalog, int N, int root_first, int root_n, int n_sup, const void* step,
                int n_back, const void* back, const uint8_t* depth, const uint32_t* first,
                const uint16_t* nchild, const uint32_t* end_off, int n_end, const uint16_t* end_pat,
                const uint32_t* lo, const uint32_t* hi, const uint16_t* order, const uint16_t* pos,
                int M, const uint32_t* child, int n_child);
int cs_set_debug(void* catalog, int phase, int f1, int stats_on);
/** Copies the four diagnostic counters; fails when statistics are not enabled. */
int cs_get_stats(void* catalog, unsigned long long* out);
int cs_set_rq(void* catalog, int n, const int* rc, const int* k);
int cs_set_leaves(void* catalog, int n, const uint8_t* prim, const int16_t* lo, const int16_t* hi);
int cs_set_sched(void* catalog, int K, int R, int n_lvl, const int* lvl_off,
                 const uint16_t* lvl_entry);
int cs_set_perm(void* catalog, const int* perm);

/** Uploads a packed chunk of molecules; returns NULL on failure. */
void* cs_chunk_create(int W, int n, int n_atoms, const int* atom_off, const uint8_t* atoms,
                      const unsigned long long* bits);
float cs_chunk_h2d_ms(void* chunk);
void cs_chunk_destroy(void* chunk);

/**
 * Selects the kernel variant of later launches on this catalog: bit 0 = exp-019 T3 (the warps of a block fetch pattern positions
 * from a shared counter; modes 0 and 10 only, any other variant bit or mode is refused). 0 (default) = the kernels of the paper's ladder. Returns 0 or a negative status.
 */
int cs_set_variant(void* catalog, int variant);

/**
 * Synchronous match. hits_host: uint32[n * 2 * ceil(M / 64)]; esc_host: int32[esc_cap * 2];
 * timings_ms[0] = kernel, [1] = device-to-host. Returns the number of escapes (it may exceed esc_cap) or a
 * negative status.
 */
int cs_match(void* catalog, void* chunk, long long budget, int blocks, int mode, int warps,
             uint32_t* hits_host, int* esc_host, int esc_cap, float* timings_ms);

/**
 * Match with the hits compacted to COO on the device (only hit pairs cross PCIe). out[0] = number of COO
 * entries (it may exceed coo_cap: retry with a larger capacity), out[1] = number of escapes.
 */
int cs_match_coo(void* catalog, void* chunk, long long budget, int blocks, int mode, int warps,
                 uint32_t* coo_mol_host, uint16_t* coo_pat_host, int coo_cap, int* esc_host,
                 int esc_cap, float* timings_ms, int* out);

#ifdef __cplusplus
}
#endif

#endif /* CUDA_SMARTS_CUDA_C_API_H */
