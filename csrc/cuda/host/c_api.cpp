// The C interface of the CUDA matcher: the only extern "C" block of the GPU library. Every function calls the host
// layer (internal/host_api.hpp) and turns a cuda_smarts::Error into a status code; the message is kept per thread
// for cs_last_error().
#include "common/status.hpp"
#include "common/types.hpp"
#include "cuda/internal/host_api.hpp"
#include "cuda_smarts/cuda_c_api.h"

#include <cstdint>
#include <exception>
#include <string>

namespace {

namespace cs = cuda_smarts;
namespace cu = cuda_smarts::cuda;

thread_local std::string g_last_error;

// Runs `f` and returns its value; on an exception stores the message and returns `on_error` (the status of an
// Error, kStatusError for any other exception).
template <typename F, typename R> R guarded(F&& f, R on_error) noexcept {
  try {
    g_last_error.clear();
    return f();
  } catch (const cs::Error& e) {
    g_last_error = e.what();
    return on_error;
  } catch (const std::exception& e) {
    g_last_error = e.what();
    return on_error;
  } catch (...) {
    g_last_error = "unknown error";
    return on_error;
  }
}

// Status-returning variant: 0 on success, the Error's status (default -1) on failure.
template <typename F> int status_of(F&& f) noexcept {
  try {
    g_last_error.clear();
    f();
    return cs::kStatusOk;
  } catch (const cs::Error& e) {
    g_last_error = e.what();
    return e.status();
  } catch (const std::exception& e) {
    g_last_error = e.what();
    return cs::kStatusError;
  } catch (...) {
    g_last_error = "unknown error";
    return cs::kStatusError;
  }
}

cu::CatalogStore& catalog_of(void* p) { return *static_cast<cu::CatalogStore*>(p); }
cu::ChunkStore& chunk_of(void* p) { return *static_cast<cu::ChunkStore*>(p); }

} // namespace

extern "C" {

const char* cs_last_error(void) { return g_last_error.c_str(); }

int cs_set_device(int device) {
  return status_of([&] { cu::set_device(device); });
}

void* cs_catalog_create(int M, int K, int n_code, const int* pred_off, const void* pred_code,
                        int n_steps, const void* steps, int n_back, const void* back,
                        const int* pat_step_off, const uint8_t* pat_ok, int R, int n_rsteps,
                        const void* rec_steps, int n_rback, const void* rec_back,
                        const int* rec_step_off, int n_prec, const int* pat_rec_off,
                        const int* pat_rec) {
  return guarded(
      [&]() -> void* {
        return cu::catalog_create(M, K, n_code, pred_off, pred_code, n_steps, steps, n_back, back,
                                  pat_step_off, pat_ok, R, n_rsteps, rec_steps, n_rback, rec_back,
                                  rec_step_off, n_prec, pat_rec_off, pat_rec);
      },
      static_cast<void*>(nullptr));
}

void cs_catalog_destroy(void* catalog) {
  cu::catalog_destroy(static_cast<cu::CatalogStore*>(catalog));
}

int cs_set_filter(void* catalog, const int* cf_off, int n_cf, const uint16_t* cf_pred,
                  const uint8_t* cf_cnt, const uint8_t* natoms, const uint8_t* nring) {
  return status_of([&] {
    cu::catalog_set_filter(catalog_of(catalog), cf_off, n_cf, cf_pred, cf_cnt, natoms, nring);
  });
}

int cs_set_trie(void* catalog, int N, int root_first, int root_n, int n_sup, const void* step,
                int n_back, const void* back, const uint8_t* depth, const uint32_t* first,
                const uint16_t* nchild, const uint32_t* end_off, int n_end, const uint16_t* end_pat,
                const uint32_t* lo, const uint32_t* hi, const uint16_t* order, const uint16_t* pos,
                int M, const uint32_t* child, int n_child) {
  return status_of([&] {
    cu::catalog_set_trie(catalog_of(catalog), N, root_first, root_n, n_sup, step, n_back, back,
                         depth, first, nchild, end_off, n_end, end_pat, lo, hi, order, pos, M,
                         child, n_child);
  });
}

int cs_set_debug(void* catalog, int phase, int f1, int stats_on) {
  return status_of([&] { cu::catalog_set_debug(catalog_of(catalog), phase, f1, stats_on); });
}

int cs_get_stats(void* catalog, unsigned long long* out) {
  return status_of([&] {
    if (!cu::catalog_get_stats(catalog_of(catalog), out))
      throw cs::Error(cs::kStatusError, "cuda_smarts: statistics are not enabled (cs_set_debug)");
  });
}

int cs_set_variant(void* catalog, int variant) {
  return status_of([&] { cu::catalog_set_variant(catalog_of(catalog), variant); });
}

int cs_set_rq(void* catalog, int n, const int* rc, const int* k) {
  return status_of([&] { cu::catalog_set_rq(catalog_of(catalog), n, rc, k); });
}

int cs_set_leaves(void* catalog, int n, const uint8_t* prim, const int16_t* lo, const int16_t* hi) {
  return status_of([&] { cu::catalog_set_leaves(catalog_of(catalog), n, prim, lo, hi); });
}

int cs_set_sched(void* catalog, int K, int R, int n_lvl, const int* lvl_off,
                 const uint16_t* lvl_entry) {
  return status_of(
      [&] { cu::catalog_set_sched(catalog_of(catalog), K, R, n_lvl, lvl_off, lvl_entry); });
}

int cs_set_perm(void* catalog, const int* perm) {
  return status_of([&] { cu::catalog_set_perm(catalog_of(catalog), perm); });
}

void* cs_chunk_create(int W, int n, int n_atoms, const int* atom_off, const uint8_t* atoms,
                      const unsigned long long* bits) {
  return guarded([&]() -> void* { return cu::chunk_create(W, n, n_atoms, atom_off, atoms, bits); },
                 static_cast<void*>(nullptr));
}

float cs_chunk_h2d_ms(void* chunk) { return cu::chunk_h2d_ms(chunk_of(chunk)); }

void cs_chunk_destroy(void* chunk) { cu::chunk_destroy(static_cast<cu::ChunkStore*>(chunk)); }

int cs_match(void* catalog, void* chunk, long long budget, int blocks, int mode, int warps,
             uint32_t* hits_host, int* esc_host, int esc_cap, float* timings_ms) {
  int escapes = 0;
  const int status = status_of([&] {
    escapes = cu::match(catalog_of(catalog), chunk_of(chunk), budget, blocks, mode, warps,
                        hits_host, esc_host, esc_cap, timings_ms);
  });
  return status == cs::kStatusOk ? escapes : status;
}

int cs_match_coo(void* catalog, void* chunk, long long budget, int blocks, int mode, int warps,
                 uint32_t* coo_mol_host, uint16_t* coo_pat_host, int coo_cap, int* esc_host,
                 int esc_cap, float* timings_ms, int* out) {
  return status_of([&] {
    cu::match_coo(catalog_of(catalog), chunk_of(chunk), budget, blocks, mode, warps, coo_mol_host,
                  coo_pat_host, coo_cap, esc_host, esc_cap, timings_ms, out);
  });
}

} // extern "C"
