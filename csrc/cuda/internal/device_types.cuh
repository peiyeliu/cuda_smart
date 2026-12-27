// Device-side data layouts shared by every kernel family: the catalog view passed to kernels by value, the
// molecule view over shared memory, and the dynamic shared-memory layout (SharedMemLayout) that the kernels
// and the launch code both use, so the two cannot drift apart.
#pragma once

#include "common/types.hpp"

#include <cuda_runtime.h>

#include <cstddef>
#include <cstdint>

namespace cuda_smarts {
namespace cuda {

struct DevCatalog {
  const int* pred_off;
  const Instr* pred_code;
  const Step* steps;
  const Back* back;
  const int* pat_step_off;
  const uint8_t* pat_ok;
  const Step* rec_steps;
  const Back* rec_back;
  const int* rec_step_off;
  u64* gP;
  size_t gPw; // b2-global: per-block global scratch for the predicate matrix (gPw words per block)
  const int* lvl_off;
  const uint16_t* lvl_entry;
  int n_lvl, nbw, K,
      R; // arms b/c/d: level-ordered schedule (entry<0x8000: predicate, else 0x8000|env)
  const int* cf_off;
  const uint16_t* cf_pred;
  const uint8_t* cf_cnt;
  const uint8_t* pat_natoms;
  const uint8_t* pat_nring; // count filter (arm c)
  const Step* tn_step;
  const Back* tn_back;
  const uint8_t* tn_depth;
  const uint32_t* tn_first;
  const uint16_t* tn_nchild;
  const uint32_t* tn_end_off;
  const uint16_t* tn_end_pat;
  const uint32_t* tn_lo;
  const uint32_t* tn_hi;
  const uint16_t* tn_order;
  const uint16_t* tn_pos;
  const uint32_t* tn_child;
  const int* rq_rc;
  const int* rq_k;
  int n_rq;
  int root_first, root_n, n_sup; // trie (arm d)
  unsigned long long* stats;
  int phase,
      f1; // diagnostics: stats[0]=pattern DFS steps [1]=env steps [2]=pairs pruned by filter [3]=pairs considered; phase 1=P only,2=+filter,0=full; f1=budget semantics (per root atom)
  const int* perm; // scheduling order of patterns (position -> pattern id)
  const int* pat_rec_off;
  const int* pat_rec; // per pattern: environments needed, dependency order
  const uint8_t* leaf_prim;
  const int16_t* leaf_lo;
  const int16_t* leaf_hi;
  int n_leaf; // b2-nodedup-sl: unique (prim, lo, hi) leaves; Instr.pad = leaf id
  int M;
};

/// A molecule tile in shared memory: atoms and adjacency [atom][kAdjRows][W].
template <int W> struct Mol {
  const uint8_t* atoms;
  const u64* adj;
  int n;
}; // shared memory; adj = [atom][6][W]

/// Dynamic shared memory of one block, in bytes (all sizes for word width W, 64 atoms per word).
///
/// Layout, in order: adjacency tile [atom][kAdjRows][W] u64, atom records [atom] x kAtomBytes, then the
/// kernel-specific region: per-warp recursive environments, per-warp step bit sets, or the predicate matrix.
struct SharedMemLayout {
  /// Molecule capacity of the tile.
  __host__ __device__ static constexpr int max_atoms(int W) { return kAtomsPerWord * W; }
  /// Adjacency tile; it starts the block's dynamic shared memory.
  __host__ __device__ static constexpr std::size_t adj_bytes(int W) {
    return static_cast<std::size_t>(max_atoms(W)) * kAdjRows * W * 8;
  }
  /// Offset of the atom records (directly after the adjacency tile).
  __host__ __device__ static constexpr std::size_t atoms_offset(int W) { return adj_bytes(W); }
  /// Offset of the kernel-specific region (directly after the atom records).
  __host__ __device__ static constexpr std::size_t region_offset(int W) {
    return atoms_offset(W) + static_cast<std::size_t>(max_atoms(W)) * kAtomBytes;
  }
  /// Molecule tile alone (the "base" of every launch).
  __host__ __device__ static constexpr std::size_t base_bytes(int W) { return region_offset(W); }
  /// Recursive environments of one warp: kMaxRec bit sets of W words.
  __host__ __device__ static constexpr std::size_t env_bytes(int W) {
    return static_cast<std::size_t>(kMaxRec) * W * 8;
  }
  /// Per-warp step bit sets (mode 10): kMaxSteps bit sets of W words for each of `warps` warps.
  __host__ __device__ static constexpr std::size_t step_sets_bytes(int W, int warps) {
    return static_cast<std::size_t>(warps) * kMaxSteps * W * 8;
  }
  /// Predicate matrix [atom][nbw] of 64-bit words (modes 2-5).
  __host__ __device__ static constexpr std::size_t pred_matrix_bytes(int W, int nbw) {
    return static_cast<std::size_t>(kAtomsPerWord) * W * nbw * 8;
  }
  /// Transposed predicate matrix [K + R][W] (modes 6-9).
  __host__ __device__ static constexpr std::size_t pred_matrix_t_bytes(int W, int K, int R) {
    return static_cast<std::size_t>(K + R) * W * 8;
  }
  /// Offset of the per-warp step bit sets, after `warps` warps' environments (mode 10).
  __host__ __device__ static constexpr std::size_t step_sets_offset(int W, int warps) {
    return region_offset(W) + static_cast<std::size_t>(warps) * env_bytes(W);
  }
};

} // namespace cuda
} // namespace cuda_smarts
