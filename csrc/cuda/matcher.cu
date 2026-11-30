// GPU matcher: host C API (ctypes, python/cuda_smarts/gpu.py), device buffer pool, kernel selection and launch, hit compaction.
// Single translation unit: the kernel families are in the kernel_*.cuh files included here.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <type_traits>
#include <algorithm>
#include "kernel_common.cuh"
#include "kernel_pair.cuh"
#include "kernel_warp.cuh"
#include "kernel_bitmatrix.cuh"
#include "kernel_trie.cuh"

#define CK(x)                                                                                                                              \
  do {                                                                                                                                     \
    cudaError_t e_ = (x);                                                                                                                  \
    if (e_ != cudaSuccess) {                                                                                                               \
      fprintf(stderr, "CUDA %s:%d %s\n", __FILE__, __LINE__, cudaGetErrorString(e_));                                                      \
      return -1;                                                                                                                           \
    }                                                                                                                                      \
  } while (0)

// ------------------------------------------------------------------ host C API (ctypes)
struct Catalog {
  DevCatalog d;
  void* bufs[48];
  int nb;
};
struct Chunk {
  int W, n, n_atoms;
  int* atom_off;
  uint8_t* atoms;
  u64* bits;
  float h2d_ms;
};

static void* dup_dev(const void* h, size_t bytes) {
  void* d = nullptr;
  if (bytes == 0)
    bytes = 4;
  if (cudaMalloc(&d, bytes) != cudaSuccess)
    return nullptr;
  if (h)
    cudaMemcpy(d, h, bytes, cudaMemcpyHostToDevice);
  return d;
}

extern "C" {
int cs_set_filter(void* p, const int* cf_off, int n_cf, const uint16_t* cf_pred, const uint8_t* cf_cnt, const uint8_t* natoms,
                  const uint8_t* nring) {
  Catalog* c = (Catalog*)p;
  int M = c->d.M;
  c->d.cf_off = (const int*)dup_dev(cf_off, (size_t)(M + 1) * 4);
  c->d.cf_pred = (const uint16_t*)dup_dev(cf_pred, (size_t)n_cf * 2 + 2);
  c->d.cf_cnt = (const uint8_t*)dup_dev(cf_cnt, (size_t)n_cf + 1);
  c->d.pat_natoms = (const uint8_t*)dup_dev(natoms, M);
  c->d.pat_nring = (const uint8_t*)dup_dev(nring, M);
  c->bufs[c->nb++] = (void*)c->d.cf_off;
  c->bufs[c->nb++] = (void*)c->d.cf_pred;
  c->bufs[c->nb++] = (void*)c->d.cf_cnt;
  c->bufs[c->nb++] = (void*)c->d.pat_natoms;
  c->bufs[c->nb++] = (void*)c->d.pat_nring;
  return 0;
}
int cs_set_trie(void* p, int N, int root_first, int root_n, int n_sup, const void* step, int n_back, const void* back, const uint8_t* depth,
                const uint32_t* first, const uint16_t* nchild, const uint32_t* end_off, int n_end, const uint16_t* end_pat,
                const uint32_t* lo, const uint32_t* hi, const uint16_t* order, const uint16_t* pos, int M, const uint32_t* child,
                int n_child) {
  Catalog* c = (Catalog*)p;
  DevCatalog& d = c->d;
  d.root_first = root_first;
  d.root_n = root_n;
  d.n_sup = n_sup;
  void** b = c->bufs + c->nb;
  b[0] = dup_dev(step, (size_t)N * 8);
  b[1] = dup_dev(back, (size_t)n_back * 4 + 4);
  b[2] = dup_dev(depth, N);
  b[3] = dup_dev(first, (size_t)N * 4);
  b[4] = dup_dev(nchild, (size_t)N * 2);
  b[5] = dup_dev(end_off, (size_t)(N + 1) * 4);
  b[6] = dup_dev(end_pat, (size_t)n_end * 2 + 2);
  b[7] = dup_dev(lo, (size_t)N * 4);
  b[8] = dup_dev(hi, (size_t)N * 4);
  b[9] = dup_dev(order, (size_t)n_sup * 2);
  b[10] = dup_dev(pos, (size_t)M * 2);
  b[11] = dup_dev(child, (size_t)n_child * 4);
  c->nb += 12;
  d.tn_child = (const uint32_t*)b[11];
  d.tn_step = (const Step*)b[0];
  d.tn_back = (const Back*)b[1];
  d.tn_depth = (const uint8_t*)b[2];
  d.tn_first = (const uint32_t*)b[3];
  d.tn_nchild = (const uint16_t*)b[4];
  d.tn_end_off = (const uint32_t*)b[5];
  d.tn_end_pat = (const uint16_t*)b[6];
  d.tn_lo = (const uint32_t*)b[7];
  d.tn_hi = (const uint32_t*)b[8];
  d.tn_order = (const uint16_t*)b[9];
  d.tn_pos = (const uint16_t*)b[10];
  return 0;
}
int cs_set_debug(void* p, int phase, int f1, int stats_on) {
  Catalog* c = (Catalog*)p;
  c->d.phase = phase;
  c->d.f1 = f1;
  if (stats_on && !c->d.stats) {
    void* b = nullptr;
    cudaMalloc(&b, 32);
    cudaMemset(b, 0, 32);
    c->d.stats = (unsigned long long*)b;
    c->bufs[c->nb++] = b;
  }
  if (!stats_on)
    c->d.stats = nullptr;
  if (c->d.stats)
    cudaMemset(c->d.stats, 0, 32);
  return 0;
}
int cs_get_stats(void* p, unsigned long long* out) {
  Catalog* c = (Catalog*)p;
  if (!c->d.stats)
    return -1;
  cudaMemcpy(out, c->d.stats, 32, cudaMemcpyDeviceToHost);
  return 0;
}
int cs_set_rq(void* p, int n, const int* rc, const int* k) {
  Catalog* c = (Catalog*)p;
  c->d.n_rq = n;
  c->d.rq_rc = (const int*)dup_dev(rc, (size_t)n * 4);
  c->d.rq_k = (const int*)dup_dev(k, (size_t)n * 4);
  c->bufs[c->nb++] = (void*)c->d.rq_rc;
  c->bufs[c->nb++] = (void*)c->d.rq_k;
  return 0;
}
int cs_set_leaves(void* p, int n, const uint8_t* prim, const int16_t* lo, const int16_t* hi) {
  Catalog* c = (Catalog*)p;
  c->d.n_leaf = n;
  c->d.leaf_prim = (const uint8_t*)(c->bufs[c->nb++] = dup_dev(prim, (size_t)n));
  c->d.leaf_lo = (const int16_t*)(c->bufs[c->nb++] = dup_dev(lo, (size_t)n * 2));
  c->d.leaf_hi = (const int16_t*)(c->bufs[c->nb++] = dup_dev(hi, (size_t)n * 2));
  return 0;
}
int cs_set_sched(void* p, int K, int R, int n_lvl, const int* lvl_off, const uint16_t* lvl_entry) {
  Catalog* c = (Catalog*)p;
  c->d.K = K;
  c->d.R = R;
  c->d.n_lvl = n_lvl;
  c->d.nbw = (K + R + 63) / 64;
  c->d.lvl_off = (const int*)dup_dev(lvl_off, (size_t)(n_lvl + 1) * 4);
  c->d.lvl_entry = (const uint16_t*)dup_dev(lvl_entry, (size_t)lvl_off[n_lvl] * 2);
  c->bufs[c->nb++] = (void*)c->d.lvl_off;
  c->bufs[c->nb++] = (void*)c->d.lvl_entry;
  return 0;
}
int cs_set_perm(void* p, const int* perm) {
  Catalog* c = (Catalog*)p;
  cudaMemcpy((void*)c->d.perm, perm, (size_t)c->d.M * 4, cudaMemcpyHostToDevice);
  return 0;
}
int cs_set_device(int dev) { return cudaSetDevice(dev) == cudaSuccess ? 0 : -1; }

// sizes: counts of elements. See INTERFACE.md.
void* cs_catalog_create(int M, int K, int n_code, const int* pred_off, const void* pred_code, int n_steps, const void* steps, int n_back,
                        const void* back, const int* pat_step_off, const uint8_t* pat_ok, int R, int n_rsteps, const void* rec_steps,
                        int n_rback, const void* rec_back, const int* rec_step_off, int n_prec, const int* pat_rec_off,
                        const int* pat_rec) {
  Catalog* c = new Catalog();
  memset(&c->d, 0, sizeof(c->d));
  c->d.M = M;
  c->d.f1 = 1;
  int i = 0;
  c->d.pred_off = (const int*)(c->bufs[i++] = dup_dev(pred_off, (size_t)(K + 1) * 4));
  c->d.pred_code = (const Instr*)(c->bufs[i++] = dup_dev(pred_code, (size_t)n_code * 8));
  c->d.steps = (const Step*)(c->bufs[i++] = dup_dev(steps, (size_t)n_steps * 8));
  c->d.back = (const Back*)(c->bufs[i++] = dup_dev(back, (size_t)n_back * 4));
  c->d.pat_step_off = (const int*)(c->bufs[i++] = dup_dev(pat_step_off, (size_t)(M + 1) * 4));
  c->d.pat_ok = (const uint8_t*)(c->bufs[i++] = dup_dev(pat_ok, (size_t)M));
  c->d.rec_steps = (const Step*)(c->bufs[i++] = dup_dev(rec_steps, (size_t)n_rsteps * 8));
  c->d.rec_back = (const Back*)(c->bufs[i++] = dup_dev(rec_back, (size_t)n_rback * 4));
  c->d.rec_step_off = (const int*)(c->bufs[i++] = dup_dev(rec_step_off, (size_t)(R + 1) * 4));
  c->d.pat_rec_off = (const int*)(c->bufs[i++] = dup_dev(pat_rec_off, (size_t)(M + 1) * 4));
  c->d.pat_rec = (const int*)(c->bufs[i++] = dup_dev(pat_rec, (size_t)n_prec * 4));
  {
    std::vector<int> id(M);
    for (int j = 0; j < M; ++j)
      id[j] = j;
    c->d.perm = (const int*)(c->bufs[i++] = dup_dev(id.data(), (size_t)M * 4));
  }
  c->nb = i;
  for (int j = 0; j < i; ++j)
    if (!c->bufs[j])
      return nullptr;
  return c;
}
void cs_catalog_destroy(void* p) {
  Catalog* c = (Catalog*)p;
  for (int i = 0; i < c->nb; ++i)
    cudaFree(c->bufs[i]);
  delete c;
}

} // extern "C" (host API part 1)

// ---- device buffer pool: power-of-two size classes, never cudaFree after warm-up (cudaFree synchronises the device)
#include <map>
#include <mutex>
static std::multimap<size_t, void*> g_pool;
static std::mutex g_pool_mu;
static size_t cls(size_t b) {
  size_t c = 1 << 16;
  while (c < b)
    c <<= 1;
  return c;
}
static void* pool_alloc(size_t bytes) {
  const size_t c = cls(bytes);
  {
    std::lock_guard<std::mutex> l(g_pool_mu);
    auto it = g_pool.find(c);
    if (it != g_pool.end()) {
      void* p = it->second;
      g_pool.erase(it);
      return p;
    }
  }
  void* p = nullptr;
  if (cudaMalloc(&p, c) != cudaSuccess)
    return nullptr;
  return p;
}
static void pool_free(void* p, size_t bytes) {
  if (!p)
    return;
  std::lock_guard<std::mutex> l(g_pool_mu);
  g_pool.emplace(cls(bytes), p);
}
static void* pool_dup(const void* h, size_t bytes) {
  void* d = pool_alloc(bytes ? bytes : 4);
  if (d && h && bytes)
    cudaMemcpy(d, h, bytes, cudaMemcpyHostToDevice);
  return d;
}

extern "C" {
void* cs_chunk_create(int W, int n, int n_atoms, const int* atom_off, const uint8_t* atoms, const u64* bits) {
  Chunk* k = new Chunk();
  k->W = W;
  k->n = n;
  k->n_atoms = n_atoms;
  cudaEvent_t e0, e1;
  cudaEventCreate(&e0);
  cudaEventCreate(&e1);
  cudaEventRecord(e0);
  k->atom_off = (int*)pool_dup(atom_off, (size_t)(n + 1) * 4);
  k->atoms = (uint8_t*)pool_dup(atoms, (size_t)n_atoms * 16);
  k->bits = (u64*)pool_dup(bits, (size_t)n_atoms * 6 * W * 8);
  cudaEventRecord(e1);
  cudaEventSynchronize(e1);
  cudaEventElapsedTime(&k->h2d_ms, e0, e1);
  cudaEventDestroy(e0);
  cudaEventDestroy(e1);
  if (!k->atom_off || !k->atoms || !k->bits)
    return nullptr;
  return k;
}
float cs_chunk_h2d_ms(void* p) { return ((Chunk*)p)->h2d_ms; }
void cs_chunk_destroy(void* p) {
  Chunk* k = (Chunk*)p;
  pool_free(k->atom_off, (size_t)(k->n + 1) * 4);
  pool_free(k->atoms, (size_t)k->n_atoms * 16);
  pool_free(k->bits, (size_t)k->n_atoms * 6 * k->W * 8);
  delete k;
}
}

static thread_local void* tl_scratch = nullptr;
static thread_local size_t tl_scratch_bytes = 0;
static int launch_match(Catalog* cat, Chunk* ch, long long budget, int blocks, int mode, int warps, uint32_t* d_hits, int2* d_esc, int* d_n,
                        int esc_cap) {
  DevCatalog dcat = cat->d;
  const int hw = 2 * ((cat->d.M + 63) / 64);
  const int g = blocks > 0 ? blocks : (ch->n < 65535 * 4 ? ch->n : 65535 * 4);
  const size_t base = (size_t)64 * ch->W * (6 * ch->W * 8 + 16);
  // static per-block tables of the count-filter / trie kernels: s_cnt[1024] (predicate ids) and s_hit/s_over/s_res[kBW=40] (<= 1280 trie patterns)
  if ((mode == 3 || mode == 4 || mode == 6 || mode == 9) && cat->d.K > 1024) {
    fprintf(
        stderr,
        "cuda_smarts: catalog has %d predicate bits; the count-filter kernels hold at most 1024 (split the catalog into sub-catalogs or use a non-filter mode)\n",
        cat->d.K);
    return -1;
  }
  if ((mode == 4 || mode == 5 || mode == 6 || mode == 7) && cat->d.n_sup > 1280) {
    fprintf(stderr, "cuda_smarts: trie arms hold at most 1280 patterns per catalog (%d given); split the catalog\n", cat->d.n_sup);
    return -1;
  }
  // an unknown mode, or an unsupported warps value or word width, is an error (it used to run silently with another kernel instantiation)
  if (mode < 0 || mode > 13) {
    fprintf(stderr, "cuda_smarts: unknown kernel mode %d (known modes: 0-13)\n", mode);
    return -1;
  }
  const bool pair = mode == 1; // the pair kernel
  if (pair ? !(warps == 1 || warps == 2 || warps == 4 || warps == 8) : !(warps == 4 || warps == 8 || warps == 16)) {
    fprintf(stderr, "cuda_smarts: mode %d supports warps per block in {%s}, got %d\n", mode, pair ? "1,2,4,8" : "4,8,16", warps);
    return -1;
  }
  if (mode != 13 && !(ch->W == 1 || ch->W == 2 || ch->W == 4)) {
    fprintf(stderr, "cuda_smarts: mode %d supports word widths W in {1,2,4}, got %d (mode 13 takes W up to 16)\n", mode, ch->W);
    return -1;
  }
  bool too_big = false; // requested dynamic shared memory exceeds this device's per-block opt-in limit
  auto go = [&](auto kern, size_t sm, int nw) {
    int dev = 0, optin = 0;
    cudaGetDevice(&dev);
    cudaDeviceGetAttribute(&optin, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev);
    if ((long long)sm > (long long)optin) {
      fprintf(stderr,
              "cuda_smarts: launch needs %zu B dynamic shared memory but device %d allows %d B per block (opt-in); "
              "use fewer warps, a smaller word width W, a deduplicated catalog, or the global-memory predicate matrix (mode b2-global)\n",
              sm, dev, optin);
      too_big = true;
      return;
    }
    cudaFuncSetAttribute((const void*)kern, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)sm);
    kern<<<g, nw * 32, sm>>>(dcat, ch->n, ch->atom_off, ch->atoms, ch->bits, d_hits, hw, budget, d_esc, d_n, esc_cap);
  };
  const int nw = warps;
  if (mode == 13) { // b2-big: global-memory molecule tile, any W in {1,2,4,8,16}; no count filter, no trie
    auto big = [&](auto wtag) {
      constexpr int WW = decltype(wtag)::value;
      auto gp = [&](auto kern, int nwk) {
        int occ = 0, nsm = 0;
        cudaOccupancyMaxActiveBlocksPerMultiprocessor(&occ, kern, nwk * 32, 0);
        cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, 0);
        const int gg = std::min(ch->n, nsm * (occ > 0 ? occ : 1));
        const size_t pw = (size_t)(cat->d.K + cat->d.R) * WW;
        tl_scratch_bytes = (size_t)gg * pw * 8;
        tl_scratch = pool_alloc(tl_scratch_bytes);
        dcat.gP = (u64*)tl_scratch;
        dcat.gPw = pw;
        kern<<<gg, nwk * 32, 0>>>(dcat, ch->n, ch->atom_off, ch->atoms, ch->bits, d_hits, hw, budget, d_esc, d_n, esc_cap);
      };
      if (nw == 4)
        gp(match_kernel_b2big<WW, 4>, 4);
      else if (nw == 16)
        gp(match_kernel_b2big<WW, 16>, 16);
      else
        gp(match_kernel_b2big<WW, 8>, 8);
    };
    switch (ch->W) {
    case 1:
      big(std::integral_constant<int, 1>());
      break;
    case 2:
      big(std::integral_constant<int, 2>());
      break;
    case 4:
      big(std::integral_constant<int, 4>());
      break;
    case 8:
      big(std::integral_constant<int, 8>());
      break;
    case 16:
      big(std::integral_constant<int, 16>());
      break;
    default:
      fprintf(stderr, "cuda_smarts: mode b2-big supports W in {1,2,4,8,16}, got %d\n", ch->W);
      return -1;
    }
    CK(cudaGetLastError());
    return 0;
  }
  const size_t rbs = (size_t)kMaxRec * ch->W * 8;
  const size_t pbs = (size_t)64 * ch->W * cat->d.nbw * 8, pbs2 = (size_t)(cat->d.K + cat->d.R) * ch->W * 8;
  auto sel = [&](auto wtag) {
    constexpr int WW = decltype(wtag)::value;
    if (mode == 11) { // b2-global: persistent blocks, predicate matrix in per-block global scratch (same transposed layout as b2)
      auto gp = [&](auto kern, int nwk) {
        cudaFuncSetAttribute((const void*)kern, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)base);
        int occ = 0, nsm = 0;
        cudaOccupancyMaxActiveBlocksPerMultiprocessor(&occ, kern, nwk * 32, base);
        cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, 0);
        const int gg = std::min(ch->n, nsm * (occ > 0 ? occ : 1));
        const size_t pw = (size_t)(cat->d.K + cat->d.R) * WW;
        tl_scratch_bytes = (size_t)gg * pw * 8;
        tl_scratch = pool_alloc(tl_scratch_bytes);
        dcat.gP = (u64*)tl_scratch;
        dcat.gPw = pw;
        kern<<<gg, nwk * 32, base>>>(dcat, ch->n, ch->atom_off, ch->atoms, ch->bits, d_hits, hw, budget, d_esc, d_n, esc_cap);
      };
      if (nw == 4)
        gp(match_kernel_b2<WW, 4, false, true>, 4);
      else if (nw == 16)
        gp(match_kernel_b2<WW, 16, false, true>, 16);
      else
        gp(match_kernel_b2<WW, 8, false, true>, 8);
    } else if (
        mode ==
        12) { // b2-nodedup-sl: per-occurrence predicates/environments (no-dedup catalog) reading shared leaf bitsets; same global-memory P layout as b2-global
      auto gp = [&](auto kern, int nwk) {
        cudaFuncSetAttribute((const void*)kern, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)base);
        int occ = 0, nsm = 0;
        cudaOccupancyMaxActiveBlocksPerMultiprocessor(&occ, kern, nwk * 32, base);
        cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, 0);
        const int gg = std::min(ch->n, nsm * (occ > 0 ? occ : 1));
        const size_t pw = (size_t)(cat->d.K + cat->d.R + cat->d.n_leaf) * WW;
        tl_scratch_bytes = (size_t)gg * pw * 8;
        tl_scratch = pool_alloc(tl_scratch_bytes);
        dcat.gP = (u64*)tl_scratch;
        dcat.gPw = pw;
        kern<<<gg, nwk * 32, base>>>(dcat, ch->n, ch->atom_off, ch->atoms, ch->bits, d_hits, hw, budget, d_esc, d_n, esc_cap);
      };
      if (nw == 4)
        gp(match_kernel_b2sl<WW, 4, false, true>, 4);
      else if (nw == 16)
        gp(match_kernel_b2sl<WW, 16, false, true>, 16);
      else
        gp(match_kernel_b2sl<WW, 8, false, true>, 8);
    } else if (mode == 2) {
      if (nw == 4)
        go(match_kernel_b<WW, 4, false>, base + pbs, 4);
      else if (nw == 16)
        go(match_kernel_b<WW, 16, false>, base + pbs, 16);
      else
        go(match_kernel_b<WW, 8, false>, base + pbs, 8);
    } else if (mode == 4) {
      if (nw == 4)
        go(match_kernel_d<WW, 4, true>, base + pbs, 4);
      else if (nw == 16)
        go(match_kernel_d<WW, 16, true>, base + pbs, 16);
      else
        go(match_kernel_d<WW, 8, true>, base + pbs, 8);
    } else if (mode == 8) {
      if (nw == 4)
        go(match_kernel_b2<WW, 4, false>, base + pbs2, 4);
      else if (nw == 16)
        go(match_kernel_b2<WW, 16, false>, base + pbs2, 16);
      else
        go(match_kernel_b2<WW, 8, false>, base + pbs2, 8);
    } else if (mode == 9) {
      if (nw == 4)
        go(match_kernel_b2<WW, 4, true>, base + pbs2, 4);
      else if (nw == 16)
        go(match_kernel_b2<WW, 16, true>, base + pbs2, 16);
      else
        go(match_kernel_b2<WW, 8, true>, base + pbs2, 8);
    } else if (mode == 6) {
      if (nw == 4)
        go(match_kernel_d2<WW, 4, true>, base + pbs2, 4);
      else if (nw == 16)
        go(match_kernel_d2<WW, 16, true>, base + pbs2, 16);
      else
        go(match_kernel_d2<WW, 8, true>, base + pbs2, 8);
    } else if (mode == 7) {
      if (nw == 4)
        go(match_kernel_d2<WW, 4, false>, base + pbs2, 4);
      else if (nw == 16)
        go(match_kernel_d2<WW, 16, false>, base + pbs2, 16);
      else
        go(match_kernel_d2<WW, 8, false>, base + pbs2, 8);
    } else if (mode == 5) {
      if (nw == 4)
        go(match_kernel_d<WW, 4, false>, base + pbs, 4);
      else if (nw == 16)
        go(match_kernel_d<WW, 16, false>, base + pbs, 16);
      else
        go(match_kernel_d<WW, 8, false>, base + pbs, 8);
    } else if (mode == 3) {
      if (nw == 4)
        go(match_kernel_b<WW, 4, true>, base + pbs, 4);
      else if (nw == 16)
        go(match_kernel_b<WW, 16, true>, base + pbs, 16);
      else
        go(match_kernel_b<WW, 8, true>, base + pbs, 8);
    } else if (mode == 10) {
      const size_t pm = (size_t)nw * kMaxSteps * ch->W * 8;
      if (nw == 4)
        go(match_kernel_a0p<WW, 4>, base + 4 * rbs + pm, 4);
      else if (nw == 16)
        go(match_kernel_a0p<WW, 16>, base + 16 * rbs + pm, 16);
      else
        go(match_kernel_a0p<WW, 8>, base + 8 * rbs + pm, 8);
    } else if (mode == 0) {
      if (nw == 4)
        go(match_kernel_a0<WW, 4>, base + 4 * rbs, 4);
      else if (nw == 16)
        go(match_kernel_a0<WW, 16>, base + 16 * rbs, 16);
      else
        go(match_kernel_a0<WW, 8>, base + 8 * rbs, 8);
    } else {
      if (nw == 1)
        go(match_kernel<WW, 1>, base, 1);
      else if (nw == 2)
        go(match_kernel<WW, 2>, base, 2);
      else if (nw == 8)
        go(match_kernel<WW, 8>, base, 8);
      else
        go(match_kernel<WW, 4>, base, 4);
    }
  };
  if (ch->W == 1)
    sel(std::integral_constant<int, 1>());
  else if (ch->W == 2)
    sel(std::integral_constant<int, 2>());
  else
    sel(std::integral_constant<int, 4>());
  if (too_big)
    return -2;
  CK(cudaGetLastError());
  return 0;
}

// hits -> COO on the device: one thread per (molecule, word), atomic append of (mol, pattern)
__global__ void compact_hits(const uint32_t* hits, int n, int hw, int M, uint32_t* coo_mol, uint16_t* coo_pat, int* cnt, int cap) {
  for (size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < (size_t)n * hw; i += (size_t)gridDim.x * blockDim.x) {
    uint32_t w = hits[i];
    const int base = (int)(i % hw) * 32, mol = (int)(i / hw);
    while (w) {
      const int b = __ffs(w) - 1;
      w &= w - 1;
      const int p = base + b;
      if (p < M) {
        const int k = atomicAdd(cnt, 1);
        if (k < cap) {
          coo_mol[k] = mol;
          coo_pat[k] = (uint16_t)p;
        }
      }
    }
  }
}

extern "C" {
// sync match; hits_host: uint32[n * 2*ceil(M/64)]; escapes_host: int32[esc_cap*2]. timings_ms[0]=kernel,[1]=d2h. returns #escapes (or -1)
int cs_match(void* catp, void* chp, long long budget, int blocks, int mode, int warps, uint32_t* hits_host, int* esc_host, int esc_cap,
             float* timings_ms) {
  Catalog* cat = (Catalog*)catp;
  Chunk* ch = (Chunk*)chp;
  const int M = cat->d.M, hw = 2 * ((M + 63) / 64);
  const size_t hb = (size_t)ch->n * hw * 4;
  uint32_t* d_hits = (uint32_t*)pool_alloc(hb);
  int2* d_esc = (int2*)pool_alloc((size_t)esc_cap * 8);
  int* d_n = (int*)pool_alloc(4);
  if (!d_hits || !d_esc || !d_n)
    return -1;
  CK(cudaMemset(d_n, 0, 4));
  CK(cudaMemset(d_hits, 0, hb));
  cudaEvent_t e0, e1, e2;
  cudaEventCreate(&e0);
  cudaEventCreate(&e1);
  cudaEventCreate(&e2);
  cudaEventRecord(e0);
  if (launch_match(cat, ch, budget, blocks, mode, warps, d_hits, d_esc, d_n, esc_cap))
    return -1;
  cudaEventRecord(e1);
  int nesc = 0;
  CK(cudaMemcpy(&nesc, d_n, 4, cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(hits_host, d_hits, hb, cudaMemcpyDeviceToHost));
  const int ncp = nesc < esc_cap ? nesc : esc_cap;
  if (ncp > 0)
    CK(cudaMemcpy(esc_host, d_esc, (size_t)ncp * 8, cudaMemcpyDeviceToHost));
  cudaEventRecord(e2);
  cudaEventSynchronize(e2);
  float k = 0, t = 0;
  cudaEventElapsedTime(&k, e0, e1);
  cudaEventElapsedTime(&t, e1, e2);
  if (timings_ms) {
    timings_ms[0] = k;
    timings_ms[1] = t;
  }
  if (tl_scratch) {
    pool_free(tl_scratch, tl_scratch_bytes);
    tl_scratch = nullptr;
  }
  pool_free(d_hits, hb);
  pool_free(d_esc, (size_t)esc_cap * 8);
  pool_free(d_n, 4);
  cudaEventDestroy(e0);
  cudaEventDestroy(e1);
  cudaEventDestroy(e2);
  return nesc;
}

// H0 path: hits compacted to COO on the device (only hit pairs cross PCIe). out[0]=#coo (may exceed coo_cap -> caller retries with a larger cap), out[1]=#escapes. returns 0 / -1.
int cs_match_coo(void* catp, void* chp, long long budget, int blocks, int mode, int warps, uint32_t* coo_mol_host, uint16_t* coo_pat_host,
                 int coo_cap, int* esc_host, int esc_cap, float* timings_ms, int* out) {
  Catalog* cat = (Catalog*)catp;
  Chunk* ch = (Chunk*)chp;
  const int M = cat->d.M, hw = 2 * ((M + 63) / 64);
  const size_t hb = (size_t)ch->n * hw * 4;
  uint32_t* d_hits = (uint32_t*)pool_alloc(hb);
  int2* d_esc = (int2*)pool_alloc((size_t)esc_cap * 8);
  int* d_cnt = (int*)pool_alloc(8);
  uint32_t* d_cm = (uint32_t*)pool_alloc((size_t)coo_cap * 4);
  uint16_t* d_cp = (uint16_t*)pool_alloc((size_t)coo_cap * 2);
  if (!d_hits || !d_esc || !d_cnt || !d_cm || !d_cp)
    return -1;
  CK(cudaMemset(d_cnt, 0, 8));
  CK(cudaMemset(d_hits, 0, hb));
  cudaEvent_t e0, e1, e2;
  cudaEventCreate(&e0);
  cudaEventCreate(&e1);
  cudaEventCreate(&e2);
  cudaEventRecord(e0);
  if (launch_match(cat, ch, budget, blocks, mode, warps, d_hits, d_esc, d_cnt, esc_cap))
    return -1;
  compact_hits<<<512, 256>>>(d_hits, ch->n, hw, M, d_cm, d_cp, d_cnt + 1, coo_cap);
  CK(cudaGetLastError());
  cudaEventRecord(e1);
  int cn[2] = {0, 0};
  CK(cudaMemcpy(cn, d_cnt, 8, cudaMemcpyDeviceToHost)); // [0] escapes, [1] coo count
  const int nc = cn[1] < coo_cap ? cn[1] : coo_cap, ne = cn[0] < esc_cap ? cn[0] : esc_cap;
  if (nc > 0) {
    CK(cudaMemcpy(coo_mol_host, d_cm, (size_t)nc * 4, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(coo_pat_host, d_cp, (size_t)nc * 2, cudaMemcpyDeviceToHost));
  }
  if (ne > 0)
    CK(cudaMemcpy(esc_host, d_esc, (size_t)ne * 8, cudaMemcpyDeviceToHost));
  cudaEventRecord(e2);
  cudaEventSynchronize(e2);
  float k = 0, t = 0;
  cudaEventElapsedTime(&k, e0, e1);
  cudaEventElapsedTime(&t, e1, e2);
  if (timings_ms) {
    timings_ms[0] = k;
    timings_ms[1] = t;
  }
  out[0] = cn[1];
  out[1] = cn[0];
  if (tl_scratch) {
    pool_free(tl_scratch, tl_scratch_bytes);
    tl_scratch = nullptr;
  }
  pool_free(d_hits, hb);
  pool_free(d_esc, (size_t)esc_cap * 8);
  pool_free(d_cnt, 8);
  pool_free(d_cm, (size_t)coo_cap * 4);
  pool_free(d_cp, (size_t)coo_cap * 2);
  cudaEventDestroy(e0);
  cudaEventDestroy(e1);
  cudaEventDestroy(e2);
  return 0;
}
}
