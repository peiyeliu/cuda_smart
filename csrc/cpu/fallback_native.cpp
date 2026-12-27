// Native RDKit fallback: the (molecule, pattern) pairs the compiled engines do not answer, matched in C++ on OpenMP threads.
// Two entry points, both for SMILES input (fmt 0) and for RDKit binaries (fmt 1, Mol.ToBinary() of our own packed corpus only):
//   cs_fb_whole: whole molecules x a list of patterns;  cs_fb_pairs: listed (molecule, pattern) pairs, grouped by molecule.
// Every error (an unreadable molecule, an exception in a thread) is reported with the index of the molecule; it is never turned into "no match".
// Linked into the RDKit-linked library `pack_native`; `cpu_engine` stays free of RDKit headers.
#include "common/types.hpp"
#include "cpu/internal/rdkit_support.hpp"
#include "cuda_smarts/cpu_c_api.h"

#include <GraphMol/GraphMol.h>
#include <GraphMol/MolPickler.h>
#include <omp.h>

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

namespace cuda_smarts::rdk {
namespace {

inline thread_local int64_t g_error_item = -1;

struct Result {
  std::vector<int64_t> rows;
  std::vector<int32_t> pats;
};

// one input molecule: SMILES (fmt 0) or RDKit binary (fmt 1); throws on an unreadable one
struct Items {
  int fmt = 0;
  std::vector<std::pair<const char*, size_t>> s; // fmt 0: n strings;  fmt 1: [off[i], off[i+1])
  bool init(int f, const char* buf, int64_t len, const int64_t* off, int64_t n) {
    fmt = f;
    if (f == 0)
      return split(buf, len, n, s);
    if (f != 1 || (n > 0 && !off))
      return false;
    s.clear();
    s.reserve(n);
    for (int64_t i = 0; i < n; ++i) {
      if (off[i] < 0 || off[i + 1] < off[i] || off[i + 1] > len)
        return false;
      s.emplace_back(buf + off[i], (size_t)(off[i + 1] - off[i]));
    }
    return true;
  }
  std::unique_ptr<RDKit::ROMol> mol(int64_t i) const {
    if (fmt == 0) {
      auto m = parse(s[i].first, s[i].second);
      if (!m)
        throw std::runtime_error("molecule does not parse");
      return std::unique_ptr<RDKit::ROMol>(m.release());
    }
    if (s[i].second == 0)
      throw std::runtime_error("empty RDKit binary");
    return std::make_unique<RDKit::ROMol>(std::string(s[i].first, s[i].second));
  }
};

struct ThreadError {
  std::mutex m;
  std::string msg;
  int64_t item = -1;
  void set(int64_t i, const std::string& s) {
    std::lock_guard<std::mutex> l(m);
    if (msg.empty()) {
      msg = s;
      item = i;
    }
  }
  bool failed() const { return !msg.empty(); }
};

int fail(const ThreadError& e) {
  g_error = "molecule " + std::to_string(e.item) + ": " + e.msg;
  g_error_item = e.item;
  return -1;
}

} // namespace
} // namespace cuda_smarts::rdk

using namespace cuda_smarts::rdk;

extern "C" {

const char* cs_fb_error(void) { return g_error.c_str(); }
int64_t cs_fb_error_item(void) { return g_error_item; }

// NOLINTBEGIN(bugprone-easily-swappable-parameters): C ABI, the argument order is fixed by the Python wrappers
void* cs_fb_whole(void* qs, int fmt, const char* buf, int64_t len, const int64_t* off, int64_t n,
                  const int32_t* pats, int64_t n_pats, int threads, int64_t* tested,
                  double* cpu_s) {
  QuerySet& q = *static_cast<QuerySet*>(qs);
  threads = std::max(1, threads);
  q.reserve_threads(threads);
  Items it;
  if (!it.init(fmt, buf, len, off, n)) {
    g_error = "input does not hold n molecules";
    g_error_item = -1;
    return nullptr;
  }
  std::vector<std::unique_ptr<RDKit::ROMol>> mols(n);
  std::vector<int32_t> all;
  if (!pats) {
    all.resize(q.smarts.size());
    std::iota(all.begin(), all.end(), 0);
    pats = all.data();
    n_pats = (int64_t)all.size();
  }
  ThreadError err;
  std::vector<double> busy(threads, 0.0);
  std::vector<int64_t> order(n);
  std::vector<std::vector<std::pair<int64_t, int32_t>>> hits(threads);
#pragma omp parallel num_threads(threads)
  {
    const int t = omp_get_thread_num();
    double t0 = omp_get_wtime();
#pragma omp for schedule(dynamic, 16)
    for (int64_t i = 0; i < n; ++i) {
      try {
        mols[i] = it.mol(i);
      } catch (const std::exception& e) {
        err.set(i, e.what());
      }
    }
    busy[t] += omp_get_wtime() - t0;
    // molecule-major order with the larger molecules first; (molecule, pattern) pairs are the unit of work
#pragma omp single
    if (!err.failed()) {
      std::iota(order.begin(), order.end(), 0);
      std::stable_sort(order.begin(), order.end(), [&](int64_t a, int64_t b) {
        return mols[a]->getNumAtoms() > mols[b]->getNumAtoms();
      });
    }
    if (!err.failed()) {
      t0 = omp_get_wtime();
#pragma omp for collapse(2) schedule(dynamic, 8) nowait
      for (int64_t k = 0; k < n; ++k) {
        for (int64_t j = 0; j < n_pats; ++j) {
          const int64_t i = order[k];
          try {
            if (has_match(*mols[i], q.get(t, pats[j])))
              hits[t].emplace_back(i, pats[j]);
          } catch (const std::exception& e) {
            err.set(i, e.what());
          }
        }
      }
      busy[t] += omp_get_wtime() - t0;
    }
  }
  if (err.failed()) {
    fail(err);
    return nullptr;
  }
  auto* r = new Result();
  std::vector<std::pair<int64_t, int32_t>> flat;
  for (auto& v : hits)
    flat.insert(flat.end(), v.begin(), v.end());
  std::sort(flat.begin(), flat.end());
  for (auto& x : flat) {
    r->rows.push_back(x.first);
    r->pats.push_back(x.second);
  }
  if (tested)
    *tested = n * n_pats;
  if (cpu_s)
    *cpu_s = std::accumulate(busy.begin(), busy.end(), 0.0);
  return r;
}

int64_t cs_fb_result_n(void* r) { return (int64_t)static_cast<Result*>(r)->rows.size(); }
void cs_fb_result_copy(void* r, int64_t* rows, int32_t* pats) {
  auto& x = *static_cast<Result*>(r);
  if (x.rows.empty())
    return;
  memcpy(rows, x.rows.data(), x.rows.size() * sizeof(int64_t));
  memcpy(pats, x.pats.data(), x.pats.size() * sizeof(int32_t));
}
void cs_fb_result_free(void* r) { delete static_cast<Result*>(r); }

int cs_fb_pairs(void* qs, int fmt, const char* buf, int64_t len, const int64_t* off, int64_t n,
                const int64_t* pair_off, const int32_t* pats, uint8_t* hit, int threads,
                double* cpu_s) {
  QuerySet& q = *static_cast<QuerySet*>(qs);
  threads = std::max(1, threads);
  q.reserve_threads(threads);
  Items it;
  if (!it.init(fmt, buf, len, off, n)) {
    g_error = "input does not hold n molecules";
    g_error_item = -1;
    return -1;
  }
  // expensive molecules first: most pairs, then the larger input
  std::vector<int64_t> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int64_t a, int64_t b) {
    const int64_t pa = pair_off[a + 1] - pair_off[a], pb = pair_off[b + 1] - pair_off[b];
    return pa != pb ? pa > pb : it.s[a].second > it.s[b].second;
  });
  ThreadError err;
  std::vector<double> busy(threads, 0.0);
#pragma omp parallel num_threads(threads)
  {
    const int t = omp_get_thread_num();
    const double t0 = omp_get_wtime();
#pragma omp for schedule(dynamic, 1) nowait
    for (int64_t k = 0; k < n; ++k) {
      const int64_t i = order[k];
      try {
        if (err.failed())
          continue;
        auto m = it.mol(i);
        for (int64_t p = pair_off[i]; p < pair_off[i + 1]; ++p)
          hit[p] = has_match(*m, q.get(t, pats[p]));
      } catch (const std::exception& e) {
        err.set(i, e.what());
      }
    }
    busy[t] += omp_get_wtime() - t0;
  }
  if (err.failed())
    return fail(err);
  if (cpu_s)
    *cpu_s = std::accumulate(busy.begin(), busy.end(), 0.0);
  return 0;
}

// the earlier SMILES-only entry point, as a wrapper
int cs_pk_match_pairs(void* qs, const char* buf, int64_t len, int64_t n, const int64_t* off,
                      const int32_t* pats, uint8_t* hit, int threads) {
  return cs_fb_pairs(qs, 0, buf, len, nullptr, n, off, pats, hit, threads, nullptr);
}
// NOLINTEND(bugprone-easily-swappable-parameters)
}
