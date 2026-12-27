// RDKit helpers shared by the two translation units of the library `pack_native` (pack_native.cpp, fallback_native.cpp): the per-thread error
// message, splitting of NUL-joined strings, SMILES / RDKit-binary parsing, per-thread query sets and the substructure test.
#pragma once

#include <GraphMol/GraphMol.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Substruct/SubstructMatch.h>

#include <cstdint>
#include <cstring>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cuda_smarts::rdk {

inline thread_local std::string g_error;

struct Error {
  std::mutex m;
  std::string msg;
  void set(const std::string& s) {
    std::lock_guard<std::mutex> l(m);
    if (msg.empty())
      msg = s;
  }
};

// strings joined by '\0' (n strings, n - 1 separators)
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters): (buffer length, item count) as in the C ABI
inline bool split(const char* buf, int64_t len, int64_t n,
                  std::vector<std::pair<const char*, size_t>>& out) {
  out.clear();
  out.reserve(n);
  if (n == 0)
    return len == 0;
  const char *p = buf, *end = buf + len;
  while (true) {
    const char* q = static_cast<const char*>(memchr(p, 0, end - p));
    if (!q)
      q = end;
    out.emplace_back(p, q - p);
    if (q == end)
      break;
    p = q + 1;
  }
  return (int64_t)out.size() == n;
}

inline std::unique_ptr<RDKit::RWMol> parse(const char* s, size_t len) {
  // Chem.MolFromSmiles with default parameters; a molecule RDKit cannot parse or sanitize gives nullptr
  try {
    return RDKit::v2::SmilesParse::MolFromSmiles(std::string(s, len));
  } catch (const std::exception&) {
    return nullptr;
  }
}

// a pattern list, parsed per thread on first use (one query object per thread: no sharing of recursive-query state)
struct QuerySet {
  std::vector<std::string> smarts;
  std::vector<std::vector<std::unique_ptr<RDKit::RWMol>>> per_thread;
  // NOLINTNEXTLINE(bugprone-easily-swappable-parameters): (thread, pattern) as in every caller
  const RDKit::RWMol& get(int t, int p) {
    auto& v = per_thread[t];
    if (v.empty())
      v.resize(smarts.size());
    if (!v[p]) {
      v[p] = RDKit::v2::SmilesParse::MolFromSmarts(smarts[p]);
      if (!v[p])
        throw std::runtime_error("unparsable SMARTS: " + smarts[p]);
    }
    return *v[p];
  }
  void reserve_threads(int n) {
    if ((int)per_thread.size() < n)
      per_thread.resize(n);
  }
};

inline bool has_match(const RDKit::ROMol& mol, const RDKit::ROMol& q) {
  // Mol.HasSubstructMatch with default parameters
  RDKit::SubstructMatchParameters ps;
  ps.useChirality = false;
  ps.useQueryQueryMatches = false;
  ps.recursionPossible = true;
  ps.uniquify = false;
  ps.maxMatches = 1;
  ps.numThreads = 1;
  return !RDKit::SubstructMatch(mol, q, ps).empty();
}

} // namespace cuda_smarts::rdk
