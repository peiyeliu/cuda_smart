// Native packer: SMILES -> the arrays of the .cspk sections (python/cuda_smarts/pack.py is the reference; the two are compared byte by
// byte), RDKit parsing in C++ on OpenMP threads, and (optional) RDKit substructure matches on the molecules parsed here (the patterns
// and molecules the compiled path does not answer). Links the RDKit of the Python `rdkit` package's own environment.
// C API for ctypes (the GIL is released during every call). Functions return < 0 on error; cs_pk_error() gives the message.
#include "common/types.hpp"
#include "cpu/internal/rdkit_support.hpp"
#include "cuda_smarts/cpu_c_api.h"

#include <GraphMol/GraphMol.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/versions.h>
#include <omp.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#ifndef CS_RDKIT_BUILD_VERSION
#error "compile with -DCS_RDKIT_BUILD_VERSION=\"<version of the RDKit headers>\""
#endif

namespace cuda_smarts {
namespace pack {
namespace {

using namespace cuda_smarts::rdk;

struct AtomRec { // ATOM_DTYPE of pack.py
  uint8_t Z, degree, total_degree, total_H, implicit_H, h_atom;
  int8_t charge;
  uint8_t total_valence, flags, ring_count, min_ring, ring_bonds, hybrid, hetero_nbrs,
      aliph_hetero_nbrs, isotope;
};
static_assert(sizeof(AtomRec) == kAtomBytes, "AtomRec layout");

struct Chunk {
  std::vector<std::unique_ptr<RDKit::RWMol>> mols;
  std::vector<int8_t>
      cls; // -1 invalid, 0 outside the packed format (RDKit only), 1 / 2 / 4 = words per adjacency row
  std::vector<std::string> blobs;
  std::vector<int64_t> hit_row;
  std::vector<int32_t> hit_pat;
};

uint8_t u8(long v, const char* what) {
  if (v < 0 || v > 255)
    throw std::runtime_error(std::string("atom field out of range: ") + what);
  return (uint8_t)v;
}

int bond_row(RDKit::Bond::BondType t) {
  switch (t) {
  case RDKit::Bond::SINGLE:
    return 0;
  case RDKit::Bond::DOUBLE:
    return 1;
  case RDKit::Bond::TRIPLE:
    return 2;
  case RDKit::Bond::AROMATIC:
    return 3;
  default:
    return 4;
  }
}

void fill_mol(const RDKit::ROMol& m, int W, AtomRec* atoms, uint64_t* adj) {
  const RDKit::RingInfo* ri = m.getRingInfo();
  for (const auto a : m.atoms()) {
    const unsigned i = a->getIdx();
    long het = 0, ahet = 0, rb = 0;
    for (const auto nb : m.atomNeighbors(a)) {
      const int z = nb->getAtomicNum();
      if (z != 1 && z != 6) {
        ++het;
        if (!nb->getIsAromatic())
          ++ahet;
      }
    }
    for (const auto b : m.atomBonds(a))
      if (ri->numBondRings(b->getIdx()) > 0)
        ++rb;
    const int charge = a->getFormalCharge();
    if (charge < -128 || charge > 127)
      throw std::runtime_error("atom field out of range: charge");
    AtomRec& r = atoms[i];
    r.Z = u8(a->getAtomicNum(), "Z");
    r.degree = u8(a->getDegree(), "degree");
    r.total_degree = u8(a->getTotalDegree(), "total_degree");
    r.total_H = u8(a->getTotalNumHs(true), "total_H");
    r.implicit_H = u8(a->getNumImplicitHs(), "implicit_H");
    r.h_atom = u8(a->getTotalNumHs(false), "h_atom");
    r.charge = (int8_t)charge;
    r.total_valence = u8(a->getTotalValence(), "total_valence");
    r.flags = (uint8_t)((a->getIsAromatic() ? 1 : 0) | (ri->numAtomRings(i) > 0 ? 2 : 0));
    r.ring_count = u8(ri->numAtomRings(i), "ring_count");
    r.min_ring = u8(ri->minAtomRingSize(i), "min_ring");
    r.ring_bonds = u8(rb, "ring_bonds");
    r.hybrid = u8((int)a->getHybridization(), "hybrid");
    r.hetero_nbrs = u8(het, "hetero_nbrs");
    r.aliph_hetero_nbrs = u8(ahet, "aliph_hetero_nbrs");
    r.isotope = u8(a->getIsotope(), "isotope");
  }
  for (const auto b : m.bonds()) {
    const unsigned i = b->getBeginAtomIdx(), j = b->getEndAtomIdx();
    const int row = bond_row(b->getBondType());
    const bool ring = ri->numBondRings(b->getIdx()) > 0;
    const unsigned pair[2][2] = {{i, j}, {j, i}};
    for (const auto& xy : pair) {
      const unsigned x = xy[0], y = xy[1];
      adj[((size_t)x * 6 + row) * W + (y >> 6)] |= (uint64_t)1 << (y & 63);
      if (ring)
        adj[((size_t)x * 6 + 5) * W + (y >> 6)] |= (uint64_t)1 << (y & 63);
    }
  }
}

// molecules outside the packed format: only the fields that exist for any molecule and that per-molecule extras read
// (Z, h_atom = GetTotalNumHs(), charge, aromatic flag); every other field stays 0
void fill_basic(const RDKit::ROMol& m, AtomRec* atoms) {
  for (const auto a : m.atoms()) {
    AtomRec& r = atoms[a->getIdx()];
    r.Z = u8(a->getAtomicNum(), "Z");
    r.h_atom = u8(a->getTotalNumHs(false), "h_atom");
    const int charge = a->getFormalCharge();
    if (charge < -128 || charge > 127)
      throw std::runtime_error("atom field out of range: charge");
    r.charge = (int8_t)charge;
    r.flags = a->getIsAromatic() ? 1 : 0;
  }
}

} // namespace
} // namespace pack
} // namespace cuda_smarts

using namespace cuda_smarts::pack;

extern "C" {

const char* cs_pk_error() { return g_error.c_str(); }
const char* cs_pk_build_rdkit_version() { return CS_RDKIT_BUILD_VERSION; }
const char* cs_pk_linked_rdkit_version() { return RDKit::rdkitVersion; }

// parse n SMILES (oversized != 0: also the classes W = 8 for 257-512 atoms and W = 16 for 513-1024); cls[i] and n_atoms[i] (0 for invalid) are filled; returns a handle (nullptr on error)
void* cs_pk_parse(const char* buf, int64_t len, int64_t n, int threads, int8_t* cls,
                  uint32_t* n_atoms, int oversized) {
  std::vector<std::pair<const char*, size_t>> s;
  if (!split(buf, len, n, s)) {
    g_error = "input does not hold n strings (a SMILES with a NUL byte?)";
    return nullptr;
  }
  auto c = std::make_unique<Chunk>();
  c->mols.resize(n);
  c->cls.resize(n);
  Error err;
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads)
  for (int64_t i = 0; i < n; ++i) {
    try {
      auto m = parse(s[i].first, s[i].second);
      int8_t k = -1;
      uint32_t na = 0;
      if (m) {
        na = m->getNumAtoms();
        k = na == 0
                ? 0
                : (na <= 64
                       ? 1
                       : (na <= 128
                              ? 2
                              : (na <= 256
                                     ? 4
                                     : (oversized ? (na <= 512 ? 8 : (na <= 1024 ? 16 : 0)) : 0))));
        for (const auto a : m->atoms())
          if (a->getIsotope() > 255)
            k = 0;
      }
      c->mols[i] = std::move(m);
      c->cls[i] = cls[i] = k;
      n_atoms[i] = na;
    } catch (const std::exception& e) {
      err.set(e.what());
    }
  }
  if (!err.msg.empty()) {
    g_error = err.msg;
    return nullptr;
  }
  return c.release();
}

// the molecules of size class W, in input order: ids[k] their positions; atom_off [n_W + 1]; atoms [N]; adj [N * 6 * W] (zeroed by the caller)
// W = 0: basic atom records only (fill_basic), adj unused
int cs_pk_fill(void* h, int W, const uint32_t* ids, int64_t n, const uint32_t* atom_off,
               void* atoms, uint64_t* adj, int threads) {
  Chunk& c = *static_cast<Chunk*>(h);
  Error err;
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads)
  for (int64_t k = 0; k < n; ++k) {
    try {
      const uint32_t o = atom_off[k];
      if (W == 0)
        fill_basic(*c.mols[ids[k]], static_cast<AtomRec*>(atoms) + o);
      else
        fill_mol(*c.mols[ids[k]], W, static_cast<AtomRec*>(atoms) + o, adj + (size_t)o * 6 * W);
    } catch (const std::exception& e) {
      err.set(e.what());
    }
  }
  if (!err.msg.empty()) {
    g_error = err.msg;
    return -1;
  }
  return 0;
}

// Mol.ToBinary() of every molecule (empty for invalid ones); lens[i] filled; returns the total length
int64_t cs_pk_blobs(void* h, int64_t* lens, int threads) {
  Chunk& c = *static_cast<Chunk*>(h);
  const int64_t n = c.mols.size();
  c.blobs.assign(n, std::string());
  Error err;
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads)
  for (int64_t i = 0; i < n; ++i) {
    try {
      if (c.mols[i])
        RDKit::MolPickler::pickleMol(*c.mols[i], c.blobs[i]);
      lens[i] = c.blobs[i].size();
    } catch (const std::exception& e) {
      err.set(e.what());
    }
  }
  if (!err.msg.empty()) {
    g_error = err.msg;
    return -1;
  }
  int64_t total = 0;
  for (int64_t i = 0; i < n; ++i)
    total += lens[i];
  return total;
}

void cs_pk_blobs_copy(void* h, uint8_t* out) {
  Chunk& c = *static_cast<Chunk*>(h);
  for (const auto& b : c.blobs) {
    memcpy(out, b.data(), b.size());
    out += b.size();
  }
}

void* cs_pk_queries(const char* buf, int64_t len, int64_t m) {
  std::vector<std::pair<const char*, size_t>> s;
  if (!split(buf, len, m, s)) {
    g_error = "pattern buffer does not hold m strings";
    return nullptr;
  }
  auto q = std::make_unique<QuerySet>();
  q->smarts.reserve(m);
  for (auto& p : s)
    q->smarts.emplace_back(p.first, p.second);
  return q.release();
}

void cs_pk_queries_free(void* q) { delete static_cast<QuerySet*>(q); }

// RDKit matches on the parsed molecules: patterns `rest` on every packed molecule, all patterns on molecules of class 0.
// Returns the number of (row, pattern) hits (fetch with cs_pk_hits); n_pairs: pairs tested.
int64_t cs_pk_match(void* h, void* qs, const int32_t* rest, int64_t n_rest, int threads,
                    int64_t* n_pairs) {
  Chunk& c = *static_cast<Chunk*>(h);
  QuerySet& q = *static_cast<QuerySet*>(qs);
  q.reserve_threads(threads);
  const int64_t n = c.mols.size(), M = q.smarts.size();
  std::vector<int64_t> big, small;
  for (int64_t i = 0; i < n; ++i) {
    if (c.cls[i] == 0)
      big.push_back(i);
    else if (c.cls[i] > 0 && n_rest > 0)
      small.push_back(i);
  }
  std::vector<std::vector<std::pair<int64_t, int32_t>>> hits(threads);
  Error err;
#pragma omp parallel num_threads(threads)
  {
    const int t = omp_get_thread_num();
#pragma omp for schedule(dynamic, 16) nowait
    for (size_t k = 0; k < small.size(); ++k) {
      try {
        const int64_t i = small[k];
        for (int64_t j = 0; j < n_rest; ++j)
          if (has_match(*c.mols[i], q.get(t, rest[j])))
            hits[t].emplace_back(i, rest[j]);
      } catch (const std::exception& e) {
        err.set(e.what());
      }
    }
#pragma omp for collapse(2) schedule(dynamic, 32)
    for (size_t k = 0; k < big.size(); ++k) {
      for (int64_t p = 0; p < M; ++p) {
        try {
          const int64_t i = big[k];
          if (has_match(*c.mols[i], q.get(t, p)))
            hits[t].emplace_back(i, (int32_t)p);
        } catch (const std::exception& e) {
          err.set(e.what());
        }
      }
    }
  }
  if (!err.msg.empty()) {
    g_error = err.msg;
    return -1;
  }
  c.hit_row.clear();
  c.hit_pat.clear();
  for (auto& v : hits)
    for (auto& x : v) {
      c.hit_row.push_back(x.first);
      c.hit_pat.push_back(x.second);
    }
  *n_pairs = (int64_t)small.size() * n_rest + (int64_t)big.size() * M;
  return c.hit_row.size();
}

void cs_pk_hits(void* h, int64_t* rows, int32_t* pats) {
  Chunk& c = *static_cast<Chunk*>(h);
  if (c.hit_row.empty())
    return;
  memcpy(rows, c.hit_row.data(), c.hit_row.size() * sizeof(int64_t));
  memcpy(pats, c.hit_pat.data(), c.hit_pat.size() * sizeof(int32_t));
}

// the molecules are destroyed on the same threads (destruction of a chunk is a large share of a serial run)
void cs_pk_free(void* h, int threads) {
  Chunk* c = static_cast<Chunk*>(h);
  const int64_t n = c->mols.size();
#pragma omp parallel for schedule(dynamic, 256) num_threads(threads)
  for (int64_t i = 0; i < n; ++i)
    c->mols[i].reset();
  delete c;
}
}
