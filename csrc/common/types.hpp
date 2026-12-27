// Types and limits shared by the CPU engine, the packer and the CUDA matcher: the compiled-catalog record
// layouts (experiments/exp-002/INTERFACE.md v1.1) and every numeric limit that more than one place relies on.
// Plain C++ (no CUDA headers), so host-only translation units can include it.
#pragma once

#include <cstddef>
#include <cstdint>

namespace cuda_smarts {

/// 64-bit word of the bit matrices. It is `unsigned long long` (not `std::uint64_t`, which is
/// `unsigned long` on Linux) because the CUDA atomics and `__ffsll` take that type.
using u64 = unsigned long long;

/// Operation codes of the predicate byte code (`Instr::op`).
enum Op : std::uint8_t {
  OP_END = 0,
  OP_PRIM = 1,
  OP_AND = 2,
  OP_OR = 3,
  OP_NOT = 4,
  OP_TRUE = 5,
  OP_REC = 6
};

// The records have no padding (natural alignment 2), so no packing pragma is needed.
/// One predicate instruction.
struct Instr {
  std::uint8_t op, prim;
  std::int16_t lo, hi;
  std::uint16_t pad;
};
/// One step of a pattern's search order.
struct Step {
  std::uint16_t pred;
  std::int8_t parent;
  std::uint8_t n_back;
  std::uint16_t bond;
  std::uint16_t back_off;
};
/// One ring-closure (back) edge of a step.
struct Back {
  std::uint8_t other, pad;
  std::uint16_t bond;
};
static_assert(sizeof(Instr) == 8, "Instr is an 8-byte record");
static_assert(sizeof(Step) == 8, "Step is an 8-byte record");
static_assert(sizeof(Back) == 4, "Back is a 4-byte record");

/// Bytes of one atom record (ATOM_DTYPE in python/cuda_smarts/pack.py).
constexpr int kAtomBytes = 16;
static_assert(kAtomBytes == 16, "AtomRec is a 16-byte record");
/// Adjacency rows per atom: five bond types plus the ring-bond row.
constexpr int kAdjRows = 6;
/// Atoms per 64-bit word of the per-molecule bit sets.
constexpr int kAtomsPerWord = 64;

// ---- limits of the matcher (mirrored in python/cuda_smarts/gpu.py and split.py)
/// Steps per pattern or environment (arrays `cand[]`, `mp[]`).
constexpr int kMaxSteps = 32;
/// Recursive environments per pattern.
constexpr int kMaxRec = 64;
/// Kernel variants (bit set of LaunchParams::variant, chosen with cs_set_variant); 0 = the kernels of the paper's ladder.
constexpr int kVariantT3 =
    1; ///< exp-019 T3: the warps of a block fetch pattern positions from a shared counter (modes 0 and 10)
constexpr int kVariantMask = kVariantT3;

/// Predicate bits one count-filter table holds (`s_cnt[]`).
constexpr int kMaxCountFilterBits = 1024;
/// Patterns one trie catalog holds.
constexpr int kMaxTriePatterns = 1280;
/// 32-bit words of the per-block trie bit sets (>= ceil(kMaxTriePatterns / 32)).
constexpr int kTrieBitsetWords = 40;
static_assert(kTrieBitsetWords * 32 >= kMaxTriePatterns, "trie bit sets must hold every pattern");
/// Kernel modes are 0..kMaxMode.
constexpr int kMaxMode = 13;
/// Upper bound of the grid of a launch: 65535 * 4 blocks.
constexpr int kMaxGridBlocks = 65535 * 4;

} // namespace cuda_smarts
