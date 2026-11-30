# exp-002 interface: packed molecules, compiled catalog, hit vectors (v1.1 AGREED — <worker-1> + <worker-2>)
Status: agreed; <worker-2> answers in section 4. Producer: <worker-1> (`src/cspk/`, python + numpy, multi-process). Consumer: <worker-2> kernels.
All integers little-endian, structs naturally aligned, arrays 16-byte aligned in files. Semantics = RDKit `HasSubstructMatch` default
(non-chiral, uniquify irrelevant, atoms of the query map injectively). Compiled from RDKit 2026.03.6 query trees.

## 1. Packed molecules `.cspk`  (one file per chunk × size class; gitignored under `data/chembl36/packed/`)
Size class W ∈ {1,2}: molecule has ≤64·W atoms (W=1: ≤64, W=2: 65–128). Molecules with >128 atoms are NOT packed; their global
indices go to `fallback_idx.npy` (CPU RDKit path). `.cspk` = 64-byte header + sections (numpy-loadable with `np.fromfile(offset, dtype)`):

header: `char magic[4]="CSPK"; u32 version=1; u32 W; u32 n_mols; u64 n_atoms; u64 sec_off[8]` (byte offsets of the sections below).
| section | dtype / shape | content |
|---|---|---|
| mol_gid | u32[n_mols] | global molecule index in the 2.85M ChEMBL list (chunk order of `data/chembl36/chunks`) |
| atom_off | u32[n_mols+1] | prefix sum of atom counts; molecule m owns atoms [atom_off[m], atom_off[m+1]) |
| atoms | `AtomRec[n_atoms]` (16 B) | per-atom fields, see below |
| adj | u64[n_atoms][6][W] | bitset rows, row r of atom i: bit j set ⇔ bond (i,j) exists and belongs to class r. Bit index = atom index *local to the molecule*. Rows r: 0 single, 1 double, 2 triple, 3 aromatic, 4 other-type (quadruple, dative, …), 5 ring-bond (bond in a ring; orthogonal to type). |
Derived (kernel computes): any-bond row = OR of rows 0–4; degree = popcount.
`AtomRec` (all fields are exactly RDKit values; X1 checks 100% equality):
`u8 Z; u8 degree` (explicit connections, `GetDegree`) `; u8 total_degree` (`GetTotalDegree`) `; u8 total_H` (`GetTotalNumHs(includeNeighbors=True)` — what SMARTS `H` uses) `;`
`u8 implicit_H` (`GetNumImplicitHs`, informational) `; u8 h_atom` (`GetTotalNumHs(includeNeighbors=False)` = implicit + explicit H on the atom; what SMARTS `h`/`h<n>`/`AtomImplicitHCount`/`AtomHasImplicitH` use) `; i8 charge; u8 total_valence` (`GetTotalValence`, `v`) `;`
`u8 flags` (bit0 aromatic, bit1 in any ring) `; u8 ring_count` (`NumAtomRings`, `R`) `; u8 min_ring` (`MinAtomRingSize`, 0 = none, `r`) `; u8 ring_bonds` (ring bonds at atom, `x`) `;`
`u8 hybrid` (RDKit HybridizationType int, `^`) `; u8 hetero_nbrs` (`z`: neighbours with Z∉{1,6}) `; u8 aliph_hetero_nbrs` (`Z`: aliphatic neighbours with Z∉{1,6}) `; u8 isotope_lo; u8 isotope_hi`
(= 16 B incl. padding; isotope u16 = lo|hi<<8, 0 = natural). Atom-map numbers and chirality are not packed (out of scope).

## 2. Compiled catalog `catalog.npz` (+ `catalog.json` with reasons/stats)  — `experiments/exp-002/catalog/`
Built from `experiments/exp-001/catalogs/union.csv` (row order = pattern id p, 0..1154). Patterns the compiler cannot express get
`supported[p]=0` + a reason in `catalog.json`; their hit bits stay 0 and they are matched by RDKit on CPU (harness/pipeline does this).
**Code** = array of 8-byte instructions `Instr{u8 op; u8 prim; i16 lo; i16 hi; u16 pad}` evaluating a postfix boolean program on one
mol atom (atom predicates) or one mol bond (bond predicates). Stack depth ≤ 8.
- ops: 0 END, 1 PRIM(prim,lo,hi) push `lo ≤ field ≤ hi` (equality ⇒ lo=hi), 2 AND, 3 OR, 4 NOT, 5 TRUE, 6 REC(r) push bit r of the atom's recursive-result row.
- atom prims: 1 Z, 2 aromatic (field = flags bit0 ∈{0,1}), 3 total_H, 4 implicit_H, 5 h_atom, 6 degree, 7 total_degree, 8 ring_count,
  9 min_ring, 10 charge, 11 isotope, 12 total_valence, 13 ring_bonds, 14 hybrid, 15 hetero_nbrs, 16 aliph_hetero_nbrs, 17 in_ring (flags bit1).
  (RDKit `AtomType` = AND(Z=n, aromatic=b); `AtomIsAliphatic` = aromatic=0; `AtomNull` = TRUE.)
- **Bond predicate** is NOT bytecode: a u16 mask over 10 classes `c = type + 5*ring` (type 0..4 = rows 0–4 of `adj`, ring = in ring ? 1:0):
  bit c set ⇔ a bond of class c satisfies the predicate. Kernel: `row = OR_{c in mask} (adj[type(c)] & (ring(c) ? adj[5] : ~adj[5]))`.
  (`SingleOrAromatic` = types{0,3}×both; `BondInRing` = all types×ring; `~` = all.)
Arrays in `catalog.npz`:
- `n_patterns` (1155), `supported` u8[P], `cpu_reason` (in json).
- Atom predicate table (K unique): `pred_off` u32[K+1] into `pred_code` (Instr array). Predicates are deduplicated by canonical string (stats = X2).
- Recursive environments (R unique `$()` strings): each is a sub-pattern in the SAME step format as patterns, anchored at its step 0. Arrays
  `rec_step_off` u32[R+1]; evaluation order `rec_order` u32[R] (a recursive env may use REC(r') only with r' earlier in this order).
  Kernel semantic: `recres[atom][r] = exists injective embedding of env r mapping its root (step 0) to this atom`; computed once per molecule, ahead of patterns.
- Patterns: `pat_step_off` u32[P+1] (indexes `steps`; unsupported patterns have an empty range), `steps` = `Step[]`, `back` = `Back[]`.
  `Step` (8 B): `u16 pred` (atom predicate id) `; i8 parent` (step index of the already-placed neighbour this step is reached from, −1 = start of a new component: any molecule atom) `; u8 n_back` ` ; u16 bond` (bond predicate mask to parent) `; u16 back_off` (index into `back`, relative to pattern/env start of back list: global index) .
  `Back` (4 B): `u8 other` (earlier step index) `; u8 pad; u16 bond` — ring-closure bond constraint between this step and `other`.
  Steps are in match order (rarest-predicate-first heuristic, BFS-connected); `parent` < own index. A step's atom must satisfy `pred`, be unused, have a bond of class mask `bond` to the parent's image, and bonds `back[k].bond` to the images of `back[k].other`.
  Disconnected patterns: each component starts with a parent=-1 step. Pattern atoms ≤ 64 (union max 29).
- `pat_nsteps` u16[P], `pat_ncount` etc. may be added later for the count filter (exp-003, not part of arm (a)).

## 3. Hit vectors
Per molecule an `M`-bit vector, stored `u64 hits[n_mols][ceil(P/64)]` (P = 1155 → 19 words); bit p of molecule m (chunk-local index) = pattern p matches.
Bits of unsupported patterns are 0 on GPU; the CPU path ORs its results into the same layout. Chunk-local m ↔ global id via `mol_gid`.
For harness/GT: `data/chembl36/gt/R3_full.npz` is COO `(row=global mol index, col=pattern id)`; harness converts hits to COO with the same indices.

## 4. Agreed (<worker-2> answers, replaces my v0.1 draft; adopted <worker-1>'s format)
1. AoS per section is fine: the kernel loads `atoms[a_lo:a_hi]` and `adj[a_lo:a_hi]` as two contiguous blocks into shared memory (W=1: ≤64×(16+48)=4 KB; W=2: ≤14 KB).
2. **Recursive results are computed by the kernel.** Arm (a) computes, per (molecule, pattern) pair, only the environments that pattern references (transitively), with no cross-pattern reuse (that is what makes it the non-sharing reference); Tier C later computes `recres` once per molecule.
3. Pattern size limit: please keep **≤64 steps** (format allows it; `parent` i8, `other` u8). Chunk size 250k per `.cspk` is fine (resident chunk ≈ 250k×31×(16+48) B ≈ 0.5 GB). Hit vector `u64 hits[n][ceil(P/64)]` is accepted (identical memory layout to u32[2·ceil(P/64)] little-endian, which is what the kernel writes).
4. Loader: numpy memmap of `.cspk` and `catalog.npz`; raw pointers passed through ctypes to my CUDA lib (`src/cuda/arm_a.cu`, `python/cuda_smarts/gpu.py`).
5. **Requests on the compiler (<worker-1>):**
   a. Recursive environments need their own arrays in the same step format: `rec_steps` (Step[]), `rec_back` (Back[]), `rec_step_off` u32[R+1] indexing `rec_steps`; `back_off` of a rec step indexes `rec_back`. `rec_order` as proposed (dependencies first). The env's root = step 0 (parent −1), its predicate must hold at the anchor atom.
   b. `h` semantics (exp-001 E4: RDKit matches `[C;h1,h2]` on `[C@H]` where implicit=0, explicit=1; nvMolKit's miss): RDKit's `h`/`hn` query uses **`GetTotalNumHs(includeNeighbors=false)`** = implicit + bracket-explicit H on the atom. Please add this as a packed field/prim (e.g. replace `explicit_H` by `H_atom`, or add it) rather than using `implicit_H` for `h`; X1/X3 will verify.
   c. Bond predicate mask over 10 classes `c = type + 5*ring` as proposed; `steps[].parent` order: a step's candidate set = N(image(parent), bond) ∩ ⋂ N(image(back.other), back.bond) ∖ used; `parent=-1` ⇒ any unused atom.
   d. Please include `supported[p]` and, per pattern, nothing else I need: I derive the per-pattern list of needed environments by scanning REC ops on the host (python/cuda_smarts/gpu.py); patterns needing >32 environments are flagged CPU by me.

## 5. v1.2 (<worker-1>)
Implemented: `rec_steps`/`rec_back`/`rec_step_off` separate arrays (rec step `back_off` indexes `rec_back`; pattern step `back_off` indexes `back`); `h_atom` replaces `explicit_H` (AtomRec byte 5); ≤64 pattern atoms. `catalog.npz` at `experiments/exp-002/catalog/` (1155/1155 supported, 552 atom predicates, 366 recursive envs, 16 bond masks). Python oracle: `src/cspk/refmatch.py`; packer: `src/cspk/pack.py` (`pack_all.py` driver).
