# exp-011 gate G0: native packer (<worker-1>)

Jobs: **w50t** `exp-011-20261128-224653-w50t` (snapshot 34b05ca; items 1-6), **8bom** `exp-011-20261129-011353-8bom` (snapshot f592577; item 5 tests
re-run after the fix below). Untimed (other work ran on the machine at times); no wall time in the gate logs may be cited, item 6 included only as
the reported microbenchmark. Files: `<job>/gate/{bytes,digests,ground_truth}.jsonl`, `micro.json`, `pytest_{python,native}.log`, `ref_matrix_*.json`.

## Result: **G0 passed** (items 1-5; item 6 reported). Timing may start.
Items 1-4 and the digests of item 5 on w50t; the pytest part of item 5 on 8bom, after one bug found by w50t was fixed.

## Items 1-4: byte identity (w50t): **passed**, 0 differences
Compared per chunk, by SHA-256 of every section of every part as written to `.cspk` (`mol_gid`, `atom_off`, `atoms`, `adj`), plus the routing lists
(`fallback` = outside the packed format: > 256 atoms, isotope > 255 or no atoms; `invalid`), `blob_off` and `blobs`.

| item | reference | ChEMBL 36 (12 chunks, 2,854,800) | ZINC-10M (40 chunks, 10,000,000) | edge100k |
|---|---|---|---|---|
| 1 native vs Python packer | Python packer | 12/12 | 40/40 | 1/1 |
| 2 native 1 thread vs 22 threads | native 22 | 12/12 | not required | 1/1 |
| 3 `dm.to_mol` + Python packer vs native | W1a mol function | 12/12 | 40/40 | 1/1 |
| 4 W2 atom counts from packed arrays vs skfp's per-Mol counts | Python extras | 12/12 | 40/40 | 1/1 |

Routed to the fallback list: ChEMBL 3,299, ZINC 0, edge100k 1,862 (+ 1 invalid). Identical lists in both packers.

**Blobs:** written natively (`MolPickler`, default pickle properties) and byte-identical to Python `ToBinary()` in every chunk above; no second
Python parse is needed for blobs.

**Adapter paths on the native packer** (consequence of items 3 and 4):

| adapter | path | Python Mol objects still built |
|---|---|---|
| W1a medchem | fast (item 3 passed: `dm.to_mol` = `Chem.MolFromSmiles` for these bytes; validity flag from the packer) | none |
| W2 Klekota-Roth | fast (item 4 passed: atom counts from the arrays; molecules outside the packed format get atom records holding Z, H count, charge, aromatic flag) | none |
| NC, matching benchmark (1155 union), PAINS | fast | none |
| W1b, W1b-default (rd_filters) | partly fast: parse and pack native; the six RDKit descriptors in the Python worker pool | every molecule (second parse, inside the wall time) |

**Delegated RDKit matches** (optional item of the plan, built inside the box): patterns the compiled path does not answer, all patterns on molecules
outside the packed format, and escaped pairs are matched in C++ on molecules parsed there (`delegate="native"`, used by all native arms; the Python-pool
variant exists as `delegate="python"`). Gated by item 5.

## Item 5: exactness on the native path
**Digests (w50t): passed, 279/279** against the references: W1a, W1b, W1b-default, W2, NC x {G, CE-d2, CE-c2} x {ChEMBL 12 chunks, edge100k} against
exp-010 X0 (job exp-010-20261126-174739-7l3v); the 1155 union and PAINS-only (480 patterns, PAINS_A/B/C) x the same arms x {ChEMBL, edge100k, seed-0
100k} against an RDKit-pool reference made in the same job. RDKit pair and escape counters of the native G runs on ChEMBL (e.g. W1a 87,967,633 pairs,
16,663 escapes, 3,299 molecules to RDKit) are of the size exp-010 reported.

**Archived ground truth** (plan C1): the RDKit-pool reference of the 1155 union equals `data/chembl36/gt/R3_full.npz` in all 12 chunks
(0 differing molecules, 18,301,565 hits).

**pytest:**
- w50t, Python packer as default: 107 passed, 2 skipped (nvMolKit not installed).
- w50t, native packer as default (`CUDA_SMARTS_PACKER=native`): **104 passed, 3 failed**, 2 skipped. See "Differences found" 1.
- 8bom, after the fix: **109 passed, 2 skipped with each default packer** (python and native), exit 0.

## Differences found (all, for the paper)
1. **Our bug, not an RDKit difference.** On the native path, step-budget escapes of a task whose items are `Mol` objects (not SMILES) were sent to the
   C++ matcher, which takes SMILES only: `TypeError` in the three cases of `tests/gpu/test_exp010_limits.py::test_overflow_paths_exact_on_10k` (an
   exception, no wrong output). Fixed in c320914 (such pairs are matched on the Mol objects); test added (`test_escaped_pairs_str_and_mol_items`). The
   change touches only the non-`str` branch of `_escapes_native`; items 1-4 and the digests of w50t use SMILES input, so they stand.
2. RDKit C++ vs Python entry points: **no difference** observed in any item.

## Item 6: microbenchmark (w50t, `micro.json`; seed-1 100k sample; reported, no threshold, machine not controlled)
| | parse µs/mol | pack µs/mol | wall µs/mol |
|---|---|---|---|
| Python, 1 process | 74.3 | 236.0 | - |
| Python packer, 22 processes (the old path, pool included) | - | - | 25.3 |
| native, 1 thread | 63.1 | 4.6 | 84.1 (with molecule destruction and array set-up) |
| native, 22 threads | 5.1 | 0.9 | 8.5 |

Hand-over to the parent: Python path 0.31 µs/mol pickle round trip (2,183 packed bytes per molecule); native path: arrays are written into numpy
memory of the calling process, no copy. Joining the input strings for the native call: 0.03 µs/mol.

## Default packer
`Matcher(packer=...)` keeps `"python"` as default (`CUDA_SMARTS_PACKER` overrides): the native library needs the RDKit development files and is not in a
default install. Every timed arm sets the packer explicitly and asserts `info()["packer"]`.

## Partial re-gate after fix eb1a383 (clarification C2, 2026-11-29): **passed**
Fix: on the native path the Python extras of one native task are split over the worker pool (`stream_native._side_extras`: one subtask per worker,
`ceil(len / procs)`); before, one pool task per native task exhausted RAM and swap in the killed X1a' (s4ua). `pack_native.cpp` unchanged: items 1-4
and 6 of w50t stand. Gated commit **eb1a383**.

- Workloads on the Python-extras path (`side_extra` true: adapter has `extra_fn` and no `extra_packed`): **W1b and W1b-default only**. W1a and W2 have
  `extra_packed`; NC, the 1155 union and PAINS have no `extra_fn`.
- Job **k3oe** `exp-011-20261129-093650-k3oe` (`run_gate_extras.sh`): item 5 digests for W1b and W1b-default x {G, CE-d2, CE-c2} x {ChEMBL 12 chunks of
  250k (last 104,800), edge100k} at 4 tasks per chunk and 22 processes: **78/78 equal to the X0 references**. `pytest tests/`: **113 passed, 2 skipped
  (nvMolKit not installed) with each default packer**.
- **Peak memory** (limit 24 GB per arm):

| arm (full ChEMBL, session settings; job eiv8, process-tree sum of RSS, GiB) | G_new | CE_new |
|---|---|---|
| W1b | 8.5 | 8.0 |
| W1b-default | 7.3 | 6.9 |
| W1a | 5.1 | 4.8 |
| NC | 2.5 | 2.3 |
| W2 | 6.6 | 6.6 |

  Job **eiv8** `exp-011-20261129-093839-eiv8` (`run_memcheck.sh`): 10/10 digests equal to the X0 references, lowest available memory 22.6 GiB. k3oe's
  `memory.log` (whole system, all its arms and the reference pool): used 1.9 GB at start, at most 12.8 GB, available never below 19.1 GB, swap unchanged.
- The session harness now aborts an arm and the session when available memory falls below 2 GB (C2 item 8).

