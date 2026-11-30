# P1 positioning table (GPU rows: <worker-2>; CPU/R1/R3 rows: <worker-1>, research/results/exp-004/cpu/summary_cpu.md)
pairs/s = (molecules × patterns) / matching-stage wall (packed/parsed data resident, fallback tail included for ours; nvMolKit = library query wall WITHOUT library build, build time listed separately). GPU = RTX 5090 Laptop, 82 SMs (per SM = per device / 82); CPU = Core Ultra 9 275HX, 24 cores (8 P + 16 E, no SMT), per core = per thread/process used (22 or 16), engines unpinned. Same-session numbers are marked; medians as in the cited sessions.
| dataset × catalog | engine | wall s | pairs/s total | per SM or per core | source |
|---|---|---|---|---|---|
| ChEMBL 100k × 1155 (1.155e8 pairs) | GPU d2 (Tier C) | 0.88 | 1.3e8 | 1.6e6 /SM | H1 (dy1t) |
| | GPU c2 | 0.88 | 1.3e8 | 1.6e6 /SM | H1 |
| | GPU a0' (≤128) | 1.05 | 1.1e8 | 1.3e6 /SM | H1 |
| | CPU cpu-d2, 22 threads | 1.95 | 5.9e7 | 2.7e6 /thread | <worker-1> F2 |
| | RDKit R3, 22 procs | 39.1 (same-session) | 3.0e6 | 1.3e5 /proc | <worker-1> F2 |
| | RDKit R1, 1 core | 324.6 | 3.6e5 | 3.6e5 /core | exp-001 |
| ChEMBL full × 1155 (3.29e9 pairs) | GPU d2 | 12.91 | 2.6e8 | 3.1e6 /SM | H1 |
| | GPU c2 | 10.52 | 3.1e8 | 3.8e6 /SM | H1 |
| | GPU a0' (≤128) | 23.18 | 1.4e8 | 1.7e6 /SM | H1 |
| | CPU cpu-d2, 22 threads | 35.3 | 9.3e7 | 4.2e6 /thread | <worker-1> F2 |
| | RDKit R3, 22 procs | 946.5 | 3.5e6 | 1.6e5 /proc | exp-001 |
| | nvMolKit 0.7.0 lib DFS b4096 (1127 pats, 3.2e9 pairs), build excluded | 140.6 | 2.3e7 | – | H1a (same session) |
| ZINC-10M × union 1155 (1.155e10 pairs) | GPU d2 | 24.10 | 4.8e8 | 5.8e6 /SM | Zg (tgad) |
| | GPU c2 | 21.34 | 5.4e8 | 6.6e6 /SM | Zg |
| | GPU a0' | 53.62 | 2.2e8 | 2.6e6 /SM | Zg |
| | CPU cpu-d2, 22 threads (16 threads) | 88.0 (98.1) | 1.3e8 (1.2e8) | 6.0e6 /thread | <worker-1> P1-CPU (kiip) |
| | CPU cpu-c2, 22 threads (16 threads) | 80.7 (92.8) | 1.4e8 (1.2e8) | 6.5e6 /thread | <worker-1> (kiip) |
| | RDKit R3 22 procs | 3,932 (GT run under contention; not a timing number) | – | – | <worker-1> |
| ZINC-10M × PAINS 480 (4.8e9 pairs) | GPU d2 | 6.44 | 7.5e8 | 9.1e6 /SM | Zg |
| | GPU c2 | 6.55 | 7.3e8 | 8.9e6 /SM | Zg |
| | GPU a0' | 15.92 | 3.0e8 | 3.7e6 /SM | Zg |
| | nvMolKit lib DFS b4096 (480 PAINS), build excluded (build 165–180 s per pass on top) | 69.16 | 6.9e7 | – | Zg |
| | CPU cpu-d2, 22 threads (16 threads) | 38.0 (42.2) | 1.3e8 (1.1e8) | 5.7e6 /thread | <worker-1> P1-CPU (kiip) |
| | CPU cpu-c2, 22 threads | 37.5 | 1.3e8 | 5.8e6 /thread | <worker-1> (kiip) |
| | RDKit R3, 22 procs (quiet, timed) | 1,025 | 4.7e6 | 2.1e5 /proc | <worker-1> (pq3o) |
| | RDKit R1, 1 pinned core | 10,438 | 4.6e5 | 4.6e5 /core | <worker-1> (nfz9) |
| ZINC-10M × 1127 nvMolKit patterns (1.127e10 pairs) | GPU d2 | 21.84 | 5.2e8 | 6.3e6 /SM | Zg add-on (do2t) |
| | GPU c2 | 19.78 | 5.7e8 | 6.9e6 /SM | Zg add-on |
| | nvMolKit lib DFS b4096, build excluded (build ≈175 s per pass on top) | 180.99 | 6.2e7 | – | Zg |
Reading (GPU vs nvMolKit, same machine): on ZINC-10M, d2 / c2 are 8.3× / 9.1× faster than nvMolKit's matching stage on the 1127 patterns (181.0 s vs 21.8 / 19.8 s) and 10.7× / 10.6× on PAINS (69.2 s vs 6.44 / 6.55 s); including nvMolKit's library build (≈175 s per pass for 10M molecules) the gap is ≈16× (1127) and ≈37× (PAINS), but note that our packing of the 10M molecules (≈260 s, 12 procs, once) is then also a preparation cost (see summary, H1a). CPU-vs-GPU wording rule of the plan (CPU 16 threads matches or beats the best GPU arm on PAINS → "a tuned CPU engine suffices"): **not met**: on ZINC × PAINS the 16-thread CPU engine takes 42.2 s vs 6.4 s for GPU d2 (GPU 6.6× faster; 22 threads 38.0 s, GPU 5.9×), on ZINC × union 98.1 s vs 24.1 s (4.1×), so a GPU advantage is claimed for these catalogs and datasets on this machine (the CPU engine itself is 27× faster than 22-process RDKit R3 on PAINS, <worker-1>); the 16→22 thread step gives only ≈1.1× on this hybrid P/E CPU. on ChEMBL (F2/F3) the 22-thread CPU engine is 2.2× (100k) / 2.7× (full) slower in wall time than GPU d2, so it does not match the GPU on this machine (per-thread vs per-SM throughput is not comparable as a hardware efficiency measure).
