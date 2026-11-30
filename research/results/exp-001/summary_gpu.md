# exp-001 GPU track summary (E3, E4, E5, E6) — <worker-2>
CPU track (E0/E1/E2/E7) is in `summary_cpu.md` (<worker-1>). Raw numbers: `metrics_gpu.json`, runs: `runs.jsonl` (tags `E3sweep_*`, `E3full_*`, `E3msweep_*`; ignore `smoke_*`). Code: `experiments/exp-001/{nv_bench.py,e3_*.sh,e5_*.sh,kern_prof.py,e4_exactness.py,analyze_msweep.py,summarize_gpu.py}`. Final commit: see `git log`. nvMolKit **0.7.0** conda-forge (cu12.9 build), RDKit 2026.03.6, RTX 5090 Laptop (sm_120 native, V4 pass).

## Deviations
- nvMolKit 0.8.0 does not exist (0.7.0 = latest; `main@b1158dd` is unreleased "0.8.0", differs from v0.7.0 by 7 files/~120 lines in substruct, none algorithmic). NV-dev not built (<worker-P>: skip unless free).
- `batchSize` is in pairs; sweep {512,1024,2048,4096,8192,16384,131072,1048576}. ≥16384 OOM or 590 s (raw-DFS 16384, CV 0.62), library ≥16384 refuses ("cannot fit one query below 85% of GPU memory"); 131072 and above OOM.
- nvMolKit rejects **28/1155 patterns** (chirality/fragment/>32 recursive, list in `nv/supported_patterns.json`) → all nvMolKit runs use **1127 patterns** (D3: 2.4% ≪ 20%). **R3 on the same 1127-pattern subset has not been run yet**; the speedups below compare nvMolKit(1127) with R3(1155) and are therefore slightly *optimistic* for nvMolKit (requested from <worker-1>).
- Full ChEMBL timed by streaming 250k-mol chunks (first attempt held 26 GB RSS and was killed). Wall = matching only (molecule loading untimed); library path builds one library per 250k chunk, build time reported separately. Peak RSS of the streamed job ≈ 7 GB. Warm-up = first chunk only; 3 timed full passes (plan allowed 1+3).
- E5: Nsight Systems on WSL2 records no CUDA kernel/memcpy data (NVTX/API only); the raw-path trace hung and was killed. Kernel shares were measured with CUPTI via `torch.profiler` (`kern_prof.py`); E5 per-pattern-class sub-runs not done.
- Throttling: SW power cap bit (0x4) is on under all load; clock samples (200 ms) kept in memory per repeat and summarised in `nv/*.json` (`stats`). Raw runs show low SM clocks because the GPU is mostly idle (host-bound), not thermal throttling; no temperature above 65 C seen. Library-path VRAM exceeds the 16 GB cap when auto-sized (peak 17.4 GB DFS-2048 full, 19.9 GB GSI) — see below.

## E3 — 100k subsample × 1127 supported patterns (1 warm-up + 5 repeats; median, 95% bootstrap CI)
| config | batchSize | median s | 95% CI | CV | mols/s | pairs/s | peak VRAM | speedup vs R3 (43.5 s, 1155 pat.) | vs R1 |
|---|---|---|---|---|---|---|---|---|---|
| N1 raw GSI (default 1024) | 1024 | 36.3 | – | 2.3% | 2.8k | – | 5.4 GB | 1.2× | – |
| N1 raw GSI best | 4096 | 17.1 | in json | 0.1% | 5.9k | 6.6e6 | 15.9 GB | 2.5× | 23× |
| N2 raw DFS (default) | 1024 | 30.9 | – | 4.2% | 3.2k | – | 4.5 GB | 1.4× | – |
| N2 raw DFS best | 4096 | 13.2 | – | 3.5% | 7.6k | 8.5e6 | 10.9 GB | 3.3× | 30× |
| N3 lib GSI (default) | 1024 | 9.33 | 9.32–9.39 | 0.3% | 10.7k | 1.2e7 | 14.4 GB | 4.7× | 42× |
| N3 lib GSI best | 4096 | 6.95 | 6.89–7.00 | 0.7% | 14.4k | 1.6e7 | 19.3 GB (>cap) | 6.3× | 57× |
| N4 lib DFS (default) | 1024 | 7.55 | – | 1.0% | 13.2k | 1.5e7 | 15.4 GB | 5.8× | 52× |
| **N4 lib DFS, best under 16 GB cap** | 2048 | **6.90** | – | 1.7% | 14.5k | 1.6e7 | 15.8 GB | **6.3× (CI 6.1–6.7)** | 57× |
| N4 lib DFS best (uncapped) | 4096 | 5.33 | 5.31–5.42 | 0.9% | 18.8k | 2.1e7 | 19.2 GB | 8.2× (CI 8.0–8.5) | 74× |
Library build (not in the times above): ≈3.5 s per 100k molecules (≈100 s per full pass). All 100k sweep numbers: `metrics_gpu.json:sweep_100k` (peak VRAM is the `nvidia-smi` total incl. other processes' ~0.9 GB). Library queries are run concurrently via futures (`maxConcurrentQueries`=30).

## E3 — full ChEMBL 36 (2,854,800 mols × 1127 patterns), 1 warm-up chunk + 3 passes, matching time only
| config | batch | median s | CV | mols/s | build s (lib) | peak VRAM | speedup vs R3-full (946.5 s, 1 run) |
|---|---|---|---|---|---|---|---|
| lib DFS | 2048 | **159.5** | 0.1% | 17.9k | ~100 | 17.4 GB | **5.9×** |
| lib GSI | 1024 | 245.9 | 0.4% | 11.6k | ~100 | 19.9 GB | 3.8× |
| raw DFS | 4096 | 350.4 | 1.8% | 8.1k | – | 11.0 GB | 2.7× |
| raw GSI | 4096 | 459.4 | 2.1% | 6.2k | – | 16.1 GB | 2.1× |
V3 (CV ≤ 5% GPU): pass for all headline configs. Full-run VRAM of the library path overshoots the 16 GB cap (auto-sized concurrency); flagged. **H1 reference (≥3× vs nvMolKit's own best) must be beaten against 159.5 s (full) / 5.3–6.9 s (100k)**; end-to-end including library build the best is ≈ 259.5 s full / ≈ 10 s per 100k.

## E3 M-sweep (100k; M = 10, 30, 100, 300, 1000, 1127; 5 draws, 1+3 repeats; nested draws)
Log-log slope b (bootstrap over draws): lib DFS b2048: **0.93** (M ≥ 100; CI 0.86–1.01; M ≥ 300: 0.96, CI 0.90–1.02); raw DFS b4096: M ≥ 100 **0.84** (0.81–0.88), M ≥ 300 0.92 (0.88–0.96); over all M raw is 0.61 (fixed per-call overhead ≈ 0.7 s at M = 10). `msweep_slopes.json`, `figures/msweep_nvmolkit.png`. **D4: not triggered** (b ≥ 0.8 at M ≥ 100): per-pair cost is ~linear in M as expected (no sharing).

## E4 — exactness vs RDKit (full ChEMBL, 1127 patterns): `disagreements/README.md`
FP = 0 in all four configs (rule-of-three bound ≈ 9e-10 per pair); FN = 208 (lib DFS, raw DFS, raw GSI identical) and 214 (lib GSI) of 17,997,871 true hits. Only 3 patterns: 1042 (128 FN) and 829 (80 FN) share an `h`/bracket-explicit-H cause (hypothesis); 879 (6 FN) lib-GSI only (overflow-recovery path, hypothesis). Not filed upstream (per decision).

## E5 / D2 headroom (CUPTI, 100k, best configs)
| config | kernel-busy s | wall s (profiled / unprofiled) | f = kernel share |
|---|---|---|---|
| lib DFS b2048 | 1.52 | 12.0 / 6.9 | **0.13 (profiled) – 0.22 (unprofiled)** |
| raw DFS b4096 | 4.30 | 11.8 / 13.2 | **0.37 – 0.33** |
Kernel time is split roughly equally between label-matrix (+paint) kernels (≈55% of lib-DFS kernel time) and DFS match/paint; GPU memcpy busy 0.3–0.6 s. Remaining wall is host: NVTX thread-time (lib DFS, 100k, 2 passes): CPU preprocess micro-batches 17.8 s, RDKit-fallback matching 11.5 s, waiting on D2H 6.1 s, fingerprint screen 3.1 s, ~46k mini-batches/226k kernel launches (`nsys/E5_lib_dfs_b2048_nvtx_sum.csv`, `kernprof_*.json`). **D2: f < 0.67 for both configs ⇒ a pure matching-kernel speedup s→∞ gives at most 1/(1−f) = 1.3× (lib) / 1.5× (raw) over nvMolKit's own pipeline; H1 (≥3×) is unreachable if "nvMolKit" means its whole pipeline and only the kernel is replaced.** A Tier C design must also replace nvMolKit's per-query/per-batch host overhead (and the RDKit fallback for the 0.56% of molecules >128 atoms).

## E6 / D1 — see `nvmolkit_kernel_audit.md`: no cross-query sharing.
## Gates: V1 pass (cpu), V2 (cpu), V3 pass (GPU CV ≤ 5%; raw-DFS default 4.2%), V4 pass.
