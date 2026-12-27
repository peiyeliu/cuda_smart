# results/: result records behind the paper

Records of the benchmark runs and statistics the paper reports, licence CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). They were exported from the development repository and sanitized by a script that is not part of this release;
668 files, 15.2 MB. `MANIFEST.sha256` lists the sha256 of every shipped file (`sha256sum -c MANIFEST.sha256` from this folder).

## Which folder backs which result group

| Label (`EXPERIMENTS.md`) | Folders |
|---|---|
|  | `exp-020/example_figure`, `run-summary-template.md` |
| E1 | `exp-020/h100_session_scripts`, `exp-020/pod0_cpu`, `exp-020/pod1_4090`, `exp-020/pod2_a100`, `exp-020/pod3_h100s1`, `exp-020/pod4_h100s1b`, `exp-020/pod5_h100s2/gate_failed_1`, `exp-020/pod5_h100s2/gate_failed_2`, `exp-020/pod5_h100s2/run-summary.md`, `exp-020/pod5_h100s2/s2c`, `exp-020/summaries_per_run` |
| E2 | `exp-020/pod0_cpu`, `exp-020/pod2_a100` |
| E3 | `exp-020/h100_session_scripts`, `exp-020/pod0_cpu`, `exp-020/pod1_4090`, `exp-020/pod4_h100s1b`, `exp-020/summaries_per_run` |
| E4 | `exp-020/pod0_cpu`, `exp-020/pod2_a100` |
| E5 | `exp-020/pod0_cpu`, `exp-020/pod1_4090`, `exp-020/summaries_per_run` |
| E6 | `exp-020/h100_session_scripts`, `exp-020/pod0_cpu`, `exp-020/pod1_4090`, `exp-020/pod4_h100s1b` |
| E8 | `exp-004/fuzz`, `exp-020/pod0_cpu`, `exp-020/pod2_a100` |
| E9 | `exp-001/data_stats.json`, `exp-001/env`, `exp-003/seed1_stats`, `exp-004/zinc` |
| E1-E9 | `notebook/cuda_smart-exp-001-exp-003-statistics-files-20261222-114524.md`, `notebook/cuda_smart-exp-020-20261221-055938.md`, `notebook/cuda_smart-exp-020-20261221-163705.md`, `notebook/cuda_smart-exp-020-20261221-182458.md`, `notebook/cuda_smart-exp-020-20261222-013901.md`, `notebook/cuda_smart-exp-020-20261222-120724.md` |

E8, ZINC20 audit (`R8c_audit_zinc`): RDKit ran once. Each nvMolKit version has two rows, both full searches: rep 0 is the warm-up and rep 1 the repeat. "Fingerprint-check rows" in `NOTE.txt` refers to how rep 1 was checked. The line "one run per arm" there does not count the warm-up of nvMolKit.

E1-E4, E8, CPU throttling (deviation from the plan). The plan required a timed cell throttled for more than 1% of its wall time (`cpu_throttled_usec`, summed over the cores, against `wall_s`) to be rerun with fewer threads; these reruns were not made, so the timings below are not valid runs in the plan's terms (the answers are). Above the limit in every timed repeat, in the cells of record (`CELLS_OF_RECORD.md`), all in `exp-020/pod2_a100/` unless named: CPU engine (`cpu_c2`, `cpu_d2`) in `R1c_chembl100k_19arms`, `R1i_chemblfull_cpu_d2`, `R1l_chemblfull_1M_sublib_cpu_d2`; nvMolKit in every cell that has it (`R1c`, `R1o`, `R1q_common_1M`, `R2_er`, `R8a`, `R8b`, `R8c`); the cold-start cells `R4_cold_*` (all arms, except the RDKit pool at full size); and, the one case above it in only some repeats, one of the three timed repeats of `gpu_countfilter` in `exp-020/pod1_4090/rc3b/R3_single` (177.0 to 186.8 s rows: the warm-up and one timed repeat; the reported median of 170.9 s is a repeat within the limit). Within the limit in every timed repeat: the H100 cells, both ZINC20 cells, our warm GPU arms on the A100, the other RTX 4090 cells, and RDKit's library and pool in the warm cells. Three warm-up runs (`rep` 0, not part of any reported time) were above it: `gpu_perpair_a128` in `pod1_4090/R1`, and `gpu_perpair` and `rdkit_pool` in `R1c_chembl100k_19arms`. `R1b_chembl100k` is of record only for its one-thread rows. The plan's rule covers the whole cell, so the other arms of these cells were to be rerun as well; their own runs stayed within the limit.

The procedure for each label is in `experiments/<folder>/PROCEDURE.md` (section of that label) and `EXPERIMENTS.md`.

## Sanitization (not byte-identical to the originals)

663 text files were rewritten; json is re-serialized (the values are unchanged except where a rule below applies). Checksums that appear inside records refer to the original files.

| What | Treatment |
|---|---|
| home, repository, conda, scratch and job-runner paths | `<home>`, `<repo>`, `<conda>`, `<scratch>`, `<job-runs>` |
| cost statements (prices per hour, balances, spend, caps, ledgers) | lines removed; in json the keys or string values removed |
| network volume id, pod ids, PCI bus ids | `<volume>`, `<pod>`, `<pci>` |
| GPU UUIDs and serial numbers | one label per card, the same in every file: `<gpu-A>`, `<gpu-B>`, ... (the serial of card A is `<gpu-A-serial>`) |
| host names of the pods | one label per host, the same in every file: `<host-1>`, `<host-2>`, ... |
| account, user and bucket names | `<hf-user>`, `<author>` |
| e-mail addresses | `<email>` |
| names of internal tools and of automated worker roles | `jobrunner`, `JOB_OUT`, `<worker-N>`, `<coordinator>` |

Kept, because reproduction needs them: job ids, GPU model, data-centre code, image tag, driver, CUDA and Python versions, `pip freeze`, commit hashes.
