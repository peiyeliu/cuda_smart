"""T8: secondary end-to-end timing = chunk-parallel pack (RDKit mol blobs -> .cspk, de-serialised driver) + disk load + GPU match + fallback tail, for a0' (1e3/w4) and d2 (1e3/w8).
Sequential stages, 1 warmup + 3 timed repetitions, fresh pack each repetition (page-cache warm). usage: t8_e2e.py {100k|full} [procs=16]
Rows -> research/results/exp-003/T8/runs.jsonl: pack_wall_s, disk_load_s, match_total_wall_s (gpu+decode+fallback tail), e2e_s = sum."""
import sys, json, subprocess, time, os, glob
PY = sys.executable; data = sys.argv[1]; procs = sys.argv[2] if len(sys.argv) > 2 else "16"
OUT = "research/results/exp-003/T8"; os.makedirs(OUT, exist_ok=True); PK = f"/tmp/t8_pack_{data}"
sel = ["--sel", "data/chembl36/chunks/subsample100k_idx.npy"] if data == "100k" else []
for rep in range(4):
    t = time.time(); subprocess.run([PY, "experiments/exp-003/pack_all.py", "--procs", procs, "--out", PK] + sel, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); pack_s = time.time() - t
    for arm, cfg in (("a0", "a0:1000:4"), ("d2", "d2:1000:8")):
        tmp = f"{OUT}/_tmp_{data}_{arm}"
        r = subprocess.run([PY, "experiments/exp-003/t_pipeline.py", "--packed", PK, "--label", f"t8_{data}", "--reps", "0+1", "--no-compare", "--perm", "cost", "--t4", cfg, "--out", tmp]
                           + (["--sub100k"] if data == "100k" else []), capture_output=True, text=True)
        row = json.loads(open(f"{tmp}/runs.jsonl").read().strip().splitlines()[-1])
        d = dict(exp="exp-003", exp_id="T8", data=data, arm=arm, repeat=rep, warmup=(rep == 0), pack_wall_s=pack_s, pack_procs=int(procs), disk_load_s=row["disk_load_s"],
                 match_total_wall_s=row["total_wall_s"], e2e_s=pack_s + row["disk_load_s"] + row["total_wall_s"], n_escapes=row["n_escapes"], kernel_ms=row["kernel_ms"])
        open(f"{OUT}/runs.jsonl", "a").write(json.dumps(d) + "\n"); print(json.dumps({k: d[k] for k in ("data", "arm", "repeat", "pack_wall_s", "match_total_wall_s", "e2e_s")}), flush=True)
