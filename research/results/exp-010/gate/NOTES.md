# X0 notes (disclosures; nothing here is a result)

| job | code | outcome | reason |
|---|---|---|---|
| exp-010-20261126-162636-7o6h | c087ad9 (snapshot 3f15136) | killed by <worker-1> at 16:42 PT after 3 rows (w1a, edge) | memory: about 3 GB of 31 GB available; adapter changed since submit (2189404); W1a reference needs the batch_size of step0.md (C2) |
| exp-010-20261126-164112-r65y | 8be13ce (snapshot 9ab916b) | killed while queued, never ran | same driver |
| exp-010-20261126-174351-s066 | c0ebf9b (snapshot 9407e07) | killed by <worker-1> about 1 minute after start, no result rows | driver used the default task size, not the 16 pack tasks per chunk of step0.md (e56e16e) |
| exp-010-20261126-174352-to6p | c0ebf9b (snapshot 01b7610) | killed while queued, never ran | same driver |
| exp-010-20261126-174740-lqyd | 2491432 (snapshot f81d0b5) | killed while queued, never ran | replaced by m1f0: policy gate with arms G and Gw only (X2 times G, Gw, Pw; the CPU engine is gated on w1b / w1b_default in the main job), to finish before the timed sessions |

Snapshot of 7l3v against its commit 2491432: the only differences outside `data/` and `research/results/` were files of the internal tooling.
No difference in
`python/`, `csrc/`, `experiments/`, `tests/`, `src/`.

7l3v (the gate that counts): exit 0, passed, 20:49 PT. Peak summed PSS 25.8 GB, **above the plan's 24 GB target** (only w2 arms exceed it);
the run is untimed and completed without swapping into trouble (swap near unused when checked at 20:35). Per arm, max over files, GB:
w1a G 15.5 / CE-d2 14.9 / CE-c2 14.5; w1b 13.4 / 13.0 / 13.0; w1b_default 10.9 / 10.5 / 10.5; w2 24.7 / 25.8 / 24.3 (library reference: w1a
13.5, w1b 8.0, w1b_default 6.7, w2 22.7). The automation tool stopped its background `job wait` commands at 20:35 for low memory; the jobs
were not affected.

m1f0 (warm-policy gate): ran after 7l3v, ended 22:39 PT, passed (240 comparisons, 0 differences), peak summed PSS 10.4 GB; job code equals
commit 5f4c007 in python/, csrc/, experiments/, tests/, src/.

Memory in 7o6h, measured while running (summed PSS): 67 gate processes 19.7 GB (parent 4.5 GB; 66 workers of three idle matcher pools, about
0.23 GB each), 25 joblib workers of the medchem reference 4.3 GB, other processes on the machine about 2 GB. The parent does not accumulate
results across files. Fixes: one matcher pool alive at a time (253cef3); the W1a reference runs in sub-chunks of 50,000 molecules; the driver
records peak summed PSS per reference and per arm.
