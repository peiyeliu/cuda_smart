#!/usr/bin/env python
"""H2 verdict from the `h2_block` cell of an R1 summary.json (design v4).
Reference = the lowest median wall time among the eight per-pair arms (modes 0 and 10 at 256 and 128 atoms, each with the native and the Python fallback). `+CountFilter` always counts with the native fallback.
Verdict ratio = reference wall / +CountFilter (native) wall: >= 1.5 clear, 1.1-1.5 small, 0.9-1.1 none, < 0.9 slower. Also written: the native-against-native ratio (best native per-pair arm / +CountFilter native) and the
+CountFilter with the Python fallback for completeness. Times are of one session only; sessions are never pooled.
The final per-pair versions (T3, exp-019) give the verdict; `base_on_both_sides` repeats it with the BASE per-pair versions (the `_base` arms).
usage: h2_verdict.py --summary R1/summary.json --out h2.json [--cell h2_block]"""
import argparse, json, sys

PER_PAIR = ("gpu_perpair0", "gpu_perpair0_a128", "gpu_perpair", "gpu_perpair_a128")
PER_PAIR_BASE = ("gpu_perpair0_base", "gpu_perpair0_a128_base", "gpu_perpair_base", "gpu_perpair_a128_base")   # exp-019: the paper's first kernels (no T3), tuned separately

BASE_LABEL = "informative: BASE rule 3 not triggered (T3 ported to modes 0 and 10)"


def band(r):
    return "clear" if r >= 1.5 else "small" if r >= 1.1 else "none" if r >= 0.9 else "slower"


def verdict(cells, cell="h2_block", per_pair=PER_PAIR):
    w = {k.split("/", 1)[1]: v for k, v in cells.items() if k.split("/", 1)[0] == cell}
    need = [a + sfx for a in per_pair for sfx in ("", "_pyfb")] + ["gpu_countfilter"]
    missing = [a for a in need if a not in w]
    if missing: return dict(ok=False, missing=missing)
    if not all(w[a]["exact"] for a in need): return dict(ok=False, error="an arm of the block is not exact")
    med = {a: w[a]["median_s"] for a in w}
    eight = {a: med[a] for a in need if a != "gpu_countfilter"}; ref = min(eight, key=eight.get); cf = med["gpu_countfilter"]
    nat = {a: med[a] for a in per_pair}; ref_nat = min(nat, key=nat.get)
    out = dict(ok=True, cell=cell, reference=ref, reference_wall_s=eight[ref], countfilter_native_wall_s=cf, ratio=eight[ref] / cf, band=band(eight[ref] / cf),
               native_vs_native=dict(reference=ref_nat, reference_wall_s=nat[ref_nat], ratio=nat[ref_nat] / cf, band=band(nat[ref_nat] / cf)),
               all_medians_s=med, flagged_repeats={a: w[a].get("flagged", 0) for a in w})
    if "gpu_countfilter_pyfb" in med: out["countfilter_python_fallback"] = dict(wall_s=med["gpu_countfilter_pyfb"], ratio_reference_to_it=eight[ref] / med["gpu_countfilter_pyfb"])
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--summary", required=True); ap.add_argument("--out", required=True); ap.add_argument("--cell", default="h2_block"); a = ap.parse_args()
    cells = json.load(open(a.summary))["cells"]
    v = verdict(cells, a.cell)
    if v["ok"]: v["base_on_both_sides"] = dict(verdict(cells, a.cell, PER_PAIR_BASE), label=BASE_LABEL)   # the same verdict with the BASE kernels of modes 0 and 10 (exp-019 rule: judged beside the final one)
    json.dump(v, open(a.out, "w"), indent=1); print(json.dumps(v, indent=1)); sys.exit(0 if v["ok"] else 1)


if __name__ == "__main__":
    main()
