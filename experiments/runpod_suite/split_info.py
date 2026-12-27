#!/usr/bin/env python
"""Save Matcher.split_info (policy, number of groups, total matrix rows) once per arm and split policy at 3,000 and 7,605 patterns, in a step of its own (no timing, no molecules):
the counts survive when the timing of the splitting ablation is cut. Arms: gpu_perpair0, gpu_perpair, gpu_countfilter, gpu_trie (policies greedy, input) and for the two per-pair arms also none.
The counts need only the compile step of the Matcher (CPU), so this runs on the CPU pod or anywhere.
usage: split_info.py --out DIR [--dry-run] [--sets n3000,n7605] [--data-dir DIR]   -> DIR/split_info.json and split_info.csv; exit 1 if a combination fails other than by being unavailable"""
import argparse, csv, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "..", "python"))
import common as C, run_stage as RS  # noqa: E402


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--dry-run", action="store_true"); ap.add_argument("--sets", default="n3000,n7605")
    ap.add_argument("--data-dir", default=C.DATA); a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); C.OUT = a.out
    import cuda_smarts
    dcfg = json.load(open(os.path.join(HERE, "configs", "datasets.json"))); rows = []; bad = 0
    for ps in a.sets.split(","):
        _, pats, _, _ = RS.load_inputs(dict(dataset="chembl_100k_seed0", patterns=ps), dcfg, a.dry_run, a.data_dir)
        for arm, policies in (("perpair0", ("greedy", "input", "none")), ("perpair", ("greedy", "input", "none")), ("countfilter", ("greedy", "input")), ("trie", ("greedy", "input"))):
            for pol in policies:
                row = dict(patterns=ps, n_patterns=len(pats), arm="gpu_" + arm, policy=pol, n_groups="", matrix_rows="", note="")
                try:
                    with cuda_smarts.Matcher(pats, backend="cuda", gpu_arm=arm, split=pol) as m: row.update(n_groups=m.split_info["n_groups"], matrix_rows=m.split_info["matrix_rows"])
                except (TypeError, ValueError) as e:      # an option the checkout does not have, or a combination the Matcher refuses
                    row["note"] = "unavailable: %s" % str(e)[:150]
                except Exception as e:                    # anything else is a failure of the step
                    row["note"] = "FAILED: %s: %s" % (type(e).__name__, str(e)[:150]); bad += 1
                rows.append(row); print(row, flush=True)
    json.dump(dict(dry_run=a.dry_run, rows=rows), open(os.path.join(a.out, "split_info.json"), "w"), indent=1)
    with open(os.path.join(a.out, "split_info.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0])); w.writeheader(); [w.writerow(r) for r in rows]
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
