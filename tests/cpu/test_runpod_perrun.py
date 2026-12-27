"""exp-020 analysis: the fallback counters in results.jsonl are running totals of an arm's Fallback object; summarize must use per-run differences."""
import json, os, sys
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SUITE = os.path.join(ROOT, "experiments", "runpod_suite")


def _rs():
    sys.path.insert(0, SUITE); sys.path.insert(0, os.path.join(ROOT, "python")); import importlib; return importlib.import_module("run_stage")


def _rec(cell, arm, rep, mols, cpu=None, **kw):
    info = dict(fallback_mols=mols, fallback_pairs=mols * 286.0, fallback_cpu_s=cpu if cpu is not None else mols * 0.015, fallback_wall_s=mols * 0.0006, fallback_threads=25.0, build_s=0.5)
    return dict(kind="repeat", cell=cell, arm=arm, rep=rep, wall_s=3.0 + rep * 0.01, ok=True, sha256="x", info=info, **kw)


def test_per_run_differences_and_the_first_record_keeps_its_value():
    R = _rs(); rec = [_rec("c", "a", i, 3455.0 * (i + 1)) for i in range(3)]
    out = R.per_run(rec)
    assert [r["info"]["fallback_mols"] for r in out] == [3455.0, 3455.0, 3455.0] and [round(r["info"]["fallback_pairs"] / 286.0) for r in out] == [3455] * 3
    assert [r["info"]["fallback_mols"] for r in rec] == [3455.0, 6910.0, 10365.0]                       # the input is not modified
    assert all(r["info"]["fallback_threads"] == 25.0 and r["info"]["build_s"] == 0.5 and r["wall_s"] == o["wall_s"] for r, o in zip(out, rec))   # other fields untouched


def test_a_superseded_rerun_is_counted_in_the_differences_but_not_in_the_medians(tmp_path):
    R = _rs()
    recs = [_rec("c", "a", 0, 100.0), _rec("c", "a", 1, 200.0), _rec("c", "a", 1, 300.0, superseded=True), _rec("c", "a", 2, 400.0), _rec("c", "b", 1, 50.0), _rec("c", "a", 3, 500.0)]
    # file order: the superseded re-run (300) is between 200 and 400: its 100 is not charged to repeat 2
    out = R.per_run(recs); assert [r["info"]["fallback_mols"] for r in out if r["arm"] == "a"] == [100.0, 100.0, 100.0, 100.0, 100.0] and [r["info"]["fallback_mols"] for r in out if r["arm"] == "b"] == [50.0]
    # the summary: medians over the repeats that count, per-run values
    with open(tmp_path / "results.jsonl", "w") as fh:
        for r in recs: fh.write(json.dumps(r) + "\n")
    rows = R.summarize(str(tmp_path)); ra = next(x for x in rows if x["arm"] == "a")
    assert ra["info_fallback_mols"] == 100.0 and abs(ra["info_fallback_cpu_s"] - 1.5) < 1e-9 and ra["info_fallback_threads"] == 25.0 and ra["n"] == 3


def test_a_reset_counter_keeps_its_value_and_cells_are_independent():
    R = _rs(); recs = [_rec("c1", "a", 0, 100.0), _rec("c1", "a", 1, 200.0), _rec("c1", "a", 2, 40.0), _rec("c2", "a", 0, 70.0), _rec("c2", "a", 1, 140.0)]
    assert [r["info"]["fallback_mols"] for r in R.per_run(recs)] == [100.0, 100.0, 40.0, 70.0, 70.0]
    assert R.per_run([dict(kind="truth", cell="c")]) == [dict(kind="truth", cell="c")] and R.per_run([]) == []


def test_a_resumed_cell_starts_a_new_total_even_when_it_equals_the_old_one():
    R = _rs()
    # first process: warm-up and repeats 1-2 (totals 100, 200, 300); killed; the resume prepares the arm again: warm-up total 100 (rep 0), repeat 1 total 200, ...
    recs = [_rec("c", "a", 0, 100.0), _rec("c", "a", 1, 200.0), _rec("c", "a", 2, 300.0), _rec("c", "a", 0, 100.0), _rec("c", "a", 1, 200.0)]
    assert [r["info"]["fallback_mols"] for r in R.per_run(recs)] == [100.0, 100.0, 100.0, 100.0, 100.0]
    # a resume without the warm-up: repeats 1-2 done (200, 300), repeat 4 comes next with a new total equal to an old one: the jump in rep starts a new total
    recs = [_rec("c", "a", 1, 100.0), _rec("c", "a", 2, 200.0), _rec("c", "a", 4, 200.0)]
    assert [r["info"]["fallback_mols"] for r in R.per_run(recs)] == [100.0, 100.0, 200.0]
    # a superseded re-run has the previous rep: still a continuation
    recs = [_rec("c", "a", 0, 100.0), _rec("c", "a", 1, 200.0), _rec("c", "a", 1, 300.0, superseded=True), _rec("c", "a", 2, 400.0)]
    assert [r["info"]["fallback_mols"] for r in R.per_run(recs)] == [100.0, 100.0, 100.0, 100.0]


def test_fresh_mode_rows_are_not_differenced_and_the_priming_is_subtracted_other_modes_are_differenced():
    mk = lambda mode, rep, mols, pf=None: dict(kind="repeat", cell="c", arm="a", rep=rep, memory_mode=mode, prime_fallback=pf, info=dict(fallback_mols=mols, fallback_pairs=5.0))
    R = _rs(); fr = R.per_run([mk("fresh", 0, 130.0, 30), mk("fresh", 1, 130.0, 30), mk("fresh", 2, 125.0, 25)])
    assert [r["info"]["fallback_mols"] for r in fr] == [100.0, 100.0, 100.0] and [r["info"]["fallback_pairs"] for r in fr] == [5.0] * 3
    for mode in ("default", "trim", "alt_untrimmed_start", "alt_trimmed_start"):
        out = R.per_run([mk(mode, 0, 100.0), mk(mode, 1, 200.0), mk(mode, 2, 300.0)])
        assert [r["info"]["fallback_mols"] for r in out] == [100.0, 100.0, 100.0], mode
