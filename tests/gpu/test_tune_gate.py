"""tune.py records only the library's shared-memory refusal (gpu.LaunchTooLarge) as a refused configuration; any other error stops it with a non-zero exit."""
import os, subprocess, sys
import pytest

pytestmark = pytest.mark.gpu
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
TUNE = os.path.join(ROOT, "experiments", "runpod_suite", "tune.py")


def _run(tmp_path, **env):
    e = dict(os.environ, **env); e["PYTHONPATH"] = os.path.join(ROOT, "python") + os.pathsep + e.get("PYTHONPATH", "")
    return subprocess.run([sys.executable, TUNE, "--out", str(tmp_path / "t.json"), "--dry-run", "--arms", "gpu_perpair_base", "--repeats", "1"], capture_output=True, text=True, env=e, cwd=ROOT)


def test_clean_dry_run_passes(tmp_path):
    r = _run(tmp_path)
    assert r.returncode == 0, r.stdout[-400:] + r.stderr[-600:]
    assert "gpu_perpair_base" in (tmp_path / "t.json").read_text()


def test_other_error_stops_tuning(tmp_path):
    r = _run(tmp_path, CS_TUNE_INJECT="fault")
    assert r.returncode != 0 and "illegal memory access" in (r.stdout + r.stderr)


def test_a_stopped_call_keeps_the_configurations_measured_so_far(tmp_path):
    import csv, json
    r = _run(tmp_path, CS_TUNE_INJECT="fault_after_2"); assert r.returncode != 0
    rows = list(csv.DictReader(open(tmp_path / "tuning_table.csv"))); assert len(rows) == 2 and all(x["exact"] == "True" and x["median_s"] for x in rows)
    lines = [json.loads(l) for l in open(tmp_path / "results.jsonl")]; assert [x["kind"] for x in lines] == ["tune_config"] * 2 and lines[0]["arm"] == "gpu_perpair_base" and lines[0]["wall_all_s"]
    assert not (tmp_path / "t.json").exists()      # the pick is made at the end only, from complete data


def test_complete_run_writes_table_and_results_for_every_configuration(tmp_path):
    import csv
    assert _run(tmp_path).returncode == 0
    assert len(list(csv.DictReader(open(tmp_path / "tuning_table.csv")))) == len(open(tmp_path / "results.jsonl").read().splitlines()) >= 12
