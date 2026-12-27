"""The memory-check script accepts only the library's shared-memory refusal (gpu.LaunchTooLarge); any other error, an illegal memory access included, must end it non-zero."""
import os, subprocess, sys
import pytest

pytestmark = pytest.mark.gpu
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(ROOT, "experiments", "exp-018", "memcheck_modes.py")


def _run(**env):
    e = dict(os.environ, **env); e["PYTHONPATH"] = os.path.join(ROOT, "python") + os.pathsep + e.get("PYTHONPATH", "")
    return subprocess.run([sys.executable, SCRIPT, "12", "30"], capture_output=True, text=True, env=e, cwd=ROOT)


def test_clean_run_passes_and_names_the_refusals():
    r = _run()
    assert r.returncode == 0, r.stdout[-500:] + r.stderr[-500:]
    assert "launches" in r.stdout
    for l in r.stdout.splitlines():
        if l.startswith("refused"): assert "dynamic shared memory" in l, l      # every refusal is the size refusal


def test_other_error_fails_the_script():
    r = _run(CS_MEMCHECK_INJECT="fault")
    assert r.returncode != 0 and "illegal memory access" in (r.stdout + r.stderr)


def test_too_large_is_a_distinct_exception():
    from cuda_smarts import gpu
    assert issubclass(gpu.LaunchTooLarge, RuntimeError)
    assert not issubclass(RuntimeError, gpu.LaunchTooLarge)
