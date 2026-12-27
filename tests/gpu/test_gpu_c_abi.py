"""The C interface of the CUDA library: every function declared in csrc/cuda/include/cuda_smarts/cuda_c_api.h is exported by libarm_a, is declared with ctypes
argument and result types in python/cuda_smarts/gpu.py, and nothing else is exported under the cs_ prefix."""
import os, re, subprocess, sys
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import c_abi_check

HEADER = os.path.join(os.path.dirname(__file__), "..", "..", "csrc", "cuda", "include", "cuda_smarts", "cuda_c_api.h")
pytestmark = [pytest.mark.gpu, pytest.mark.skipif(not os.path.exists(HEADER), reason="no cuda_c_api.h (source checkout, after the C-interface step)")]


def test_cuda_symbols():
    gpu = pytest.importorskip("cuda_smarts.gpu")
    L = gpu.lib(); decl = c_abi_check.parse(HEADER)
    assert len(decl) >= 17            # the 16 cs_* symbols of v0.1.0 and cs_last_error
    problems = c_abi_check.check(L, HEADER)
    assert not problems, problems
    out = subprocess.run(["nm", "-D", "--defined-only", gpu.build()], capture_output=True, text=True)
    if out.returncode: pytest.skip("nm not available")
    exported = {l.split()[-1] for l in out.stdout.splitlines() if " T " in l and l.split()[-1].startswith("cs_")}
    assert exported == {d[0] for d in decl}, (sorted(exported ^ {d[0] for d in decl}))


def test_header_parser_is_not_vacuous():
    names = {d[0] for d in c_abi_check.parse(HEADER)}
    assert {"cs_match", "cs_match_coo", "cs_catalog_create", "cs_chunk_create", "cs_last_error"} <= names
