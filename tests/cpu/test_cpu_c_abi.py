"""The C interface of the CPU side: every function declared in csrc/cpu/include/cuda_smarts/cpu_c_api.h is exported by the built libraries (cpu_engine, pack_native)
and declared with ctypes argument and result types in the wrapper; the libraries export nothing else under the cpu_ / cs_pk_ prefixes."""
import os, re, subprocess, sys
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import c_abi_check

HEADER = os.path.join(os.path.dirname(__file__), "..", "..", "csrc", "cpu", "include", "cuda_smarts", "cpu_c_api.h")
pytestmark = pytest.mark.skipif(not os.path.exists(HEADER), reason="source checkout only: the header is not part of an installed package")


def _declared(prefix): return [d for d in c_abi_check.parse(HEADER) if d[0].startswith(prefix)]


def _exported(path, prefix):
    out = subprocess.run(["nm", "-D", "--defined-only", path], capture_output=True, text=True)
    if out.returncode: pytest.skip("nm not available")
    return {l.split()[-1] for l in out.stdout.splitlines() if re.search(r" T ", l) and l.split()[-1].startswith(prefix)}


def test_cpu_engine_symbols():
    from cuda_smarts import cpu
    L = cpu.lib(); decl = _declared("cpu_")
    assert len(decl) == 10   # 7 of v0.1.0 + cpu_decode_count, cpu_decode_fill, cpu_decode_dense (exp-018 D)
    problems = [p for p in c_abi_check.check(L, HEADER) if p.split(":")[0].startswith("cpu_")]
    assert not problems, problems
    from cuda_smarts import _native
    path = _native.find("cpu_engine", source="cpu/cpu_engine.cpp", flags=_native.cpu_flags())
    assert _exported(path, "cpu_") == {d[0] for d in decl}


def test_pack_native_symbols():
    pack_native = pytest.importorskip("cuda_smarts.pack_native")
    try: L = pack_native.load()
    except RuntimeError as e: pytest.skip(str(e))
    decl = _declared("cs_pk_")
    assert len(decl) == 13
    problems = [p for p in c_abi_check.check(L, HEADER) if p.split(":")[0].startswith("cs_pk_")]
    assert not problems, problems
    assert _exported(pack_native.build(), "cs_pk_") == {d[0] for d in decl}


def test_header_parser_is_not_vacuous():
    names = {d[0] for d in c_abi_check.parse(HEADER)}
    assert {"cpu_match", "cpu_catalog_create", "cs_pk_parse", "cs_pk_match_pairs", "cs_pk_error"} <= names
