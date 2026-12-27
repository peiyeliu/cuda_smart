"""ctypes wrapper of the native packer (csrc/cpu/pack_native.cpp): SMILES strings -> the packed arrays of pack.py, parsed and packed by
RDKit in C++ on OpenMP threads, plus RDKit matches on the molecules parsed there. pack.py stays the reference implementation.

The library links the RDKit of the running environment (conda: librdkit + librdkit-dev + Boost headers). load() refuses a library whose
RDKit version (headers it was compiled with, or the library it is linked to) differs from rdBase.rdkitVersion."""
import ctypes, os, re, shutil, sys, threading, time
import numpy as np
from rdkit import rdBase

from . import _native
from .pack import ATOM_DTYPE

_lib = None
_error = None
_lock = threading.Lock()


def _prefix():
    return os.environ.get("CUDA_SMARTS_RDKIT_PREFIX") or sys.prefix


def header_version(prefix):
    """version of the RDKit headers under prefix (from the cmake package file installed with them)"""
    f = os.path.join(prefix, "lib", "cmake", "rdkit", "rdkit-config-version.cmake")
    if not os.path.exists(f) or not os.path.isdir(os.path.join(prefix, "include", "rdkit")):
        raise RuntimeError("no RDKit development files under %s (conda: librdkit-dev libboost-devel)" % prefix)
    m = re.search(r'PACKAGE_VERSION\s+"([^"]+)"', open(f).read())
    if not m:
        raise RuntimeError("cannot read the RDKit version from %s" % f)
    return m.group(1)


def build_flags(prefix, version):
    lib = os.path.join(prefix, "lib")
    f = _native.cpu_flags()
    f[f.index("-std=c++17")] = "-std=c++20"
    f += ["-DCS_RDKIT_BUILD_VERSION=\"%s\"" % version, "-DBOOST_ALLOW_DEPRECATED_HEADERS",
          "-isystem", os.path.join(prefix, "include", "rdkit"), "-isystem", os.path.join(prefix, "include"),
          "-L" + lib, "-Wl,-rpath," + lib]
    return f


LIBS = ["-lRDKitSubstructMatch", "-lRDKitSmilesParse", "-lRDKitGraphMol", "-lRDKitRDGeneral"]


def build():
    if os.environ.get("CUDA_SMARTS_PACK_NATIVE_LIB") or os.path.exists(os.path.join(_native.PKG, "_libs", "libpack_native" + _native._suffix())):
        return _native.find("pack_native")
    prefix = _prefix()
    cxx = os.environ.get("CUDA_SMARTS_CXX") or next((p for p in (os.path.join(prefix, "bin", "x86_64-conda-linux-gnu-g++"),
                                                               os.path.join(prefix, "bin", "g++")) if os.path.exists(p)), None) or shutil.which("g++")
    return _native.find("pack_native", sources=["cpu/pack_native.cpp", "cpu/fallback_native.cpp"], compiler=cxx, flags=build_flags(prefix, header_version(prefix)), libs=LIBS)


def load():
    """the loaded library; raises RuntimeError (and keeps raising) when it cannot be built / loaded or the RDKit versions differ"""
    global _lib, _error
    with _lock:
        if _lib is not None:
            return _lib
        if _error is not None:
            raise RuntimeError(_error)
        try:
            L = ctypes.CDLL(build())
            P, C, I, I64 = ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_int64
            for name, res, args in (("cs_pk_error", C, []), ("cs_pk_build_rdkit_version", C, []), ("cs_pk_linked_rdkit_version", C, []),
                                    ("cs_pk_parse", P, [C, I64, I64, I, P, P, I]), ("cs_pk_fill", I, [P, I, P, I64, P, P, P, I]),
                                    ("cs_pk_blobs", I64, [P, P, I]), ("cs_pk_blobs_copy", None, [P, P]), ("cs_pk_queries", P, [C, I64, I64]),
                                    ("cs_pk_queries_free", None, [P]), ("cs_pk_match", I64, [P, P, P, I64, I, P]), ("cs_pk_hits", None, [P, P, P]),
                                    ("cs_pk_free", None, [P, I]), ("cs_pk_match_pairs", I, [P, C, I64, I64, P, P, P, I]),
                                    ("cs_fb_error", C, []), ("cs_fb_error_item", I64, []), ("cs_fb_whole", P, [P, I, P, I64, P, I64, P, I64, I, P, P]),
                                    ("cs_fb_result_n", I64, [P]), ("cs_fb_result_copy", None, [P, P, P]), ("cs_fb_result_free", None, [P]),
                                    ("cs_fb_pairs", I, [P, I, P, I64, P, I64, P, P, P, I, P])):
                f = getattr(L, name); f.restype = res; f.argtypes = args
            built, linked = L.cs_pk_build_rdkit_version().decode(), L.cs_pk_linked_rdkit_version().decode()
            if not built == linked == rdBase.rdkitVersion:
                raise RuntimeError("RDKit version mismatch: native packer compiled with %s, linked to %s, Python rdkit is %s" %
                                   (built, linked, rdBase.rdkitVersion))
        except Exception as e:
            _error = "native packer unavailable: %s" % e
            raise RuntimeError(_error) from e
        _lib = L
        return _lib


def _ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def _err(L):
    return RuntimeError("native packer: " + L.cs_pk_error().decode(errors="replace"))


def join(smiles):
    """list of str -> bytes joined by NUL; TypeError if an item is not a str"""
    return "\0".join(smiles).encode()


class Queries:
    """a pattern list for the RDKit matches made in C++ (used by one calling thread at a time)"""
    def __init__(self, patterns):
        self.L = load(); self.M = len(patterns); b = join(patterns)
        self.h = self.L.cs_pk_queries(b, len(b), self.M)
        if not self.h:
            raise _err(self.L)

    def __del__(self):
        if getattr(self, "h", None):
            self.L.cs_pk_queries_free(self.h); self.h = None

    def match_pairs(self, smiles, off, pats, threads=1):
        """molecule i is tested against pats[off[i]:off[i+1]] -> bool per pair"""
        off = np.ascontiguousarray(off, np.int64); pats = np.ascontiguousarray(pats, np.int32); hit = np.zeros(len(pats), np.uint8)
        b = join(smiles)
        if self.L.cs_pk_match_pairs(self.h, b, len(b), len(smiles), _ptr(off), _ptr(pats), _ptr(hit), threads) < 0:
            raise _err(self.L)
        return hit.view(bool)


def pack(smiles, threads, queries=None, rest=(), blobs=False, other=False, oversized=False):
    """smiles: list of str. -> dict(n, parts [(W, local ids uint32, dict(atom_off, atoms, adj))], fallback [ids], invalid [ids],
    times dict of (t0, t1) monotonic intervals; with queries: R, C (RDKit hits of `rest` on packed molecules and of all patterns on
    fallback molecules) and rdkit_pairs; with other: other = (ids, atom_off, atoms) of the fallback molecules, atom records holding
    only Z, h_atom, charge and the aromatic flag; with blobs: blobs uint8, blob_len int64 [n] (Mol.ToBinary(), empty for invalid molecules))"""
    L = load(); n = len(smiles); times = {}
    t0 = time.monotonic()
    b = join(smiles) if n else b""
    cls = np.zeros(n, np.int8); na = np.zeros(n, np.uint32)
    h = L.cs_pk_parse(b, len(b), n, threads, _ptr(cls), _ptr(na), int(bool(oversized)))
    if not h:
        raise _err(L)
    try:
        t1 = time.monotonic(); times["parse"] = (t0, t1)
        parts = []
        for W in ((1, 2, 4, 8, 16) if oversized else (1, 2, 4)):
            ids = np.nonzero(cls == W)[0].astype(np.uint32)
            if not len(ids):
                continue
            off = np.zeros(len(ids) + 1, np.uint32); off[1:] = np.cumsum(na[ids]); N = int(off[-1])
            atoms = np.zeros(N, ATOM_DTYPE); adj = np.zeros((N, 6, W), np.uint64)
            if L.cs_pk_fill(h, W, _ptr(ids), len(ids), _ptr(off), _ptr(atoms), _ptr(adj), threads) < 0:
                raise _err(L)
            parts.append((W, ids, dict(atom_off=off, atoms=atoms, adj=adj)))
        out = dict(n=n, parts=parts, fallback=np.nonzero(cls == 0)[0].tolist(), invalid=np.nonzero(cls < 0)[0].tolist(), times=times)
        if other:
            ids = np.nonzero(cls == 0)[0].astype(np.uint32); off = np.zeros(len(ids) + 1, np.uint32); off[1:] = np.cumsum(na[ids]); atoms = np.zeros(int(off[-1]), ATOM_DTYPE)
            if len(ids) and L.cs_pk_fill(h, 0, _ptr(ids), len(ids), _ptr(off), _ptr(atoms), None, threads) < 0:
                raise _err(L)
            out["other"] = (ids, off, atoms)
        if blobs:
            lens = np.zeros(n, np.int64); total = L.cs_pk_blobs(h, _ptr(lens), threads)
            if total < 0:
                raise _err(L)
            buf = np.zeros(total, np.uint8); L.cs_pk_blobs_copy(h, _ptr(buf)); out["blobs"] = buf; out["blob_len"] = lens
        t2 = time.monotonic(); times["pack"] = (t1, t2)
        if queries is not None:
            r = np.ascontiguousarray(rest, np.int32); pairs = ctypes.c_int64(0)
            k = L.cs_pk_match(h, queries.h, _ptr(r), len(r), threads, ctypes.byref(pairs))
            if k < 0:
                raise _err(L)
            R = np.zeros(k, np.int64); C = np.zeros(k, np.int32); L.cs_pk_hits(h, _ptr(R), _ptr(C))
            out.update(R=R, C=C.astype(np.int64), rdkit_pairs=pairs.value); times["fallback"] = (t2, time.monotonic())
        return out
    finally:
        t = time.monotonic(); L.cs_pk_free(h, threads); times["free"] = (t, time.monotonic())
