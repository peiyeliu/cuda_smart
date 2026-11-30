"""Locating / building the native libraries without hard-coded paths.
Lookup order for library `name` ("cpu_engine" | "arm_a"):
 1. environment variable CUDA_SMARTS_<NAME>_LIB (explicit path to the shared library);
 2. a library installed with the package (<package dir>/_libs/lib<name>.so — built by CMake / scikit-build-core);
 3. source checkout only: JIT build of csrc/... into a user cache dir (XDG_CACHE_HOME or ~/.cache/cuda_smarts), keyed by the source hash and flags.
Build flags are portable by default; CUDA_SMARTS_NATIVE=1 opts in to -march=native (what the research timings used)."""
import glob, hashlib, os, platform, shutil, subprocess, sys

PKG = os.path.dirname(os.path.abspath(__file__))
ENV = "CUDA_SMARTS"

def _suffix(): return ".dylib" if sys.platform == "darwin" else ".so"

def _csrc():
    for up in (os.path.join(PKG, "..", ".."), os.path.join(PKG, "..")):
        d = os.path.join(up, "csrc")
        if os.path.isdir(d): return os.path.abspath(d)
    return None

def cache_dir():
    base = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    d = os.path.join(base, ENV.lower()); os.makedirs(d, exist_ok=True); return d

def cpu_flags():
    f = ["-O3", "-fopenmp", "-shared", "-fPIC", "-std=c++17"]
    if os.environ.get(ENV + "_NATIVE") == "1": f.append("-march=native")
    elif platform.machine() in ("x86_64", "AMD64"): f += ["-march=x86-64-v3"]   # AVX2/BMI2/POPCNT baseline (2015+ CPUs); native is opt-in
    return f

def find(name, source=None, compiler=None, flags=None, libs=None):
    env = os.environ.get("%s_%s_LIB" % (ENV, name.upper()))
    if env: return env
    p = os.path.join(PKG, "_libs", "lib" + name + _suffix())
    if os.path.exists(p): return p
    csrc = _csrc()
    if csrc is None or source is None:
        raise RuntimeError("native library %r not found: install the package (cmake build) or set %s_%s_LIB" % (name, ENV, name.upper()))
    src = os.path.join(csrc, source); d = os.path.dirname(src)
    text = b"".join(open(f, "rb").read() for f in [src] + sorted(glob.glob(os.path.join(d, "*.cuh")) + glob.glob(os.path.join(d, "*.h"))))   # the source and the headers beside it
    h = hashlib.md5(text + " ".join(list(flags or []) + list(libs or [])).encode()).hexdigest()[:10]
    out = os.path.join(cache_dir(), "lib%s_%s%s" % (name, h, _suffix()))
    if not os.path.exists(out):
        cc = compiler or shutil.which("g++") or shutil.which("c++")
        if cc is None: raise RuntimeError("no C++ compiler found to build %s" % name)
        tmp = out + ".tmp%d" % os.getpid(); subprocess.run([cc] + list(flags or []) + [src, "-o", tmp] + list(libs or []), check=True); os.replace(tmp, out)
    return out

def find_cuda_compiler():
    for cand in (os.environ.get("NVCC"), os.path.join(os.environ.get("CUDA_HOME", ""), "bin", "nvcc") if os.environ.get("CUDA_HOME") else None, shutil.which("nvcc")):
        if cand and os.path.exists(cand): return cand
    return None
