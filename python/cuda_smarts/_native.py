"""Locating / building the native libraries without hard-coded paths.
Lookup order for library `name` ("cpu_engine" | "arm_a"):
 1. environment variable CUDA_SMARTS_<NAME>_LIB (explicit path to the shared library);
 2. a library installed with the package (<package dir>/_libs/lib<name>.so — built by CMake / scikit-build-core);
 3. source checkout only: JIT build of csrc/... into a user cache dir (XDG_CACHE_HOME or ~/.cache/cuda_smarts), keyed by the hash of all sources, all
    headers (nested folders included), the flags and the compiler.
Build flags are portable by default; CUDA_SMARTS_NATIVE=1 opts in to -march=native (what the research timings used)."""
import concurrent.futures, hashlib, os, platform, shutil, subprocess, sys, tempfile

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

HEADER_EXT = (".h", ".hh", ".hpp", ".cuh")
LINK_ONLY = ("--shared", "-shared")


def sources_in(subtree, exts=(".cu", ".cpp")):
    """all source files under csrc/<subtree> (recursive, sorted), as paths relative to csrc; the source list of a library built from a whole folder"""
    csrc = _csrc(); root = os.path.join(csrc, subtree) if csrc else None
    if root is None or not os.path.isdir(root): return []
    return sorted(os.path.relpath(os.path.join(d, f), csrc) for d, _, fs in os.walk(root) for f in fs if f.endswith(exts))


def header_files(csrc, sources):
    """every header the sources can include: all headers, recursively, under csrc/common and under the top folder of each source (nested folders included)"""
    tops = {"common"} | {s.replace("\\", "/").split("/")[0] for s in sources if "/" in s}
    return sorted(os.path.join(d, f) for t in sorted(tops) for d, _, fs in os.walk(os.path.join(csrc, t)) for f in fs if f.endswith(HEADER_EXT))


def include_dirs(csrc, sources):
    """-I paths: csrc itself, and for each top folder of the sources the folder and its include/ subfolder (when present)"""
    tops = sorted({s.replace("\\", "/").split("/")[0] for s in sources if "/" in s}); out = [csrc]
    for t in tops:
        for d in (os.path.join(csrc, t), os.path.join(csrc, t, "include")):
            if os.path.isdir(d): out.append(d)
    return out


def cache_key(csrc, sources, flags, libs, compiler):
    h = hashlib.md5()
    for f in [os.path.join(csrc, s) for s in sources] + header_files(csrc, sources):   # path relative to csrc and content of every file
        h.update(os.path.relpath(f, csrc).encode() + b"\0"); h.update(open(f, "rb").read()); h.update(b"\0")
    h.update((" ".join(list(flags or []) + list(libs or [])) + "|" + str(compiler)).encode())
    return h.hexdigest()[:10]


def _run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode: raise RuntimeError("native build failed: %s\n%s" % (" ".join(cmd[:6]) + " ...", r.stderr[-4000:]))


def find(name, source=None, compiler=None, flags=None, libs=None, sources=None):
    """path of the library; `sources`: file names relative to csrc (a list; `source` is one name). Several sources are compiled to objects in parallel
    and linked; the cache key covers every source, every header under csrc/common and the source folders (nested ones too), the flags and the compiler."""
    env = os.environ.get("%s_%s_LIB" % (ENV, name.upper()))
    if env: return env
    p = os.path.join(PKG, "_libs", "lib" + name + _suffix())
    if os.path.exists(p): return p
    csrc = _csrc(); sources = list(sources or ([source] if source else []))
    if csrc is None or not sources:
        raise RuntimeError("native library %r not found: install the package (cmake build) or set %s_%s_LIB" % (name, ENV, name.upper()))
    cc = compiler or shutil.which("g++") or shutil.which("c++")
    if cc is None: raise RuntimeError("no C++ compiler found to build %s" % name)
    out = os.path.join(cache_dir(), "lib%s_%s%s" % (name, cache_key(csrc, sources, flags, libs, cc), _suffix()))
    if os.path.exists(out): return out
    flags = list(flags or []); inc = ["-I" + d for d in include_dirs(csrc, sources)]; tmp = out + ".tmp%d" % os.getpid()
    if len(sources) == 1 and not os.path.exists(os.path.join(csrc, "common")):   # one file, no shared headers: the original one-step build
        _run([cc] + flags + inc + [os.path.join(csrc, sources[0]), "-o", tmp] + list(libs or []))
    else:
        cflags = [f for f in flags if f not in LINK_ONLY and not f.startswith(("-L", "-Wl,"))]; tmpdir = tempfile.mkdtemp(prefix="cs_obj_", dir=cache_dir())
        try:
            objs = [os.path.join(tmpdir, "%d_%s.o" % (i, os.path.basename(s))) for i, s in enumerate(sources)]
            with concurrent.futures.ThreadPoolExecutor(max_workers=min(len(sources), os.cpu_count() or 1)) as ex:
                for f in [ex.submit(_run, [cc] + cflags + inc + ["-c", os.path.join(csrc, s), "-o", o]) for s, o in zip(sources, objs)]: f.result()
            _run([cc] + flags + objs + ["-o", tmp] + list(libs or []))
        finally: shutil.rmtree(tmpdir, ignore_errors=True)
    os.replace(tmp, out)
    return out

def find_cuda_compiler():
    for cand in (os.environ.get("NVCC"), os.path.join(os.environ.get("CUDA_HOME", ""), "bin", "nvcc") if os.environ.get("CUDA_HOME") else None, shutil.which("nvcc")):
        if cand and os.path.exists(cand): return cand
    return None
