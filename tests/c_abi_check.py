"""Shared by tests/cpu/test_c_abi.py and tests/gpu/test_c_abi.py: parse a C header of this project and compare it with a loaded shared library and with the
ctypes declarations of the Python wrapper (every exported function exists, has the argument count and, for pointer / non-int results, the result type that the
header declares; none is left with the ctypes default)."""
import ctypes, re

CT = {"int": ctypes.c_int, "long": ctypes.c_long, "float": ctypes.c_float, "double": ctypes.c_double, "int64_t": ctypes.c_int64, "int32_t": ctypes.c_int32, "uint32_t": ctypes.c_uint32,
      "long long": ctypes.c_longlong, "void": None}


def parse(header_path):
    """[(name, return type, [parameter types])] of the function declarations in a C header"""
    text = re.sub(r"/\*.*?\*/", " ", open(header_path).read(), flags=re.S); text = re.sub(r"//[^\n]*", " ", text)
    text = "\n".join(l for l in text.splitlines() if not l.lstrip().startswith("#"))
    out = []
    for m in re.finditer(r"([A-Za-z_][\w \t\*]*?)\b(\w+)\s*\(([^()]*)\)\s*;", text):
        ret, name, args = " ".join(m.group(1).split()), m.group(2), m.group(3).strip()
        if ret in ("typedef", "return"): continue
        params = [] if args in ("", "void") else [a.strip() for a in args.split(",")]
        out.append((name, ret, params))
    return out


def check(lib, header_path):
    """returns a list of problems (empty = the library exports every declared function and the wrapper declares all of them)"""
    bad = []; decl = parse(header_path)
    if not decl: return ["no declarations found in %s" % header_path]
    for name, ret, params in decl:
        try: f = getattr(lib, name)
        except AttributeError: bad.append("%s: not exported by the library" % name); continue
        if f.argtypes is None: bad.append("%s: ctypes argtypes not declared" % name)
        elif len(f.argtypes) != len(params): bad.append("%s: %d ctypes argtypes, %d parameters in the header" % (name, len(f.argtypes), len(params)))
        if "*" in ret:
            want = ctypes.c_char_p if "char" in ret else ctypes.c_void_p
            if f.restype is not want: bad.append("%s: restype %r, header returns %r" % (name, f.restype, ret))
        elif ret in CT and f.restype is not CT[ret]: bad.append("%s: restype %r, header returns %r" % (name, f.restype, ret))
    return bad
