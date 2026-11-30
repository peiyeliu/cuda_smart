"""cuda_smarts: exact batched SMARTS has-match (RDKit semantics) with a compiled catalog, on the CPU or with CUDA. Public API: README.md ("Python API") and the docstrings of api.py.
Lower-level modules (pack, compile, compile2, split, cpu, gpu): see experiments/exp-002/INTERFACE.md."""
import sys as _sys

__all__ = ["Matcher", "PackedCorpus", "match", "filter", "pack", "save", "load"]
_API = ("Matcher", "PackedCorpus", "match", "filter", "save", "load")


def __getattr__(name):   # lazy: importing the package does not import RDKit
    if name in __all__:
        import importlib
        # `pack` is both the public function and the packer submodule (cuda_smarts.pack): load the submodule first, then bind the function
        # and give it the module's names, so that both `cs.pack(mols)` and `import cuda_smarts.pack as P; P.pack_mols` work.
        mod = importlib.import_module(__name__ + ".pack"); api = importlib.import_module(__name__ + ".api")

        def pack(mols_or_smiles, **kwargs):
            return api.pack(mols_or_smiles, **kwargs)
        pack.__doc__ = api.pack.__doc__
        for k, v in vars(mod).items():
            if not k.startswith("__"):
                setattr(pack, k, v)
        globals().update({n: getattr(api, n) for n in _API}); globals()["pack"] = pack
        return globals()[name]
    raise AttributeError("module %r has no attribute %r" % (__name__, name))


class _Package(type(_sys)):
    """a direct `import cuda_smarts.pack` would bind the submodule over the public function: resolve `pack` through __getattr__ instead"""
    def __setattr__(self, name, value):
        if name == "pack" and isinstance(value, type(_sys)):
            return
        super().__setattr__(name, value)


_sys.modules[__name__].__class__ = _Package
