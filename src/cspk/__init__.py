"""Legacy import alias for the research scripts in experiments/ and tests/ (they do `sys.path.insert(0, "src"); from cspk.pack import ...`).
The code lives in python/cuda_smarts/ (the installable package); this alias makes `cspk.<module>` resolve to it from a source checkout. Not part of the installed package."""
import os, sys
_py = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python")
if _py not in sys.path: sys.path.insert(0, _py)
import cuda_smarts as _pkg
__path__ = list(_pkg.__path__)
