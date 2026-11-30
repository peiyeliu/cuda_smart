"""Baseline matchers used in the study (parameters as in experiments exp-001..005). Every function takes RDKit molecules and SMARTS strings and returns
hit pairs (mol_index int64[k], pattern_index int64[k]) sorted by (mol, pattern); has-match semantics (a pair is a hit if the pattern matches at least once).

RDKit: R1 python loop, R2 FilterCatalog (single thread; catalogs only), R3 process pool, R4 FilterCatalog in a process pool, R5 SubstructLibrary.
nvMolKit (optional, needs a CUDA build of nvMolKit >= 0.7): nvmolkit_raw (hasSubstructMatch), nvmolkit_lib (SubstructLibrary). Defaults: batch 4096."""
from .rdkit_baselines import r1_loop, r3_pool, r2_filtercatalog, r4_filtercatalog_pool, r5_substructlibrary
from .nvmolkit_baselines import nvmolkit_available, nvmolkit_supported, nvmolkit_raw, nvmolkit_lib
__all__ = ["r1_loop", "r3_pool", "r2_filtercatalog", "r4_filtercatalog_pool", "r5_substructlibrary", "nvmolkit_available", "nvmolkit_supported", "nvmolkit_raw", "nvmolkit_lib"]
