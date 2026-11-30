# exp-013 step 0: catalogs

Written by `experiments/exp-013/build.py`. 300 and 600: first ids of `default_rng(0).permutation(1155)` over C1k (nested), one pass (`whole`). 1155 (whole), 3000, 5000, 7605 (grouped split): exp-007 lists and compiled sub-catalogs, unchanged. GPU-unsupported patterns are further removed at load time by the driver (see its log).

| K | sub-catalogs | compiler-supported | outside the checked GPU mask (compiler-unsupported or flagged) | SHA-256 of the list |
|---|---|---|---|---|
| 300 | 1 | 300 | 0 | `b5df58d13a7dd11a680c3f96aa8337cd8e65665ff8e9dd8cf8434f9ae438c0c4` |
| 600 | 1 | 600 | 0 | `0a5aa8b7b210e5bb06bebf45e2adb501dc90eefc508bf66f928caff354e7d8f9` |
| 1155 | 1 | 1155 | 0 | `90cb1cec996bf4c423f2057447d4fc9f116263f6a802f50abe692b7a0a81c771` |
| 3000 | 3 | 2997 | 3 | `ea20f0bfc450668aaf5bf60611f2c98ac1c4cfbdf7c3abd7e52ec06a0468b899` |
| 5000 | 4 | 4994 | 6 | `d0c0f1d3b5c756c24dc65b2db644bc4bc094c54f0e2e24bc01776571d0e4965d` |
| 7605 | 7 | 7595 | 10 | `6ae0b3bf5ca975df3e56753cc964480f068c700e22d7162043712da1e650b5fd` |
