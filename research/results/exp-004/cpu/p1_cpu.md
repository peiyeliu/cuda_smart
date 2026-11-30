# P1 CPU positioning rows (job kiip, quiet machine, unpinned, 1 warm-up + 3 timed, interleaved arms)
Hybrid CPU Core Ultra 9 275HX (8P+16E, no SMT): per-core numbers are **per core (mixed P/E)**. Wall = engine + decode + RDKit tail (ChEMBL only: 3,299 molecules >256 atoms / isotope >255 take ~5.7 s of the full-ChEMBL wall; ZINC has none). Pairs = patterns × all molecules (ZINC-10M: 1e7; ChEMBL full: 2,854,800).

| data | catalog | arm | threads | wall s (median, n=3) | pairs/s total | pairs/s per core (mixed P/E) | engine+decode s |
|---|---|---|---|---|---|---|---|
| chembl | pains | cpu-c2 | 16 | 16.67 | 82 M | 5.1 M | 14.52 |
| chembl | pains | cpu-c2 | 22 | 14.88 | 92 M | 4.2 M | 12.82 |
| chembl | pains | cpu-d2 | 16 | 16.22 | 84 M | 5.3 M | 14.10 |
| chembl | pains | cpu-d2 | 22 | 14.77 | 93 M | 4.2 M | 12.70 |
| chembl | union | cpu-c2 | 16 | 38.64 | 85 M | 5.3 M | 32.92 |
| chembl | union | cpu-c2 | 22 | 33.07 | 100 M | 4.5 M | 27.32 |
| chembl | union | cpu-d2 | 16 | 39.95 | 83 M | 5.2 M | 34.22 |
| chembl | union | cpu-d2 | 22 | 34.43 | 96 M | 4.4 M | 28.80 |
| zinc | pains | cpu-c2 | 16 | 41.39 | 116 M | 7.2 M | 41.39 |
| zinc | pains | cpu-c2 | 22 | 37.52 | 128 M | 5.8 M | 37.52 |
| zinc | pains | cpu-d2 | 16 | 42.19 | 114 M | 7.1 M | 42.18 |
| zinc | pains | cpu-d2 | 22 | 38.02 | 126 M | 5.7 M | 38.02 |
| zinc | union | cpu-c2 | 16 | 92.79 | 124 M | 7.8 M | 92.79 |
| zinc | union | cpu-c2 | 22 | 80.72 | 143 M | 6.5 M | 80.72 |
| zinc | union | cpu-d2 | 16 | 98.09 | 118 M | 7.4 M | 98.09 |
| zinc | union | cpu-d2 | 22 | 87.98 | 131 M | 6.0 M | 87.98 |

RDKit baselines (other sessions):

| baseline | wall s | pairs/s total | pairs/s per core |
|---|---|---|---|
| RDKit R3, ZINC-10M x PAINS (22 procs, job pq3o) | 1025.4 | 4.7 M | 0.21 M |
| RDKit R1, ZINC-10M x PAINS (1 pinned core, job nfz9) | 10437.7 | 0.5 M | 0.46 M |
| RDKit R3, ChEMBL full x union (22 procs, exp-001, 1 run) | 946.5 | 3.5 M | 0.16 M |
