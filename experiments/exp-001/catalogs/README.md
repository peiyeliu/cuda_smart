# Catalog files of the 1,155-pattern union

Made by `experiments/exp-001/extract_catalogs.py` from the RDKit FilterCatalog sets.

## `union.csv` (one row per unique pattern)

| Column | Content |
|---|---|
| `id` | pattern id, the row order (0 to 1154) |
| `families` | the sets that hold the pattern, separated by `\|` |
| `smarts` | the SMARTS string |
| `natoms` | number of query atoms |
| `recursive` | 1 if the string has a recursive environment `$(...)` |
| `disconnected` | 1 if the query has more than one connected component (-1 if the string did not parse) |
| `chirality` | **not chirality:** 1 if the string contains `@`. In this catalog every such `@` is a ring-bond mark (`@`, `!@`); no pattern has a chirality or bond-stereo mark (73 rows are 1). The name is kept because scripts and tests read the file |
| `flags` | empty, or notes of the extraction separated by `;`: `countM-4294967295` means that the RDKit catalog entry asks for at least M matches (the runs here test for one match) |

## `family_map.csv`

One row per set entry: `family`, `entry_idx`, `description` (the entry's name in the RDKit catalog), `pattern_id` (the `id` above).
