# This repository: what it contains and how it differs from the development repository (release of 2026-11-30)

A snapshot with a fresh history (one commit). It holds the code (the cleaned library, tests, build files), the unmodified pre-cleanup library in
`legacy/library-pre-cleanup/`, experiment scripts, result summaries and data, run records and notebook entries of E8–E13, `EXPERIMENTS.md`, the
figure script with its tables and the reproducers in `repro/`.

**Not part of it:** the manuscript, planning, design and review documents, literature notes, internal coordination files, per-process and most job logs
(experiment-level `logs/` folders are shipped for E1–E5), the data bundles and result tarballs of the rented-GPU runs, every cost statement of those
runs, and third-party data or pattern lists that are not redistributed. Excluded files are listed in `PUBLISH_EXCLUDED.tsv`; files over 3 MB and data
in `data/README.md` and the `README.md` of the result folders concerned. No ZINC molecules or ID lists, CDK-derived pattern lists, LGPL pattern files
or code are redistributed; scripts rebuild or download them.

## Licences
Code: Apache-2.0 (`LICENSE`). Result data: CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). Third-party-derived files are not relicensed: `DATA_LICENSE.md`.

## Path sanitisation
Records (job manifests, logs, result JSON, notes) were path-sanitised and are not byte-identical to the originals. Device identifiers of the GPUs were
removed.

| placeholder | stands for |
|---|---|
| `<repo>` | repository root on the research machine |
| `<job-runs>` | the job runner's directory of code snapshots |
| `<conda>` | the conda installation |
| `<home>` | the home directory |
| `<scratch>` | temporary working directories |
| `<host>` | machine name |

Scripts that had absolute paths derive the repository root from their own location and take the interpreter from `PY` and the CUDA compiler from
`NVCC` or `PATH`; some scripts keep `$HOME/...` environment paths of the research machine, and some research drivers need its job runner and data.

## Replaced names
Names of internal tooling and of automated worker roles in records, logs, notebooks and scripts were replaced by neutral placeholders (for example
`<worker-1>`, `<coordinator>`, a `jobrunner` command and the `JOB_OUT` environment variable), and entries naming internal tool files were removed
from changed-file lists. Such files are not byte-identical to the originals; checksum lists inside records refer to the original files. Scripts that
call `jobrunner` need the project's job runner, which is not part of this repository (`experiments/exp-008/cloud/bin/jobrunner` is a stand-in for it).

## Dangling references
Records (summaries, notebook entries, manifests, release checks, comments in scripts) are left as written. They may mention files that are not part of
this repository (plans, designs, reviews, the manuscript, earlier locations such as `paper/` or `repro/data/`), development branches, job-snapshot
references and commit hashes that do not exist here. Job ids identify result folders and manifests where those are included.
