# The library before the release cleanup

`python/`, `csrc/`, `tests/`, `repro/` and the adapters are the released library (v0.1.0) and run as documented in the README. The scripts under
`experiments/exp-002` … `experiments/exp-008` are the research record. 25 of them call `cs_set_mode` / `cs_set_warps`, two process-global setters that
v0.1.0 removed (kernel family and warp count are now arguments of each call), so they fail on v0.1.0 with an attribute error. The scripts put the
repository's own `python/` first on the import path, so setting `PYTHONPATH` is not enough. To run one, use a scratch copy of the repository in which
`python/` and `csrc/` are replaced by (or symlinked to) `legacy/library-pre-cleanup/python` and `legacy/library-pre-cleanup/csrc`; the library is then
built from that source as in the README. That directory is the library exactly as it was at development commit bd90271 (SHA-256 of the archive:
`aeee1c85ab3f901304a632e5268bd04d9c3c987f9ca5c85803115aa13a3d87c8`, of `git archive --format=tar bd90271 csrc python`); the release-equivalence checks
compare v0.1.0 with it. The E11 sessions, both H100 sessions of E12 and the final alert-filtering and Klekota–Roth sessions of E8 ran exactly this
code; the matching-benchmark session of E8 and the E9 sessions of 29 November predate the disclosed task-split fix and differ from it in that one
file. It is provided unmodified and is not maintained, built or tested by this repository's CI. Sessions before 29 November 2026 ran on earlier states
of this code; their exact code is recorded per job in the development repository (not public; on request). The scripts also expect the original data
layout (`data/`, not distributed in full) and the job runner used during the project.
