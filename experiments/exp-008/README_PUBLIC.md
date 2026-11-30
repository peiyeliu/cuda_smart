# exp-008 (paper experiment E12)

Scripts of the rented-GPU runs. They belong to the library code **before** the cleanup (E13): they use the low-level setters `cs_set_mode` /
`cs_set_warps`, so they run against the bundle built from that earlier code, not against the code in this repository. The data bundle is not included.
`run_validation.sh` here carries the environment export line that was missing in the bundle of session 2, plus its static check (`cloud/test_env.sh`);
see `research/results/exp-008/summary.md`. Cost details were removed from the public copy.
