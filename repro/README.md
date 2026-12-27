# Reproduction helpers

- `figures/fig_sizes.py`, `figures/fig_gpu_gain.py` — redraw the two data figures of the paper (Figures 4 and 5) from `results/`; run them from the repository root.
- `figures/make_figures.py` — redraws the figures of the first release (v0.1.0) from `figures/data/` (copies of result tables under `research/results/`, at the same relative paths):
  `python repro/figures/make_figures.py [--out DIR]`, default output `repro/figures/out/`.
- `nvmolkit/`, `rdkit_reparse/` — fresh-process reproducers of the behaviour described in their README files (nothing was filed upstream).
