# exp-014 step 0: nvMolKit release status

Checked 2026-11-29T10:16:01Z (<worker-2>; read-only queries, nothing posted).

| source | command | result |
|---|---|---|
| PyPI | `curl https://pypi.org/pypi/nvmolkit/json` | latest 0.7.0; releases 0.5.0, 0.5.0.post1, 0.5.1, 0.6.0, 0.7.0 |
| conda-forge | `curl https://api.anaconda.org/package/conda-forge/nvmolkit` | latest 0.7.0; versions 0.2.0 ... 0.7.0 |
| git tags | `git ls-remote --tags https://github.com/NVIDIA-Digital-Bio/nvMolKit.git` | refs/tags/v0.1.0 refs/tags/v0.2.0 refs/tags/v0.3.0 refs/tags/v0.4.0 refs/tags/v0.5.0 refs/tags/v0.5.1 refs/tags/v0.6.0 refs/tags/v0.7.0  |
| git main | `git ls-remote ... refs/heads/main` | b1158dd35ffba735fbed389548661b17d3c567bd	refs/heads/main |
| GitHub latest release | `curl https://api.github.com/repos/NVIDIA-BioNeMo/nvMolKit/releases/latest` |  "tag_name": "v0.7.0", "published_at": "2026-10-09T15:38:47Z",  |
| project wheel index (rdkit2026.3.6) | `curl https://nvidia-bionemo.github.io/nvMolKit/wheels/rdkit2026.3.6/simple/nvmolkit/` | lists 0.7.0 wheels (output filtered to the last matches) |

**Conclusion:** 0.8.0 is not released. The README at main already describes 0.8.0 wheels (RDKit 2026.09.2), which were not
found on PyPI, conda-forge, as a git tag or as the latest GitHub release.
Per plan: build main at the pinned commit `b1158dd35ffba735fbed389548661b17d3c567bd` (equal to main today; copy in
`data/nvmolkit_src_dl/nvMolKit`), env `cs_nvmain`, name "main@b1158dd (unreleased 0.8.0)".
