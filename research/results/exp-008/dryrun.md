# exp-008 local dry run (preparation; no cloud result yet)

Job `exp-008-20261129-184909-2xe3` on the laptop RTX 5090 (sm_120): the script finished with `final status: complete` in 31 min
(steps: S0 4 s, S1 env 73 s + build 64 s, S2 patterns 1 s + tests 242 s + guard 1 s, S3 94 s, S4 354 s, S5 1018 s).
- S2: 108 passed, 3 skipped (E&R data not shipped), 4 deselected (nvMolKit baseline), with each default packer;
  shared-memory guard: 20 of 20 configurations above this device's limit rejected.
- S3: no exactness failure on 100k and full ChEMBL x 1155, five arms. S4: no checksum or count failure.
- S5: 16 runs, 0 failed or digest mismatches.
- Timings of this dry run are **not results** (not a quiet-machine session in the sense of the plan, not cited).
- Bundle: `data/exp008/cuda_smart_cloud_1b6064b056.tar.gz`, 897,589,162 bytes (8.0 GB unpacked), commit
  `1b6064b056115787bfd8ebd77601a47ff600f663`, SHA-256 `1f4c5bd2c2ad0aba9565643fdaa7edec7bf127fed853cc154d02c8b79154fa31`;
  per-file list `experiments/exp-008/cloud/SHA256SUMS`. The README inside the bundle is the pre-dry-run text; the
  repository README `experiments/exp-008/cloud/README.md` has the measured times. Code and data are as dry-run.
- Not covered locally: any architecture other than sm_120, a fresh machine's driver / image, upload and download.
- Failed earlier attempts: `...184549-03pj` (nvidia-smi not on the dry run's PATH), `...184728-zkwi` (conda
  environment directories clashed with bundle directories).
