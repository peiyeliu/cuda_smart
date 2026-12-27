# cuda-smarts ground truth and catalogs (exp-020, Pod 0)
Private. RDKit-only ground truth (Chem.Mol.HasSubstructMatch pairs) made on a RunPod CPU pod, seed 42 where a seed applies, date 2026-12-21.
- truth/reproducers__reproducers, er_114901__er616, chembl_full__n7605, zinc_10m__union1155: made with code 3c75d01ca61874f52bc7051a4cc966e71eac5801 (make_truth.py and ground_truth.py are identical in rc2).
- truth/edge_100k__fuzz_100k (99,999 molecules x 99,983 patterns, exp-004's 17 pathological patterns excluded): code e1496f110e3ceedf21cb2163e318daeb3772bb50 (v0.2.0-rc2), --part-size 10000.
- catalogs/: pattern lists catalog_K1155/K2000/K3000/K5000/K7605.smarts, pool.tsv, drops.tsv, stats.json built by prepare_data.py --what catalogs (pinned CDK files, checksums checked).
- CHECKSUMS.txt: sha256 of every truth file and the catalogs and data files; counts.json of each truth job in truth-counts/ ; data-manifest.json: files seen on the pod.
Raw data (ChEMBL 36, ZINC20 sample, E&R) is not copied here beyond what the earlier uploads hold.
