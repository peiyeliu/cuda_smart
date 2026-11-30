# exp-010 licences of libraries and pattern sets (checked 2026-11-26 by <worker-2> from the installed packages / pinned sources)
Not legal advice; "unclear" = no explicit grant found for that data, treated as not redistributable.
**No pattern file is committed**: `experiments/exp-010/fetch_patterns.py` extracts every set from the pinned installed packages into gitignored `data/exp010/patterns/` (checksums committed).

| item | version / commit | licence (where read) | origin | redistribute the data? |
|---|---|---|---|---|
| medchem (code) | 2.1.1 = ea1fada | Apache-2.0 (dist-info, LICENSE.md) | datamol-io | code yes |
| medchem `common_alerts_collection.csv` (2458) | same | shipped in the Apache-2.0 package; no separate data licence. docs/index.md: "derived from the ChEMBL database curation scheme and public literature", list put together by P. Walters. Rows carry `source` = ChEMBL or "Litterature" | ChEMBL structural_alerts (CC BY-SA 3.0) + literature alert lists | **unclear** (ChEMBL rows share-alike; literature rows without a stated grant): fetch script only |
| rd_filters (code) | 11a3b31 | MIT (LICENSE, (c) 2018 P. Walters) | PatWalters | code yes |
| rd_filters `alert_collection.csv` (1251) | same | MIT repo; README: alerts taken from the ChEMBL `structural_alerts` table (8 sets), SMARTS edited for RDKit | ChEMBL (CC BY-SA 3.0, ftp.ebi.ac.uk/.../chembl_36/LICENSE) | attribution + share-alike would apply: fetch script only |
| scikit-fingerprints (code) | db5504a | MIT (LICENSE.md) | scikit-fingerprints team | code yes |
| Klekota-Roth SMARTS (4860, skfp `tree_data.json`) | same | skfp source comment and the CDK file header (KlekotaRothFingerprinter.java): "released as public domain" | Klekota & Roth 2008 supplementary data via CDK (CDK as a whole is LGPL-2.1) | file header says public domain; we still fetch only |
| Laggner / InteLigand SMARTS (306 usable) | same | file header: LGPL, (c) 2005 Inte:Ligand | C. Laggner | LGPL: fetch only |
| RDKit `fr_` SMARTS (85, FragmentDescriptors.csv) | rdkit 2026.03.6 | BSD-3-Clause (file header) | RDKit | yes with notice; fetched anyway |
| datamol | 0.13.0 | Apache-2.0 | datamol-io | n/a |
| talus (arm T) | rev dfc18f8914fa | LGPL-3.0-or-later (generated file header, LICENSE.LESSER) | A. Dalke, hg.sr.ht/~dalke/talus | not committed (`fetch_talus.py`, checksums); nothing posted upstream |
| ChEMBL 36 (molecules) | exp-004 corpus | CC BY-SA 3.0 | EBI | not committed |
