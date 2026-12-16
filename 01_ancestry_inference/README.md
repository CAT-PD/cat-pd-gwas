# Ancestry inference

Global and local ancestry. Scripts are numbered in the order they were run:

| Step | Script | What it does |
|---|---|---|
| 0 | `00_run_pca_admixture.sh` | Principal components (GCTA) and supervised ADMIXTURE (K=10, GP2 reference groups); independent of steps 1-3 |
| 1 | `01_run_gnomix.sh` | G-nomix local-ancestry inference per chromosome (settings in `gnomix_config.yaml`) |
| 2 | `02_rename_msp.py` | Harmonises sample identifiers and order in each G-nomix `.msp` file |
| 3 | `03_run_extract_tracts.sh` | Ancestry-specific dosages and haplotype counts for TRACTOR-Mix, using `extract_tracts.py` |

`extract_tracts.py` (version 1.2.0; original code by Elizabeth G. Atkinson) is redistributed from the Tractor-Mix installation used (https://github.com/Atkinson-Lab/Tractor-Mix), under its MIT License (Copyright (c) 2025, Tractor-Mix authors).

No participant-level data are included. Paths are placeholders (`/path/to/...`); set them for your environment (see the `config` files where present).
