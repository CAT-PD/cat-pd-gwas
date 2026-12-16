# Sensitivity analyses

Sensitivity analyses of the lead associations. Scripts are numbered in the order they were run:

| Step | Script | What it does |
|---|---|---|
| 0 | `00_chr12_genotype_representation_plink_commands.sh` | Chromosome 12 lead variants in the Central Asian group: allele frequencies from imputed dosages (all and unrelated participants) and hard calls, and association using imputed dosages |
| 1 | `01_by_nationality_and_chip_plink_commands.sh` | Chromosome 12 association within each country (Armenia, Azerbaijan, Georgia, Kazakhstan, Tajikistan) and in the BeadChip-batch subset (`keep_mixed_chips`) |
| 2 | `02_LRRK2_G2019S_plink_commands.sh` | Genotypes of LRRK2 p.Gly2019Ser exported for the carrier check |

No participant-level data are included. Paths are placeholders (`/path/to/...`); set them for your environment (see the `config` files where present).
