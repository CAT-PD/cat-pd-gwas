#!/usr/bin/env python3
# Builds the supplementary table of regional QTL look-ups at chromosome 12 from
# Master_chr12_QTL_summary.tsv (dataset labels, harmonised columns); writes TSV, CSV and XLSX
# under QTL_DIR/publication_outputs/tables/.

import pandas as pd
from pathlib import Path
import os

WORK = Path(os.environ.get("QTL_DIR", "output/QTL_lookup"))

master = WORK / "Master_chr12_QTL_summary.tsv"

outdir = WORK / "publication_outputs" / "tables"
outdir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(master, sep="\t", dtype=str)

#---------------------------------------------------------
# Dataset names
#---------------------------------------------------------

dataset = []

for s in df["SOURCE"]:

    if "GTEx" in s:
        dataset.append("GTEx v8")

    elif "Catalogue" in s:
        dataset.append("eQTL Catalogue")

    else:
        dataset.append(s)

df["Dataset"] = dataset

#---------------------------------------------------------
# Use gene symbol if present
#---------------------------------------------------------

df["Gene"] = df["GENE_SYMBOL"]

missing = (
    df["Gene"].isna()
    | (df["Gene"].str.strip()=="")
)

df.loc[missing,"Gene"] = df.loc[missing,"GENE_ID"]

#---------------------------------------------------------
# Columns for publication
#---------------------------------------------------------

cols = [

"Dataset",
"STUDY",
"TISSUE",
"QTL_TYPE",
"Gene",
"GENE_ID",
"QTL_LEAD_RSID",
"CHR",
"POS",
"REF",
"ALT",
"QTL_MAF",
"QTL_BETA",
"QTL_SE",
"QTL_P",
"GWAS_RSID",
"GWAS_BETA",
"GWAS_SE",
"GWAS_P",
"CAS_R2_WITH_rs78334131",
"DISTANCE_FROM_rs78334131_BP",
"INTERPRETATION"

]

publication = df[cols].copy()

publication.columns = [

"Dataset",
"Study",
"Tissue",
"QTL_type",
"Gene",
"Ensembl_ID",
"Lead_QTL_variant",
"Chr",
"Position",
"Ref",
"Alt",
"QTL_MAF",
"QTL_beta",
"QTL_SE",
"QTL_P",
"Matched_GWAS_variant",
"GWAS_beta",
"GWAS_SE",
"GWAS_P",
"CAS_r2",
"Distance_to_rs78334131_bp",
"Interpretation"

]

#---------------------------------------------------------
# Numeric conversion
#---------------------------------------------------------

numeric = [

"Position",
"QTL_MAF",
"QTL_beta",
"QTL_SE",
"QTL_P",
"GWAS_beta",
"GWAS_SE",
"GWAS_P",
"CAS_r2",
"Distance_to_rs78334131_bp"

]

for c in numeric:

    publication[c] = pd.to_numeric(
        publication[c],
        errors="coerce"
    )

#---------------------------------------------------------
# Sorting
#---------------------------------------------------------

publication = publication.sort_values(

by=[
"QTL_type",
"Tissue",
"Gene",
"QTL_P"
]

)

#---------------------------------------------------------
# Formatting
#---------------------------------------------------------

publication["QTL_P"] = publication["QTL_P"].map(

lambda x:
"" if pd.isna(x)
else f"{x:.3e}"

)

publication["GWAS_P"] = publication["GWAS_P"].map(

lambda x:
"" if pd.isna(x)
else f"{x:.3e}"

)

publication["CAS_r2"] = publication["CAS_r2"].map(

lambda x:
"" if pd.isna(x)
else round(x,4)

)

publication.to_csv(

outdir/"Supplementary_Table_chr12_regional_QTL.tsv",
sep="\t",
index=False

)

publication.to_csv(

outdir/"Supplementary_Table_chr12_regional_QTL.csv",
index=False

)

publication.to_excel(

outdir/"Supplementary_Table_chr12_regional_QTL.xlsx",
index=False

)

print()

print("Done.")

print()

print(publication.head())

print()

print("Rows:",len(publication))

print()

print("Saved:")

print(outdir)
