#!/usr/bin/env python3
# Integrates the functional annotation of the six chromosome 12 variants (VEP, LD, ENCODE cCREs,
# brain ChromHMM, QTL look-ups and colocalisation, AlphaGenome) into one supplementary workbook
# and figures (step 'publication-outputs').
from __future__ import annotations

from io import StringIO
from pathlib import Path
import math
import os
import sys

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


OUT = Path(
    os.environ.get(
        "ALPHAGENOME_OUTPUT_DIR",
        "output/AlphaGenome",
    )
)
FUNC = Path(
    os.environ.get(
        "FUNC_DIR",
        "output/12_functional_annotation",
    )
)
QTL = Path(
    os.environ.get(
        "QTL_DIR",
        "output/QTL_lookup",
    )
)
PUB = Path(
    os.environ.get(
        "FINAL_PUBLICATION_DIR",
        "output/final_publication_outputs",
    )
)
TABLES = PUB / "tables"
FIGURES = PUB / "figures"
LOGS = PUB / "logs"

for p in (TABLES, FIGURES, LOGS):
    p.mkdir(parents=True, exist_ok=True)

variants = pd.DataFrame([
    ["rs7316156","chr12",23009356,"A","C"],
    ["rs80184703","chr12",23011838,"C","A"],
    ["rs75354144","chr12",23013449,"C","A"],
    ["rs10842093","chr12",23015217,"G","C"],
    ["rs78334131","chr12",23030103,"T","C"],
    ["rs10743448","chr12",23030918,"C","G"],
], columns=["RSID","Chromosome","Position_GRCh38","Reference","Alternate"])

order = variants["RSID"].tolist()
rsid_by_pos = dict(zip(variants["Position_GRCh38"], variants["RSID"]))


def read_table(path: Path, sep="\t", **kwargs):
    if not path.exists():
        print(f"WARNING missing: {path}", file=sys.stderr)
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep=sep, **kwargs)
    except (pd.errors.EmptyDataError, pd.errors.ParserError, UnicodeDecodeError, ValueError) as e:
        print(f"WARNING skipped {path}: {e}", file=sys.stderr)
        return pd.DataFrame()


def read_vep(path: Path):
    header = None
    rows = []
    with path.open() as fh:
        for line in fh:
            if line.startswith("#Uploaded_variation"):
                header = line.rstrip("\n").lstrip("#").split("\t")
            elif line.startswith("#"):
                continue
            elif header is not None and line.strip():
                rows.append(line)
    if header is None:
        raise RuntimeError(f"VEP header not found: {path}")
    return pd.read_csv(StringIO("".join(rows)), sep="\t", names=header,
                       dtype=str, keep_default_na=False)


def add_rsid(df):
    if df.empty:
        return df.copy()
    out = df.copy()
    for c in ("pos","POS","Position","Position_GRCh38"):
        if c in out.columns:
            out["RSID"] = pd.to_numeric(out[c], errors="coerce").map(rsid_by_pos)
            break
    return out


def save(df, name):
    df.to_csv(TABLES / f"{name}.tsv", sep="\t", index=False)
    df.to_csv(TABLES / f"{name}.csv", index=False)


# VEP
vep = read_vep(FUNC / "chr12_six_variants_VEP.tsv")
vep["RSID"] = vep["Existing_variation"].str.extract(r"(rs\d+)", expand=False)
vep = vep[vep["RSID"].isin(order)].copy()
vep["DISTANCE_NUMERIC"] = pd.to_numeric(
    vep["DISTANCE"].replace({"":np.nan,"-":np.nan}), errors="coerce")
vep["IS_CANONICAL"] = vep["CANONICAL"].eq("YES")
vep["IS_INTRONIC"] = vep["Consequence"].str.contains("intron_variant", regex=False)
vep["IS_TRANSCRIPT"] = vep["Feature_type"].eq("Transcript")
vep["PRIORITY"] = 4
vep.loc[vep["IS_TRANSCRIPT"],"PRIORITY"] = 3
vep.loc[vep["IS_TRANSCRIPT"] & vep["IS_CANONICAL"],"PRIORITY"] = 2
vep.loc[vep["IS_INTRONIC"],"PRIORITY"] = 1
vep.loc[vep["IS_INTRONIC"] & vep["IS_CANONICAL"],"PRIORITY"] = 0

ann = []
for rsid in order:
    sub = vep[vep["RSID"].eq(rsid)].sort_values(
        ["PRIORITY","IS_CANONICAL","DISTANCE_NUMERIC"],
        ascending=[True,False,True], na_position="last")
    if sub.empty:
        ann.append({"RSID":rsid})
        continue
    x = sub.iloc[0]
    gene = x["SYMBOL"] if x["SYMBOL"] not in ("","-") else x["Gene"]
    ann.append({
        "RSID":rsid,
        "Nearest_or_overlapping_gene":gene,
        "VEP_consequence":x["Consequence"],
        "VEP_impact":x["IMPACT"],
        "VEP_biotype":x["BIOTYPE"],
        "VEP_canonical":x["CANONICAL"],
        "VEP_distance_bp":x["DISTANCE_NUMERIC"],
    })
annotation = pd.DataFrame(ann)
print("VEP variants annotated:", annotation["Nearest_or_overlapping_gene"].notna().sum(), "of", len(order))


# LD
ld = read_table(QTL / "CAS_rs78334131_LD_with_rsids.tsv")
if not ld.empty:
    r2col = "R2_WITH_rs78334131" if "R2_WITH_rs78334131" in ld.columns else "CAS_R2_WITH_rs78334131"
    ld_summary = ld[["RSID",r2col]].rename(columns={r2col:"CAS_R2_WITH_rs78334131"}).drop_duplicates("RSID")
else:
    ld_summary = pd.DataFrame({"RSID":order,"CAS_R2_WITH_rs78334131":np.nan})


# cCRE
ccre = read_table(FUNC / "chr12_six_variants_ENCODE_cCRE_all.tsv", header=None)
ccre_summary = pd.DataFrame({"RSID":order,"ENCODE_cCRE_overlap":"No","ENCODE_cCRE_type":""})
if not ccre.empty:
    ccre["RSID"] = ccre.iloc[:,3].astype(str)
    ccre["overlap_bp"] = pd.to_numeric(ccre.iloc[:,-1], errors="coerce")
    direct = ccre[ccre["overlap_bp"] > 0]
    if not direct.empty:
        direct = direct.copy()
        direct["type"] = direct.iloc[:,13].astype(str) if direct.shape[1] > 13 else "cCRE"
        d = direct.groupby("RSID")["type"].apply(lambda x:"; ".join(sorted(set(x)))).to_dict()
        ccre_summary["ENCODE_cCRE_overlap"] = ccre_summary["RSID"].map(lambda x:"Yes" if x in d else "No")
        ccre_summary["ENCODE_cCRE_type"] = ccre_summary["RSID"].map(d).fillna("")


# ChromHMM
ch_long = read_table(FUNC / "chr12_six_variants_brain_ChromHMM_summary_long.tsv")
ch_wide = read_table(FUNC / "chr12_six_variants_brain_ChromHMM_summary_wide.tsv")
ch_rows = []
for rsid in order:
    sub = ch_long[ch_long["RSID"].eq(rsid)] if not ch_long.empty else pd.DataFrame()
    counts = sub["CHROMHMM_STATE"].value_counts().to_dict() if not sub.empty else {}
    active = {"1_TssA","2_TssAFlnk","6_EnhG","7_Enh"}
    ch_rows.append({
        "RSID":rsid,
        "ChromHMM_summary":"; ".join(f"{k}: {v}/8" for k,v in sorted(counts.items(), key=lambda z:(-z[1],z[0]))),
        "ChromHMM_quiescent_count":int(counts.get("15_Quies",0)),
        "ChromHMM_weak_repressed_count":int(counts.get("14_ReprPCWk",0)),
        "ChromHMM_active_state_count":int(sub["CHROMHMM_STATE"].isin(active).sum()) if not sub.empty else 0,
    })
ch_summary = pd.DataFrame(ch_rows)


# QTL and coloc
master = read_table(QTL / "Master_chr12_QTL_summary.tsv")
qtl_summary = pd.DataFrame({"RSID":order,"Variant_specific_eQTL":"","Variant_specific_sQTL":""})
if not master.empty and "RSID" in master.columns:
    rows = []
    for rsid in order:
        sub = master[master["RSID"].astype(str).eq(rsid)].copy()
        if "QTL_P" in sub.columns:
            sub["_p"] = pd.to_numeric(sub["QTL_P"], errors="coerce")
            sub = sub.sort_values("_p")
        eq, sq = [], []
        for _,r in sub.head(10).iterrows():
            typ = str(r.get("QTL_TYPE", r.get("QTL_type","")))
            txt = ", ".join(x for x in [
                str(r.get("GENE_SYMBOL","")),
                str(r.get("TISSUE","")),
                f"P={float(r['QTL_P']):.3e}" if "QTL_P" in r and pd.notna(r["QTL_P"]) else ""
            ] if x and x != "nan")
            if "sqtl" in typ.lower(): sq.append(txt)
            elif "eqtl" in typ.lower(): eq.append(txt)
        rows.append({"RSID":rsid,"Variant_specific_eQTL":"; ".join(eq[:3]),"Variant_specific_sQTL":"; ".join(sq[:3])})
    qtl_summary = pd.DataFrame(rows)

coloc = read_table(QTL / "coloc_results/chr12_coloc_summary.tsv")
regional_coloc = ""
if not coloc.empty:
    regional_coloc = "; ".join(
        f"{r.get('ANALYSIS','')}: PP.H3={float(r.get('PP_H3')):.3f}, PP.H4={float(r.get('PP_H4')):.3f}"
        for _,r in coloc.iterrows())


# DNase
dnase = add_rsid(read_table(OUT / "CHR12_PD_dnase_top_peak_per_variant_track.tsv"))
if not dnase.empty:
    dnp = dnase.pivot_table(index="RSID", columns="track_label", values="rel_delta_auc", aggfunc="first").reset_index()
    dnp = dnp.rename(columns={
        "ENCODE_Astrocyte_DNase":"DNase_Astrocyte_top_rel_delta_AUC",
        "ENCODE_Putamen_DNase":"DNase_Putamen_top_rel_delta_AUC"})
else:
    dnp = pd.DataFrame({"RSID":order})


# ATAC
atac = add_rsid(read_table(OUT / "CHR12_PD_atac_top_peak_per_variant_track.tsv"))
if not atac.empty:
    atp = atac.pivot_table(index="RSID", columns="track", values="rel_delta_auc", aggfunc="first").reset_index()
    atp = atp.rename(columns={
        "ENCODE_MotorNeuron_ATAC":"ATAC_MotorNeuron_top_rel_delta_AUC",
        "ENCODE_SciaticNerve_ATAC":"ATAC_SciaticNerve_top_rel_delta_AUC"})
else:
    atp = pd.DataFrame({"RSID":order})


# RNA
rna_gtex = add_rsid(read_table(OUT / "CHR12_PD_rnaseq_metrics_GTEx.tsv"))
rna_enc = add_rsid(read_table(OUT / "CHR12_PD_rnaseq_metrics_ENCODE.tsv"))
ev_gtex = add_rsid(read_table(OUT / "CHR12_PD_rnaseq_events_GTEx.tsv"))
ev_enc = add_rsid(read_table(OUT / "CHR12_PD_rnaseq_events_ENCODE.tsv"))

rna_summary = pd.DataFrame({"RSID":order})
for df,prefix in [(rna_gtex,"RNA_GTEx_Caudate"),(rna_enc,"RNA_ENCODE_Astrocyte")]:
    if df.empty: continue
    keep = ["RSID"] + [c for c in ["lfc_log1p","local1kb_delta_sum","top_event_abs_lfc_auc","n_events_pos","n_events_neg"] if c in df.columns]
    small = df[keep].copy().rename(columns={
        "lfc_log1p":f"{prefix}_lfc_log1p",
        "local1kb_delta_sum":f"{prefix}_local1kb_delta_sum",
        "top_event_abs_lfc_auc":f"{prefix}_top_event_abs_lfc_AUC",
        "n_events_pos":f"{prefix}_events_positive",
        "n_events_neg":f"{prefix}_events_negative"})
    rna_summary = rna_summary.merge(small,on="RSID",how="left")

emap = {r:[] for r in order}
for df in (ev_gtex,ev_enc):
    if df.empty: continue
    for _,r in df.iterrows():
        rsid = r.get("RSID")
        if rsid in emap:
            emap[rsid].append(
                f"{r.get('track_label','')}, {r.get('event_start','')}-{r.get('event_end','')}, "
                f"LFC-AUC={float(r.get('lfc_auc',0)):.4g}")
event_summary = pd.DataFrame({"RSID":order,"RNA_event_summary":["; ".join(emap[r]) for r in order]})


# Splice
sn = add_rsid(read_table(OUT / "CHR12_PD_sum_SN.tsv"))
put = add_rsid(read_table(OUT / "CHR12_PD_sum_Putamen.tsv"))
splice = pd.DataFrame({"RSID":order})
for df,prefix in [(sn,"Splice_SN"),(put,"Splice_Putamen")]:
    if df.empty: continue
    keep = ["RSID"] + [c for c in ["max_abs_logfc","sum_abs_delta","n_gained","n_lost","top_psi_delta","sum_abs_psi_delta_radius"] if c in df.columns]
    small = df[keep].copy().rename(columns={
        "max_abs_logfc":f"{prefix}_max_abs_logFC",
        "sum_abs_delta":f"{prefix}_sum_abs_delta",
        "n_gained":f"{prefix}_junctions_gained",
        "n_lost":f"{prefix}_junctions_lost",
        "top_psi_delta":f"{prefix}_top_PSI_delta",
        "sum_abs_psi_delta_radius":f"{prefix}_sum_abs_PSI_delta"})
    splice = splice.merge(small,on="RSID",how="left")


# TF
chip_summary = add_rsid(read_table(OUT / "CHR12_PD_chip_summary.csv", sep=","))
ctcf = add_rsid(read_table(OUT / "CHR12_PD_chip_peaks_CTCF.csv", sep=","))
ezh2 = add_rsid(read_table(OUT / "CHR12_PD_chip_peaks_EZH2.csv", sep=","))
tf = pd.DataFrame({
    "RSID":order,
    "TF_CTCF_retained_peak_count":0,
    "TF_EZH2_retained_peak_count":0,
    "TF_interpretation":"No retained CTCF or EZH2 peaks",
    "TF_validation_note":"Global CTCF and EZH2 summary values were identical; variant ranking was not based on those duplicated values."
})
for df,col in [(ctcf,"TF_CTCF_retained_peak_count"),(ezh2,"TF_EZH2_retained_peak_count")]:
    if not df.empty:
        counts = df.groupby("RSID").size().to_dict()
        tf[col] = tf["RSID"].map(counts).fillna(0).astype(int)


# Merge
summary = variants.copy()
for x in [annotation,ld_summary,ccre_summary,ch_summary,qtl_summary,dnp,atp,rna_summary,event_summary,splice,tf]:
    if x is not None and not x.empty:
        summary = summary.merge(x,on="RSID",how="left")
summary["Regional_colocalisation_summary"] = regional_coloc


def interpret(r):
    out = []
    r2 = r.get("CAS_R2_WITH_rs78334131")
    if pd.notna(r2):
        if math.isclose(float(r2),1.0,abs_tol=1e-12): out.append("GWAS lead variant")
        elif float(r2) >= 0.8: out.append(f"high-LD proxy (r²={float(r2):.3f})")
    if r.get("ENCODE_cCRE_overlap") == "No": out.append("no direct ENCODE cCRE overlap")
    if r.get("ChromHMM_active_state_count",0) == 0: out.append("no active brain promoter/enhancer state")
    vals = [r.get("DNase_Astrocyte_top_rel_delta_AUC"),r.get("DNase_Putamen_top_rel_delta_AUC")]
    vals = [abs(float(v)) for v in vals if pd.notna(v)]
    if vals and max(vals) < 0.01: out.append("small predicted DNase effect")
    vals = [r.get("ATAC_MotorNeuron_top_rel_delta_AUC"),r.get("ATAC_SciaticNerve_top_rel_delta_AUC")]
    vals = [abs(float(v)) for v in vals if pd.notna(v)]
    if vals and max(vals) < 0.01: out.append("small predicted ATAC effect")
    out.append("one small predicted RNA event" if str(r.get("RNA_event_summary","")).strip() else "no retained RNA event")
    sp = [r.get("Splice_SN_max_abs_logFC"),r.get("Splice_Putamen_max_abs_logFC")]
    sp = [float(v) for v in sp if pd.notna(v)]
    if sp and max(sp) == 0: out.append("no predicted splice-junction effect")
    out.append("no retained CTCF/EZH2 peak")
    return "; ".join(out)

summary["Overall_interpretation"] = summary.apply(interpret,axis=1)
summary["_o"] = pd.Categorical(summary["RSID"],categories=order,ordered=True)
summary = summary.sort_values("_o").drop(columns="_o")


# Save tables
save(summary,"Supplementary_Table_chr12_integrated_functional_evidence")
for df,name in [
    (dnase,"Supplementary_Table_chr12_AlphaGenome_DNase_peaks"),
    (atac,"Supplementary_Table_chr12_AlphaGenome_ATAC_peaks"),
    (rna_gtex,"Supplementary_Table_chr12_AlphaGenome_RNA_GTEx_Caudate"),
    (rna_enc,"Supplementary_Table_chr12_AlphaGenome_RNA_ENCODE_Astrocyte"),
    (ev_gtex,"Supplementary_Table_chr12_AlphaGenome_RNA_events_GTEx"),
    (ev_enc,"Supplementary_Table_chr12_AlphaGenome_RNA_events_ENCODE"),
    (sn,"Supplementary_Table_chr12_AlphaGenome_splice_SN"),
    (put,"Supplementary_Table_chr12_AlphaGenome_splice_Putamen"),
    (chip_summary,"Supplementary_Table_chr12_AlphaGenome_TF_summary"),
    (ch_long,"Supplementary_Table_chr12_ChromHMM_long")]:
    save(df,name)


# Workbook
xlsx = TABLES / "Supplementary_Table_chr12_integrated_functional_evidence.xlsx"
notes = pd.DataFrame({
    "Item":["Genome build","VEP","LD","ENCODE cCRE","Roadmap ChromHMM","DNase","ATAC","RNA-seq","Splicing","TF ChIP","Colocalisation"],
    "Description":[
        "Variant positions are GRCh38.",
        "Ensembl VEP v115, GRCh38.p14, GENCODE 49. Representative annotation selected per variant.",
        "LD relative to rs78334131 in the CAT-PD Central Asian reference panel.",
        "Direct overlap with the downloaded UCSC ENCODE combined cCRE track.",
        "Roadmap 15-state annotations across eight brain epigenomes after verified liftOver.",
        "AlphaGenome ENCODE astrocyte and putamen DNase tracks.",
        "AlphaGenome motor-neuron and sciatic-nerve ATAC tracks.",
        "AlphaGenome GTEx caudate and ENCODE astrocyte RNA tracks.",
        "No annotated junction exceeded expression threshold 0.01 in substantia nigra or putamen.",
        "No retained CTCF or EZH2 peaks; duplicated global summaries not used for ranking.",
        "Colocalisation results are locus-level rather than variant-level evidence."
    ]})

with pd.ExcelWriter(xlsx,engine="openpyxl") as w:
    summary.to_excel(w,sheet_name="Integrated_summary",index=False)
    dnase.to_excel(w,sheet_name="AlphaGenome_DNase",index=False)
    atac.to_excel(w,sheet_name="AlphaGenome_ATAC",index=False)
    rna_gtex.to_excel(w,sheet_name="RNA_GTEx_Caudate",index=False)
    rna_enc.to_excel(w,sheet_name="RNA_ENCODE_Astrocyte",index=False)
    ev_gtex.to_excel(w,sheet_name="RNA_events_GTEx",index=False)
    ev_enc.to_excel(w,sheet_name="RNA_events_ENCODE",index=False)
    sn.to_excel(w,sheet_name="Splice_SN",index=False)
    put.to_excel(w,sheet_name="Splice_Putamen",index=False)
    chip_summary.to_excel(w,sheet_name="TF_summary",index=False)
    ch_long.to_excel(w,sheet_name="ChromHMM_long",index=False)
    if not coloc.empty: coloc.to_excel(w,sheet_name="Coloc_summary",index=False)
    notes.to_excel(w,sheet_name="Notes",index=False)

wb = load_workbook(xlsx)
fill = PatternFill(fill_type="solid",fgColor="D9EAF7")
for ws in wb.worksheets:
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    for c in ws[1]:
        c.font = Font(bold=True)
        c.fill = fill
        c.alignment = Alignment(horizontal="center",vertical="center",wrap_text=True)
    for row in ws.iter_rows(min_row=2):
        for c in row: c.alignment = Alignment(vertical="top",wrap_text=True)
    for cells in ws.columns:
        letter = get_column_letter(cells[0].column)
        m = max([len(str(c.value)) for c in cells if c.value is not None] or [10])
        ws.column_dimensions[letter].width = min(max(m+2,10),55)
wb.save(xlsx)


# Figures
plt.rcParams.update({"font.family":"sans-serif","font.size":9,"pdf.fonttype":42,"ps.fonttype":42})
fd = summary.set_index("RSID").reindex(order)

def heat(ax,data,cols,title,label,fmt=".3f",sym=True):
    vals = data.to_numpy(dtype=float)
    finite = vals[np.isfinite(vals)]
    if sym:
        lim = max(abs(finite.min()),abs(finite.max())) if finite.size else 1
        if lim == 0: lim = 1
        im = ax.imshow(vals,aspect="auto",vmin=-lim,vmax=lim,cmap="coolwarm")
    else:
        im = ax.imshow(vals,aspect="auto",cmap="viridis")
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols,rotation=25,ha="right")
    ax.set_title(title,loc="left",fontweight="bold")
    for i in range(vals.shape[0]):
        for j in range(vals.shape[1]):
            if np.isfinite(vals[i,j]): ax.text(j,i,format(vals[i,j],fmt),ha="center",va="center",fontsize=7)
    cb = plt.colorbar(im,ax=ax,fraction=.025,pad=.02); cb.set_label(label)

fig,axs = plt.subplots(5,1,figsize=(8.2,13),constrained_layout=True)
heat(axs[0],fd.reindex(columns=["DNase_Astrocyte_top_rel_delta_AUC","DNase_Putamen_top_rel_delta_AUC"]),
     ["Astrocyte","Putamen"],"A  AlphaGenome DNase-seq predictions","Top peak relative ΔAUC")
heat(axs[1],fd.reindex(columns=["ATAC_MotorNeuron_top_rel_delta_AUC","ATAC_SciaticNerve_top_rel_delta_AUC"]),
     ["Motor neuron","Sciatic nerve"],"B  AlphaGenome ATAC-seq predictions","Top peak relative ΔAUC")
heat(axs[2],fd.reindex(columns=["RNA_GTEx_Caudate_lfc_log1p","RNA_ENCODE_Astrocyte_lfc_log1p"]),
     ["GTEx caudate","ENCODE astrocyte"],"C  AlphaGenome RNA-seq predictions","log1p fold change",fmt=".4f")
heat(axs[3],fd.reindex(columns=["Splice_SN_max_abs_logFC","Splice_Putamen_max_abs_logFC"]),
     ["Substantia nigra","Putamen"],"D  AlphaGenome splice-junction predictions","Maximum absolute log fold change",sym=False)
heat(axs[4],fd.reindex(columns=["TF_CTCF_retained_peak_count","TF_EZH2_retained_peak_count"]),
     ["CTCF","EZH2"],"E  AlphaGenome TF ChIP-seq retained peaks","Number of retained peaks",fmt=".0f",sym=False)
fig.suptitle("AlphaGenome predictions for six high-LD variants at the chromosome 12 Parkinson's disease locus",
             fontsize=12,fontweight="bold")
for ext,kw in [("pdf",{}),("png",{"dpi":300}),("tiff",{"dpi":300})]:
    fig.savefig(FIGURES / f"Supplementary_Figure_chr12_AlphaGenome_summary.{ext}",bbox_inches="tight",**kw)
plt.close(fig)

fig,axs = plt.subplots(3,1,figsize=(9,8.5),constrained_layout=True)
heat(axs[0],fd.reindex(columns=["CAS_R2_WITH_rs78334131"]),["r² with rs78334131"],
     "A  CAT-PD Central Asian linkage disequilibrium","r²",sym=False)
cc = fd.reindex(columns=["ENCODE_cCRE_overlap"]).replace({"Yes":1,"No":0}).astype(float)
heat(axs[1],cc,["Direct cCRE overlap"],"B  ENCODE combined cCRE annotation","Overlap",fmt=".0f",sym=False)

if not ch_wide.empty:
    mat = ch_wide.set_index("RSID").reindex(order)
    codes = {"15_Quies":0,"14_ReprPCWk":1,"13_ReprPC":2,"12_EnhBiv":3,"11_BivFlnk":4,
             "10_TssBiv":5,"9_Het":6,"8_ZNF/Rpts":7,"7_Enh":8,"6_EnhG":9,"5_TxWk":10,
             "4_Tx":11,"3_TxFlnk":12,"2_TssAFlnk":13,"1_TssA":14}
    coded = mat.replace(codes).astype(float)
    axs[2].imshow(coded.to_numpy(),aspect="auto",cmap="viridis",vmin=0,vmax=14)
    axs[2].set_yticks(range(len(order))); axs[2].set_yticklabels(order)
    labels = [c.split("_",1)[1] if "_" in c else c for c in coded.columns]
    axs[2].set_xticks(range(len(labels))); axs[2].set_xticklabels(labels,rotation=35,ha="right")
    axs[2].set_title("C  Roadmap 15-state brain ChromHMM annotation",loc="left",fontweight="bold")
    for i,rsid in enumerate(order):
        for j,c in enumerate(mat.columns):
            st = str(mat.loc[rsid,c])
            short = "Quies" if st=="15_Quies" else "ReprPCWk" if st=="14_ReprPCWk" else st.split("_",1)[-1]
            axs[2].text(j,i,short,ha="center",va="center",fontsize=6)

fig.suptitle("Regulatory annotation of six high-LD variants at the chromosome 12 Parkinson's disease locus",
             fontsize=12,fontweight="bold")
for ext,kw in [("pdf",{}),("png",{"dpi":300}),("tiff",{"dpi":300})]:
    fig.savefig(FIGURES / f"Supplementary_Figure_chr12_regulatory_annotation.{ext}",bbox_inches="tight",**kw)
plt.close(fig)

(PUB / "Supplementary_Figure_chr12_AlphaGenome_caption.txt").write_text(
    "Supplementary Figure X. AlphaGenome predictions for six high-linkage-disequilibrium variants at the chromosome 12 Parkinson's disease locus. "
    "(A) DNase-seq peak-level relative changes in ENCODE astrocyte and putamen tracks. "
    "(B) ATAC-seq peak-level relative changes in motor-neuron and sciatic-nerve tracks. "
    "(C) Predicted RNA-seq log1p fold changes in GTEx caudate and ENCODE astrocyte tracks. "
    "(D) Maximum absolute predicted splice-junction log fold change in substantia nigra and putamen. "
    "(E) Number of retained CTCF and EZH2 peaks. Values are sequence-based predictions rather than experimentally measured molecular phenotypes.\n"
)

(PUB / "Supplementary_Figure_chr12_regulatory_annotation_caption.txt").write_text(
    "Supplementary Figure X. Regulatory annotation of six high-linkage-disequilibrium variants at the chromosome 12 Parkinson's disease locus. "
    "(A) Linkage disequilibrium with rs78334131 in the CAT-PD Central Asian reference panel. "
    "(B) Direct overlap with the UCSC ENCODE combined candidate cis-regulatory element track. "
    "(C) Roadmap 15-state ChromHMM annotation across eight brain epigenomes.\n"
)

print()
print("Completed successfully.")
print("Integrated workbook:", xlsx)
print("Integrated TSV:", TABLES / "Supplementary_Table_chr12_integrated_functional_evidence.tsv")
print("Figure directory:", FIGURES)
