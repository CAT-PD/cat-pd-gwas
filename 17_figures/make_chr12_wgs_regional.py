#!/usr/bin/env python3
"""Supplementary figure: WGS regional association around rs10743448, (A) marginal and (B) conditional on the lead.
Input: chr12_region_scan_full.tsv (CATPD_chr12_haplotype_search).  Usage: python3 make_chr12_wgs_regional.py <tsv> <out_prefix>"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
d = pd.read_csv(sys.argv[1], sep="\t"); out = sys.argv[2]; LEAD = "12:23030918:C:G"; SEC = "12:23030103:T:C"
d = d[np.isfinite(d["P"])]; d["mb"] = d["POS"] / 1e6
bins = [-0.01, 0.2, 0.4, 0.6, 0.8, 1.01]; cols = ["#bdbdbd", "#4a78b0", "#5aa45a", "#f0912f", "#d62728"]
labs = ["<0.2 or unavailable", "0.2–0.4", "0.4–0.6", "0.6–0.8", "≥0.8"]
d["c"] = pd.cut(d["r2"].fillna(0), bins, labels=cols).astype(str)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})
fig, axs = plt.subplots(2, 1, figsize=(7.2, 4.6), sharex=True, gridspec_kw={"hspace": 0.28})
for ax, col, ttl, tag in ((axs[0], "P", "WGS association", "A"), (axs[1], "P_cond_lead", "Conditional on rs10743448", "B")):
    x = d[np.isfinite(d[col])].sort_values("r2", na_position="first")
    ax.scatter(x["mb"], -np.log10(x[col]), c=x["c"], s=6, linewidths=0, rasterized=True)
    for vid, nm in ((LEAD, "rs10743448"), (SEC, "rs78334131")):
        v = x[x["ID"] == vid]
        if len(v): ax.scatter(v["mb"], -np.log10(v[col]), marker="D" if vid == LEAD else "o", s=36 if vid == LEAD else 18,
                              c="purple" if vid == LEAD else "#d62728", edgecolors="black", linewidths=0.4, zorder=3)
    if col == "P":
        v = x[x["ID"] == LEAD]; ax.annotate("rs10743448", (v["mb"].iloc[0], -np.log10(v[col].iloc[0])), xytext=(8, 6), textcoords="offset points", fontsize=7, fontweight="bold")
    ax.axhline(-np.log10(5e-8), ls="--", lw=0.6, color="#b2182b"); ax.set_ylim(0, max(8, -np.log10(d["P"].min()) + 1))
    ax.set_ylabel("−log$_{10}$(P)"); ax.set_title(ttl, loc="left", fontweight="bold", fontsize=8)
    ax.text(-0.075, 1.04, tag, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
axs[1].set_xlabel("Chromosome 12 position (Mb; GRCh38)")
h = [plt.Line2D([], [], marker="o", ls="", color=c, ms=4, label=l) for c, l in zip(cols, labs)] + [plt.Line2D([], [], marker="D", ls="", color="purple", mec="black", ms=5, label="rs10743448")]
axs[0].legend(handles=h, title="r² with rs10743448 (CAT-PD WGS)", ncol=6, loc="lower left", bbox_to_anchor=(0, 1.12), frameon=False, fontsize=6.5, title_fontsize=7, handletextpad=0.2, columnspacing=0.8)
fig.subplots_adjust(left=0.09, right=0.98, top=0.86, bottom=0.1)
for ext in ("pdf", "png"): fig.savefig(f"{out}.{ext}", dpi=600)
Image.open(f"{out}.png").convert("RGB").save(f"{out}.tif", dpi=(600, 600), compression="tiff_lzw"); print("saved", out + ".pdf/.png/.tif")
