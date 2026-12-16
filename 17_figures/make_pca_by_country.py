#!/usr/bin/env python3
"""figure: principal components by country of recruitment, coloured by genetically inferred
ancestry, with all other participants in grey. Reuses the inputs, readers, and palette of
make_cohort_map_and_ancestry.py (definitions only), so it matches figure exactly.

Place this file in the same folder as make_cohort_map_and_ancestry.py
(/path/to/cohort_data/Post_GWAS/GWAS_audit/scripts/) and run:  python3 make_pca_by_country.py
"""
import os, sys, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "make_cohort_map_and_ancestry.py")
code = open(SRC).read()
cut = code.find("\ndef main")
if cut < 0:
    sys.exit("could not find 'def main' in make_cohort_map_and_ancestry.py")
ns = {"__name__": "figS3_defs"}
exec(compile(code[:cut], SRC, "exec"), ns)
DEF, ANC_COL, CTRY_NAME = ns["DEF"], ns["ANC_COL"], ns["CTRY_NAME"]

pl = ns["read_pop"](DEF["pop"]).merge(ns["read_labels"](DEF["labels"]), on="IID")
d = ns["read_eigenvec"](DEF["eigenvec"]).merge(pl, on="IID", how="inner")
print(f"PCA: {len(d):,} participants (expected: 6,008)")
print("by country:", d["country"].value_counts().to_dict())

COUNTRIES = ["KAZ", "GEO", "AZE", "ARM", "TJK"]
pairs = [("PC1", "PC2"), ("PC2", "PC3"), ("PC3", "PC4")]
order = [a for a in ANC_COL if a in set(d["label"])]

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})
fig, axes = plt.subplots(5, 3, figsize=(183 / 25.4, 230 / 25.4))
for r, c in enumerate(COUNTRIES):
    sub = d[d["country"] == c]
    for k, (x, y) in enumerate(pairs):
        ax = axes[r, k]
        ax.scatter(d[x], d[y], s=1.2, c="#DDDDDD", lw=0, rasterized=True)
        for a in order:
            s = sub[sub["label"] == a]
            if len(s):
                ax.scatter(s[x], s[y], s=2.5, c=ANC_COL[a], lw=0, rasterized=True)
        ax.set_xlabel(x, fontsize=7)
        ax.set_ylabel(y, fontsize=7)
        ax.tick_params(labelsize=6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        if k == 0:
            ax.set_title(f"{CTRY_NAME.get(c, c)} (n={len(sub):,})", loc="left", fontweight="bold", fontsize=8)

handles = [Line2D([], [], marker="o", ls="", ms=4, color=ANC_COL[a], label=a) for a in order]
handles.append(Line2D([], [], marker="o", ls="", ms=4, color="#DDDDDD", label="Other countries"))
fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=7,
           handletextpad=0.2, columnspacing=1.0)
fig.tight_layout(rect=(0, 0.035, 1, 1))

out = "/path/to/cohort_data/Post_GWAS/figures_1_2/figure"
fig.savefig(out + ".png", dpi=600)
fig.savefig(out + ".pdf")
Image.open(out + ".png").convert("RGB").save(out + ".tif", compression="tiff_lzw", dpi=(600, 600))
print("saved", out + ".png/.pdf/.tif")
