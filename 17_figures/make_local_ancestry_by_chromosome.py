#!/usr/bin/env python3
"""figure: mean local-ancestry proportion along each autosome (G-nomix, per window),
averaged over the participants shown in figure.

Reuses the inputs (msp_dir, pop file), the country reader, and the palette of
make_cohort_map_and_ancestry.py (definitions only), so it uses the same G-nomix run, participants,
and colours as Figures 2B-C.

Place this file in the same folder as make_cohort_map_and_ancestry.py
(/path/to/cohort_data/Post_GWAS/GWAS_audit/scripts/) and run:  python3 make_local_ancestry_by_chromosome.py
Outputs: figure.png/.pdf/.tif and figure_source_data.tsv in Post_GWAS/figures_1_2/
"""
import os, sys, re
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from PIL import Image

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "make_cohort_map_and_ancestry.py")
code = open(SRC).read()
cut = code.find("\ndef main")
if cut < 0:
    sys.exit("could not find 'def main' in make_cohort_map_and_ancestry.py")
ns = {"__name__": "figS4_defs"}
exec(compile(code[:cut], SRC, "exec"), ns)
DEF, ANC_COL = ns["DEF"], ns["ANC_COL"]

# participants: the same set as figure (G-nomix participants with a country in the QC'd pop file)
keep = set(ns["read_pop"](DEF["pop"])["IID"].astype(str))

rows = []
names = None
for c in range(1, 23):
    f = os.path.join(DEF["msp_dir"], f"CATPD_chrom{c}", f"chr{c}.renamed.msp")
    with open(f) as fh:
        first = fh.readline()
    codes = dict((k, int(v)) for k, v in re.findall(r"(\w+)=(\d+)", first))
    if names is None:
        names = [k for k, _ in sorted(codes.items(), key=lambda kv: kv[1])]
        print("ancestry codes:", codes)
    m = pd.read_csv(f, sep="\t", skiprows=1)
    m.columns = [str(x).lstrip("#") for x in m.columns]
    hap = [x for x in m.columns[6:] if x.rsplit(".", 1)[0] in keep]
    if c == 1:
        print(f"participants used: {len(hap) // 2:,} (expected: 5,918)")
    A = m[hap].to_numpy()
    for k, nm in enumerate(names):
        prop = (A == codes[nm]).mean(axis=1)
        rows.append(pd.DataFrame({"chrom": c, "start": m["spos"], "end": m["epos"], "ancestry": nm, "proportion": prop}))
src = pd.concat(rows, ignore_index=True)
out_dir = "/path/to/cohort_data/Post_GWAS/figures_1_2"
src.to_csv(f"{out_dir}/figure_source_data.tsv", sep="\t", index=False)

# genome-wide (length-weighted) mean per ancestry, for the legend and as a check against figure
src["len"] = src["end"] - src["start"]
gw = src.groupby("ancestry").apply(lambda x: np.average(x["proportion"], weights=x["len"]))
print("genome-wide mean proportions:", gw.round(3).to_dict())

MAX_WIN = 2e6   # windows longer than 2 Mb are not drawn
w = src.drop_duplicates(["chrom", "start", "end"]); w = w.assign(L=w["end"] - w["start"])
print(f"windows >2 Mb (not drawn): {(w.L > MAX_WIN).sum()} of {len(w)}, covering {w.L[w.L > MAX_WIN].sum() / w.L.sum():.1%} of the windowed genome")

order = [a for a in names if a in ANC_COL]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})
fig, axes = plt.subplots(5, 5, figsize=(183 / 25.4, 200 / 25.4), sharey=True)
axes = axes.ravel()
for i, c in enumerate(range(1, 23)):
    ax = axes[i]
    s = src[src["chrom"] == c]
    for a in order:
        t = s[s["ancestry"] == a].sort_values("start")
        st, en = t["start"].to_numpy(), t["end"].to_numpy()
        mid = (st + en) / 2e6
        y = t["proportion"].to_numpy().astype(float)
        y[(en - st) > MAX_WIN] = np.nan                              # long windows (centromeres, sparse regions): not drawn
        ax.plot(mid, y, color=ANC_COL[a], lw=0.8)
    ax.set_title(f"Chromosome {c}", fontsize=7, pad=2)
    ax.set_ylim(0, 1)
    ax.tick_params(labelsize=5.5)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    if i % 5 == 0:
        ax.set_ylabel("Mean proportion", fontsize=6.5)
    if i >= 17:
        ax.set_xlabel("Position (Mb)", fontsize=6.5)
for ax in axes[22:]:
    ax.axis("off")
handles = [Patch(facecolor=ANC_COL[a], label=f"{a} ({gw[a]:.1%})") for a in order]
axes[23].legend(handles=handles, loc="center", frameon=False, fontsize=7, title="Local ancestry\n(genome-wide mean)", title_fontsize=7)
fig.tight_layout()
out = f"{out_dir}/figure"
fig.savefig(out + ".png", dpi=600)
fig.savefig(out + ".pdf")
Image.open(out + ".png").convert("RGB").save(out + ".tif", compression="tiff_lzw", dpi=(600, 600))
print("saved", out + ".png/.pdf/.tif and figure_source_data.tsv")
