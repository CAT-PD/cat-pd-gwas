#!/usr/bin/env python3
"""
Figures 1 and 2 of the CAT-PD GWAS paper, redrawn from source data at journal page width (183 mm),
600 dpi (PNG/TIFF) and as vector PDF, with one consistent palette and print-size text.

figure  A  participating centres (map, reused at native 600-dpi resolution)
          B  genetic ancestry (GenoTools predictions) and country of recruitment
figure  A  principal components 1-4, coloured by genetic ancestry (top) and country (bottom)
          B  local-ancestry karyograms of one representative participant from Armenia and Kazakhstan (G-nomix)
          C  genome-wide local-ancestry proportions per participant, by country (G-nomix; GP2 local-ancestry panel)
          D  supervised ADMIXTURE (K = 10, GP2 reference panel) per participant, by country

Usage: python3 make_cohort_map_and_ancestry.py --map figure_map_600dpi.png --out-dir figures_1_2 [--karyo ARM_ID,KAZ_ID]
"""
import argparse, glob, os, re, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

B = "/path/to/cohort_data/GWAS_FILES/apr5/input"
DEF = dict(pop=f"{B}/meta/CATPD_covariate_for_qc.pop",
           labels=f"{B}/meta/CATPD_qc_ancestry_umap_linearsvc_predicted_labels.txt",
           eigenvec=f"{B}/raw/PCA/AutosomalPCA_PCs.eigenvec",
           q=f"{B}/raw/Admixture/CATPD_Unrelated/LD_Bfile1And2.10.Q",
           fam=f"{B}/raw/Admixture/CATPD_Unrelated/LD_Bfile1And2.fam",
           msp_dir="/path/to/cohort_data/MATALAB/output/DATA/LA/Result")
ADMIX_ORDER = ["AJ", "EUR", "FIN", "EAS", "AMR", "SAS", "AFR", "AAC", "CAS", "MDE"]      # column order of the .Q file
ANC_COL = {"EUR": "#3C5AA6", "FIN": "#9DB7E3", "AJ": "#7B68B5", "MDE": "#1B9E77", "CAS": "#E6AB02", "CAH": "#A6761D",
           "SAS": "#D9418C", "EAS": "#E3651D", "AFR": "#5A5A5A", "AAC": "#B5B5B5", "AMR": "#7FBF3F", "NAT": "#7FBF3F"}
ANC_NAME = {"EUR": "European", "FIN": "Finnish", "AJ": "Ashkenazi Jewish", "MDE": "Middle Eastern", "CAS": "Central Asian",
            "CAH": "Complex admixture history", "SAS": "South Asian", "EAS": "East Asian", "AFR": "African",
            "AAC": "African admixed", "AMR": "Latino/admixed American", "NAT": "Native American"}
CTRY_COL = {"KAZ": "#A6CEE3", "GEO": "#66C2A5", "AZE": "#FDBF6F", "ARM": "#AF9DD1", "TJK": "#A8D96B"}   # as in the map
CTRY_NAME = {"KAZ": "Kazakhstan", "GEO": "Georgia", "AZE": "Azerbaijan", "ARM": "Armenia", "TJK": "Tajikistan"}
W = 7.2                                                                                               # inches (183 mm)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5,
                     "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2,
                     "pdf.fonttype": 42})
def letter(fig, ax_or_xy, s):
    x, y = ax_or_xy if isinstance(ax_or_xy, tuple) else (ax_or_xy.get_position().x0, ax_or_xy.get_position().y1)
    fig.text(x - 0.045 if not isinstance(ax_or_xy, tuple) else x, y + (0.012 if not isinstance(ax_or_xy, tuple) else 0), s,
             fontsize=10, fontweight="bold", va="bottom", ha="left")
def save(fig, out, name):
    for ext in ("pdf", "png"): fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=600, facecolor="white")
    im = Image.open(os.path.join(out, f"{name}.png")).convert("RGB")
    im.save(os.path.join(out, f"{name}.tif"), dpi=(600, 600), compression="tiff_lzw")
    print(f"saved {name}.pdf/.png/.tif  {im.size[0]} x {im.size[1]} px = {im.size[0]/600*25.4:.0f} x {im.size[1]/600*25.4:.0f} mm")

# ---------------------------------------------------------------- data
def read_pop(f):
    d = pd.read_csv(f, sep=r"\s+"); idc = "ID" if "ID" in d else d.columns[0]
    return d.rename(columns={idc: "IID", "POP": "country"})[["IID", "country"]]
def read_labels(f):
    d = pd.read_csv(f, sep=r"\s+"); return d[["IID", "label"]]
def read_eigenvec(f):
    first = open(f).readline().split()
    d = pd.read_csv(f, sep=r"\s+", header=0 if first[0].lstrip("#") in ("FID", "IID") else None)
    if d.columns[0] in (0, "0") or isinstance(d.columns[0], (int, np.integer)):
        d.columns = ["FID", "IID"] + [f"PC{i}" for i in range(1, d.shape[1] - 1)]
    d = d.rename(columns={"#FID": "FID", "#IID": "IID"})
    return d[["IID", "PC1", "PC2", "PC3", "PC4"]]
def read_admixture(q, fam):
    Q = pd.read_csv(q, sep=r"\s+", header=None); Q.columns = ADMIX_ORDER[:Q.shape[1]]
    ids = pd.read_csv(fam, sep=r"\s+", header=None, usecols=[1])[1].astype(str)
    Q.insert(0, "IID", ids.values); return Q
def read_msp(msp_dir):
    """Genome-wide local-ancestry proportions per participant (window length-weighted), plus per-chromosome calls."""
    tot = None; chroms = {}; codes = None; ids = None
    for c in range(1, 23):
        f = os.path.join(msp_dir, f"CATPD_chrom{c}", f"chr{c}.renamed.msp")
        if not os.path.exists(f): sys.exit(f"missing {f}")
        with open(f) as fh: head = fh.readline()
        cc = dict((k, int(v)) for k, v in re.findall(r"(\w+)=(\d+)", head)); codes = codes or cc
        d = pd.read_csv(f, sep="\t", skiprows=1)
        hap = d.columns[6:]; L = (d["epos"] - d["spos"]).to_numpy(float); A = d[hap].to_numpy(np.int8)
        chroms[c] = (d["spos"].to_numpy(), d["epos"].to_numpy(), A, list(hap))
        part = np.stack([((A == k) * L[:, None]).sum(0) for k in sorted(codes.values())], 1)   # haps x ancestries
        tot = part if tot is None else tot + part
        if ids is None: ids = [h.rsplit(".", 1)[0] for h in hap]
    names = [k for k, v in sorted(codes.items(), key=lambda kv: kv[1])]
    per = tot.reshape(-1, 2, tot.shape[1]).sum(1); per = per / per.sum(1, keepdims=True)
    g = pd.DataFrame(per, columns=names); g.insert(0, "IID", ids[::2]); return g, chroms, names

# ---------------------------------------------------------------- panels
def pct(v, n): return "<0.1%" if 100 * v / n < 0.1 else f"{100 * v / n:.1f}%"
def donut(ax, counts, colours, title, names):
    counts = counts.sort_values(ascending=False); n = counts.sum()
    w, _ = ax.pie(counts.values, colors=[colours.get(k, "#cccccc") for k in counts.index], startangle=90, counterclock=False,
                  wedgeprops=dict(width=0.46, edgecolor="white", linewidth=0.6))
    for wedge, (k, v) in zip(w, counts.items()):
        if v / n >= 0.06:
            a = np.deg2rad((wedge.theta1 + wedge.theta2) / 2); ax.text(0.77 * np.cos(a), 0.77 * np.sin(a), f"{100*v/n:.1f}%",
                                                                       ha="center", va="center", fontsize=5.8, color="black")
    ax.text(0, 0, f"n={n:,}", ha="center", va="center", fontsize=7, fontweight="bold"); ax.set_title(title, fontweight="bold", pad=3)
    h = [Patch(facecolor=colours.get(k, "#cccccc"), label=(f"{names.get(k, k)} ({k})" if names is ANC_NAME else names.get(k, k)) + f"  {v:,} ({pct(v, n)})") for k, v in counts.items()]
    ax.legend(handles=h, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, handlelength=1, handleheight=1, labelspacing=0.35, fontsize=5.8)
def stacked(ax, df, comps, colours, title):
    dom = df[comps].mean().idxmax(); df = df.sort_values([dom] + [c for c in comps if c != dom], ascending=False)
    x = np.arange(len(df) + 1); lo = np.zeros(len(df))
    for c in comps:
        hi = lo + df[c].to_numpy()
        ax.fill_between(x, np.r_[lo, lo[-1]], np.r_[hi, hi[-1]], step="post", color=colours[c], linewidth=0, rasterized=True); lo = hi
    ax.set_xlim(0, len(df)); ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1]); ax.set_xticks([])
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.text(0.0, 1.03, title, transform=ax.transAxes, fontsize=6.5, fontweight="bold", va="bottom")
    ax.text(1.0, 1.03, f"n={len(df):,}", transform=ax.transAxes, fontsize=6, va="bottom", ha="right", color="#444444")
def karyogram(ax, chroms, iid, names, title):
    for c in range(1, 23):
        s, e, A, hap = chroms[c]
        for j, h in enumerate((f"{iid}.0", f"{iid}.1")):
            k = hap.index(h); x = c + (j - 0.5) * 0.36
            for i in range(len(s)):
                ax.add_patch(plt.Rectangle((x - 0.16, s[i] / 1e6), 0.32, (e[i] - s[i]) / 1e6, color=ANC_COL[names[A[i, k]]], linewidth=0, rasterized=True))
    ax.set_xlim(0.4, 22.6); ax.set_ylim(250, 0); ax.set_xticks(range(1, 23)); ax.set_xticklabels([str(c) if c % 2 or c < 10 else "" for c in range(1, 23)], fontsize=5.5)
    ax.set_ylabel("Position (Mb)"); ax.set_title(title, fontweight="bold", pad=2, loc="left")
    for s in ("top", "right"): ax.spines[s].set_visible(False)

# ---------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser()
    for k, v in DEF.items(): p.add_argument(f"--{k.replace('_', '-')}", default=v)
    p.add_argument("--panel-c-table", default="", help="optional: per-participant global ancestry (IID + one column per reference population, e.g. 1000 Genomes EUR EAS AMR AFR SAS) for panel C; default is the G-nomix local-ancestry proportions")
    p.add_argument("--panel-c-title", default="Global ancestry (1000 Genomes reference)")
    p.add_argument("--map", required=True); p.add_argument("--out-dir", required=True); p.add_argument("--karyo", default="")
    a = p.parse_args(); os.makedirs(a.out_dir, exist_ok=True)
    pop, lab = read_pop(a.pop), read_labels(a.labels)
    pl = pop.merge(lab, on="IID", how="inner")
    print(f"participants with country and ancestry label: {len(pl):,} (pop file {len(pop):,}; label file {len(lab):,})")
    # ---------------- figure
    mp = Image.open(a.map); mh = W * mp.height / mp.width
    H1 = mh + 1.95 + 0.5; fig = plt.figure(figsize=(W, H1))
    axm = fig.add_axes([0, (1.95 + 0.3) / H1, 1, mh / H1]); axm.imshow(mp, interpolation="none"); axm.set_axis_off()
    fig.text(0.01, 1 - 0.03 / H1, "A", fontsize=10, fontweight="bold", va="top")
    a1 = fig.add_axes([0.02, 0.08 / H1, 0.23, 1.85 / H1]); a2 = fig.add_axes([0.55, 0.08 / H1, 0.23, 1.85 / H1])
    donut(a1, pl["label"].value_counts(), ANC_COL, "Genetic ancestry", ANC_NAME)
    donut(a2, pl["country"].value_counts(), CTRY_COL, "Country of recruitment", CTRY_NAME)
    fig.text(0.01, (1.95 + 0.24) / H1, "B", fontsize=10, fontweight="bold", va="top")
    save(fig, a.out_dir, "figure"); plt.close(fig)
    pl["label"].value_counts().rename_axis("ancestry").reset_index(name="n").to_csv(os.path.join(a.out_dir, "figure_ancestry_counts.tsv"), sep="\t", index=False)
    pl["country"].value_counts().rename_axis("country").reset_index(name="n").to_csv(os.path.join(a.out_dir, "figure_country_counts.tsv"), sep="\t", index=False)
    # ---------------- figure data
    pcs = read_eigenvec(a.eigenvec).merge(pl, on="IID", how="inner"); print(f"PCA: {len(pcs):,} participants")
    adm = read_admixture(a.q, a.fam).merge(pop, on="IID", how="inner"); print(f"ADMIXTURE: {len(adm):,} participants")
    g, chroms, la_names = read_msp(a.msp_dir); g = g.merge(pop, on="IID", how="inner"); print(f"local ancestry: {len(g):,} participants; groups {la_names}")
    ctry = [c for c in ["KAZ", "GEO", "AZE", "ARM", "TJK"] if c in set(pop["country"])]
    if a.karyo: kid = dict(zip(["ARM", "KAZ"], a.karyo.split(",")))
    else:
        kid = {}
        for c in ("ARM", "KAZ"):
            s = g[g["country"] == c]; med = s[la_names].median(); kid[c] = s.loc[((s[la_names] - med) ** 2).sum(axis=1).idxmin(), "IID"]
    print("karyogram participants (closest to the country median):", kid)
    # ---------------- figure layout
    H2 = 8.9; fig = plt.figure(figsize=(W, H2))
    def box(x, y, w, h): return fig.add_axes([x / W, 1 - (y + h) / H2, w / W, h / H2])
    pairs = [("PC1", "PC2"), ("PC2", "PC3"), ("PC3", "PC4")]
    order_l = [k for k in ANC_COL if k in set(pcs["label"])]; order_c = ctry
    axA = []
    for r, (col, order, colours) in enumerate([("label", order_l, ANC_COL), ("country", order_c, CTRY_COL)]):
        for j, (x, y) in enumerate(pairs):
            ax = box(0.42 + j * 1.95, 0.25 + r * 1.62, 1.5, 1.28); axA.append(ax)
            for k in order:
                s = pcs[pcs[col] == k]; ax.scatter(s[x], s[y], s=0.6, color=colours[k], linewidths=0, rasterized=True)
            ax.set_xlabel(x, labelpad=1); ax.set_ylabel(y, labelpad=1); ax.tick_params(labelsize=5)
            ax.xaxis.set_major_locator(plt.MaxNLocator(3)); ax.yaxis.set_major_locator(plt.MaxNLocator(4))
            for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
        ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3, color=colours[k], label=k) for k in order], loc="center left",
                  bbox_to_anchor=(1.02, 0.5), frameon=False, handletextpad=0.2, labelspacing=0.3,
                  title="Ancestry" if col == "label" else "Country", title_fontsize=6)
    fig.text(0.01, 1 - 0.12 / H2, "A", fontsize=10, fontweight="bold", va="top")
    yB = 3.6
    for j, c in enumerate(("ARM", "KAZ")):
        ax = box(0.42 + j * 2.95, yB + 0.25, 2.6, 1.45)
        karyogram(ax, chroms, kid[c], la_names, f"{CTRY_NAME[c]} (representative participant)")
        if j: ax.set_ylabel("")
    fig.legend(handles=[Patch(facecolor=ANC_COL[k], label=k) for k in la_names], loc="upper left", bbox_to_anchor=(6.12 / W, 1 - (yB + 0.3) / H2),
               frameon=False, title="Local\nancestry", title_fontsize=6, handlelength=1, handleheight=1, labelspacing=0.3)
    fig.text(0.01, 1 - (yB + 0.02) / H2, "B", fontsize=10, fontweight="bold", va="top")
    yC = 5.75; hh = 0.42; gap = 0.18
    if a.panel_c_table:
        cdf = pd.read_csv(a.panel_c_table, sep=None, engine="python"); cdf = cdf.rename(columns={cdf.columns[0]: "IID"})
        ccomps = [c for c in cdf.columns if c not in ("IID", "FID", "country", "label")]
        for c in ccomps: ANC_COL.setdefault(c, "#999999")
        cdf = cdf.merge(pop, on="IID", how="inner"); print(f"panel C table: {len(cdf):,} participants; components {ccomps}")
        cspec = (cdf, ccomps, "C", a.panel_c_title)
    else:
        cspec = (g, la_names, "C", "Local ancestry (G-nomix)")
    for j, (df, comps, ttl, lt) in enumerate([cspec, (adm, [c for c in ADMIX_ORDER if c in adm], "D", "ADMIXTURE (K=10)")]):
        x0 = 0.42 + j * 3.35
        for i, c in enumerate(ctry):
            ax = box(x0, yC + 0.25 + i * (hh + gap), 2.45, hh)
            stacked(ax, df[df["country"] == c], comps, ANC_COL, CTRY_NAME[c])
            if i == 2: ax.set_ylabel("Ancestry proportion")
        cols = [k for k in comps]
        fig.legend(handles=[Patch(facecolor=ANC_COL[k], label=k) for k in cols], loc="upper left",
                   bbox_to_anchor=((x0 + 2.5) / W, 1 - (yC + 0.3) / H2), frameon=False, title="Ancestry", title_fontsize=6,
                   handlelength=1, handleheight=1, labelspacing=0.3)
        fig.text(x0 / W - 0.045, 1 - (yC - 0.07) / H2, ttl, fontsize=10, fontweight="bold", va="top")
        fig.text((x0 + 1.22) / W, 1 - (yC - 0.04) / H2, lt, fontsize=7, fontweight="bold", va="top", ha="center")
    save(fig, a.out_dir, "figure"); plt.close(fig)
    for d, nm in ((cspec[0], "figure_ancestry_proportions_by_country.tsv"), (adm, "figure_admixture_by_country.tsv")):
        d.drop(columns="IID").groupby("country").mean().round(4).to_csv(os.path.join(a.out_dir, nm), sep="\t")
    print("source-data summaries written to", a.out_dir)

if __name__ == "__main__":
    main()
