#!/usr/bin/env python3
"""Supplementary figure: risk-allele odds ratios at rs10743448, rs78334131 (chromosome 12)
and rs356182 (SNCA, positive control) across CAT-PD analyses and in European data.
All values are taken from the deposited summary statistics and result files (sources in
the comments); signs are reversed where the source reports the non-risk allele.
Outputs: cross_method_forest.{png,pdf,tif} and cross_method_source_data.tsv"""
import math, csv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.ticker as mt
from PIL import Image
Z = 1.959964
def fb(b, se, p, flip=False):            # beta for the risk allele -> OR, 95% CI, P
    b = -b if flip else b
    return math.exp(b), math.exp(b - Z * se), math.exp(b + Z * se), p
def fo(o, lo, hi, p, invert=False):       # OR given for the other allele -> invert
    return (1 / o, 1 / hi, 1 / lo, p) if invert else (o, lo, hi, p)
VARS = [("rs10743448", "C", "Chromosome 12: rs10743448 (C)"),
        ("rs78334131", "C", "Chromosome 12: rs78334131 (C)"),
        ("rs356182",   "G", "SNCA: rs356182 (G)")]
# (group, label, {variant: (OR, L95, U95, P), ...}, {variant: n})
rows = [
 ("Full cohort", "SAIGE",                              # CATPD_SAIGE (effect allele: G at rs10743448, C at rs78334131, A at rs356182)
  {"rs10743448": fb(-0.555181, 0.0933364, 2.71148e-09, True), "rs78334131": fb(0.50327, 0.0903468, 2.541129e-08),
   "rs356182": fb(-0.271254, 0.0447707, 1.371865e-09, True)}, {"rs10743448": 6259, "rs78334131": 6259, "rs356182": 6259}),
 ("Full cohort", "ATT (unrelated)",                    # CATPD_ATT (n = participants with a genotype call)
  {"rs10743448": fb(-0.587593, 0.0963327, 8.85749e-10, True), "rs78334131": fb(0.515097, 0.0919837, 1.95678e-08),
   "rs356182": fb(-0.29293, 0.0450285, 6.36712e-11, True)}, {"rs10743448": 5811, "rs78334131": 5964, "rs356182": 5961}),
 ("Full cohort", "Logistic regression (unrelated)",    # conditional-analysis deposit: unconditional models (A1 = risk allele)
  {"rs10743448": fb(math.log(1.77205), 0.0946932, 1.52201e-09), "rs78334131": fb(math.log(1.69937), 0.0915699, 7.00866e-09),
   "rs356182": fb(math.log(1.33518), 0.0449362, 1.25312e-10)}, {"rs10743448": 5998, "rs78334131": 5998, "rs356182": 5998}),
 ("Ancestry strata", "Central Asian",                  # chr12: dosage regression in the Central Asian stratum; SNCA: CAS_metal_input (EA = A)
  {"rs10743448": fb(0.543511, 0.170687, 0.00145123), "rs78334131": fb(0.428149, 0.157118, 0.00642975),
   "rs356182": fb(-0.290732, 0.0684011, 2.13382e-05, True)}, {"rs10743448": 2001, "rs78334131": 2001, "rs356182": 2001}),
 ("Ancestry strata", "Middle Eastern",                 # MDE_metal_input (EA = risk allele at all three)
  {"rs10743448": fb(0.598113, 0.131704, 5.58971e-06), "rs78334131": fb(0.584829, 0.133081, 1.1101e-05),
   "rs356182": fb(0.303602, 0.0744566, 4.5508e-05)}, {"rs10743448": 2829, "rs78334131": 2829, "rs356182": 2829}),
 ("Ancestry strata", "European",                       # EUR_metal_input
  {"rs10743448": fb(0.829021, 0.280983, 0.00317332), "rs78334131": fb(0.697161, 0.26448, 0.00838979),
   "rs356182": fb(0.173883, 0.127006, 0.170973)}, {"rs10743448": 795, "rs78334131": 795, "rs356182": 795}),
 ("Meta-analysis", "GWAMA, fixed effects",             # GWAMA_Fixed_CAS_MDE_EUR (chr12: MDE + EUR only; SNCA: reference allele A)
  {"rs10743448": fb(-0.639706318641244, 0.119253772967469, 8.31e-08, True), "rs78334131": fb(0.607523930585151, 0.118879728248552, 3.28e-07),
   "rs356182": fo(0.755829, 0.689553, 0.828476, 2.31e-09, invert=True)}, {"rs10743448": 3624, "rs78334131": 3624, "rs356182": 5625}),
 ("TRACTOR-Mix tracts", "East Asian",                  # CATPD_TRACTORMIX_cond_* (conditional model; effect allele = ALT)
  {"rs10743448": fb(-0.30952, 0.225, 0.16893, True), "rs78334131": fb(0.36522, 0.21954, 0.096189),
   "rs356182": fb(-0.19313, 0.09503, 0.04212, True)}, {v: 5907 for v, _, _ in VARS}),
 ("TRACTOR-Mix tracts", "Ashkenazi Jewish",
  {"rs10743448": fb(-0.53904, 0.23969, 0.024518, True), "rs78334131": fb(0.57013, 0.23576, 0.015594),
   "rs356182": fb(-0.3955, 0.10924, 0.00029402, True)}, {v: 5907 for v, _, _ in VARS}),
 ("TRACTOR-Mix tracts", "European",
  {"rs10743448": fb(-0.61601, 0.14423, 1.945e-05, True), "rs78334131": fb(0.55317, 0.14488, 0.00013441),
   "rs356182": fb(-0.31397, 0.06773, 3.5561e-06, True)}, {v: 5907 for v, _, _ in VARS}),
 ("TRACTOR-Mix tracts", "South Asian",
  {"rs10743448": fb(-0.25144, 0.12185, 0.039067, True), "rs78334131": fb(0.64206, 0.20601, 0.0018291),
   "rs356182": fb(-0.19428, 0.12078, 0.10771, True)}, {v: 5907 for v, _, _ in VARS}),
 ("TRACTOR-Mix tracts", "West Eurasian, merged (sensitivity)",   # la_sensitivity_results (Eff_WEU, for ALT)
  {"rs10743448": fb(-0.41474, 0.08455, 9.3373e-07, True), "rs78334131": fb(0.58051, 0.10602, 4.3591e-08),
   "rs356182": fb(-0.30987, 0.05219, 2.8891e-09, True)}, {v: 5907 for v, _, _ in VARS}),
 ("External", "Leonard et al, European",               # Leonard look-up (risk-allele ORs)
  {"rs10743448": (1.008, 0.984, 1.033, 0.51), "rs78334131": (1.003, 0.979, 1.027, 0.837),
   "rs356182": (1.206, 1.190, 1.223, 7.47e-158)}, {v: "" for v, _, _ in VARS}),
]
with open("cross_method_source_data.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["group", "analysis", "variant", "risk_allele", "n", "OR", "L95", "U95", "P"])
    for g, l, est, ns in rows:
        for v, a, _ in VARS:
            o, lo, hi, p = est[v]; w.writerow([g, l, v, a, ns[v], f"{o:.3f}", f"{lo:.3f}", f"{hi:.3f}", f"{p:.3g}"])
sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
def pf(p):
    if p >= 0.001: return f"{p:.3f}" if p < 0.1 else f"{p:.2f}"
    m, e = f"{p:.1e}".split("e"); return f"{m}×10{str(int(e)).translate(sup)}"
cols = {"Full cohort": "#1f4e79", "Ancestry strata": "#2e75b6", "Meta-analysis": "#7f6000",
        "TRACTOR-Mix tracts": "#548235", "External": "#7f7f7f"}
items, prev = [], None
for r in rows:
    if r[0] != prev: items.append(("H", r[0])); prev = r[0]
    items.append(("R", r))
nY = len(items)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
fig, axes = plt.subplots(1, 3, figsize=(17, 0.30 * nY + 1.9), sharey=True)
for k, (ax, (v, a, title)) in enumerate(zip(axes, VARS)):
    for i, it in enumerate(items):
        y = nY - i
        if it[0] == "H":
            if k == 0: ax.text(-0.03, y, it[1], transform=ax.get_yaxis_transform(), ha="right", va="center", fontweight="bold")
            continue
        g, l, est, ns = it[1]
        if k == 0:
            mark = "†" if l == "Central Asian" else ("‡" if l.startswith("GWAMA") else "")
            ax.text(-0.03, y, l + mark, transform=ax.get_yaxis_transform(), ha="right", va="center")
        o, lo, hi, p = est[v]; c = cols[g]; sens = "sensitivity" in l
        ax.plot([lo, hi], [y, y], color=c, lw=1.3, solid_capstyle="butt")
        ax.plot(o, y, marker="D" if sens else ("o" if g == "External" else "s"), color=c, ms=4.5 if sens else 5, mfc="white" if sens else c)
        ax.text(1.03, y, f"{o:.2f} ({lo:.2f}–{hi:.2f})", transform=ax.get_yaxis_transform(), ha="left", va="center")
        ax.text(1.68, y, pf(p), transform=ax.get_yaxis_transform(), ha="left", va="center")
    ax.text(1.03, nY + 0.75, "OR (95% CI)", transform=ax.get_yaxis_transform(), fontweight="bold")
    ax.text(1.68, nY + 0.75, "P", transform=ax.get_yaxis_transform(), fontweight="bold")
    ax.axvline(1, color="black", lw=0.8, ls="--"); ax.set_xscale("log")
    ax.set_xticks([0.75, 1, 1.5, 2, 3, 4]); ax.xaxis.set_major_formatter(mt.FixedFormatter(["0.75", "1", "1.5", "2", "3", "4"]))
    ax.xaxis.set_minor_locator(mt.NullLocator()); ax.set_xlim(0.7, 4.3); ax.set_ylim(0.4, nY + 1.2); ax.set_yticks([])
    ax.set_xlabel(f"Odds ratio for the {a} (risk) allele"); ax.set_title(title, fontweight="bold", fontsize=9, pad=14)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
fig.subplots_adjust(left=0.135, right=0.81, top=0.92, bottom=0.13, wspace=1.05)
fig.text(0.01, 0.025, "ORs for the risk allele (C at rs10743448 and rs78334131; G at rs356182). Open diamond: sensitivity analysis. "
         "†Chromosome 12 variants: tested by logistic regression of imputed dosages in the same 2001 participants and model,\nbecause both fell below the "
         "stratified GWAS minor-allele-frequency threshold (risk-allele frequency 0·044–0·046). ‡Chromosome 12: Middle Eastern and European strata only "
         "(n=3624); rs356182: all three strata (n=5625).", fontsize=7, color="#333333", va="bottom")
fig.savefig("cross_method_forest.png", dpi=300); fig.savefig("cross_method_forest.pdf")
Image.open("cross_method_forest.png").convert("RGB").save("cross_method_forest.tif", compression="tiff_lzw", dpi=(300, 300))
print("saved")
