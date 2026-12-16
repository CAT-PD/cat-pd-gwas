#!/usr/bin/env python3
"""Forest plot of rs10743448 C (risk) allele odds ratios across CAT-PD analyses and in European data
(main-text chromosome 12 figure, panel B). Reads the estimates produced by make_cross_method_forest.py
(results/cross_method_source_data.tsv), so both figures use identical values.
Outputs: results/chr12_forest_panel.{png,pdf} and results/chr12_forest_panel_source_data.tsv
Run from this folder after make_cross_method_forest.py: python3 make_chr12_forest_panel.py"""
import csv, math
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
SRC, OUT = "results/cross_method_source_data.tsv", "results/chr12_forest_panel"
KEEP = [("Full cohort", "SAIGE", "SAIGE"), ("Full cohort", "ATT (unrelated)", "ATT (unrelated)"),
        ("Ancestry strata", "Central Asian", "Central Asian*"), ("Ancestry strata", "Middle Eastern", "Middle Eastern"),
        ("Ancestry strata", "European", "European"),
        ("TRACTOR-Mix tracts", "East Asian", "East Asian"), ("TRACTOR-Mix tracts", "Ashkenazi Jewish", "Ashkenazi Jewish"),
        ("TRACTOR-Mix tracts", "European", "European"), ("TRACTOR-Mix tracts", "South Asian", "South Asian"),
        ("External", "Leonard et al, European", "Leonard et al (European)")]
COL = {"Full cohort": "#1f4e79", "Ancestry strata": "#c55a11", "TRACTOR-Mix tracts": "#548235", "External": "#7f7f7f"}
rows = {(r["group"], r["analysis"]): r for r in csv.DictReader(open(SRC), delimiter="\t") if r["variant"] == "rs10743448"}
sel = [(g, lab, rows[(g, a)]) for g, a, lab in KEEP if (g, a) in rows]
missing = [a for g, a, _ in KEEP if (g, a) not in rows]
if missing: raise SystemExit(f"missing estimates: {missing}")
fig, ax = plt.subplots(figsize=(5.2, 4.6)); y = len(sel)
ticks, labels, prev = [], [], None
for g, lab, r in sel:
    if prev and g != prev: y -= 0.5
    o, lo, hi = float(r["OR"]), float(r["L95"]), float(r["U95"])
    ax.plot([lo, hi], [y, y], color=COL[g], lw=1.4); ax.plot(o, y, "s" if g != "External" else "o", color=COL[g], ms=5)
    ax.text(5.3, y, f"{o:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=7.5)
    ticks.append(y); labels.append(lab); prev = g; y -= 1
ax.axvline(1, color="#999999", lw=0.8, ls="--"); ax.set_xscale("log"); ax.set_xlim(0.4, 5)
ax.set_xticks([0.5, 1, 2, 4]); ax.set_xticklabels(["0.5", "1", "2", "4"]); ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=8)
ax.set_xlabel("Odds ratio (95% CI), rs10743448 C allele", fontsize=8.5)
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.text(0.01, 0.01, "*Dosage regression (below the stratified GWAS frequency threshold)", fontsize=6.5)
fig.tight_layout(rect=(0, 0.03, 0.86, 1)); fig.savefig(f"{OUT}.png", dpi=300); fig.savefig(f"{OUT}.pdf")
with open(f"{OUT}_source_data.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n"); w.writerow(["group", "label", "n", "OR", "L95", "U95", "P"])
    for g, lab, r in sel: w.writerow([g, lab, r["n"], r["OR"], r["L95"], r["U95"], r["P"]])
print(f"wrote {OUT}.png/.pdf and source data ({len(sel)} estimates)")
