import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
plt.rcParams.update({"font.family": "DejaVu Sans"})
rows = [  # label, PD, atypical, other, controls, group
 ("DNA", 2546, 111, 135, 4622, "Genetic"), ("Genotyped (NeuroBooster array)", 2449, 101, 127, 4207, "Genetic"),
 ("Whole-genome sequencing", 1278, 95, 110, 3310, "Genetic"),
 ("Serum", 1109, 57, 0, 358, "Biofluids and cells"), ("Whole-blood RNA", 959, 43, 0, 402, "Biofluids and cells"),
 ("Plasma", 274, 23, 0, 193, "Biofluids and cells"), ("Fibroblast lines", 38, 17, 0, 7, "Biofluids and cells"),
 ("≥1 follow-up assessment", 614, 103, 0, 0, "Longitudinal"), ("≥2 follow-up assessments", 388, 67, 0, 0, "Longitudinal"),
 ("Biospecimens at ≥2 time points", 302, 53, 0, 0, "Longitudinal")]
cols = ["#2E6DA4", "#C0504D", "#9B7BB5", "#9FB7C9"]; names = ["PD", "Atypical parkinsonism", "Other diagnoses", "Controls"]
fig, ax = plt.subplots(figsize=(14.4, 5.2)); fig.subplots_adjust(left=0.22, right=0.80, top=0.86, bottom=0.12)
y, ticks, labels, gy = 0, [], [], {}
for i, r in enumerate(rows):
    if i == 0 or r[5] != rows[i - 1][5]:
        y += 0.9 if i else 0.0
        ax.text(-0.015, y - 0.75, r[5], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=10.5, fontweight="bold", color="#333333")
        y += 0.25
    gy.setdefault(r[5], []).append(y); ticks.append(y); labels.append(r[0])
    left = 0
    for v, c in zip(r[1:5], cols):
        ax.barh(y, v, left=left, color=c, height=0.72, edgecolor="white", linewidth=0.5); left += v
    ax.text(left + 60, y, f"{left:,}".replace(",", " ") if left >= 10000 else f"{left}", va="center", fontsize=10.5, color="#222222")
    y += 1
ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=10.5)

ax.set_xlim(0, 8200); ax.set_ylim(y - 0.2, -1.2); ax.set_xlabel("Participants", fontsize=10.5)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.tick_params(axis="x", labelsize=10)
ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"{int(v)}"))
ax.legend(handles=[matplotlib.patches.Patch(color=c, label=n) for c, n in zip(cols, names)], loc="lower right", frameon=False, fontsize=10, ncol=1, bbox_to_anchor=(1.27, 0.0))
fig.text(0.06, 0.95, "CAT-PD biobank (about 11 500 samples collected)", fontsize=13.5, fontweight="bold")
fig.savefig("biobank_holdings.png", dpi=600); fig.savefig("biobank_holdings.pdf")
