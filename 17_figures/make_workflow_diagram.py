import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from PIL import Image
plt.rcParams.update({"font.family": "DejaVu Sans"})
W, H = 16, 13
fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
C = {"in": ("#F1EAF6", "#7B4FA0", "#4A2A66"), "qc": ("#E8F0FA", "#3B6EA8", "#16365C"), "anc": ("#FDF1E3", "#C77A1E", "#7A4610"),
     "gwas": ("#E4F2EA", "#2E7D57", "#1D5A3C"), "post": ("#F3EFEA", "#8C8273", "#3D3A35")}
def box(x, y, w, h, title, sub="", kind="qc", ts=11.5, ss=9.6):
    fc, ec, tc = C[kind]
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12", fc=fc, ec=ec, lw=1.4))
    if sub:
        ax.text(x + w / 2, y + h - 0.2, title, ha="center", va="top", fontsize=ts, fontweight="bold", color=tc)
        ax.text(x + w / 2, y + h - 0.58, sub, ha="center", va="top", fontsize=ss, color="#333333", linespacing=1.3)
    else:
        ax.text(x + w / 2, y + h / 2, title, ha="center", va="center", fontsize=ts, fontweight="bold", color=tc)
def arr(x1, y1, x2, y2, label=None, lx=0.1, ha="left"):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", color="#555555", lw=1.4, shrinkA=0, shrinkB=0))
    if label: ax.text((x1 + x2) / 2 + lx, (y1 + y2) / 2, label, ha=ha, va="center", fontsize=9, color="#555555", style="italic")
def elbow(x1, y1, xm, y2):  # down then across then down
    ax.plot([x1, x1, xm], [y1, (y1 + y2) / 2 + 0.25, (y1 + y2) / 2 + 0.25], color="#555555", lw=1.4)
    arr(xm, (y1 + y2) / 2 + 0.25, xm, y2)
# input
box(5.5, 11.75, 5.0, 0.95, "NeuroBooster array genotypes", "6486 samples released by GP2", kind="in")
# two QC streams
box(0.6, 9.55, 6.2, 1.45, "Ancestry-stratified QC (GenoTools)", "Ancestry assignment (GP2 reference panel);\nsample and variant QC within each group", kind="qc")
box(9.2, 9.55, 6.2, 1.45, "Admixture-aware QC (GWASQC)", "Sample and variant QC of the pooled cohort;\n216 samples removed; 6270 participants passed\n(relatedness assessed with NAToRA)", kind="qc")
elbow(8.0, 11.75, 3.7, 11.0); elbow(8.0, 11.75, 12.3, 11.0)
# imputation
box(0.6, 7.75, 6.2, 1.15, "Imputation (TOPMed, per group)", "CAS, MDE, and EUR groups; R²≥0·3", kind="qc")
box(12.0, 7.75, 3.4, 1.15, "Imputation (TOPMed)", "R²≥0·3", kind="qc")
box(9.2, 7.55, 2.5, 1.55, "Global ancestry", "PCA (GCTA);\nADMIXTURE\n(K=10)", kind="anc")
box(12.5, 5.6, 2.9, 1.5, "Local ancestry", "Typed variants;\nG-nomix → tracts\n(extract_tracts)", kind="anc")
arr(3.7, 9.55, 3.7, 8.9); arr(13.7, 9.55, 13.7, 8.9); arr(10.45, 9.55, 10.45, 9.1)
arr(13.95, 7.75, 13.95, 7.1)
# GWAS row
y = 3.0; h = 2.0
box(0.6, y, 3.0, h, "Stratified GWAS", "PLINK 2 logistic\nregression\nCAS 2001; MDE 2829;\nEUR 795", kind="gwas")
box(3.8, y, 3.0, h, "Meta-analysis", "METAL (CAS+MDE)\nGWAMA fixed and\nrandom (CAS+MDE+\nEUR); 5625", kind="gwas")
box(7.4, y, 2.6, h, "SAIGE", "Mixed model;\nrelated individuals\nretained\nn=6259", kind="gwas")
box(10.2, y, 2.6, h, "ATT", "Trend test\n(admix-kit);\nunrelated\nn=5998", kind="gwas")
box(13.0, y, 2.6, h, "TRACTOR-Mix", "Ancestry-specific\ndosages (EAS, AJ,\nEUR, SAS)\nn=5907", kind="gwas")
arr(2.1, 7.75, 2.1, y + h)
arr(3.6, y + h / 2, 3.8, y + h / 2)
# pooled imputation to SAIGE and ATT
ax.plot([12.2, 12.2], [7.75, 5.35], color="#555555", lw=1.4); ax.plot([8.7, 12.2], [5.35, 5.35], color="#555555", lw=1.4)
arr(8.7, 5.35, 8.7, y + h); arr(11.5, 5.35, 11.5, y + h)
for xt in (9.0, 11.0):
    ax.annotate("", xy=(xt, y + h), xytext=(10.45, 7.55), arrowprops=dict(arrowstyle="-|>", color="#C77A1E", lw=1.1, ls="--"))
ax.text(10.6, 6.3, "PCs as\ncovariates", fontsize=8.8, color="#C77A1E", style="italic", ha="left")
arr(14.3, 5.6, 14.3, y + h)
# post-GWAS row
box(0.6, 0.75, 14.8, 1.5, "Post-GWAS analyses", "Conditional analyses (GCTA-COJO with WGS LD panel, n=4462; individual-level, n=5998)  ·  Fine-mapping (SuSiE-RSS, in-sample LD, n=6259)\nConcordance with published PD loci  ·  Polygenic risk scores (n=5998)  ·  Chromosome 12: WGS validation (n=2904), tagged-variant search,\nexternal look-ups, functional annotation  ·  Suggestive signals (1q32, chromosome 21)", kind="post", ss=9.8)
for x in (2.1, 5.3, 8.7, 11.5, 14.3): ax.plot([x, x], [y, 2.25], color="#AAAAAA", lw=1.0, ls=":")
fig.savefig("figure.png", dpi=300); fig.savefig("figure.pdf")
Image.open("figure.png").convert("RGB").save("figure.tif", dpi=(300, 300), compression="tiff_lzw")
Image.open("figure.png").resize((1600, int(1600 * H / W))).save("/tmp/s2prev.png")
