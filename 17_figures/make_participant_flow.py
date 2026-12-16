import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from PIL import Image
plt.rcParams.update({"font.family": "DejaVu Sans"})
W, H = 16, 12.6
fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
MAIN, MAINE = "#E8F0FA", "#3B6EA8"; EXC, EXCE = "#F3EFEA", "#8C8273"; AN, ANE = "#E4F2EA", "#2E7D57"; WG, WGE = "#F1EAF6", "#7B4FA0"
def box(x, y, w, h, title, sub="", fc=MAIN, ec=MAINE, tc="#16365C", ts=11.5, ss=10):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12", fc=fc, ec=ec, lw=1.4))
    if sub:
        ax.text(x + 0.18, y + h - 0.2, title, ha="left", va="top", fontsize=ts, fontweight="bold", color=tc)
        ax.text(x + 0.18, y + h - 0.62, sub, ha="left", va="top", fontsize=ss, color="#333333", linespacing=1.35)
    else:
        ax.text(x + w / 2, y + h / 2, title, ha="center", va="center", fontsize=ts, fontweight="bold", color=tc)
def arrow(x1, y1, x2, y2, c="#6B6B6B"):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", color=c, lw=1.4, shrinkA=0, shrinkB=0))
def excl(xa, ya, x, y, w, h, text):
    ax.plot([xa, x], [ya, ya], color="#6B6B6B", lw=1.4); arrow(x - 0.001, ya, x, ya)
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.1", fc=EXC, ec=EXCE, lw=1.1))
    ax.text(x + 0.15, y + h / 2, text, ha="left", va="center", fontsize=10, color="#3D3A35", linespacing=1.3)
# headers
ax.text(0.6, 12.25, "A  Genotyping (NeuroBooster array)", fontsize=14, fontweight="bold", color="#16365C")
ax.text(11.2, 12.25, "B  Whole-genome sequencing", fontsize=14, fontweight="bold", color="#4A2A66")
# --- array spine
cx, bw = 0.6, 4.6
box(cx, 10.85, bw, 1.0, "PD cases and controls collected", "n=7168\n2546 PD, 4622 controls")
arrow(cx + bw / 2, 10.85, cx + bw / 2, 7.85); excl(cx + bw / 2, 9.35, 5.6, 8.95, 4.3, 0.8, "Failed DNA quality control or GP2\narray quality control, n=682")
box(cx, 6.85, bw, 1.0, "Genotyped, passed GP2 quality control", "n=6486")
arrow(cx + bw / 2, 6.85, cx + bw / 2, 5.85); excl(cx + bw / 2, 6.35, 5.6, 5.8, 4.3, 1.1, "Failed CAT-PD quality control\n(call rate, sex, heterozygosity,\nduplicates), n=216")
box(cx, 4.65, bw, 1.2, "Passed CAT-PD quality control", "n=6270\n2328 PD, 3942 controls")
# --- analysis sets
y_an, h_an = 1.0, 2.2
ax.plot([cx + bw / 2, cx + bw / 2], [4.65, 3.85], color="#6B6B6B", lw=1.4)
xs = [0.25, 3.45, 6.65]; bws = 3.0
ax.plot([xs[0] + bws / 2, xs[2] + bws / 2], [3.85, 3.85], color="#6B6B6B", lw=1.4)
for x in xs: arrow(x + bws / 2, 3.85, x + bws / 2, y_an + h_an)
box(xs[0], y_an, bws, h_an, "Full cohort (SAIGE)", "n=6259\n2328 PD, 3931 controls\n\nRelated individuals\nretained; 11 controls\nwithout recorded age\nexcluded", fc=AN, ec=ANE, tc="#1D5A3C", ts=11, ss=9.6)
box(xs[1], y_an, bws, h_an, "Unrelated participants", "n=5998\n2247 PD, 3751 controls\n\nATT; PRS; conditional\nanalyses. TRACTOR-Mix:\nn=5907 with local-\nancestry calls", fc=AN, ec=ANE, tc="#1D5A3C", ts=11, ss=9.6)
box(xs[2], y_an, bws, h_an, "Ancestry strata", "CAS n=2001 (860/1141)\nMDE n=2829 (619/2210)\nEUR n=795 (489/306)\n\nMeta-analyses:\nMETAL (CAS+MDE),\nGWAMA (all three)", fc=AN, ec=ANE, tc="#1D5A3C", ts=11, ss=9.6)
for x in xs[1:]:
    ax.text(x + bws / 2 + 0.08, 3.5, "unrelated", ha="left", va="center", fontsize=8.8, color="#777777", style="italic")
ax.text(xs[2] + bws + 0.15, 2.4, "Unrelated sets: −262 related\nindividuals or ancestry outliers;\n−10 without complete covariates", ha="left", va="center", fontsize=9.2, color="#3D3A35", linespacing=1.3)
# --- WGS branch
wx, ww = 11.2, 4.4
box(wx, 10.85, ww, 1.0, "CAT-PD genomes (GP2 release 12)", "n=4793", fc=WG, ec=WGE, tc="#4A2A66")
arrow(wx + ww / 2, 10.85, wx + ww / 2, 9.55)
ax.text(wx + ww / 2 + 0.12, 10.2, "−331 related individuals\n(kinship ≥0·0884)", ha="left", va="center", fontsize=9.6, color="#3D3A35")
box(wx, 8.25, ww, 1.3, "Unrelated participants", "n=4462\nLinkage-disequilibrium reference\npanel (COJO, regional LD)", fc=WG, ec=WGE, tc="#4A2A66", ss=9.6)
box(wx, 5.85, ww, 1.75, "Chromosome 12 validation", "Sequencing association:\nn=2904 (994 PD)\nTagged-variant search: n=2909\nArray–sequencing concordance:\nn=2800", fc=AN, ec=ANE, tc="#1D5A3C", ss=9.6)
ax.annotate("", xy=(wx + ww / 2, 7.6), xytext=(wx + ww / 2, 8.25), arrowprops=dict(arrowstyle="-", color="#BBBBBB", lw=1.2, ls="--"))
ax.text(wx + ww / 2 + 0.12, 7.92, "subsets with GWAS covariates", ha="left", va="center", fontsize=9, color="#777777", style="italic")
fig.savefig("figure.png", dpi=300); fig.savefig("figure.pdf")
Image.open("figure.png").convert("RGB").save("figure.tif", dpi=(300, 300), compression="tiff_lzw")
Image.open("figure.png").resize((1600, int(1600 * H / W))).save("/tmp/s1prev.png")
