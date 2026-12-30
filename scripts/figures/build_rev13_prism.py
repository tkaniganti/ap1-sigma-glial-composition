import argparse
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
from docx import Document

_ap = argparse.ArgumentParser(
    description="Rebuild Figures 2 and 3 in the rev13 style, and optionally insert them "
                "into the manuscript. The manuscript .docx is not distributed in this deposit.")
_ap.add_argument("--rev12", default=None,
                 help="rev12 manuscript .docx to update; omit to build the figures only")
_ap.add_argument("--rev13", default=None,
                 help="where to write the updated manuscript (default: --rev12 with rev13 in its name)")
_ap.add_argument("--out-dir", default=None,
                 help="where to write the figures; defaults to figures/ in this bundle")
_ap.add_argument("--xbg-csv", default=None,
                 help="per-region background rates CSV; defaults to the copy in this bundle")
_args, _ = _ap.parse_known_args()

_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
mid_dir = os.path.abspath(_args.out_dir) if _args.out_dir else os.path.join(_REPO, "figures")
rev12_path = os.path.abspath(_args.rev12) if _args.rev12 else None
if _args.rev13:
    rev13_path = os.path.abspath(_args.rev13)
elif rev12_path:
    rev13_path = rev12_path.replace("rev12", "rev13")
else:
    rev13_path = None
xbg_csv = (os.path.abspath(_args.xbg_csv) if _args.xbg_csv
           else os.path.join(_REPO, "data", "cis_regulatory", "xbg_per_region_rates.csv"))
os.makedirs(mid_dir, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
    "axes.edgecolor": "black",
    "axes.linewidth": 1.0,
    "axes.titleweight": "normal",
})

NAVY = "#1B365D"
SLATE_BLUE = "#3B6998"
TEAL = "#2A9D8F"
TERRA = "#C84B31"
AMBER = "#B45309"
GOLD = "#D97706"
GRAY = "#64748B"
LIGHT_GRAY = "#E5E7EB"
DARK = "#111827"
BG_TINT = "#F8FAFC"

def prism(ax, xbounds=None, ybounds=None, offset=6):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_visible(True)
        ax.spines[s].set_position(("outward", offset))
        ax.spines[s].set_linewidth(1.0)
        ax.spines[s].set_color("black")
    if xbounds is not None:
        ax.spines["bottom"].set_bounds(*xbounds)
    if ybounds is not None:
        ax.spines["left"].set_bounds(*ybounds)
    ax.tick_params(direction="out", color="black", width=1.0, length=4)
    ax.grid(False)

# =============================================================================
# 1. Prism-style Figure 2 (Panel A: exact Fig6 per-donor values, no AP1G2 box; Panel B: 6-class shift + GSE73721 note)
# =============================================================================
fig2 = plt.figure(figsize=(11.6, 4.7), dpi=300, facecolor="white")
axA = fig2.add_axes([0.075, 0.16, 0.235, 0.72])
axB = fig2.add_axes([0.505, 0.16, 0.455, 0.72])

# Panel A exact per-donor log2FC values
fig2a_data = {
    "vs AP1B1": [2.443490074768276, 2.441260013096345, 2.627031567133366],
    "vs AP1G1": [1.566346822553809, 1.418218641513760, 1.357672367957077],
    "vs AP1M1": [1.296648686439004, 1.300836438546178, 1.666708860828542],
}
refs = list(fig2a_data.keys())
cols_a = [NAVY, SLATE_BLUE, TEAL]
jitters = [-0.07, 0.07, 0.0]

for i, (lbl, col) in enumerate(zip(refs, cols_a)):
    vals = np.array(fig2a_data[lbl], dtype=float)
    med = float(np.median(vals))
    axA.bar(i, med, width=0.52, color=col, edgecolor="black", linewidth=0.85, zorder=2)
    xs = [i + j for j in jitters]
    axA.scatter(xs, vals, s=26, facecolors="white", edgecolors="black", linewidths=0.95, zorder=4)
    axA.text(i, vals.max() + 0.10, f"+{med:.2f}", ha="center", va="bottom", fontsize=9.0, color="black")

axA.set_xticks(range(3))
axA.set_xticklabels(refs, fontsize=8.8, color="black")
axA.set_xlim(-0.55, 2.55)
axA.set_ylim(0, 3.05)
axA.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
axA.tick_params(axis="y", labelsize=8.6)
axA.set_ylabel("Human OPC\u2192ODC AP1S2 log2FC", fontsize=9.2, color="black", labelpad=6)
axA.set_title("Reference-subunit bias", loc="left", fontsize=10.5, pad=10, color="black")
prism(axA, xbounds=(0, 2), ybounds=(0, 3.0), offset=6)

# Panel B
classes = [
    "Astrocyte\n(13 vs 48)",
    "Oligodendrocyte\n(13 vs 50)",
    "Microglia\n(8 vs 20)",
    "OPC\n(12 vs 33)",
    "PVALB interneuron\n(5 vs 5)",
    "SST interneuron\n(5 vs 21)",
]
gaps = [0.66, 0.56, 0.53, 0.36, 0.33, 0.26]
aucs = [
    "AUC 1.00, q = 2.5e-7",
    "AUC 1.00, q = 2.5e-7",
    "AUC 1.00, q = 1.5e-4",
    "AUC 1.00, q = 1.6e-6",
    "AUC 1.00, q = 1.6e-2",
    "AUC 0.99, q = 1.5e-4",
]
cols_b = ["#2A7B6F", "#255799", "#2A7B6F", "#2A7B6F", "#94A3B8", "#94A3B8"]
y_b = np.arange(len(classes))[::-1]

axB.barh(y_b, gaps, height=0.58, color=cols_b, edgecolor="black", linewidth=0.85, zorder=2)
for yi, g, a in zip(y_b, gaps, aucs):
    axB.text(g + 0.015, yi, f"+{g:.2f}  ({a})", va="center", ha="left", fontsize=8.3, color="black")

axB.set_yticks(y_b)
axB.set_yticklabels(classes, fontsize=8.3, color="black")
axB.set_xlim(0, 1.05)
axB.set_xticks([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
axB.tick_params(axis="x", labelsize=8.6)
axB.set_ylim(-1.65, 5.55)
axB.set_xlabel("Human minus rodent median AP1S2 share (master_shares.csv)", fontsize=9.2, color="black", labelpad=6)
axB.set_title("Multi-class human-vs.-rodent shift across brain cell types", loc="left", fontsize=10.5, pad=10, color="black")
prism(axB, xbounds=(0.0, 0.7), ybounds=(0, 5), offset=6)
axB.tick_params(axis="y", length=0)

gse_txt = (
    "Within-study bulk control (GSE73721)\n"
    "Uniform 0.1 FPKM floor; AP family p = 0.16\n"
    "Human (n = 10): AP1S1 37.4th < AP1S2 50.2nd\n"
    "Mouse (n = 4): AP1S1 57.7th > AP1S2 48.8th"
)
axB.text(0.99, 0.01, gse_txt, transform=axB.transAxes, ha="right", va="bottom",
         fontsize=7.6, color="#1F2937", linespacing=1.32)

fig2.text(0.012, 0.94, "A", fontsize=13.5, fontweight="bold", color="black", va="top", ha="left")
fig2.text(0.365, 0.94, "B", fontsize=13.5, fontweight="bold", color="black", va="top", ha="left")

fig2_out = os.path.join(mid_dir, "fig2_prism_rev13.png")
fig2.savefig(fig2_out, dpi=300, facecolor="white")
plt.close(fig2)
print("Saved:", fig2_out)

# =============================================================================
# 2. Prism-style Figure 3 (Panels A, B, C cleanly regenerated in vector matplotlib)
# =============================================================================
xbg = pd.read_csv(xbg_csv)
fig3 = plt.figure(figsize=(8.6, 4.65), dpi=300, facecolor="white")
gs = fig3.add_gridspec(2, 2, height_ratios=[1.25, 0.95], width_ratios=[1.02, 1.24],
                       hspace=0.48, wspace=0.28, left=0.075, right=0.985, top=0.90, bottom=0.03)

# Panel A (Prism drop-in)
ax3A = fig3.add_subplot(gs[0, 0])
loci = ["Element 1\n(+17.6 kb)", "ODC_445421\n(+31.2 kb)", "Element 2\n(+168.3 kb)"]
h_odc = [5.24, 1.24, 1.96]
m_odc = [4.42, 1.06, 0.77]
x = np.arange(3)
w = 0.34
ax3A.bar(x - w / 2, h_odc, w, color=NAVY, edgecolor="black", lw=0.8, label="Human (hg38)", zorder=3)
ax3A.bar(x + w / 2, m_odc, w, color=TERRA, edgecolor="black", lw=0.8, label="Mouse (mm10)", zorder=3)
LBL = dict(bbox=dict(facecolor="white", edgecolor="none", pad=0.6), zorder=6)
for xi, hv, mv, sp in zip(x, h_odc, m_odc, ["spec 4.79\nvs 3.58", "flat\n39.5% repeat", "spec 2.07\nvs 0.67"]):
    ax3A.text(xi - w / 2, hv + 0.14, f"{hv:.2f}", ha="center", fontsize=7.6, color=NAVY, **LBL)
    ax3A.text(xi + w / 2, mv + 0.14, f"{mv:.2f}", ha="center", fontsize=7.6, color=TERRA, **LBL)
    ax3A.text(xi, max(hv, mv) + 0.76, sp, ha="center", va="bottom", fontsize=7.0,
              color=GOLD if xi == 2 else DARK, zorder=6)
ax3A.axhline(1.0, color=GRAY, linestyle=":", lw=0.9, zorder=2)
ax3A.set_xticks(x)
ax3A.set_xticklabels(loci, fontsize=7.6, color="black")
ax3A.set_xlim(-0.62, 2.62)
ax3A.set_ylim(0, 7.05)
ax3A.set_yticks(np.arange(0, 7.1, 1))
ax3A.tick_params(axis="y", labelsize=7.6)
ax3A.set_ylabel("STEAM-v1 predicted ODC activity", fontsize=8.0, color="black")
ax3A.set_title("Cross-species predicted ODC activity", loc="left", fontsize=9.0, pad=8, color="black")
ax3A.legend(frameon=False, fontsize=7.4, loc="upper right")
prism(ax3A, xbounds=(0, 2), ybounds=(0, 7.0), offset=6)
ax3A.text(-0.18, 1.11, "A", transform=ax3A.transAxes, fontsize=11.5, fontweight="bold", color="black", va="bottom", ha="left")

# Panel B (Matched X-linked MotEvo nulls, offset Prism axes for consistency)
gs_b = gs[0, 1].subgridspec(2, 1, hspace=0.45)
prom = xbg[xbg["role"] == "promoter"]["pr_rl_per_kb_35"].values
dist = xbg[xbg["role"] == "distal_1kb"]["pr_rl_per_kb_35"].values
bins = np.linspace(0, 5.2, 14)

ax_p = fig3.add_subplot(gs_b[0, 0])
ax_p.hist(prom, bins=bins, density=True, color=LIGHT_GRAY, edgecolor="#475569", lw=0.55)
yp = ax_p.get_ylim()[1]
ax_p.set_ylim(0, yp * 1.32)
ax_p.axvline(0.00, color=NAVY, linestyle="--", lw=1.35, zorder=5)
ax_p.text(0.10, ax_p.get_ylim()[1] * 0.90, "AP1S2 promoter: 0.00/kb (p=1.00; X med 1.00)",
          fontsize=6.6, color=NAVY, fontweight="bold", va="top")
ax_p.text(0.99, 0.88, "X promoters (n=244)", transform=ax_p.transAxes,
          ha="right", va="top", fontsize=6.6, color=GRAY, fontweight="bold")
ax_p.set_xlim(-0.15, 5.2)
ax_p.set_xticklabels([])
ax_p.set_ylabel("Dens.", fontsize=7.4, color="black")
ax_p.set_title("Matched X-linked MotEvo nulls (post \u2265 0.35)", loc="left", fontsize=9.0, pad=6, color="black")
prism(ax_p, xbounds=(0, 5), offset=5)
ax_p.tick_params(axis="y", labelsize=7.2)
ax_p.text(-0.14, 1.25, "B", transform=ax_p.transAxes, fontsize=11.5, fontweight="bold", color="black", va="bottom", ha="left")

ax_d = fig3.add_subplot(gs_b[1, 0])
ax_d.hist(dist, bins=bins, density=True, color="#CBD5E1", edgecolor="#475569", lw=0.55)
yd = ax_d.get_ylim()[1]
ax_d.set_ylim(0, yd * 1.50)
yd2 = ax_d.get_ylim()[1]
ax_d.axvline(0.999, color=GOLD, linestyle="--", lw=1.3, zorder=5)
ax_d.text(0.93, yd2 * 0.95, "Elem. 2\nSREBF2\np=0.355", fontsize=6.2, color=GOLD, fontweight="bold", ha="right", va="top")
ax_d.axvline(1.876, color=SLATE_BLUE, linestyle="--", lw=1.3, zorder=5)
ax_d.text(1.81, yd2 * 0.95, "Elem. 1\np=0.355", fontsize=6.2, color=SLATE_BLUE, fontweight="bold", ha="right", va="top")
ax_d.axvline(2.146, color=TERRA, linestyle="--", lw=1.3, zorder=5)
ax_d.text(2.22, yd2 * 0.95, "ODC_445421\np=0.132 (1/466 bp)", fontsize=6.2, color=TERRA, fontweight="bold", ha="left", va="top")
ax_d.text(0.99, 0.88, "X distal 1-kb (n=76)", transform=ax_d.transAxes,
          ha="right", va="top", fontsize=6.6, color=GRAY, fontweight="bold")
ax_d.set_xlim(-0.15, 5.2)
ax_d.set_xlabel("Primate-present, rodent-divergent sites per kb", fontsize=7.8, color="black")
ax_d.set_ylabel("Dens.", fontsize=7.4, color="black")
prism(ax_d, xbounds=(0, 5), offset=5)
ax_d.tick_params(labelsize=7.2)

# Panel C (Corrected coordinates + hs/bits column cleanly inside box)
ax3C = fig3.add_subplot(gs[1, :])
ax3C.axis("off")
ax3C.set_xlim(0, 100)
ax3C.set_ylim(0, 10)
ax3C.text(-0.04, 1.10, "C", transform=ax3C.transAxes, fontsize=11.5, fontweight="bold", color="black", va="bottom", ha="left")
ax3C.text(0.5, 9.75, "Element 2 (+168.3 kb): focal primate-present SRE-1 divergence inside STEAM-v1 ODC peak bin",
          fontsize=8.6, color="black", va="top")

y_bar = 4.6
ax3C.plot([1.5, 46.5], [y_bar, y_bar], color="#94A3B8", lw=2.8, solid_capstyle="round", zorder=1)
ax3C.add_patch(FancyBboxPatch((7.5, y_bar - 1.25), 14.5, 2.5, boxstyle="round,pad=0.15",
                              fc="#DBEAFE", ec=NAVY, lw=1.1, zorder=2))
ax3C.text(14.75, y_bar, "DMR core\n(218 bp, 0% repeat)", ha="center", va="center",
          fontsize=6.5, color=NAVY, fontweight="bold", zorder=3)
ax3C.text(14.75, y_bar - 2.30, "BACH1 + NFE2L2 (NRF2)\npost = 0.875 (all 4 sp.)", ha="center", va="top", fontsize=6.3, color=NAVY)

ax3C.annotate("", xy=(32.0, y_bar + 1.85), xytext=(22.3, y_bar + 1.85),
              arrowprops=dict(arrowstyle="<->", color=GRAY, lw=0.9))
ax3C.text(27.15, y_bar + 2.22, "248 bp", ha="center", va="bottom", fontsize=6.3, color=GRAY)

ax3C.add_patch(FancyBboxPatch((32.2, y_bar - 1.25), 11.8, 2.5, boxstyle="round,pad=0.15",
                              fc="#FEF3C7", ec=GOLD, lw=1.2, zorder=2))
ax3C.text(38.1, y_bar, "STEAM-v1 ODC\npeak bin", ha="center", va="center",
          fontsize=6.5, color="#92400E", fontweight="bold", zorder=3)
ax3C.text(38.1, y_bar - 2.30, "SRE-1 motif\nchrX:16,024,750-759", ha="center", va="top", fontsize=6.4, color="#7C2D12", fontweight="bold")

ax3C.add_patch(FancyBboxPatch((48.2, 0.25), 51.2, 7.9, boxstyle="round,pad=0.20",
                              fc=BG_TINT, ec="#CBD5E1", lw=0.9))
ax3C.text(49.5, 7.40, "4-species SRE-1 alignment (mismatches vs. human shaded red)", fontsize=6.6, fontweight="bold", color=DARK)
seqs = [
    ("Human (hg38)",      "G T C A C C C C A C", "0.376", NAVY,       "2/2 hs (14.89 b)"),
    ("Macaque (rheMac3)", "G T C A C C C C A C", "0.376", SLATE_BLUE, "2/2 hs (14.89 b)"),
    ("Mouse (mm10)",      "C T T A C C T C A G", "0.000", TERRA,      "0/2 hs (1.99 b)"),
    ("Rat (rn6)",         "G A C A C C T C A C", "0.000", AMBER,      "1/2 hs (5.47 b)"),
]
for idx, (sp_lbl, seq_sp, post, col, note) in enumerate(seqs):
    yy = 5.75 - idx * 1.48
    ax3C.text(49.5, yy, sp_lbl, fontsize=6.2, color=col, fontweight="bold", va="center")
    bases = seq_sp.split()
    for bi, b in enumerate(bases):
        bx = 64.8 + bi * 1.44
        is_hu_match = (b == "GTCACCCCAC"[bi])
        fc = "#DCFCE7" if (idx < 2 and bi >= 1) else ("#FEE2E2" if (idx >= 2 and not is_hu_match) else "none")
        if fc != "none":
            ax3C.add_patch(mpatches.Rectangle((bx - 0.54, yy - 0.52), 1.10, 1.04, fc=fc, ec="none"))
        ax3C.text(bx, yy, b, fontsize=6.4, family="monospace", fontweight="bold",
                  color=DARK if is_hu_match else TERRA, ha="center", va="center")
    ax3C.text(79.8, yy, f"p={post}", fontsize=6.1, family="monospace", fontweight="bold", color=col, va="center")
    ax3C.text(87.2, yy, note, fontsize=6.1, color=col, fontweight="semibold", va="center")

fig3_out = os.path.join(mid_dir, "fig3_prism_rev13.png")
fig3.savefig(fig3_out, dpi=300, facecolor="white")
plt.close(fig3)
print("Saved:", fig3_out)

# =============================================================================
# 3. Update rev12 -> rev13 (swap Figure 2 & Figure 3 images + narrow P56 & P83)
# =============================================================================
if rev12_path is None:
    print("Figures written to", mid_dir)
    print("No --rev12 given, so the manuscript step was skipped. The manuscript .docx "
          "is not part of this deposit; pass --rev12 to run the insertion step.")
    raise SystemExit(0)

doc = Document(rev12_path)

def replace_in_para(p, old_s, new_s):
    assert old_s in p.text, f"Missing target:\n{old_s}\nIN:\n{p.text}"
    for r in p.runs:
        if old_s in r.text:
            r.text = r.text.replace(old_s, new_s, 1)
            return
    ref = p.runs[0]
    fn, fs = ref.font.name, ref.font.size
    txt = p.text.replace(old_s, new_s, 1)
    p.text = ""
    nr = p.add_run(txt)
    nr.font.name, nr.font.size = fn, fs

old_p56 = (
    "Across Element 2 (1,001 bp in hg38; 814 bp lifted and 1,001-bp centered windows in mm10, chrX:163,663,402-163,664,215), "
    "neither human nor mouse carries a canonical CACGTG E-box, and the best JASPAR MA0828.3 match falls below its "
    "composition-matched random median in both species (human -3.31 vs. -2.16 bits; mouse -5.80 vs. -3.74 / -3.16 bits), "
    "excluding compensatory E-box gain in mouse (Athanikar & Osborne, 1998)."
)
new_p56 = (
    "Across Element 2 (1,001 bp in hg38; 814 bp lifted and 1,001-bp centered windows in mm10, chrX:163,663,402-163,664,215), "
    "neither human nor mouse carries a canonical CACGTG E-box, and in human the best JASPAR MA0828.3 match falls below its "
    "composition-matched random median (-3.31 vs. -2.16 bits), consistent with sterol-responsive regulation acting through "
    "direct-repeat SREs instead of palindromic E-boxes (Athanikar & Osborne, 1998)."
)
replace_in_para(doc.paragraphs[56], old_p56, new_p56)

old_p83 = (
    "Across the full 1,001-bp human Element 2 window and the orthologous mouse mm10 interval (814 bp lifted at "
    "chrX:163,663,402-163,664,215 and 1,001-bp centered window) there is no canonical CACGTG E-box, and the "
    "best-scoring SREBF2 E-box match (JASPAR CORE MA0828.3) falls below its composition-matched random median in "
    "both species (human -3.31 vs. -2.16 bits; mouse -5.80 vs. -3.74 bits in 814 bp and -3.16 bits in 1,001 bp), "
    "consistent with sterol-responsive regulation acting through direct-repeat SREs instead of palindromic E-boxes "
    "(Athanikar & Osborne, 1998)."
)
new_p83 = (
    "Across the full 1,001-bp human Element 2 window and the orthologous mouse mm10 interval (814 bp lifted at "
    "chrX:163,663,402-163,664,215 and 1,001-bp centered window) there is no canonical CACGTG E-box. In human the "
    "best-scoring SREBF2 E-box match (JASPAR CORE MA0828.3) also falls below its composition-matched random median "
    "(-3.31 vs. -2.16 bits), consistent with sterol-responsive regulation acting through direct-repeat SREs instead "
    "of palindromic E-boxes (Athanikar & Osborne, 1998)."
)
replace_in_para(doc.paragraphs[83], old_p83, new_p83)

# Swap Figure 2 (inline_shapes[1]) and Figure 3 A-C (inline_shapes[2])
for idx, img_p in [(1, fig2_out), (2, fig3_out)]:
    sh = doc.inline_shapes[idx]
    rid = sh._inline.graphic.graphicData.pic.blipFill.blip.embed
    part = doc.part.related_parts[rid]
    with open(img_p, "rb") as f:
        part._blob = f.read()

doc.save(rev13_path)
print("Saved:", rev13_path)

doc2 = Document(rev13_path)
ft = "\n".join(p.text for p in doc2.paragraphs)
for tok in ["-5.80", "-3.74", "-3.16", "rat C3->A", "pan-glial", "Pan-glial", "\u2014", "rather than", "BP001163", "16,024,748", "GSE52564", "0.753", "6.69", "12.38", "14.43", "-1.44", "Figure 4"]:
    print(f"Audit forbidden {repr(tok)}: {ft.count(tok)}")
print("Paragraphs:", len(doc2.paragraphs), "Inline shapes:", len(doc2.inline_shapes))
