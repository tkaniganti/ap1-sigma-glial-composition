#!/usr/bin/env python3
"""Build Nature-style Figures 1, 2, and 3 (modeled on Nature s41586-026-11356-z)
from verified source data in ap1_sigma_glial_composition_v1.1.2.
"""
import argparse
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, PathPatch, Rectangle
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
from matplotlib.font_manager import FontProperties

_HERE = os.path.dirname(os.path.abspath(__file__))
_DEFAULT_ROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))

_ap = argparse.ArgumentParser(
    description="Generate 600-DPI Nature / Communications Biology style Figures 1, 2, and 3."
)
_ap.add_argument("--repo-root", default=_DEFAULT_ROOT,
                 help="Path to the repository root (default: two levels above this script)")
_ap.add_argument("--out-dir", default=None,
                 help="Output directory for PNG and PDF figures (default: <repo-root>/figures)")
_ap.add_argument("--dpi", type=int, default=600,
                 help="Raster output resolution in DPI (default: 600 for Communications Biology)")
_args = _ap.parse_args()

STAGE = os.path.abspath(_args.repo_root)
OUT = os.path.abspath(_args.out_dir) if _args.out_dir else os.path.join(STAGE, "figures")
DPI = _args.dpi
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Helvetica", "Arial", "DejaVu Sans"],
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.75,
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "text.color": "#1A1A1A",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Nature s41586-026-11356-z muted palette
CORAL = "#DF5A4F"
CORAL_LIGHT = "#F4B4AE"
CORAL_FILL = "#F8CCC8"
BLUE = "#4E84B4"
BLUE_LIGHT = "#A6C8E2"
BLUE_FILL = "#CCE0F0"
GREEN = "#2E8B57"
GREEN_LIGHT = "#9BD0B0"
GREEN_FILL = "#C9E8D5"
AMBER = "#E08E36"
AMBER_FILL = "#F8DFC0"
SLATE = "#6B7280"
GREY_LIGHT = "#D1D5DB"
DARK = "#1F2937"

# Classic WebLogo / Nature DNA base colors
BASE_COL = {
    "A": "#1A9641",
    "C": "#2B6CB0",
    "G": "#E69F00",
    "T": "#D73027",
}


def style_nature_ax(ax, grid_y=False):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.75)
    ax.spines["bottom"].set_linewidth(0.75)
    ax.spines["left"].set_color("#222222")
    ax.spines["bottom"].set_color("#222222")
    ax.tick_params(direction="out", width=0.75, length=3.2, labelsize=7.5)
    if grid_y:
        ax.yaxis.grid(True, linestyle=":", linewidth=0.5, color="#E2E8F0", zorder=0)
        ax.set_axisbelow(True)
    else:
        ax.grid(False)


def add_panel_label(fig, x, y, letter):
    fig.text(x, y, letter, fontsize=11.5, fontweight="bold", ha="left", va="top", color="#111111")


def draw_boxplot_strip(ax, groups, positions, fill_cols, edge_cols, seed=42, box_w=0.44):
    """Nature panel-c style translucent pastel boxplot with overlaid donor dots."""
    rng = np.random.default_rng(seed)
    for vals, pos, fc, ec in zip(groups, positions, fill_cols, edge_cols):
        v = np.asarray(vals, dtype=float)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        iqr = q3 - q1
        lo = v[v >= q1 - 1.5 * iqr].min()
        hi = v[v <= q3 + 1.5 * iqr].max()
        # Whiskers
        ax.plot([pos, pos], [lo, q1], color=ec, linewidth=0.85, zorder=2)
        ax.plot([pos, pos], [q3, hi], color=ec, linewidth=0.85, zorder=2)
        ax.plot([pos - box_w * 0.28, pos + box_w * 0.28], [lo, lo], color=ec, linewidth=0.85, zorder=2)
        ax.plot([pos - box_w * 0.28, pos + box_w * 0.28], [hi, hi], color=ec, linewidth=0.85, zorder=2)
        # Box
        rect = Rectangle((pos - box_w / 2, q1), box_w, max(q3 - q1, 1e-4),
                         facecolor=fc, edgecolor=ec, linewidth=0.9, alpha=0.72, zorder=3)
        ax.add_patch(rect)
        # Median line
        ax.plot([pos - box_w / 2, pos + box_w / 2], [med, med], color=ec, linewidth=1.6, zorder=4)
        # Jittered donor dots
        jit = rng.uniform(-box_w * 0.26, box_w * 0.26, size=len(v))
        ax.scatter(pos + jit, v, s=14, facecolor=ec, edgecolor="white", linewidth=0.35, alpha=0.82, zorder=5)


def draw_sequence_logo(ax, pfm_fwd):
    """Render a vector-exact information-content sequence logo from a 4xW forward PFM."""
    bases = ["A", "C", "G", "T"]
    counts = np.array([[float(pfm_fwd[b][i]) for i in range(len(pfm_fwd["A"]))] for b in bases])
    probs = counts / counts.sum(axis=0, keepdims=True)
    # Shannon information content in bits (max 2.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        ent = -np.nansum(np.where(probs > 0, probs * np.log2(probs), 0.0), axis=0)
    ic = 2.0 - ent
    heights = probs * ic[None, :]

    fp = FontProperties(family="Liberation Sans", weight="bold")
    W = counts.shape[1]
    for col in range(W):
        order = np.argsort(heights[:, col])
        y_curr = 0.0
        for bi in order:
            h = heights[bi, col]
            if h < 0.015:
                continue
            letter = bases[bi]
            tp = TextPath((0, 0), letter, size=1.0, prop=fp)
            bb = tp.get_extents()
            # Normalize glyph to [0, 0.86] x [0, h]
            sx = 0.84 / max(bb.width, 1e-6)
            sy = h / max(bb.height, 1e-6)
            tr = (Affine2D()
                  .translate(-bb.x0, -bb.y0)
                  .scale(sx, sy)
                  .translate(col + 0.5 + 0.08, y_curr))
            patch = PathPatch(tr.transform_path(tp), facecolor=BASE_COL[letter],
                              edgecolor="none", zorder=4)
            ax.add_patch(patch)
            y_curr += h


# =============================================================================
# FIGURE 1 — Nature style (a, b, c)
# =============================================================================
ms = pd.read_csv(os.path.join(STAGE, "data/composition/report_tables/master_shares.csv"))
odc = ms[ms["class"].str.lower() == "oligodendrocyte"]

sp_order = ["human", "macaque", "zebrafish", "mouse", "rat"]
sp_labels = ["Human\n(n = 13)", "Macaque\n(n = 3)", "Zebrafish\n(n = 4)", "Mouse\n(n = 14)", "Rat\n(n = 36)"]
f1a_groups = [odc[odc["species"] == s]["share_AP1S2"].values for s in sp_order]
assert [len(g) for g in f1a_groups] == [13, 3, 4, 14, 36]

xl_f2 = pd.read_excel(os.path.join(STAGE, "source_data/figure_source_data_and_statistics.xlsx"),
                      sheet_name="Fig2", skiprows=2)
primate_diff = xl_f2[xl_f2["species"].isin(["human", "macaque"])]["difference"].dropna().astype(float).values
mouse_diff = xl_f2[xl_f2["species"] == "mouse"]["difference"].dropna().astype(float).values
rat_diff = xl_f2[xl_f2["species"] == "rat"]["difference"].dropna().astype(float).values
assert len(primate_diff) == 12 and len(mouse_diff) == 12 and len(rat_diff) == 19

sea = pd.read_csv(os.path.join(STAGE, "data/expression/seaad_odc_per_donor_results.csv"))
sea = sea[~sea["young_allen"].astype(bool)].copy()
sea_norm_all = sea[sea["disease"].str.lower() == "normal"]["sigma1b_share"].values
sea_norm_80 = sea[(sea["disease"].str.lower() == "normal") & (sea["aged80plus"].astype(bool))]["sigma1b_share"].values
sea_dem = sea[sea["disease"].str.lower() != "normal"]["sigma1b_share"].values
assert (len(sea_norm_80), len(sea_norm_all), len(sea_dem)) == (39, 42, 40)

fig1 = plt.figure(figsize=(10.8, 3.85), dpi=DPI, facecolor="white")
ax1a = fig1.add_axes([0.065, 0.17, 0.31, 0.70])
ax1b = fig1.add_axes([0.445, 0.17, 0.22, 0.70])
ax1c = fig1.add_axes([0.735, 0.17, 0.24, 0.70])

# Panel a
draw_boxplot_strip(
    ax1a, f1a_groups, np.arange(5),
    [BLUE_FILL, BLUE_FILL, GREEN_FILL, CORAL_FILL, CORAL_FILL],
    [BLUE, BLUE, GREEN, CORAL, CORAL],
    seed=11, box_w=0.48
)
ax1a.plot([2.5, 2.5], [0.0, 1.02], color="#9CA3AF", linestyle="--", linewidth=0.8, zorder=1)
for i, (g, col) in enumerate(zip(f1a_groups, [BLUE, BLUE, GREEN, CORAL, CORAL])):
    med = float(np.median(g))
    y_lbl = max(g) + 0.032 if i != 2 else min(g) - 0.065
    ax1a.text(i, y_lbl, f"{med:.2f}", ha="center", va="bottom" if i != 2 else "top",
              fontsize=7.6, fontweight="bold", color=col)
# Significance bracket Human vs Mouse — clean clearance above 0.84 and divider line
ax1a.plot([0, 0, 3, 3], [1.08, 1.11, 1.11, 1.08], color="#222222", linewidth=0.75)
ax1a.text(1.5, 1.13, "KW H = 51.75, P = 1.55e-10\nHuman vs. mouse q = 5.63e-5",
          ha="center", va="bottom", fontsize=6.8, color="#222222")
ax1a.text(1.0, 0.04, "Ancestral high\n(primate + fish)", ha="center", va="bottom",
          fontsize=6.9, style="italic", color=BLUE)
ax1a.text(3.5, 0.04, "Derived\nrodent loss", ha="center", va="bottom",
          fontsize=6.9, style="italic", color=CORAL)
ax1a.set_xticks(range(5))
ax1a.set_xticklabels(sp_labels, fontsize=7.2)
ax1a.set_xlim(-0.55, 4.55)
ax1a.set_ylim(0.0, 1.32)
ax1a.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax1a.set_ylabel("AP1S2 / (AP1S1 + AP1S2) share", fontsize=8.0)
ax1a.set_title("Five-species mature ODCs", loc="left", fontsize=8.8, fontweight="bold", pad=8)
style_nature_ax(ax1a)
add_panel_label(fig1, 0.012, 0.96, "a")

# Panel b
draw_boxplot_strip(
    ax1b, [primate_diff, mouse_diff, rat_diff], np.arange(3),
    [BLUE_FILL, CORAL_FILL, AMBER_FILL],
    [BLUE, CORAL, AMBER],
    seed=22, box_w=0.46
)
ax1b.axhline(0.0, color="#555555", linestyle="--", linewidth=0.85, zorder=1)
for i, (g, col, above) in enumerate(zip([primate_diff, mouse_diff, rat_diff],
                                        [BLUE, CORAL, AMBER], [True, False, True])):
    med = float(np.median(g))
    y_lbl = max(g) + 0.025 if above else min(g) - 0.03
    ax1b.text(i, y_lbl, f"{med:+.2f}", ha="center", va="bottom" if above else "top",
              fontsize=7.6, fontweight="bold", color=col)
ax1b.text(1.95, 0.37, "Mouse M1 sign reversal\nP = 4.88e-4", ha="right", va="top",
          fontsize=6.8, color="#222222",
          bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.6))
ax1b.set_xticks(range(3))
ax1b.set_xticklabels(["Primate\n(12/12 +)", "Mouse M1\n(12/12 -)", "Rat amyg.\n(13/19 +)"], fontsize=7.2)
ax1b.set_xlim(-0.55, 2.55)
ax1b.set_ylim(-0.30, 0.42)
ax1b.set_ylabel("Within-donor \u0394 share (ODC - OPC)", fontsize=8.0)
ax1b.set_title("Paired OPC to ODC shift", loc="left", fontsize=8.8, fontweight="bold", pad=8)
style_nature_ax(ax1b)
add_panel_label(fig1, 0.392, 0.96, "b")

# Panel c
draw_boxplot_strip(
    ax1c, [sea_norm_80, sea_norm_all, sea_dem], np.arange(3),
    [BLUE_FILL, BLUE_FILL, AMBER_FILL],
    [BLUE, "#3A6B94", AMBER],
    seed=33, box_w=0.46
)
for i, (g, col) in enumerate(zip([sea_norm_80, sea_norm_all, sea_dem], [BLUE, "#3A6B94", AMBER])):
    med = float(np.median(g))
    ax1c.text(i, max(g) + 0.022, f"{med:.3f}", ha="center", va="bottom",
              fontsize=7.5, fontweight="bold", color=col)
ax1c.plot([1, 1, 2, 2], [1.03, 1.055, 1.055, 1.03], color="#222222", linewidth=0.75)
ax1c.text(1.5, 1.068, "U = 776, P = 0.556 (depth P = 0.620)", ha="center", va="bottom",
          fontsize=6.7, color="#222222")
ax1c.axhline(0.337, color=CORAL, linestyle="--", linewidth=0.9, zorder=1)
ax1c.text(2.45, 0.358, "Mouse M1 nuclear (0.337)", ha="right", va="bottom",
          fontsize=6.8, fontweight="bold", color=CORAL)
ax1c.set_xticks(range(3))
ax1c.set_xticklabels(["Norm. 80+\n(n = 39)", "Normal\n(n = 42)", "Dementia\n(n = 40)"], fontsize=7.2)
ax1c.set_xlim(-0.55, 2.55)
ax1c.set_ylim(0.26, 1.16)
ax1c.set_yticks([0.3, 0.5, 0.7, 0.9, 1.0])
ax1c.set_ylabel("Nuclear 10x v3 AP1S2 share", fontsize=8.0)
ax1c.set_title("SEA-AD aged stability", loc="left", fontsize=8.8, fontweight="bold", pad=8)
style_nature_ax(ax1c)
add_panel_label(fig1, 0.682, 0.96, "c")

fig1.savefig(os.path.join(OUT, "Figure1_nature_style.png"), dpi=DPI, facecolor="white")
fig1.savefig(os.path.join(OUT, "Figure1_nature_style.pdf"), facecolor="white")
plt.close(fig1)

# =============================================================================
# FIGURE 2 — Nature style (a, b)
# =============================================================================
fig2 = plt.figure(figsize=(10.6, 4.1), dpi=DPI, facecolor="white")
ax2a = fig2.add_axes([0.075, 0.16, 0.25, 0.72])
ax2b = fig2.add_axes([0.495, 0.16, 0.47, 0.72])

fig2a_data = {
    "vs. AP1B1": [2.443490074768276, 2.441260013096345, 2.627031567133366],
    "vs. AP1G1": [1.566346822553809, 1.418218641513760, 1.357672367957077],
    "vs. AP1M1": [1.296648686439004, 1.300836438546178, 1.666708860828542],
}
refs = list(fig2a_data.keys())
cols_2a = [BLUE, GREEN, "#5FA89A"]
jitters = [-0.08, 0.08, 0.0]

for i, (lbl, col) in enumerate(zip(refs, cols_2a)):
    vals = np.array(fig2a_data[lbl], dtype=float)
    med = float(np.median(vals))
    ax2a.bar(i, med, width=0.52, color=col, alpha=0.88, edgecolor="none", zorder=2)
    # Range whisker (Nature panel i-k style)
    ax2a.plot([i, i], [vals.min(), vals.max()], color="#222222", linewidth=0.9, zorder=3)
    xs = [i + j for j in jitters]
    ax2a.scatter(xs, vals, s=22, facecolor="white", edgecolor="#222222", linewidths=0.85, zorder=4)
    ax2a.text(i, vals.max() + 0.10, f"+{med:.2f}", ha="center", va="bottom",
              fontsize=7.8, fontweight="bold", color="#222222")

ax2a.set_xticks(range(3))
ax2a.set_xticklabels(refs, fontsize=7.6)
ax2a.set_xlim(-0.55, 2.55)
ax2a.set_ylim(0, 3.05)
ax2a.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
ax2a.set_ylabel("Human OPC to ODC AP1S2 log\u2082FC", fontsize=8.0)
ax2a.set_title("Reference-subunit bias", loc="left", fontsize=8.8, fontweight="bold", pad=8)
style_nature_ax(ax2a)
add_panel_label(fig2, 0.014, 0.96, "a")

classes = [
    "Astrocyte (13 vs. 48)",
    "Oligodendrocyte (13 vs. 50)",
    "Microglia (8 vs. 20)",
    "OPC (12 vs. 33)",
    "PVALB interneuron (5 vs. 5)",
    "SST interneuron (5 vs. 21)",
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
cols_2b = [GREEN, BLUE, GREEN, GREEN, "#9AA5B1", "#9AA5B1"]
y_b = np.arange(len(classes))[::-1]

ax2b.barh(y_b, gaps, height=0.56, color=cols_2b, alpha=0.88, edgecolor="none", zorder=2)
for yi, g, a in zip(y_b, gaps, aucs):
    ax2b.text(g + 0.014, yi, f"+{g:.2f}  ({a})", va="center", ha="left", fontsize=7.3, color="#1A1A1A")

ax2b.set_yticks(y_b)
ax2b.set_yticklabels(classes, fontsize=7.5)
ax2b.set_xlim(0, 1.05)
ax2b.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
ax2b.set_xlabel("Human minus rodent median AP1S2 share (master_shares.csv)", fontsize=8.0)
ax2b.set_title("Multi-class human-vs.-rodent shift across brain cell types",
               loc="left", fontsize=8.8, fontweight="bold", pad=8)
style_nature_ax(ax2b)

# Minimal Nature-style control note
ax2b.text(
    0.99, 0.04,
    "Within-study bulk control (GSE73721)\n"
    "Uniform 0.1 FPKM floor; AP family P = 0.16\n"
    "Human (n = 10): AP1S1 37.4th < AP1S2 50.2nd\n"
    "Mouse (n = 4): AP1S1 57.7th > AP1S2 48.8th",
    transform=ax2b.transAxes, ha="right", va="bottom", fontsize=6.7,
    color="#374151", linespacing=1.35,
    bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.6)
)
add_panel_label(fig2, 0.365, 0.96, "b")

fig2.savefig(os.path.join(OUT, "Figure2_nature_style.png"), dpi=DPI, facecolor="white")
fig2.savefig(os.path.join(OUT, "Figure2_nature_style.pdf"), facecolor="white")
plt.close(fig2)

# =============================================================================
# FIGURE 3 — Unified 4-panel Nature style (a, b, c, d) with true MA0596.1 logo
# =============================================================================
fig3 = plt.figure(figsize=(11.2, 9.8), dpi=DPI, facecolor="white")

# Row 1: Panel a (STEAM-v1) & Panel b (MotEvo nulls)
ax3a = fig3.add_axes([0.068, 0.725, 0.37, 0.215])
ax3b1 = fig3.add_axes([0.555, 0.845, 0.415, 0.095])
ax3b2 = fig3.add_axes([0.555, 0.725, 0.415, 0.095])

# Row 2: Panel c (Element 2 schematic + 4-species alignment)
ax3c = fig3.add_axes([0.04, 0.495, 0.93, 0.165])

# Row 3: Panel d (Nature i/j/k signature: PWM logo + brackets + aligned sequences on left; score bar chart on right)
ax3d_logo = fig3.add_axes([0.165, 0.285, 0.33, 0.145])
ax3d_seq  = fig3.add_axes([0.04,  0.075, 0.47, 0.205])
ax3d_bar  = fig3.add_axes([0.585, 0.115, 0.385, 0.305])

# --- Panel a: STEAM-v1 ---
elems = ["Element 1\n(+17.6 kb)", "ODC_445421\n(+31.2 kb)", "Element 2\n(+168.3 kb)"]
hum_v = [5.24, 1.24, 1.96]
mou_v = [4.42, 1.06, 0.77]
x_e = np.arange(3)
w = 0.33
ax3a.bar(x_e - w/2, hum_v, width=w, color=BLUE, alpha=0.90, label="Human (hg38)", zorder=3)
ax3a.bar(x_e + w/2, mou_v, width=w, color=CORAL, alpha=0.90, label="Mouse (mm10)", zorder=3)
ax3a.axhline(1.0, color="#888888", linestyle="--", linewidth=0.75, zorder=1)
for xi, hv, mv in zip(x_e, hum_v, mou_v):
    ax3a.text(xi - w/2, hv + 0.12, f"{hv:.2f}", ha="center", va="bottom", fontsize=7.4, color=BLUE, fontweight="bold")
    ax3a.text(xi + w/2, mv + 0.12, f"{mv:.2f}", ha="center", va="bottom", fontsize=7.4, color=CORAL, fontweight="bold",
              bbox=dict(facecolor="white", edgecolor="none", pad=0.4))
ax3a.text(0, 6.05, "spec 4.79\nvs. 3.58", ha="center", va="bottom", fontsize=6.9, color="#374151")
ax3a.text(1, 2.05, "spec 1.60 vs. 1.14\n39.5% repeat", ha="center", va="bottom", fontsize=6.9, color="#374151")
ax3a.text(2, 2.75, "spec 2.07\nvs. 0.67", ha="center", va="bottom", fontsize=7.0, color=AMBER, fontweight="bold")
ax3a.set_xticks(x_e)
ax3a.set_xticklabels(elems, fontsize=7.6)
ax3a.set_ylim(0, 7.2)
ax3a.set_ylabel("STEAM-v1 predicted ODC activity", fontsize=7.8)
ax3a.set_title("Cross-species predicted ODC activity", loc="left", fontsize=8.8, fontweight="bold", pad=8)
ax3a.legend(frameon=False, fontsize=7.3, loc="upper right")
style_nature_ax(ax3a)
add_panel_label(fig3, 0.012, 0.975, "a")

# --- Panel b: MotEvo turnover nulls ---
xbg = pd.read_csv(os.path.join(STAGE, "data/cis_regulatory/xbg_per_region_rates.csv"))
# Check column names dynamically
prom = xbg[xbg["role"].astype(str).str.lower().str.contains("prom")]["pr_rl_per_kb_35"].values
dist = xbg[xbg["role"].astype(str).str.lower().str.contains("dist")]["pr_rl_per_kb_35"].values
assert len(prom) == 244 and len(dist) == 76, f"Got {len(prom)}, {len(dist)}"

bins_p = np.linspace(0, 5.2, 15)
ax3b1.hist(prom, bins=bins_p, density=True, color=BLUE_FILL, edgecolor=BLUE, linewidth=0.6, alpha=0.85, zorder=2)
ax3b1.plot([0.0, 0.0], [0.0, 0.72], color=BLUE, linestyle="--", linewidth=1.2, zorder=3)
ax3b1.set_ylim(0, 0.96)
ax3b1.set_yticks([0.0, 0.3, 0.6])
ax3b1.text(0.14, 0.88, "AP1S2 promoter: 0.00/kb (P = 1.00; X med 1.00)",
           ha="left", va="top", fontsize=6.9, fontweight="bold", color=BLUE)
ax3b1.text(0.99, 0.88, "X promoters (n = 244)", transform=ax3b1.transAxes,
           ha="right", va="top", fontsize=6.9, color=SLATE)
ax3b1.set_xlim(-0.15, 5.3)
ax3b1.set_xticklabels([])
ax3b1.set_ylabel("Density", fontsize=7.4)
ax3b1.set_title("Matched X-linked MotEvo turnover nulls (post \u2265 0.35)",
                loc="left", fontsize=8.8, fontweight="bold", pad=8)
style_nature_ax(ax3b1)

bins_d = np.linspace(0, 5.2, 15)
ax3b2.hist(dist, bins=bins_d, density=True, color=BLUE_FILL, edgecolor=BLUE, linewidth=0.6, alpha=0.85, zorder=2)
ax3b2.plot([1.0, 1.0], [0.0, 1.12], color=AMBER, linestyle="--", linewidth=1.2, zorder=3)
ax3b2.plot([1.88, 1.88], [0.0, 1.12], color=BLUE, linestyle="--", linewidth=1.2, zorder=3)
ax3b2.plot([2.15, 2.15], [0.0, 1.12], color=CORAL, linestyle="--", linewidth=1.2, zorder=3)
ax3b2.set_ylim(0, 1.62)
ax3b2.set_yticks([0.0, 0.5, 1.0])
# All three labels sit cleanly in open white space above the tallest bar (height 1.04)
import json as _json
_xbg_sum = _json.loads(open(os.path.join(STAGE, "data/cis_regulatory/xbg_empirical_summary.json"), encoding="utf-8").read())
_p_el2 = _xbg_sum["placements"]["distal_1kb"]["AP1S2_element2"]["thr_35"]["empirical_p_ge"]
_p_el1 = _xbg_sum["placements"]["distal_1kb"]["AP1S2_element1"]["thr_35"]["empirical_p_ge"]
_p_odc = _xbg_sum["placements"]["distal_1kb"]["AP1S2_ODC_445421"]["thr_35"]["empirical_p_ge"]
ax3b2.text(0.95, 1.56, f"Elem. 2 SREBF2\nP = {_p_el2:.3f}", ha="center", va="top", fontsize=6.5, color=AMBER, fontweight="bold")
ax3b2.text(1.78, 1.56, f"Elem. 1\nP = {_p_el1:.3f}", ha="right", va="top", fontsize=6.5, color=BLUE, fontweight="bold")
ax3b2.text(2.22, 1.56, f"ODC_445421\nP = {_p_odc:.3f}", ha="left", va="top", fontsize=6.5, color=CORAL, fontweight="bold")
ax3b2.text(0.99, 0.92, "X distal 1-kb (n = 76)", transform=ax3b2.transAxes,
           ha="right", va="top", fontsize=6.9, color=SLATE)
ax3b2.set_xlim(-0.15, 5.3)
ax3b2.set_xlabel("Primate-present, rodent-divergent sites per kb", fontsize=7.8)
ax3b2.set_ylabel("Density", fontsize=7.4)
style_nature_ax(ax3b2)
add_panel_label(fig3, 0.498, 0.975, "b")

# --- Panel c: Element 2 genomic schematic + 4-species alignment (Nature panel-a box grammar) ---
ax3c.set_xlim(0, 100)
ax3c.set_ylim(0, 10)
ax3c.axis("off")
ax3c.text(0.0, 10.15, "Element 2 (+168.3 kb): focal primate-present SRE-1 divergence inside STEAM-v1 ODC peak bin",
          fontsize=8.8, fontweight="bold", ha="left", va="top", color="#111111")

# Genomic track line
ax3c.plot([2, 47], [5.2, 5.2], color="#94A3B8", linewidth=2.2, solid_capstyle="round", zorder=1)
# DMR core rounded box
dmr_box = FancyBboxPatch((6.5, 3.4), 14.5, 3.6, boxstyle="round,pad=0.25,rounding_size=0.45",
                         facecolor=BLUE_FILL, edgecolor=BLUE, linewidth=1.1, zorder=2)
ax3c.add_patch(dmr_box)
ax3c.text(13.75, 5.2, "DMR core\n(218 bp, 0% repeat)", ha="center", va="center",
          fontsize=7.3, fontweight="bold", color="#1E3A5F", zorder=3)
ax3c.text(13.75, 1.8, "BACH1 + NFE2L2 (NRF2)\npost = 0.875 (all 4 sp.)", ha="center", va="center",
          fontsize=6.8, color="#374151")

# 248 bp arrow
ax3c.annotate("", xy=(31.0, 7.2), xytext=(21.3, 7.2),
              arrowprops=dict(arrowstyle="<->", color="#4B5563", lw=0.9))
ax3c.text(26.15, 7.55, "248 bp", ha="center", va="bottom", fontsize=7.0, color="#4B5563")

# Human ODC ATAC peak box
atac_box = FancyBboxPatch((31.2, 3.4), 13.0, 3.6, boxstyle="round,pad=0.25,rounding_size=0.45",
                          facecolor=AMBER_FILL, edgecolor=AMBER, linewidth=1.1, zorder=2)
ax3c.add_patch(atac_box)
ax3c.text(37.7, 5.2, "STEAM-v1 ODC\npeak bin", ha="center", va="center",
          fontsize=7.3, fontweight="bold", color="#7C2D12", zorder=3)
ax3c.text(37.7, 1.8, "SRE-1 motif\nchrX:16,024,750-759", ha="center", va="center",
          fontsize=6.8, fontweight="bold", color="#9A3412")

# Right panel: 4-species SRE-1 alignment card
aln_bg = FancyBboxPatch((50.5, 0.6), 49.0, 7.7, boxstyle="round,pad=0.2,rounding_size=0.4",
                        facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.8, zorder=1)
ax3c.add_patch(aln_bg)
ax3c.text(52.2, 7.55, "4-species SRE-1 alignment (mismatches vs. human shaded coral)",
          fontsize=7.3, fontweight="bold", color="#1F2937", ha="left", va="center")

sp_rows = [
    ("Human (hg38)",       "GTCACCCCAC", "0.376", "2/2 hs (14.89 b)", BLUE),
    ("Macaque (rheMac3)",  "GTCACCCCAC", "0.376", "2/2 hs (14.89 b)", BLUE),
    ("Mouse (mm10)",       "CTTACCTCAG", "0.000", "0/2 hs (1.99 b)",  CORAL),
    ("Rat (rn6)",          "GACACCTCAC", "0.000", "1/2 hs (5.47 b)",  AMBER),
]
ref_seq = "GTCACCCCAC"
for ri, (sp_name, seq, post, sc, col) in enumerate(sp_rows):
    y_r = 5.95 - ri * 1.48
    ax3c.text(52.2, y_r, sp_name, fontsize=7.2, fontweight="bold", color=col, ha="left", va="center")
    for ci, ch in enumerate(seq):
        x_c = 66.8 + ci * 1.42
        is_mm = (ch != ref_seq[ci])
        if is_mm:
            ax3c.add_patch(Rectangle((x_c - 0.56, y_r - 0.52), 1.12, 1.04,
                                     facecolor=CORAL_FILL, edgecolor="none", zorder=2))
            tcol = "#B91C1C"
        elif ci in (1, 2, 3, 4, 6, 7, 8, 9) and ri < 2:
            ax3c.add_patch(Rectangle((x_c - 0.56, y_r - 0.52), 1.12, 1.04,
                                     facecolor=GREEN_FILL, edgecolor="none", alpha=0.65, zorder=2))
            tcol = "#111827"
        else:
            tcol = "#111827"
        ax3c.text(x_c, y_r, ch, fontsize=7.3, fontweight="bold", family="monospace",
                  color=tcol, ha="center", va="center", zorder=3)
    ax3c.text(81.6, y_r, f"post = {post}", fontsize=7.0, fontweight="bold", color=col, ha="left", va="center")
    ax3c.text(90.2, y_r, sc, fontsize=7.0, fontweight="bold", color=col, ha="left", va="center")

add_panel_label(fig3, 0.012, 0.675, "c")

# --- Panel d: Nature i/j/k signature — true JASPAR MA0596.1 PWM logo + brackets + 6-seq alignment + vertical bars ---
# Exact JASPAR MA0596.1 (47 sites) reverse-complemented to forward 5'->3' SRE-1 orientation
pfm_cat = {
    "A": [24, 0, 0, 10, 2, 2, 0, 0, 47, 2],
    "C": [9, 0, 3, 0, 10, 9, 0, 0, 0, 16],
    "G": [14, 0, 44, 37, 27, 36, 0, 47, 0, 2],
    "T": [0, 47, 0, 0, 8, 0, 47, 0, 0, 27],
}
comp_map = {"A": "T", "T": "A", "C": "G", "G": "C"}
pfm_fwd = {b: list(reversed(pfm_cat[comp_map[b]])) for b in "ACGT"}

# Shaded half-site bands on logo axis (exact Nature panel i/j/k styling)
ax3d_logo.axvspan(1.5, 5.5, color="#E0F2F1", alpha=0.75, zorder=0)   # hs1 (pos 2-5)
ax3d_logo.axvspan(6.5, 10.5, color="#FDECE2", alpha=0.75, zorder=0)  # hs2 (pos 7-10)
draw_sequence_logo(ax3d_logo, pfm_fwd)

# Colored horizontal brackets & labels above the logo (exact Nature panel i/j/k!)
ax3d_logo.plot([1.58, 5.42], [2.14, 2.14], color=GREEN, linewidth=1.6, clip_on=False)
ax3d_logo.text(3.5, 2.22, "hs1 (5'-PyCAPy-3')", ha="center", va="bottom",
               fontsize=7.3, fontweight="bold", color=GREEN, clip_on=False)
ax3d_logo.plot([6.58, 10.42], [2.14, 2.14], color=BLUE, linewidth=1.6, clip_on=False)
ax3d_logo.text(8.5, 2.22, "hs2 (5'-PyCAPy-3')", ha="center", va="bottom",
               fontsize=7.3, fontweight="bold", color=BLUE, clip_on=False)
ax3d_logo.text(6.0, 2.16, "sp", ha="center", va="bottom", fontsize=6.5, color=SLATE, clip_on=False)

ax3d_logo.set_xlim(0.5, 10.5)
ax3d_logo.set_ylim(0.0, 2.08)
ax3d_logo.set_xticks(range(1, 11))
ax3d_logo.set_xticklabels([f"{p}*" if p in (2, 3, 4, 9) else str(p) for p in range(1, 11)], fontsize=7.0)
ax3d_logo.set_yticks([0, 1, 2])
ax3d_logo.set_ylabel("Bits", fontsize=7.6)
ax3d_logo.set_title("JASPAR MA0596.1 (SREBF2, N = 47)", loc="left", fontsize=8.4, fontweight="bold", pad=22)
style_nature_ax(ax3d_logo)

# Aligned 6-sequence comparison strip directly below the PWM logo
ax3d_seq.set_xlim(0, 100)
ax3d_seq.set_ylim(0, 10)
ax3d_seq.axis("off")

seq_rows = [
    ("Ldlr (mouse)",       "ATCACCCCAT", "2/2", GREEN),
    ("LDLR (human)",       "ATCACCCCAC", "2/2", GREEN),
    ("AP1S2 El2 (prim.)",  "GTCACCCCAC", "2/2", BLUE),
    ("Cyp51 (mouse)",      "ATCACCTCAG", "1/2", AMBER),
    ("Ap1s2 El2 (rat)",    "GACACCTCAC", "1/2", AMBER),
    ("Ap1s2 El2 (mouse)",  "CTTACCTCAG", "0/2", CORAL),
]
# Map columns 1..10 of ax3d_logo onto ax3d_seq x-coordinates cleanly
# ax3d_logo left = 0.165, width = 0.33 -> spans figure x [0.165, 0.495]
# ax3d_seq  left = 0.04,  width = 0.47 -> spans figure x [0.04,  0.51]
def fig_x_to_seq_x(fx):
    return (fx - 0.04) / 0.47 * 100.0

col_centers = [fig_x_to_seq_x(0.165 + (i + 0.5) / 10.0 * 0.33) for i in range(10)]
canon = "ATCACCCCAT"

for ri, (name, seq, hs_txt, col) in enumerate(seq_rows):
    y_r = 8.6 - ri * 1.48
    if ri == 2:
        ax3d_seq.add_patch(FancyBboxPatch((0.5, y_r - 0.58), 99.0, 1.16, boxstyle="round,pad=0.05",
                                          facecolor="#EFF6FF", edgecolor="none", zorder=0))
    elif ri == 5:
        ax3d_seq.add_patch(FancyBboxPatch((0.5, y_r - 0.58), 99.0, 1.16, boxstyle="round,pad=0.05",
                                          facecolor="#FEF2F2", edgecolor="none", zorder=0))
    ax3d_seq.text(1.2, y_r, name, fontsize=7.2, fontweight="bold", color=col, ha="left", va="center")
    for ci, ch in enumerate(seq):
        xc = col_centers[ci]
        # Highlight half-site breaks in coral, intact half-site bases clean
        breaks_hs1 = (ci == 1 and ch not in "CT") or (ci == 2 and ch != "C") or (ci == 3 and ch != "A") or (ci == 4 and ch not in "CT")
        breaks_hs2 = (ci == 6 and ch not in "CT") or (ci == 7 and ch != "C") or (ci == 8 and ch != "A") or (ci == 9 and ch not in "CT")
        if breaks_hs1 or breaks_hs2:
            ax3d_seq.add_patch(Rectangle((xc - 2.6, y_r - 0.50), 5.2, 1.00,
                                         facecolor=CORAL_FILL, edgecolor=CORAL, linewidth=0.55, zorder=2))
            tcol = "#B91C1C"
        elif ci in (1, 2, 3, 4, 6, 7, 8, 9):
            ax3d_seq.add_patch(Rectangle((xc - 2.6, y_r - 0.50), 5.2, 1.00,
                                         facecolor="#F0FDF4", edgecolor="#BBF7D0", linewidth=0.45, zorder=2))
            tcol = "#111827"
        else:
            tcol = "#4B5563"
        ax3d_seq.text(xc, y_r, ch, fontsize=7.4, fontweight="bold", family="monospace",
                      color=tcol, ha="center", va="center", zorder=3)
    ax3d_seq.text(98.8, y_r, hs_txt, fontsize=7.0, fontweight="bold", color=col, ha="right", va="center")

# Right side of Panel d: Nature vertical bar chart of MA0596.1 scores + 100k seed-42 null
bar_labels = ["Ldlr\n(ms)", "LDLR\n(hs)", "AP1S2\n(prim.)", "Cyp51\n(ms)", "Ap1s2\n(rat)", "Ap1s2\n(ms)"]
bar_scores = [16.40, 15.64, 14.89, 13.15, 5.47, 1.99]
bar_cols   = [GREEN, GREEN, BLUE, AMBER, AMBER, CORAL]
xb = np.arange(len(bar_scores))

ax3d_bar.axhspan(0, 6.45, color="#F1F5F9", alpha=0.65, zorder=0)
ax3d_bar.axhline(6.45, color="#64748B", linestyle="--", linewidth=0.9, zorder=1)
ax3d_bar.axhline(12.28, color="#334155", linestyle=":", linewidth=1.05, zorder=1)
ax3d_bar.bar(xb, bar_scores, width=0.56, color=bar_cols, alpha=0.90, edgecolor="none", zorder=3)
for xi, sc, col in zip(xb, bar_scores, bar_cols):
    ax3d_bar.text(xi, sc + 0.35, f"{sc:.2f}", ha="center", va="bottom",
                  fontsize=7.2, fontweight="bold", color=col)

ax3d_bar.text(5.48, 6.72, "Null median (6.45)", ha="right", va="bottom", fontsize=6.7, color="#475569")
ax3d_bar.text(5.48, 12.52, "Null 95th (12.28)", ha="right", va="bottom", fontsize=6.7, color="#1E293B", fontweight="bold")
ax3d_bar.text(
    5.45, 9.75,
    "Cyp51 vs. mouse Ap1s2\n\u0394 = -11.16 b (pos 1: -3.60;\npos 3 invariant: -7.56)",
    ha="right", va="center", fontsize=6.5, color="#7C2D12",
    bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFFBEB", edgecolor=AMBER, linewidth=0.6)
)
ax3d_bar.set_xticks(xb)
ax3d_bar.set_xticklabels(bar_labels, fontsize=7.1)
ax3d_bar.set_xlim(-0.55, 5.58)
ax3d_bar.set_ylim(0, 19.0)
ax3d_bar.set_yticks([0, 4, 8, 12, 16])
ax3d_bar.set_ylabel("MA0596.1 log-odds score (bits)", fontsize=7.8)
ax3d_bar.set_title("SRE-1 motif score vs. Element 2 null (n = 100,000, seed 42)",
                   loc="left", fontsize=8.3, fontweight="bold", pad=8)
style_nature_ax(ax3d_bar)
add_panel_label(fig3, 0.012, 0.458, "d")

# Crisp bottom caption strip
fig3.text(
    0.04, 0.016,
    "MA0596.1 (47 sites; +0.25 pseudocount, uniform 0.25 background, better strand); asterisks mark invariant positions (2, 3, 4, 9).\n"
    "Element 2 null: 100,000 random 750-bp windows at 42.8% GC, seed = 42 (median 6.45, 95th 12.28, 99th 14.43 bits); zero canonical CACGTG E-boxes.",
    fontsize=6.6, color="#4B5563", ha="left", va="bottom"
)

fig3.savefig(os.path.join(OUT, "Figure3_nature_style.png"), dpi=DPI, facecolor="white")
fig3.savefig(os.path.join(OUT, "Figure3_nature_style.pdf"), facecolor="white")
plt.close(fig3)

print("SUCCESS: Built Figure1, Figure2, and Figure3 in Nature style.")
