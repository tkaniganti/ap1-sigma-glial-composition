#!/usr/bin/env python3
"""Build Nature-style Figures 1, 2, and 3 (modeled on Nature s41586-026-11356-z)
from the tables in this bundle.

From v1.1.11 the statistics printed on Figures 1a, 1b, 2b and 3d are read from
tables, not typed: data/composition/report_tables/donor_level_*.csv and
individual_level_paired_*.csv (written by scripts/composition/donor_level_stats.py)
and data/cis_regulatory/sre1_ma0596_null_summary.csv (written by
scripts/cis_regulatory/score_sre1_motifs.py --null-summary-out).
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
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "figure.facecolor": "#FFFFFF",
    "axes.facecolor": "#FFFFFF",
    "axes.edgecolor": "#D7D7D7",
    "axes.linewidth": 0.6,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": "#F1F1F1",
    "grid.linewidth": 0.5,
    "xtick.color": "#81818A",
    "ytick.color": "#81818A",
    "xtick.labelcolor": "#37373E",
    "ytick.labelcolor": "#37373E",
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "text.color": "#111114",
    "axes.labelcolor": "#111114",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# SigCurve-derived palette: tokens read from the app stylesheet, tints composited over white.
# Hue family carries the biology: cool = high sigma1B state, warm = rodent low state.
CORAL = "#AE1939"          # --error  : mouse / rodent
CORAL_LIGHT = "#E5B5C0"
CORAL_FILL = "#EFD1D7"
BLUE = "#1D4ED8"           # --accent : human / macaque
BLUE_LIGHT = "#B7C6F3"
BLUE_FILL = "#D2DCF7"
GREEN = "#0F766E"          # --fit    : zebrafish outgroup
GREEN_LIGHT = "#B2D3D1"
GREEN_FILL = "#CFE4E2"
AMBER = "#884408"          # --amber  : rat / secondary series
AMBER_FILL = "#E7DACE"
SLATE = "#62626B"          # --mute
GREY_LIGHT = "#D5D5DC"
DARK = "#111114"           # --ink

# Classic WebLogo / Nature DNA base colors
BASE_COL = {
    "A": "#1A9641",
    "C": "#2B6CB0",
    "G": "#E69F00",
    "T": "#D73027",
}


def style_nature_ax(ax, grid_y=False):
    # SigCurve chrome: hairline frame and a continuous hairline y-grid on every panel.
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.6)
    ax.spines["bottom"].set_linewidth(0.6)
    ax.spines["left"].set_color("#D7D7D7")
    ax.spines["bottom"].set_color("#D7D7D7")
    ax.tick_params(direction="out", width=0.6, length=3.0, labelsize=7.5,
                   color="#81818A", labelcolor="#37373E")
    ax.yaxis.grid(True, linestyle="-", linewidth=0.5, color="#F1F1F1", zorder=0)
    ax.xaxis.grid(False)
    ax.set_axisbelow(True)


def add_panel_label(fig, x, y, letter):
    fig.text(x, y, letter, fontsize=11.5, fontweight="bold", ha="left", va="top", color="#111114")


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
import json as _json

RT = os.path.join(STAGE, "data/composition/report_tables")
ms = pd.read_csv(os.path.join(RT, "master_shares.csv"))
odc = ms[ms["class"].str.lower() == "oligodendrocyte"]

# One value per individual.  A row of master_shares.csv is a unit: one donor in one
# dataset and one region.  Human donors recur across datasets and regions, so the 13
# human oligodendrocyte units are 4 donors; every other species has one unit per
# individual.  Boxes, filled points and tests use individuals; the human units are
# drawn behind them as open circles.
dls = _json.load(open(os.path.join(RT, "donor_level_stats.json"), encoding="utf-8"))
f1a_ind = pd.read_csv(os.path.join(RT, "donor_level_F1a_values.csv"))
f1a_pw = pd.read_csv(os.path.join(RT, "donor_level_F1a_pairwise.csv"))
pair_ind = pd.read_csv(os.path.join(RT, "individual_level_paired_opc_oligo.csv"))
pair_sum = pd.read_csv(os.path.join(RT, "individual_level_paired_summary.csv")).set_index("paired_set")
by_class = pd.read_csv(os.path.join(RT, "donor_level_by_class.csv")).set_index("cell_class")
UNIT_GREY = "#81818A"


def fmt_p(p):
    """Compact scientific notation with three significant figures: 6.54e-4."""
    m, e = f"{float(p):.2e}".split("e")
    return f"{m}e{int(e)}"


sp_order = ["human", "macaque", "mouse", "rat"]
f1a_groups = [f1a_ind[f1a_ind["species"] == s]["share_AP1S2"].values for s in sp_order]
f1a_units = [odc[odc["species"] == s]["share_AP1S2"].values for s in sp_order]
assert [len(g) for g in f1a_groups] == [4, 3, 14, 36]
assert [len(g) for g in f1a_units] == [13, 3, 14, 36]
sp_labels = [f"Human\n(n = {len(f1a_groups[0])} donors;\n{len(f1a_units[0])} units)", "Macaque\n(n = 3)",
             "Mouse\n(n = 14)", "Rat\n(n = 36)"]


def _ind_diffs(name):
    return pair_ind[pair_ind["paired_set"] == name]["difference"].astype(float).values


primate_diff = _ind_diffs("primate_all")
mouse_diff = _ind_diffs("mouse_BICCN_M1")
rat_diff = _ind_diffs("rat_amygdala")
assert (len(primate_diff), len(mouse_diff), len(rat_diff)) == (7, 12, 19)
_key = ["species", "dataset", "region", "unit"]
_od = ms[ms["cell_type"] == "oligodendrocyte"][_key + ["share_AP1S2"]]
_op = ms[ms["cell_type"] == "oligodendrocyte precursor cell"][_key + ["share_AP1S2"]]
_pu = _od.merge(_op, on=_key, suffixes=("_oligo", "_opc")).dropna()
_pu = _pu[_pu["species"].isin(["human", "macaque"])]
primate_unit_diff = (_pu["share_AP1S2_oligo"] - _pu["share_AP1S2_opc"]).values
assert len(primate_unit_diff) == int(pair_sum.loc["primate_all", "n_units"]) == 15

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
    ax1a, f1a_groups, np.arange(4),
    [BLUE_FILL, BLUE_FILL, CORAL_FILL, CORAL_FILL],
    [BLUE, BLUE, CORAL, CORAL],
    seed=11, box_w=0.48
)
ax1a.plot([1.5, 1.5], [0.0, 1.02], color="#81818A", linestyle="--", linewidth=0.8, zorder=1)
# The 13 human donor-by-region units, behind the four donor values
_rng_u = np.random.default_rng(7)
ax1a.scatter(_rng_u.uniform(-0.21, 0.21, size=len(f1a_units[0])), f1a_units[0], s=9,
             facecolor="none", edgecolor=UNIT_GREY, linewidth=0.55, zorder=4.5)
ax1a.text(0.0, 0.70, "open circles:\n13 donor-by-\nregion units", ha="center", va="top",
          fontsize=6.2, color=UNIT_GREY, linespacing=1.15)
for i, (g, u, col) in enumerate(zip(f1a_groups, f1a_units, [BLUE, BLUE, CORAL, CORAL])):
    med = float(np.median(g))
    y_lbl = max(max(g), max(u)) + 0.032
    ax1a.text(i, y_lbl, f"{med:.2f}", ha="center", va="bottom",
              fontsize=7.6, fontweight="bold", color=col)
# Significance bracket Human vs Mouse, clear of the human values and the divider line
_kw = dls["F1a_kruskal_individual_level"]
_hm = f1a_pw[(f1a_pw["a"] == "human") & (f1a_pw["b"] == "mouse")].iloc[0]
ax1a.plot([0, 0, 2, 2], [1.08, 1.11, 1.11, 1.08], color="#62626B", linewidth=0.75)
ax1a.text(1.0, 1.13, f"Human vs. mouse exact P = {fmt_p(_hm['exact_p'])}\n"
                     f"(complete separation, U = 56, saturated)",
          ha="center", va="bottom", fontsize=6.8, color="#62626B")
ax1a.text(0.5, 0.04, "Primates\n(high σ1B)", ha="center", va="bottom",
          fontsize=6.9, style="italic", color=BLUE)
ax1a.text(2.5, 0.04, "Rodents\n(low σ1B)", ha="center", va="bottom",
          fontsize=6.9, style="italic", color=CORAL)
ax1a.set_xticks(range(4))
ax1a.set_xticklabels(sp_labels, fontsize=7.2)
ax1a.set_xlim(-0.55, 3.55)
ax1a.set_ylim(0.0, 1.32)
ax1a.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax1a.set_ylabel("AP1S2 / (AP1S1 + AP1S2) share", fontsize=8.0)
ax1a.set_title("Four-species mammalian ODCs", loc="left", fontsize=8.8, fontweight="bold", pad=8)
style_nature_ax(ax1a)
add_panel_label(fig1, 0.012, 0.96, "a")

# Panel b
draw_boxplot_strip(
    ax1b, [primate_diff, mouse_diff, rat_diff], np.arange(3),
    [BLUE_FILL, CORAL_FILL, AMBER_FILL],
    [BLUE, CORAL, AMBER],
    seed=22, box_w=0.46
)
ax1b.axhline(0.0, color="#62626B", linestyle="--", linewidth=0.85, zorder=1)
# The 15 primate donor-by-region units, behind the seven individuals
_rng_b = np.random.default_rng(8)
ax1b.scatter(_rng_b.uniform(-0.21, 0.21, size=len(primate_unit_diff)), primate_unit_diff, s=9,
             facecolor="none", edgecolor=UNIT_GREY, linewidth=0.55, zorder=4.5)
ax1b.text(0.0, -0.025, "open circles:\n15 donor-by-\nregion units", ha="center", va="top",
          fontsize=6.2, color=UNIT_GREY, linespacing=1.15)
for i, (g, u, col, above) in enumerate(zip([primate_diff, mouse_diff, rat_diff],
                                           [primate_unit_diff, mouse_diff, rat_diff],
                                           [BLUE, CORAL, AMBER], [True, False, True])):
    med = float(np.median(g))
    y_lbl = max(max(g), max(u)) + 0.025 if above else min(g) - 0.03
    ax1b.text(i, y_lbl, f"{med:+.2f}", ha="center", va="bottom" if above else "top",
              fontsize=7.6, fontweight="bold", color=col)
_pp, _mp, _rp = pair_sum.loc["primate_all"], pair_sum.loc["mouse_BICCN_M1"], pair_sum.loc["rat_amygdala"]
ax1b.text(2.47, 0.405, "Exact Wilcoxon P\n"
                       f"Primate {fmt_p(_pp['wilcoxon_exact_p'])}\n"
                       f"Mouse M1 {fmt_p(_mp['wilcoxon_exact_p'])}\n"
                       f"Rat {fmt_p(_rp['wilcoxon_exact_p'])}", ha="right", va="top",
          fontsize=6.6, color="#62626B", linespacing=1.25,
          bbox=dict(boxstyle="round,pad=0.28", facecolor="none", edgecolor="none"))
ax1b.set_xticks(range(3))
ax1b.set_xticklabels([
    f"Primate\n({int(_pp['individuals_up'])}/{int(_pp['n_individuals'])} +;\n{int(_pp['n_units'])} units)",
    f"Mouse M1\n({int(_mp['n_individuals']) - int(_mp['individuals_up'])}/{int(_mp['n_individuals'])} -)",
    f"Rat amyg.\n({int(_rp['individuals_up'])}/{int(_rp['n_individuals'])} +)"], fontsize=7.2)
ax1b.set_xlim(-0.55, 2.55)
ax1b.set_ylim(-0.30, 0.42)
ax1b.set_ylabel("Within-individual \u0394 share (ODC - OPC)", fontsize=8.0)
ax1b.set_title("Paired OPC to ODC shift", loc="left", fontsize=8.8, fontweight="bold", pad=8)
style_nature_ax(ax1b)
add_panel_label(fig1, 0.392, 0.96, "b")

# Panel c
draw_boxplot_strip(
    ax1c, [sea_norm_80, sea_norm_all, sea_dem], np.arange(3),
    [BLUE_FILL, BLUE_FILL, AMBER_FILL],
    [BLUE, "#3B5FC0", AMBER],
    seed=33, box_w=0.46
)
for i, (g, col) in enumerate(zip([sea_norm_80, sea_norm_all, sea_dem], [BLUE, "#3B5FC0", AMBER])):
    med = float(np.median(g))
    ax1c.text(i, max(g) + 0.022, f"{med:.3f}", ha="center", va="bottom",
              fontsize=7.5, fontweight="bold", color=col)
ax1c.plot([1, 1, 2, 2], [1.03, 1.055, 1.055, 1.03], color="#62626B", linewidth=0.75)
ax1c.text(1.5, 1.068, "U = 776, P = 0.556 (depth P = 0.620)", ha="center", va="bottom",
          fontsize=6.7, color="#62626B")
ax1c.axhline(0.337, color=CORAL, linestyle="--", linewidth=0.9, zorder=1)
ax1c.text(2.45, 0.358, "Mouse M1 nuclear (0.337)", ha="right", va="bottom",
          fontsize=6.8, fontweight="bold", color=CORAL)
ax1c.set_xticks(range(3))
# The 39 normal donors aged 80 or over are a subset of the 42 normal donors
assert set(sea[(sea["disease"].str.lower() == "normal") & (sea["aged80plus"].astype(bool))].index) <= \
    set(sea[sea["disease"].str.lower() == "normal"].index)
ax1c.set_xticklabels([f"Normal 80+\n({len(sea_norm_80)} of the {len(sea_norm_all)})",
                      f"Normal, all\n(n = {len(sea_norm_all)})", f"Dementia\n(n = {len(sea_dem)})"], fontsize=7.2)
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
cols_2a = [BLUE, GREEN, "#0F766E"]
jitters = [-0.08, 0.08, 0.0]

for i, (lbl, col) in enumerate(zip(refs, cols_2a)):
    vals = np.array(fig2a_data[lbl], dtype=float)
    med = float(np.median(vals))
    ax2a.bar(i, med, width=0.52, color=col, alpha=0.88, edgecolor="none", zorder=2)
    # Range whisker (Nature panel i-k style)
    ax2a.plot([i, i], [vals.min(), vals.max()], color="#62626B", linewidth=0.9, zorder=3)
    xs = [i + j for j in jitters]
    ax2a.scatter(xs, vals, s=22, facecolor="white", edgecolor="#62626B", linewidths=0.85, zorder=4)
    ax2a.text(i, vals.max() + 0.10, f"+{med:.2f}", ha="center", va="bottom",
              fontsize=7.8, fontweight="bold", color="#62626B")

ax2a.set_xticks(range(3))
ax2a.set_xticklabels(refs, fontsize=7.6)
ax2a.set_xlim(-0.55, 2.55)
ax2a.set_ylim(0, 3.05)
ax2a.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
ax2a.set_ylabel("Human OPC to ODC AP1S2 log\u2082FC", fontsize=8.0)
ax2a.set_title("Reference-subunit bias", loc="left", fontsize=8.8, fontweight="bold", pad=8)
style_nature_ax(ax2a)
add_panel_label(fig2, 0.014, 0.96, "a")

# Human donors against rodent animals: one value per human donor, exact Mann-Whitney,
# Benjamini-Hochberg across the 12 classes tested (donor_level_by_class.csv)
_cls = [("astrocyte", "Astrocyte", GREEN), ("oligodendrocyte", "Oligodendrocyte", BLUE),
        ("microglial cell", "Microglia", GREEN), ("OPC", "OPC", GREEN),
        ("pvalb GABAergic interneuron", "PVALB interneuron", "#A1A1AC"),
        ("sst GABAergic interneuron", "SST interneuron", "#A1A1AC")]
assert len(by_class) == int(dls["F2b_n_classes_tested"]) == 12
classes, gaps, aucs, cols_2b = [], [], [], []
for _k, _name, _col in _cls:
    _r = by_class.loc[_k]
    classes.append(f"{_name} ({int(_r['human_donors'])} vs. {int(_r['rodent_individuals'])})")
    gaps.append(float(_r["gap"]))
    aucs.append(f"AUC {_r['AUC']:.2f}, q = {fmt_p(_r['bh_q_12'])}")
    cols_2b.append(_col)
assert gaps == sorted(gaps, reverse=True), "Figure 2b classes are no longer in order of gap"
y_b = np.arange(len(classes))[::-1]

ax2b.barh(y_b, gaps, height=0.56, color=cols_2b, alpha=0.88, edgecolor="none", zorder=2)
for yi, g, a in zip(y_b, gaps, aucs):
    ax2b.text(g + 0.014, yi, f"+{g:.2f}  ({a})", va="center", ha="left", fontsize=7.3, color="#111114")

ax2b.set_yticks(y_b)
ax2b.set_yticklabels(classes, fontsize=7.5)
ax2b.set_xlim(0, 1.05)
ax2b.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
ax2b.set_xlabel("Human minus rodent median AP1S2 share (n = human donors vs. rodent animals)", fontsize=8.0)
ax2b.set_title("Multi-class human-vs.-rodent shift across brain cell types",
               loc="left", fontsize=8.8, fontweight="bold", pad=8)
style_nature_ax(ax2b)

# Minimal Nature-style control note
ax2b.text(
    0.99, 0.04,
    "Within-study bulk astrocyte control (GSE73721)\n"
    "Uniform 0.1 FPKM floor; AP family P = 0.16\n"
    "Human (n = 10): AP1S1 37.4th < AP1S2 50.2nd\n"
    "Mouse (n = 4): AP1S1 57.7th > AP1S2 48.8th",
    transform=ax2b.transAxes, ha="right", va="bottom", fontsize=6.7,
    color="#37373E", linespacing=1.35,
    bbox=dict(boxstyle="round,pad=0.35", facecolor="none", edgecolor="none")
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
ax3a.axhline(1.0, color="#81818A", linestyle="--", linewidth=0.75, zorder=1)
for xi, hv, mv in zip(x_e, hum_v, mou_v):
    ax3a.text(xi - w/2, hv + 0.12, f"{hv:.2f}", ha="center", va="bottom", fontsize=7.4, color=BLUE, fontweight="bold")
    ax3a.text(xi + w/2, mv + 0.12, f"{mv:.2f}", ha="center", va="bottom", fontsize=7.4, color=CORAL, fontweight="bold",
              bbox=dict(facecolor="white", edgecolor="none", pad=0.4))
ax3a.text(0, 6.05, "spec 4.79\nvs. 3.58", ha="center", va="bottom", fontsize=6.9, color="#37373E")
ax3a.text(1, 2.05, "spec 1.60 vs. 1.14\n39.5% repeat", ha="center", va="bottom", fontsize=6.9, color="#37373E")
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
          fontsize=8.8, fontweight="bold", ha="left", va="top", color="#111114")

# Genomic track line
ax3c.plot([2, 47], [5.2, 5.2], color="#81818A", linewidth=2.2, solid_capstyle="round", zorder=1)
# DMR core rounded box
dmr_box = FancyBboxPatch((6.5, 3.4), 14.5, 3.6, boxstyle="round,pad=0.25,rounding_size=0.45",
                         facecolor=BLUE_FILL, edgecolor=BLUE, linewidth=1.1, zorder=2)
ax3c.add_patch(dmr_box)
ax3c.text(13.75, 5.2, "DMR core\n(218 bp, 0% repeat)", ha="center", va="center",
          fontsize=7.3, fontweight="bold", color="#1D4ED8", zorder=3)
ax3c.text(13.75, 1.8, "BACH1 + NFE2L2 (NRF2)\npost = 0.875 (all 4 sp.)", ha="center", va="center",
          fontsize=6.8, color="#37373E")

# 248 bp arrow
ax3c.annotate("", xy=(31.0, 7.2), xytext=(21.3, 7.2),
              arrowprops=dict(arrowstyle="<->", color="#62626B", lw=0.9))
ax3c.text(26.15, 7.55, "248 bp", ha="center", va="bottom", fontsize=7.0, color="#62626B")

# Human ODC ATAC peak box
atac_box = FancyBboxPatch((31.2, 3.4), 13.0, 3.6, boxstyle="round,pad=0.25,rounding_size=0.45",
                          facecolor=AMBER_FILL, edgecolor=AMBER, linewidth=1.1, zorder=2)
ax3c.add_patch(atac_box)
ax3c.text(37.7, 5.2, "STEAM-v1 ODC\npeak bin", ha="center", va="center",
          fontsize=7.3, fontweight="bold", color="#884408", zorder=3)
ax3c.text(37.7, 1.8, "SRE-1 motif\nchrX:16,024,750-759", ha="center", va="center",
          fontsize=6.8, fontweight="bold", color="#884408")

# Right panel: 4-species SRE-1 alignment card
aln_bg = FancyBboxPatch((50.5, 0.6), 49.0, 7.7, boxstyle="round,pad=0.2,rounding_size=0.4",
                        facecolor="#FAFAF8", edgecolor="#E4E4E4", linewidth=0.8, zorder=1)
ax3c.add_patch(aln_bg)
ax3c.text(52.2, 7.55, "4-species SRE-1 alignment (mismatches vs. human shaded coral)",
          fontsize=7.3, fontweight="bold", color="#111114", ha="left", va="center")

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
            tcol = "#AE1939"
        elif ci in (1, 2, 3, 4, 6, 7, 8, 9) and ri < 2:
            ax3c.add_patch(Rectangle((x_c - 0.56, y_r - 0.52), 1.12, 1.04,
                                     facecolor=GREEN_FILL, edgecolor="none", alpha=0.65, zorder=2))
            tcol = "#111114"
        else:
            tcol = "#111114"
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
ax3d_logo.axvspan(1.5, 5.5, color="#E2EFEE", alpha=0.75, zorder=0)   # hs1 (pos 2-5)
ax3d_logo.axvspan(6.5, 10.5, color="#F1E9E1", alpha=0.75, zorder=0)  # hs2 (pos 7-10)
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
                                          facecolor="#EBEFFB", edgecolor="none", zorder=0))
    elif ri == 5:
        ax3d_seq.add_patch(FancyBboxPatch((0.5, y_r - 0.58), 99.0, 1.16, boxstyle="round,pad=0.05",
                                          facecolor="#F9EDEF", edgecolor="none", zorder=0))
    ax3d_seq.text(1.2, y_r, name, fontsize=7.2, fontweight="bold", color=col, ha="left", va="center")
    for ci, ch in enumerate(seq):
        xc = col_centers[ci]
        # Highlight half-site breaks in coral, intact half-site bases clean
        breaks_hs1 = (ci == 1 and ch not in "CT") or (ci == 2 and ch != "C") or (ci == 3 and ch != "A") or (ci == 4 and ch not in "CT")
        breaks_hs2 = (ci == 6 and ch not in "CT") or (ci == 7 and ch != "C") or (ci == 8 and ch != "A") or (ci == 9 and ch not in "CT")
        if breaks_hs1 or breaks_hs2:
            ax3d_seq.add_patch(Rectangle((xc - 2.6, y_r - 0.50), 5.2, 1.00,
                                         facecolor=CORAL_FILL, edgecolor=CORAL, linewidth=0.55, zorder=2))
            tcol = "#AE1939"
        elif ci in (1, 2, 3, 4, 6, 7, 8, 9):
            ax3d_seq.add_patch(Rectangle((xc - 2.6, y_r - 0.50), 5.2, 1.00,
                                         facecolor="#E9F3F2", edgecolor="#C3DDDB", linewidth=0.45, zorder=2))
            tcol = "#111114"
        else:
            tcol = "#62626B"
        ax3d_seq.text(xc, y_r, ch, fontsize=7.4, fontweight="bold", family="monospace",
                      color=tcol, ha="center", va="center", zorder=3)
    ax3d_seq.text(98.8, y_r, hs_txt, fontsize=7.0, fontweight="bold", color=col, ha="right", va="center")

# Right side of Panel d: Nature vertical bar chart of MA0596.1 scores + 100k seed-42 null
bar_labels = ["Ldlr\n(ms)", "LDLR\n(hs)", "AP1S2\n(prim.)", "Cyp51\n(ms)", "Ap1s2\n(rat)", "Ap1s2\n(ms)"]
bar_scores = [16.40, 15.64, 14.89, 13.15, 5.47, 1.99]
bar_cols   = [GREEN, GREEN, BLUE, AMBER, AMBER, CORAL]
xb = np.arange(len(bar_scores))

# Composition-matched null at the element's own length (1,001 bp from v1.1.11)
_null = pd.read_csv(os.path.join(STAGE, "data/cis_regulatory/sre1_ma0596_null_summary.csv"))
_null = _null[_null["reported"] == 1].iloc[0]
NULL_MED, NULL_P95, NULL_P99 = float(_null["median"]), float(_null["p95"]), float(_null["p99"])
NULL_WIN, NULL_N, NULL_SEED = int(_null["window_bp"]), int(_null["n_draws"]), int(_null["seed"])
ax3d_bar.axhspan(0, NULL_MED, color="#FAFAF8", alpha=0.65, zorder=0)
ax3d_bar.axhline(NULL_MED, color="#62626B", linestyle="--", linewidth=0.9, zorder=1)
ax3d_bar.axhline(NULL_P95, color="#37373E", linestyle=":", linewidth=1.05, zorder=1)
ax3d_bar.bar(xb, bar_scores, width=0.56, color=bar_cols, alpha=0.90, edgecolor="none", zorder=3)
for xi, sc, col in zip(xb, bar_scores, bar_cols):
    ax3d_bar.text(xi, sc + 0.35, f"{sc:.2f}", ha="center", va="bottom",
                  fontsize=7.2, fontweight="bold", color=col)

ax3d_bar.text(5.48, NULL_MED + 0.27, f"Null median ({NULL_MED:.2f})", ha="right", va="bottom", fontsize=6.7, color="#62626B")
ax3d_bar.text(5.48, NULL_P95 + 0.24, f"Null 95th ({NULL_P95:.2f})", ha="right", va="bottom", fontsize=6.7, color="#111114", fontweight="bold")
ax3d_bar.text(
    5.45, 9.75,
    "Cyp51 vs. mouse Ap1s2\n\u0394 = -11.16 b (pos 1: -3.60;\npos 3 invariant: -7.56)",
    ha="right", va="center", fontsize=6.5, color="#884408",
    bbox=dict(boxstyle="round,pad=0.28", facecolor="none", edgecolor="none")
)
ax3d_bar.set_xticks(xb)
ax3d_bar.set_xticklabels(bar_labels, fontsize=7.1)
ax3d_bar.set_xlim(-0.55, 5.58)
ax3d_bar.set_ylim(0, 19.0)
ax3d_bar.set_yticks([0, 4, 8, 12, 16])
ax3d_bar.set_ylabel("MA0596.1 log-odds score (bits)", fontsize=7.8)
ax3d_bar.set_title(f"SRE-1 motif score vs. Element 2 null (n = {NULL_N:,}, seed {NULL_SEED})",
                   loc="left", fontsize=8.3, fontweight="bold", pad=8)
style_nature_ax(ax3d_bar)
add_panel_label(fig3, 0.012, 0.458, "d")

# Crisp bottom caption strip
fig3.text(
    0.04, 0.016,
    "MA0596.1 (47 sites; +0.25 pseudocount, uniform 0.25 background, better strand); asterisks mark invariant positions (2, 3, 4, 9).\n"
    f"Element 2 null: {NULL_N:,} random {NULL_WIN:,}-bp windows (the element's length) at 42.8% GC, seed = {NULL_SEED} "
    f"(median {NULL_MED:.2f}, 95th {NULL_P95:.2f}, 99th {NULL_P99:.2f} bits); zero canonical CACGTG E-boxes.",
    fontsize=6.6, color="#62626B", ha="left", va="bottom"
)


# Figure 3 of the manuscript is NOT built here. build_figure3_rev32.py is the sole writer
# of figures/Figure3_nature_style.png; the fig3 below is the superseded SRE-1 half-site
# panel and must keep a filename of its own.
fig3.savefig(os.path.join(OUT, "Figure_SRE1_halfsite_superseded.png"), dpi=DPI, facecolor="white")
fig3.savefig(os.path.join(OUT, "Figure_SRE1_halfsite_superseded.pdf"), facecolor="white")
plt.close(fig3)

print("SUCCESS: Built Figure1, Figure2, and the superseded SRE-1 half-site panel.\nNOTE: Figure 3 of the manuscript is built by scripts/figures/build_figure3_rev32.py,\n      which is the only script that writes figures/Figure3_nature_style.png.")
