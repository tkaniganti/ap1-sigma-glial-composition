#!/usr/bin/env python3
"""Build new Main Figure 3 (rev32 / v1.1.13):
a. Multi-dataset cortical & regional breadth (1,982 human units / 134 datasets vs. 42 mouse units / 6 datasets)
b. Marker-matched late oligodendrocytes (Human M1, Mouse M1, Mouse M2; >=100 nuclei/donor)
c. Sex-stratified & male-only XCI control (Human SEA-AD, Macaque M1, Mouse M1)
d. Three-way sigma composition (AP1S2, AP1S1, AP1S3) and per-AP1B1 stoichiometry
"""
import argparse
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Helvetica", "Arial", "DejaVu Sans"],
    "axes.edgecolor": "#1E293B",
    "axes.linewidth": 0.7,
    "xtick.color": "#1E293B",
    "ytick.color": "#1E293B",
    "text.color": "#0F172A",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

BLUE = "#3C5488"
BLUE_FILL = "#D6DFEE"
TEAL = "#00A087"
TEAL_FILL = "#CBECE6"
SKY = "#4DBBD5"
CORAL = "#E64B35"
CORAL_FILL = "#FAD7D2"
AMBER = "#D97706"
AMBER_FILL = "#FDE8C8"
SLATE = "#8491B4"
DARK = "#0F172A"
MUTED = "#475569"


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out", length=3.0, width=0.65, labelsize=7.2)


def draw_box(ax, vals, pos, fc, ec, seed=42, box_w=0.34, dot_size=8, max_dots=120):
    v = np.asarray(vals, dtype=float)
    v = v[~np.isnan(v)]
    if len(v) == 0:
        return
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    lo, hi = np.min(v), np.max(v)
    if len(v) > 1:
        ax.plot([pos, pos], [lo, q1], color=ec, lw=0.85, zorder=2)
        ax.plot([pos, pos], [q3, hi], color=ec, lw=0.85, zorder=2)
        ax.plot([pos - box_w * 0.28, pos + box_w * 0.28], [lo, lo], color=ec, lw=0.85, zorder=2)
        ax.plot([pos - box_w * 0.28, pos + box_w * 0.28], [hi, hi], color=ec, lw=0.85, zorder=2)
        rect = Rectangle((pos - box_w / 2, q1), box_w, max(q3 - q1, 1e-4),
                         facecolor=fc, edgecolor=ec, lw=0.85, alpha=0.75, zorder=3)
        ax.add_patch(rect)
        ax.plot([pos - box_w / 2, pos + box_w / 2], [med, med], color=ec, lw=1.6, zorder=4)
    rng = np.random.default_rng(seed)
    pts = v if len(v) <= max_dots else rng.choice(v, size=max_dots, replace=False)
    jit = rng.uniform(-box_w * 0.28, box_w * 0.28, size=len(pts))
    ax.scatter(pos + jit, pts, s=dot_size, facecolor=ec, edgecolor="white", lw=0.25, alpha=0.65 if len(v) > 30 else 0.85, zorder=5)


def classify_human_tissue(t):
    tl = str(t).lower()
    if "cerebell" in tl or "vermis" in tl:
        return "Cerebellum"
    if "hypothalam" in tl or "preoptic" in tl or "mammillary" in tl or "arcuate" in tl:
        return "Hypothalamus"
    cort_kw = ["cortex", "gyrus", "lobe", "brodmann", "sulcus", "operculum", "insula", "precuneus",
               "cuneus", "subiculum", "parahippocamp", "entorhinal", "piriform", "cingulate", "pole"]
    if any(k in tl for k in cort_kw):
        return "Cortex"
    return "Other"


def classify_mouse_tissue(t):
    tl = str(t).lower()
    if "cerebell" in tl:
        return "Cerebellum"
    if "hypothalam" in tl:
        return "Hypothalamus"
    if "cortex" in tl:
        return "Cortex"
    return "Whole brain"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo-root", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--dpi", type=int, default=600)
    args = ap.parse_args()

    expr = os.path.join(args.repo_root, "data/expression")
    h_ref = pd.read_csv(os.path.join(expr, "census_nonseaad_nuclear_reference.csv"))
    m_ref = pd.read_csv(os.path.join(expr, "mouse_census_10x_nuclear_odc.csv"))
    m_ref = m_ref[m_ref["tot"] >= 20].copy()
    p8 = pd.read_csv(os.path.join(expr, "point8_marker_matched_odc.csv"))
    sex_df = pd.read_csv(os.path.join(expr, "sex_stratified_odc_summary.csv"))
    s3_df = pd.read_csv(os.path.join(expr, "threeway_ap1s3_and_per_ap1b1_summary.csv"))

    # Also load per-donor values for Panel c (SEA-AD, Macaque M1, Mouse M1)
    sea = pd.read_csv(os.path.join(expr, "seaad_odc_per_donor_results.csv"))
    sea = sea[~sea["young_allen"].astype(bool)].copy()
    rt = os.path.join(args.repo_root, "data/composition/report_tables")
    m1_share = pd.read_csv(os.path.join(rt, "results_m1_share.csv"))
    mac_m1 = m1_share[(m1_share["dataset"] == "macaque_M1") & (m1_share["cell_type"] == "oligodendrocyte")].dropna(subset=["share_AP1S2"]).copy()
    stoich = pd.read_csv(os.path.join(rt, "stoich_ratios.csv"))
    ms_m1 = stoich[(stoich["species"] == "mouse") & (stoich["cell_type"] == "oligodendrocyte")].copy()
    ms_m1["share"] = ms_m1["AP1S2"] / (ms_m1["AP1S1"] + ms_m1["AP1S2"])
    ms_m1["sex"] = ms_m1["donor_id"].apply(lambda d: "female" if str(d).startswith("F") else "male")

    fig = plt.figure(figsize=(10.6, 7.6), dpi=args.dpi, facecolor="white")
    # 2x2 grid with generous margins
    ax_a = fig.add_axes([0.075, 0.57, 0.41, 0.35])
    ax_b = fig.add_axes([0.565, 0.57, 0.40, 0.35])
    ax_c = fig.add_axes([0.075, 0.11, 0.41, 0.34])
    ax_d = fig.add_axes([0.565, 0.11, 0.40, 0.34])

    # =========================================================================
    # PANEL a: Multi-dataset cortical & regional breadth (Point 5)
    # =========================================================================
    h_ref["reg_grp"] = h_ref["tissue"].apply(classify_human_tissue)
    m_ref["reg_grp"] = m_ref["tissue"].apply(classify_mouse_tissue)

    h_cort = h_ref[h_ref["reg_grp"] == "Cortex"]["sigma1b_share"].values
    m_cort = m_ref[m_ref["reg_grp"] == "Cortex"]["share"].values
    h_cb = h_ref[h_ref["reg_grp"] == "Cerebellum"]["sigma1b_share"].values
    m_cb = m_ref[m_ref["reg_grp"] == "Cerebellum"]["share"].values
    h_hyp = h_ref[h_ref["reg_grp"] == "Hypothalamus"]["sigma1b_share"].values
    m_hyp = m_ref[m_ref["reg_grp"] == "Hypothalamus"]["share"].values
    h_oth = h_ref[h_ref["reg_grp"] == "Other"]["sigma1b_share"].values
    m_wb = m_ref[m_ref["reg_grp"] == "Whole brain"]["share"].values

    groups_a = [
        (0.0, h_cort, BLUE_FILL, BLUE),
        (0.45, m_cort, CORAL_FILL, CORAL),
        (1.3, h_cb, BLUE_FILL, BLUE),
        (1.75, m_cb, CORAL_FILL, CORAL),
        (2.6, h_hyp, BLUE_FILL, BLUE),
        (3.05, m_hyp, CORAL_FILL, CORAL),
        (3.9, h_oth, BLUE_FILL, BLUE),
        (4.35, m_wb, CORAL_FILL, CORAL),
    ]
    for idx, (pos, vals, fc, ec) in enumerate(groups_a):
        draw_box(ax_a, vals, pos, fc, ec, seed=100 + idx, box_w=0.34, dot_size=7, max_dots=140)
        med = float(np.median(vals))
        if ec == BLUE:
            y_off, va = np.max(vals) + 0.025, "bottom"
        elif idx == 1:  # Mouse cortex: place label slightly right/above whisker or below at 0.13
            y_off, va = np.min(vals) - 0.025, "top"
        elif idx == 5:  # Mouse hypothalamus (n=1 at 0.56): place cleanly above point
            y_off, va = np.max(vals) + 0.032, "bottom"
        else:
            y_off, va = np.min(vals) - 0.045, "top"
        ax_a.text(pos, min(1.06, max(0.03, y_off)), f"{med:.2f}", ha="center", va=va,
                  fontsize=6.6, fontweight="bold", color=ec)

    # Non-overlap is marked by the two dotted reference lines alone; the shaded band and
    # its callout were removed, and the zero-overlap result is stated in the figure caption.
    ax_a.axhline(float(np.min(h_cort)), color=BLUE, ls=":", lw=0.7, alpha=0.7)
    ax_a.axhline(float(np.max(m_cort)), color=CORAL, ls=":", lw=0.7, alpha=0.7)

    ax_a.set_xticks([0.225, 1.525, 2.825, 4.125])
    ax_a.set_xticklabels([
        f"Cortex\n(H {len(h_cort)} / M {len(m_cort)})",
        f"Cerebellum\n(H {len(h_cb)} / M {len(m_cb)})",
        f"Hypothalamus\n(H {len(h_hyp)} / M {len(m_hyp)})",
        f"Other / WB\n(H {len(h_oth)} / M {len(m_wb)})"
    ], fontsize=6.8)
    ax_a.set_xlim(-0.45, 4.8)
    ax_a.set_ylim(0.0, 1.15)
    ax_a.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_a.set_ylabel("AP1S2 / (AP1S1 + AP1S2) share", fontsize=7.8)
    ax_a.set_title("Multi-dataset nuclear ODC breadth (134 human vs. 6 mouse datasets)", loc="left", fontsize=8.4, fontweight="bold", pad=7)
    # Legend
    ax_a.scatter([], [], s=22, color=BLUE, label="Human (1,982 units, 134 ds)")
    ax_a.scatter([], [], s=22, color=CORAL, label=f"Mouse ({len(m_ref)} units, 6 ds)")
    ax_a.legend(loc="lower right", frameon=False, fontsize=6.5, handletextpad=0.3)
    style_ax(ax_a)
    fig.text(0.015, 0.945, "a", fontsize=11, fontweight="bold", color=DARK)

    # =========================================================================
    # PANEL b: Marker-matched late oligodendrocytes (Point 8)
    # =========================================================================
    gates = ["All ODC", "OPALIN+", "KLK6+", "OPALIN+ or KLK6+", "MOG+"]
    gate_labels = ["All ODC", "OPALIN+", "KLK6+", "OPALIN+ /\nKLK6+", "MOG+"]
    x_pos = np.arange(len(gates))
    cohorts = [
        ("Human M1", BLUE, "o", -0.22),
        ("Mouse M1", CORAL, "s", 0.0),
        ("Mouse M2", AMBER, "^", 0.22),
    ]
    for cname, col, mkr, dx in cohorts:
        sub = p8[p8["cohort"] == cname].set_index("marker_gate")
        for i, g in enumerate(gates):
            row = sub.loc[g]
            if row["status"] != "evaluable" or pd.isna(row["median_sigma1b"]):
                ax_b.text(i + dx, 0.32, "NE\n(n=1)", ha="center", va="center", fontsize=5.8, color=MUTED, style="italic")
                continue
            med = float(row["median_sigma1b"])
            lo = float(row["min_sigma1b"])
            hi = float(row["max_sigma1b"])
            ax_b.plot([i + dx, i + dx], [lo, hi], color=col, lw=1.1, alpha=0.75, zorder=2)
            ax_b.scatter([i + dx], [med], s=28, color=col, marker=mkr, edgecolor="white", lw=0.4, zorder=4)
        ax_b.scatter([], [], s=26, color=col, marker=mkr, label=f"{cname} (10x 3' v3)")

    ax_b.axhline(0.5, color="#CBD5E1", ls="--", lw=0.7, zorder=0)
    ax_b.set_xticks(x_pos)
    ax_b.set_xticklabels(gate_labels, fontsize=6.9)
    ax_b.set_xlim(-0.55, 4.55)
    ax_b.set_ylim(0.0, 1.05)
    ax_b.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_b.set_ylabel("Donor median σ1B share (range)", fontsize=7.8)
    ax_b.set_title("Marker-matched late ODCs (≥100 nuclei per donor)", loc="left", fontsize=8.4, fontweight="bold", pad=7)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=False,
                fontsize=6.5, handletextpad=0.3, columnspacing=1.1)
    style_ax(ax_b)
    fig.text(0.505, 0.945, "b", fontsize=11, fontweight="bold", color=DARK)

    # =========================================================================
    # PANEL c: Sex-stratified & male-only XCI control (Point 1)
    # =========================================================================
    sea_f = sea[sea["sex"].str.lower() == "female"]["sigma1b_share"].values
    sea_m = sea[sea["sex"].str.lower() == "male"]["sigma1b_share"].values
    mac_f = mac_m1[mac_m1["sex"].str.lower() == "female"]["share_AP1S2"].values
    mac_m = mac_m1[mac_m1["sex"].str.lower() == "male"]["share_AP1S2"].values
    ms_f = ms_m1[ms_m1["sex"] == "female"]["share"].values
    ms_m = ms_m1[ms_m1["sex"] == "male"]["share"].values

    assert (len(sea_f), len(sea_m)) == (50, 32)
    assert (len(mac_f), len(mac_m)) == (28, 25)
    assert (len(ms_f), len(ms_m)) == (6, 6)

    sex_groups = [
        (0.0, sea_f, BLUE_FILL, BLUE),
        (0.45, sea_m, "#BACAE4", "#1E3A8A"),
        (1.35, mac_f, TEAL_FILL, TEAL),
        (1.80, mac_m, "#A7F3D0", "#047857"),
        (2.70, ms_f, CORAL_FILL, CORAL),
        (3.15, ms_m, "#FECACA", "#991B1B"),
    ]
    for idx, (pos, vals, fc, ec) in enumerate(sex_groups):
        draw_box(ax_c, vals, pos, fc, ec, seed=200 + idx, box_w=0.34, dot_size=9, max_dots=60)
        med = float(np.median(vals))
        y_lbl = np.min(vals) - 0.045 if pos < 2.2 else np.max(vals) + 0.03
        va = "top" if pos < 2.2 else "bottom"
        ax_c.text(pos, max(0.03, min(1.02, y_lbl)), f"{med:.2f}", ha="center", va=va,
                  fontsize=6.5, fontweight="bold", color=ec)

    # Within-species p labels
    ax_c.text(0.225, 1.02, "P = 0.33", ha="center", va="bottom", fontsize=6.5, color=MUTED)
    ax_c.text(1.575, 1.02, "P = 0.28", ha="center", va="bottom", fontsize=6.5, color=MUTED)
    ax_c.text(2.925, 0.52, "P = 0.59", ha="center", va="bottom", fontsize=6.5, color=MUTED)

    # Male-only cross-species bracket
    ax_c.plot([0.45, 0.45, 3.15, 3.15], [1.10, 1.13, 1.13, 1.10], color=DARK, lw=0.75)
    ax_c.text(1.80, 1.145, "Male-only (single X): Human n = 32 vs. Mouse n = 6, U = 192, exact P = 7.24e-7",
              ha="center", va="bottom", fontsize=6.4, fontweight="bold", color=DARK)

    ax_c.set_xticks([0.0, 0.45, 1.35, 1.80, 2.70, 3.15])
    ax_c.set_xticklabels([
        "F\n(50)", "M\n(32)", "F\n(28)", "M\n(25)", "F\n(6)", "M\n(6)"
    ], fontsize=6.8)
    ax_c.text(0.225, -0.17, "Human SEA-AD", ha="center", va="top", fontsize=7.2, fontweight="bold", color=BLUE, transform=ax_c.get_xaxis_transform())
    ax_c.text(1.575, -0.17, "Macaque M1", ha="center", va="top", fontsize=7.2, fontweight="bold", color=TEAL, transform=ax_c.get_xaxis_transform())
    ax_c.text(2.925, -0.17, "Mouse M1", ha="center", va="top", fontsize=7.2, fontweight="bold", color=CORAL, transform=ax_c.get_xaxis_transform())

    ax_c.set_xlim(-0.45, 3.60)
    ax_c.set_ylim(0.0, 1.27)
    ax_c.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_c.set_ylabel("AP1S2 / (AP1S1 + AP1S2) share", fontsize=7.8)
    ax_c.set_title("Sex-stratified ODC share & male-only XCI control", loc="left", fontsize=8.4, fontweight="bold", pad=7)
    style_ax(ax_c)
    fig.text(0.015, 0.475, "c", fontsize=11, fontweight="bold", color=DARK)

    # =========================================================================
    # PANEL d: Three-way sigma composition (AP1S2, AP1S1, AP1S3) + per-AP1B1
    # =========================================================================
    # Panel d values are read from the archived summary table, never hardcoded,
    # so the figure cannot drift from data/expression/threeway_ap1s3_and_per_ap1b1_summary.csv.
    # Pooled columns use the uniform cohort floor (>=100 mature oligodendrocytes and
    # >=20 summed AP1S1+AP1S2 counts per donor); the per-AP1B1 medians additionally use
    # the >=20 AP1B1 reference floor, so their donor sets differ on purpose.
    _d_keys = [
        ("Human\nSEA-AD",  "Human SEA-AD"),
        ("Human\nAllen",   "Human Allen MTG"),
        ("Macaque\nM1",    "Macaque M1"),
        ("Mouse\nM1",      "Mouse M1"),
    ]
    d_cohorts = []
    for _label, _prefix in _d_keys:
        _hits = s3_df[s3_df["cohort"].str.startswith(_prefix)]
        if len(_hits) != 1:
            raise ValueError(
                f"{_prefix!r} matched {len(_hits)} rows of "
                f"threeway_ap1s3_and_per_ap1b1_summary.csv; expected exactly 1"
            )
        _r = _hits.iloc[0]
        _s2 = float(_r["pooled_3way_s1b"])
        _s3 = float(_r["pooled_ap1s3_share"])
        d_cohorts.append((
            f"{_label}\n(n={int(_r['n_donors'])})",
            _s2,
            1.0 - _s2 - _s3,
            _s3,
            float(_r["median_S2_per_AP1B1"]),
            float(_r["median_S1_per_AP1B1"]),
        ))
    xd = np.arange(len(d_cohorts))
    w = 0.52
    s2_vals = [c[1] for c in d_cohorts]
    s1_vals = [c[2] for c in d_cohorts]
    s3_vals = [c[3] for c in d_cohorts]

    ax_d.bar(xd, s2_vals, width=w, color=BLUE, edgecolor="white", lw=0.6, label="AP1S2 (σ1B)")
    ax_d.bar(xd, s1_vals, width=w, bottom=s2_vals, color=CORAL, edgecolor="white", lw=0.6, label="AP1S1 (σ1A)")
    ax_d.bar(xd, s3_vals, width=w, bottom=np.array(s2_vals) + np.array(s1_vals), color=AMBER, edgecolor="white", lw=0.6, label="AP1S3 (σ1C)")

    for i, (lbl, s2, s1, s3, s2b, s1b) in enumerate(d_cohorts):
        ax_d.text(i, s2 / 2, f"{s2*100:.1f}%", ha="center", va="center", fontsize=6.7, fontweight="bold", color="white")
        if s1 > 0.12:
            ax_d.text(i, s2 + s1 / 2, f"{s1*100:.1f}%", ha="center", va="center", fontsize=6.6, fontweight="bold", color="white")
        ax_d.text(i, 1.02, f"S3: {s3*100:.1f}%\nS2/B1={s2b:.2f}\nS1/B1={s1b:.2f}",
                  ha="center", va="bottom", fontsize=5.9, color=DARK, linespacing=1.15)

    ax_d.set_xticks(xd)
    ax_d.set_xticklabels([c[0] for c in d_cohorts], fontsize=6.9)
    ax_d.set_xlim(-0.55, 3.55)
    ax_d.set_ylim(0.0, 1.28)
    ax_d.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_d.set_ylabel("Three-way pooled σ fraction", fontsize=7.8)
    ax_d.set_title("Three-way σ composition & per-AP1B1 stoichiometry", loc="left", fontsize=8.4, fontweight="bold", pad=7)
    ax_d.legend(loc="upper right", ncol=3, frameon=False, fontsize=6.3, bbox_to_anchor=(1.0, 1.02), columnspacing=0.8, handletextpad=0.3)
    style_ax(ax_d)
    fig.text(0.505, 0.475, "d", fontsize=11, fontweight="bold", color=DARK)

    for ext in ("png", "pdf"):
        out_path = os.path.join(args.out_dir, f"Figure3_nature_style.{ext}")
        fig.savefig(out_path, dpi=args.dpi, facecolor="white")
        print(f"Saved: {out_path}")
    plt.close(fig)


if __name__ == "__main__":
    main()
