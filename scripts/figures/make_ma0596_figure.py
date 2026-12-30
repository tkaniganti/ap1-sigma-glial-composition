import argparse
import json
import math
import os
import urllib.request
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec

UA = "make_ma0596_figure/1.0"
_ap = argparse.ArgumentParser()
_ap.add_argument("--out-dir", default=None,
                 help="where to write the figure; defaults to figures/ in this bundle")
_ap.add_argument("--offline", action="store_true",
                 help="use the copy of MA0596.1 embedded below and make no JASPAR request")
_args, _ = _ap.parse_known_args()
_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
out_dir = os.path.abspath(_args.out_dir) if _args.out_dir else os.path.join(_REPO, "figures")
os.makedirs(out_dir, exist_ok=True)

# 1. JASPAR CORE MA0596.1: fetched live, or with --offline taken from the copy below,
#    which is the matrix embedded in scripts/cis_regulatory/score_sre1_motifs.py
#    (JASPAR CORE release 11, SREBF2, 47 sites)
PFM_EMBEDDED = {
    "A": [24, 0, 0, 10, 2, 2, 0, 0, 47, 2],
    "C": [9, 0, 3, 0, 10, 9, 0, 0, 0, 16],
    "G": [14, 0, 44, 37, 27, 36, 0, 47, 0, 2],
    "T": [0, 47, 0, 0, 8, 0, 47, 0, 0, 27],
}
if _args.offline:
    pfm = PFM_EMBEDDED
else:
    url = "https://jaspar.elixir.no/api/v1/matrix/MA0596.1/?format=json"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=15) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    pfm = data["pfm"]
    assert all([int(round(v)) for v in pfm[b]] == PFM_EMBEDDED[b] for b in "ACGT"), \
        "the live JASPAR MA0596.1 matrix differs from the embedded copy"
L = len(pfm["A"])
N_sites = int(round(sum(pfm[b][0] for b in "ACGT")))
comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
fwd_counts = {b: [pfm[comp[b]][L - 1 - i] for i in range(L)] for b in "ACGT"}

# Build log-odds PWM (+0.25 pseudocount per base, uniform 0.25 background)
pc = 0.25
pwm = {b: [] for b in "ACGT"}
for i in range(L):
    tot = sum(fwd_counts[b][i] for b in "ACGT") + 4 * pc
    for b in "ACGT":
        pwm[b].append(math.log2((fwd_counts[b][i] + pc) / tot / 0.25))

def score_seq(seq):
    return sum(pwm[b][i] for i, b in enumerate(seq))

invariant_pos = [i + 1 for i in range(L) if sum(1 for b in "ACGT" if fwd_counts[b][i] > 0) == 1]

# 2. Composition-matched Element 2 background (42.8% GC, chrX:16,023,956-16,024,956), read from the
#    table written by scripts/cis_regulatory/score_sre1_motifs.py --null-summary-out.  From v1.1.11
#    the reported null draws windows of the element's own length (1,001 bp); earlier releases drew 750 bp.
import csv
with open(os.path.join(_REPO, "data", "cis_regulatory", "sre1_ma0596_null_summary.csv")) as _fh:
    _null = [r for r in csv.DictReader(_fh) if r["reported"] == "1"][0]
bg_med, bg_p95, bg_p99 = float(_null["median"]), float(_null["p95"]), float(_null["p99"])
bg_win, bg_n, bg_seed = int(_null["window_bp"]), int(_null["n_draws"]), int(_null["seed"])

# 3. Six sequences (ordered top to bottom by score)
rows = [
    {
        "label": "Ldlr (mouse)",
        "sub": "Orthologous promoter sequence",
        "seq": "ATCACCCCAT",
        "hs_count": "2/2",
        "color": "#0F766E",
        "bold": False,
    },
    {
        "label": "LDLR (human)",
        "sub": "Mutagenized reference (Smith 1990)",
        "seq": "ATCACCCCAC",
        "hs_count": "2/2",
        "color": "#0F766E",
        "bold": False,
    },
    {
        "label": "AP1S2 El2 (human/macaque)",
        "sub": "Distal enhancer (chrX:16,024,750-16,024,759)",
        "seq": "GTCACCCCAC",
        "hs_count": "2/2",
        "color": "#1D4ED8",
        "bold": True,
    },
    {
        "label": "Cyp51 (mouse)",
        "sub": "Binding-validated (Rozman 1999)",
        "seq": "ATCACCTCAG",
        "hs_count": "1/2",
        "color": "#D97706",
        "bold": False,
    },
    {
        "label": "Ap1s2 El2 (rat)",
        "sub": "Orthologous distal element",
        "seq": "GACACCTCAC",
        "hs_count": "1/2",
        "color": "#D97706",
        "bold": False,
    },
    {
        "label": "Ap1s2 El2 (mouse)",
        "sub": "Orthologous distal element",
        "seq": "CTTACCTCAG",
        "hs_count": "0/2",
        "color": "#DC2626",
        "bold": True,
    },
]

for r in rows:
    r["score"] = score_seq(r["seq"])

def base_breaks_halfsite(pos_1based, base):
    if pos_1based in (2, 7):
        return base not in "CT"
    if pos_1based in (3, 8):
        return base != "C"
    if pos_1based in (4, 9):
        return base != "A"
    if pos_1based in (5, 10):
        return base not in "CT"
    return False

# 4. Build single-panel unified publication figure (Panel D of Figure 3)
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
})

fig = plt.figure(figsize=(12.6, 6.5), dpi=300, facecolor="white")
gs = GridSpec(1, 2, width_ratios=[1.25, 1.32], wspace=0.04, left=0.025, right=0.975, top=0.79, bottom=0.205)
ax_seq = fig.add_subplot(gs[0, 0])
ax_bar = fig.add_subplot(gs[0, 1])

n_rows = len(rows)
y_pos = np.arange(n_rows)[::-1]

# --- LEFT: Labels + Parsed Sequence Grid ---
ax_seq.set_xlim(0, 11.7)
ax_seq.set_ylim(-0.65, n_rows - 0.15)
ax_seq.axis("off")

base_x = [
    5.60,                    # pos 1 (flank)
    6.18, 6.60, 7.02, 7.44,  # pos 2-5 (hs1: PyCAPy)
    8.00,                    # pos 6 (spacer)
    8.56, 8.98, 9.40, 9.82,  # pos 7-10 (hs2: PyCAPy)
]
badge_x = 10.85

hdr_y = n_rows - 0.22
ax_seq.text(base_x[0], hdr_y + 0.20, "Flk", ha="center", va="bottom", fontsize=7.5, color="#64748B", fontweight="bold")
ax_seq.text(np.mean(base_x[1:5]), hdr_y + 0.20, "hs1 (PyCAPy)", ha="center", va="bottom", fontsize=8.2, color="#0F172A", fontweight="bold")
ax_seq.text(base_x[5], hdr_y + 0.20, "sp", ha="center", va="bottom", fontsize=7.5, color="#64748B", fontweight="bold")
ax_seq.text(np.mean(base_x[6:10]), hdr_y + 0.20, "hs2 (PyCAPy)", ha="center", va="bottom", fontsize=8.2, color="#0F172A", fontweight="bold")
ax_seq.text(badge_x, hdr_y + 0.20, "Intact", ha="center", va="bottom", fontsize=8.0, color="#0F172A", fontweight="bold")

ax_seq.plot([base_x[1] - 0.18, base_x[4] + 0.18], [hdr_y + 0.14, hdr_y + 0.14], color="#334155", lw=1.0)
ax_seq.plot([base_x[6] - 0.18, base_x[9] + 0.18], [hdr_y + 0.14, hdr_y + 0.14], color="#334155", lw=1.0)

for idx, bx in enumerate(base_x):
    pos1 = idx + 1
    is_inv = pos1 in invariant_pos
    lbl = f"{pos1}*" if is_inv else f"{pos1}"
    ax_seq.text(
        bx, hdr_y - 0.08, lbl, ha="center", va="center",
        fontsize=7.3, fontweight="bold" if is_inv else "normal",
        color="#0F172A" if is_inv else "#64748B",
    )

for row_idx, r in enumerate(rows):
    y = y_pos[row_idx]
    if "AP1S2" in r["label"] or "Ap1s2 El2 (mouse)" in r["label"]:
        bg_c = "#EFF6FF" if "human" in r["label"] else "#FEF2F2"
        rect = mpatches.FancyBboxPatch(
            (0.02, y - 0.37), 11.50, 0.74,
            boxstyle="round,pad=0.02,rounding_size=0.08",
            facecolor=bg_c, edgecolor="none", zorder=0
        )
        ax_seq.add_patch(rect)

    ax_seq.text(
        0.14, y + 0.11, r["label"], ha="left", va="center",
        fontsize=9.5, fontweight="bold" if r["bold"] else "semibold",
        color="#0F172A",
    )
    ax_seq.text(
        0.14, y - 0.17, r["sub"], ha="left", va="center",
        fontsize=7.4, color="#475569",
    )

    seq = r["seq"]
    for i, base in enumerate(seq):
        pos1 = i + 1
        bx = base_x[i]
        breaks = base_breaks_halfsite(pos1, base)
        in_hs = pos1 in (2, 3, 4, 5, 7, 8, 9, 10)
        is_inv = pos1 in invariant_pos

        if breaks:
            fc, ec, tc, fw, lw = "#FEE2E2", "#DC2626", "#991B1B", "bold", (1.15 if is_inv else 0.9)
        elif in_hs:
            fc = "#F0FDF4" if is_inv else "#F8FAFC"
            ec = "#86EFAC" if is_inv else "#CBD5E1"
            tc, fw, lw = "#0F172A", ("bold" if is_inv else "normal"), 0.8
        else:
            fc, ec, tc, fw, lw = "#F1F5F9", "#E2E8F0", "#475569", "normal", 0.6

        box = mpatches.FancyBboxPatch(
            (bx - 0.175, y - 0.23), 0.35, 0.46,
            boxstyle="round,pad=0.01,rounding_size=0.05",
            facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2
        )
        ax_seq.add_patch(box)
        ax_seq.text(
            bx, y, base, ha="center", va="center",
            fontsize=8.8, family="DejaVu Sans Mono",
            fontweight=fw, color=tc, zorder=3
        )

    badge_fc = {"2/2": "#DCFCE7", "1/2": "#FEF3C7", "0/2": "#FEE2E2"}[r["hs_count"]]
    badge_tc = {"2/2": "#166534", "1/2": "#92400E", "0/2": "#991B1B"}[r["hs_count"]]
    badge = mpatches.FancyBboxPatch(
        (badge_x - 0.42, y - 0.21), 0.84, 0.42,
        boxstyle="round,pad=0.01,rounding_size=0.10",
        facecolor=badge_fc, edgecolor=badge_tc, linewidth=0.8, zorder=2
    )
    ax_seq.add_patch(badge)
    ax_seq.text(badge_x, y, r["hs_count"], ha="center", va="center", fontsize=8.3, fontweight="bold", color=badge_tc, zorder=3)

# --- RIGHT: MA0596.1 Log-Odds Horizontal Bars + GC-Matched Element 2 Background ---
ax_bar.set_ylim(-0.65, n_rows - 0.15)
ax_bar.set_xlim(0, 19.5)

for row_idx, r in enumerate(rows):
    y = y_pos[row_idx]
    if "AP1S2" in r["label"] or "Ap1s2 El2 (mouse)" in r["label"]:
        bg_c = "#EFF6FF" if "human" in r["label"] else "#FEF2F2"
        ax_bar.axhspan(y - 0.37, y + 0.37, color=bg_c, zorder=0)

ax_bar.axvspan(0, bg_med, color="#E2E8F0", alpha=0.45, zorder=1)
ax_bar.axvspan(bg_med, bg_p95, color="#F1F5F9", alpha=0.55, zorder=1)
ax_bar.axvline(bg_med, color="#64748B", linestyle="--", linewidth=1.1, zorder=2)
ax_bar.axvline(bg_p95, color="#334155", linestyle=":", linewidth=1.25, zorder=2)

ax_bar.text(bg_med, n_rows - 0.20, f"GC-matched median\n{bg_med:.2f} bits", ha="center", va="bottom", fontsize=7.6, color="#475569", fontweight="semibold")
ax_bar.text(bg_p95, n_rows - 0.20, f"GC-matched 95th pct\n{bg_p95:.2f} bits", ha="center", va="bottom", fontsize=7.6, color="#1E293B", fontweight="semibold")

bar_h = 0.50
for row_idx, r in enumerate(rows):
    y = y_pos[row_idx]
    ax_bar.barh(
        y, r["score"], height=bar_h, color=r["color"],
        edgecolor="#0F172A" if r["bold"] else "none",
        linewidth=0.9 if r["bold"] else 0.0,
        alpha=0.92, zorder=3
    )
    ax_bar.text(
        r["score"] + 0.25, y, f"{r['score']:.2f} bits",
        ha="left", va="center", fontsize=8.8,
        fontweight="bold" if r["bold"] else "semibold",
        color="#0F172A", zorder=5,
        bbox=dict(facecolor="white", alpha=0.78, edgecolor="none", pad=1.0)
    )

callout_text = (
    "Within-pair delta (Cyp51 vs. Ap1s2 mouse)\n"
    "Shared 3' half (CTCAG); 2 substitutions = -11.16 bits:\n"
    "  Pos 1 (A->C, tolerant flank):    -3.60 bits\n"
    "  Pos 3 (C->T, invariant contact): -7.56 bits"
)
ax_bar.text(
    9.65, 0.08, callout_text,
    ha="left", va="bottom", fontsize=7.5, color="#1E293B",
    linespacing=1.38,
    bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=2.5),
    zorder=5
)

ax_bar.set_yticks([])
ax_bar.set_xlabel("JASPAR CORE MA0596.1 (SREBF2) log-odds score (bits)", fontsize=9.6, fontweight="semibold", color="#0F172A", labelpad=8)
ax_bar.set_xticks([0, 4, 8, 12, 16])
ax_bar.tick_params(axis="x", labelsize=8.8, colors="#334155")
ax_bar.spines["top"].set_visible(False)
ax_bar.spines["right"].set_visible(False)
ax_bar.spines["left"].set_color("#94A3B8")
ax_bar.spines["bottom"].set_color("#334155")

legend_handles = [
    mpatches.Patch(color="#0F766E", label="2/2 half-sites intact (LDLR/Ldlr)"),
    mpatches.Patch(color="#1D4ED8", label="2/2 half-sites intact (AP1S2 El2 primate)"),
    mpatches.Patch(color="#D97706", label="1/2 half-site intact (Cyp51, Ap1s2 rat)"),
    mpatches.Patch(color="#DC2626", label="0/2 half-sites intact (Ap1s2 El2 mouse)"),
]
fig.legend(
    handles=legend_handles, loc="upper center", bbox_to_anchor=(0.50, 0.89),
    ncol=4, frameon=False, fontsize=8.0, handlelength=1.2, columnspacing=1.4
)

# Panel D label + title matching Panels A-C
fig.text(0.012, 0.965, "D", ha="left", va="top", fontsize=15.0, fontweight="bold", color="#0F172A")
fig.text(
    0.042, 0.96,
    "AP1S2 Element 2 SRE-1 divergence: PyCAPy direct-repeat half-site parse and JASPAR MA0596.1 scoring",
    ha="left", va="top", fontsize=11.8, fontweight="bold", color="#0F172A"
)

footer = (
    f"Scoring: JASPAR CORE MA0596.1 (SREBF2, N = {N_sites} sites; +0.25/base pseudocount; uniform 0.25 background). "
    f"Asterisks (*) mark invariant MA0596.1 positions (2, 3, 4, 9).\n"
    f"Background null: {bg_n:,} random {bg_win:,}-bp windows (the element's length) matched to Element 2 base composition (42.8% GC, chrX:16,023,956-16,024,956), both strands, seed = {bg_seed} "
    f"(median = {bg_med:.2f}, 95th = {bg_p95:.2f}, 99th = {bg_p99:.2f} bits).\n"
    "Red cells mark substitutions breaking the 5'-PyCAPy-3' direct-repeat half-site consensus (Vallett et al., 1996).\n"
    "Human LDLR mutagenized in Smith et al. (1990); mouse Cyp51 binding-validated in Rozman et al. (1999); Element 2 has zero canonical CACGTG E-boxes (Athanikar & Osborne, 1998)."
)
fig.text(0.025, 0.02, footer, ha="left", va="bottom", fontsize=7.0, color="#475569", linespacing=1.38)

png_path = os.path.abspath(os.path.join(out_dir, "AP1S2_MA0596_SRE1_halfsite_analysis.png"))
pdf_path = os.path.abspath(os.path.join(out_dir, "AP1S2_MA0596_SRE1_halfsite_analysis.pdf"))
fig.savefig(png_path, dpi=300, facecolor="white")
fig.savefig(pdf_path, facecolor="white")
plt.close(fig)
print(f"Regenerated Panel 3D with composition-matched background ({bg_med:.2f} / {bg_p95:.2f} / {bg_p99:.2f}, "
      f"{bg_win} bp windows, n={bg_n:,}, seed={bg_seed}):", png_path)
