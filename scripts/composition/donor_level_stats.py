#!/usr/bin/env python3
"""Donor-level statistics for Figures 1a, 1b and 2b (added in v1.1.11).

master_shares.csv holds one row per unit, where a unit is one donor in one
dataset and one region.  For mouse, rat, macaque and zebrafish every unit is a
different animal or pool.  For human the same four donors recur across the
Jorstad MTG and Siletti datasets and across regions, so the 13 human
oligodendrocyte rows are 13 units from 4 donors.  Tests that treat those rows
as independent overstate n.

This script collapses every species to one value per individual (the median of
that individual's units) and recomputes the tests behind the main figures at
that level.  It reads only master_shares.csv and writes, next to it:

  donor_level_F1a_values.csv            one row per individual, oligodendrocytes
  donor_level_F1a_pairwise.csv          exact Mann-Whitney for the 10 species pairs, BH q
  individual_level_paired_opc_oligo.csv one row per individual, OPC and oligodendrocyte
  individual_level_paired_summary.csv   one row per paired set, units and individuals
  donor_level_by_class.csv              human donors against rodent animals, 12 classes
  donor_level_stats.json                the same results plus the Kruskal-Wallis test
  controls_donor_level.json             the estimator controls, run on every execution

Usage
-----
    python3 scripts/composition/donor_level_stats.py
    python3 scripts/composition/donor_level_stats.py --report-tables <dir>

The controls run first on every invocation and the script exits non-zero if
any fails.
"""
import argparse
import json
import os
import sys
from math import comb

import numpy as np
import pandas as pd
from scipy import stats

_HERE = os.path.dirname(os.path.abspath(__file__))
_DEFAULT = os.path.abspath(os.path.join(_HERE, "..", "..", "data", "composition", "report_tables"))

ODC = "oligodendrocyte"
OPC = "oligodendrocyte precursor cell"
PRIMATES = ("human", "macaque")
RODENTS = ("mouse", "rat")


def mwu_exact(a, b):
    """Two-sided exact Mann-Whitney U; returns (U for a, p)."""
    r = stats.mannwhitneyu(np.asarray(a, float), np.asarray(b, float),
                           alternative="two-sided", method="exact")
    return float(r.statistic), float(r.pvalue)


def bh(p):
    """Benjamini-Hochberg q values, returned in the input order."""
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p, kind="mergesort")
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out


def per_individual(df, value_cols, by=("species", "unit")):
    """Median of each individual's units, with the unit count."""
    g = df.groupby(list(by), sort=True)
    out = g[list(value_cols)].median()
    out["n_units"] = g.size()
    return out.reset_index()


def wilcoxon_exact(d):
    """Two-sided exact Wilcoxon signed-rank p; NaN when it cannot be computed."""
    d = np.asarray(d, float)
    if len(d) < 1 or np.all(d == 0):
        return float("nan")
    try:
        return float(stats.wilcoxon(d, alternative="two-sided", method="exact").pvalue)
    except ValueError:
        return float("nan")


def sign_p(d):
    """Two-sided exact binomial sign test p."""
    d = np.asarray(d, float)
    d = d[d != 0]
    if len(d) == 0:
        return float("nan")
    return float(stats.binomtest(int((d > 0).sum()), len(d), 0.5).pvalue)


def run_controls():
    """Estimator controls with set answers, each with a zero case."""
    c = {}

    # 1. exact Mann-Whitney: complete separation of 4 against 14
    u, p = mwu_exact([15, 16, 17, 18], range(1, 15))
    c["mwu_complete_separation_4v14"] = dict(got=[u, p], expected=[56.0, 2 / comb(18, 4)],
                                             passed=bool(u == 56.0 and abs(p - 2 / comb(18, 4)) < 1e-12))
    # 1b. zero case: interleaved groups give U = n1*n2/2 and p = 1
    u0, p0 = mwu_exact([1, 4, 5, 8], [2, 3, 6, 7])
    c["mwu_zero_case_interleaved"] = dict(got=[u0, p0], expected=[8.0, 1.0],
                                          passed=bool(u0 == 8.0 and abs(p0 - 1.0) < 1e-12))

    # 2. exact Wilcoxon: seven pairs, all positive
    w = wilcoxon_exact([.1, .2, .3, .4, .5, .6, .7])
    c["wilcoxon_all_positive_n7"] = dict(got=w, expected=2 / 2 ** 7, passed=bool(abs(w - 2 / 2 ** 7) < 1e-12))
    # 2b. zero case: a symmetric set of differences gives p = 1
    w0 = wilcoxon_exact([-.3, -.2, -.1, .1, .2, .3])
    c["wilcoxon_zero_case_symmetric"] = dict(got=w0, expected=1.0, passed=bool(abs(w0 - 1.0) < 1e-12))

    # 3. Benjamini-Hochberg on a vector with a known answer
    q = bh([0.01, 0.02, 0.03, 0.04]).tolist()
    c["bh_known_vector"] = dict(got=q, expected=[0.04] * 4, passed=bool(np.allclose(q, 0.04)))
    # 3b. zero case: all p = 1 gives all q = 1
    q0 = bh([1.0, 1.0, 1.0]).tolist()
    c["bh_zero_case"] = dict(got=q0, expected=[1.0] * 3, passed=bool(np.allclose(q0, 1.0)))

    # 4. collapse to individuals: three units of one donor and one of another
    t = pd.DataFrame(dict(species="x", unit=["a", "a", "a", "b"], v=[0.2, 0.4, 0.9, 0.5]))
    g = per_individual(t, ["v"]).set_index("unit")
    ok = abs(g.loc["a", "v"] - 0.4) < 1e-12 and abs(g.loc["b", "v"] - 0.5) < 1e-12 \
        and int(g.loc["a", "n_units"]) == 3 and len(g) == 2
    c["collapse_known_medians"] = dict(got=[float(g.loc["a", "v"]), float(g.loc["b", "v"]), len(g)],
                                       expected=[0.4, 0.5, 2], passed=bool(ok))
    # 4b. zero case: one unit per individual leaves the table unchanged
    t0 = pd.DataFrame(dict(species="x", unit=list("abcd"), v=[0.1, 0.2, 0.3, 0.4]))
    g0 = per_individual(t0, ["v"])
    c["collapse_zero_case"] = dict(got=g0.v.tolist(), expected=t0.v.tolist(),
                                   passed=bool(np.allclose(g0.v.values, t0.v.values) and (g0.n_units == 1).all()))
    return c


def fmt(x):
    return None if x != x else float(x)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--report-tables", default=_DEFAULT,
                    help="directory holding master_shares.csv; outputs are written there")
    args = ap.parse_args(argv)
    T = os.path.abspath(args.report_tables)

    controls = run_controls()
    failed = [k for k, v in controls.items() if not v["passed"]]
    for k, v in controls.items():
        print("  [control] %-32s %s" % (k, "PASS" if v["passed"] else "FAIL"))

    ms = pd.read_csv(os.path.join(T, "master_shares.csv")).dropna(subset=["share_AP1S2"])
    od = ms[ms.cell_type == ODC]
    op = ms[ms.cell_type == OPC]

    # 5. the unit-level Kruskal-Wallis in figure_stats.json is reproduced from the same rows,
    #    which ties this script to the table the earlier releases reported from
    unit_groups = [g.share_AP1S2.values for _, g in od.groupby("species", sort=True)]
    H_unit, p_unit = stats.kruskal(*unit_groups)
    fs_path = os.path.join(T, "figure_stats.json")
    if os.path.exists(fs_path):
        ref = json.load(open(fs_path))["F1_kruskal_across_species"]
        ok = abs(H_unit - ref["H"]) < 1e-9
        controls["unit_level_KW_matches_figure_stats"] = dict(got=float(H_unit), expected=ref["H"], passed=bool(ok))
        print("  [control] %-32s %s" % ("unit_level_KW_matches_figure_stats", "PASS" if ok else "FAIL"))
        if not ok:
            failed.append("unit_level_KW_matches_figure_stats")
    json.dump(controls, open(os.path.join(T, "controls_donor_level.json"), "w"), indent=2)
    if failed:
        print("\nCONTROLS FAILED: %s" % ", ".join(failed))
        return 1
    print("  all controls passed\n")

    out = {"unit_definition": "one donor in one dataset and one region",
           "individual_definition": "one donor, animal or embryo pool; value = median of its units"}

    # ---- Figure 1a: oligodendrocyte share, one value per individual ----------
    f1 = per_individual(od, ["share_AP1S2"])
    f1.to_csv(os.path.join(T, "donor_level_F1a_values.csv"), index=False)
    summ = {}
    for sp, g in f1.groupby("species", sort=True):
        u = od[od.species == sp]
        summ[sp] = dict(n_units=int(len(u)), n_individuals=int(len(g)),
                        unit_median=float(u.share_AP1S2.median()),
                        individual_median=float(g.share_AP1S2.median()),
                        individual_min=float(g.share_AP1S2.min()),
                        individual_max=float(g.share_AP1S2.max()))
    out["F1a_summary"] = summ
    H, p = stats.kruskal(*[g.share_AP1S2.values for _, g in f1.groupby("species", sort=True)])
    out["F1a_kruskal_individual_level"] = dict(H=float(H), p=float(p),
                                               groups={k: v["n_individuals"] for k, v in summ.items()})
    out["F1a_kruskal_unit_level"] = dict(H=float(H_unit), p=float(p_unit),
                                         groups={k: v["n_units"] for k, v in summ.items()})
    species = sorted(summ)
    rows = []
    for i, a in enumerate(species):
        for b in species[i + 1:]:
            va = f1[f1.species == a].share_AP1S2.values
            vb = f1[f1.species == b].share_AP1S2.values
            U, pv = mwu_exact(va, vb)
            rows.append(dict(a=a, b=b, n_a=len(va), n_b=len(vb), U=U, exact_p=pv,
                             min_possible_p=2 / comb(len(va) + len(vb), len(va)),
                             complete_separation=bool(U in (0.0, float(len(va) * len(vb))))))
    pw = pd.DataFrame(rows)
    pw["bh_q_10"] = bh(pw.exact_p.values)
    pw.to_csv(os.path.join(T, "donor_level_F1a_pairwise.csv"), index=False)
    out["F1a_pairwise_individual_level"] = pw.to_dict(orient="records")

    # ---- Figure 1b: paired OPC to oligodendrocyte, per individual ------------
    key = ["species", "dataset", "region", "unit"]
    P = od[key + ["share_AP1S2"]].merge(op[key + ["share_AP1S2"]], on=key, suffixes=("_oligo", "_opc"))
    P = P.rename(columns={"share_AP1S2_opc": "OPC", "share_AP1S2_oligo": "oligodendrocyte"})
    P["difference"] = P.oligodendrocyte - P.OPC
    P = P.sort_values(key).reset_index(drop=True)
    sets = {
        "primate_all": P[P.species.isin(PRIMATES)],
        "human_all": P[P.species == "human"],
        "macaque_all": P[P.species == "macaque"],
        "mouse_BICCN_M1": P[(P.species == "mouse") & (P.dataset == "BICCN M1")],
        "mouse_all": P[P.species == "mouse"],
        "rat_amygdala": P[P.species == "rat"],
    }
    ind_rows, srows = [], []
    for name, S in sets.items():
        I = per_individual(S, ["OPC", "oligodendrocyte", "difference"])
        I.insert(0, "paired_set", name)
        ind_rows.append(I)
        d = I.difference.values
        srows.append(dict(
            paired_set=name, n_units=int(len(S)), n_individuals=int(len(I)),
            unit_OPC_median=float(S.OPC.median()), unit_oligo_median=float(S.oligodendrocyte.median()),
            unit_median_difference=float(S.difference.median()), units_up=int((S.difference > 0).sum()),
            individual_OPC_median=float(I.OPC.median()), individual_oligo_median=float(I.oligodendrocyte.median()),
            individual_median_difference=float(np.median(d)), individuals_up=int((d > 0).sum()),
            wilcoxon_exact_p=fmt(wilcoxon_exact(d)), sign_test_p=fmt(sign_p(d)),
            min_possible_p=2 / 2 ** len(d)))
    ind = pd.concat(ind_rows, ignore_index=True)
    ind.to_csv(os.path.join(T, "individual_level_paired_opc_oligo.csv"), index=False)
    ps = pd.DataFrame(srows)
    ps.to_csv(os.path.join(T, "individual_level_paired_summary.csv"), index=False)
    out["F1b_paired_sets"] = ps.to_dict(orient="records")

    # ---- Figure 2b: human donors against rodent animals, every class ---------
    ms2 = ms.copy()
    ms2["grp"] = ms2.species.map({"human": "human", "mouse": "rodent", "rat": "rodent"})
    ms2 = ms2.dropna(subset=["grp"])
    crow = []
    for cl, d in ms2.groupby("class", sort=True):
        hu, ro = d[d.grp == "human"], d[d.grp == "rodent"]
        if len(hu) < 1 or len(ro) < 1:
            continue
        hd = hu.groupby("unit").share_AP1S2.median()
        rd = ro.groupby(["species", "dataset", "unit"]).share_AP1S2.median()
        U, pv = mwu_exact(hd.values, rd.values)
        Uu, pu = stats.mannwhitneyu(hu.share_AP1S2, ro.share_AP1S2, alternative="two-sided")
        crow.append(dict(
            cell_class=cl, human_units=int(len(hu)), human_donors=int(len(hd)),
            rodent_units=int(len(ro)), rodent_individuals=int(len(rd)),
            human_donor_median=float(hd.median()), rodent_median=float(rd.median()),
            gap=float(hd.median() - rd.median()), AUC=float(U / (len(hd) * len(rd))),
            exact_p=pv, min_possible_p=2 / comb(len(hd) + len(rd), len(hd)),
            unit_level_gap=float(hu.share_AP1S2.median() - ro.share_AP1S2.median()),
            unit_level_p=float(pu)))
    bc = pd.DataFrame(crow)
    bc["bh_q_12"] = bh(bc.exact_p.values)
    bc["unit_level_bh_q"] = bh(bc.unit_level_p.values)
    bc = bc.sort_values("exact_p", kind="mergesort").reset_index(drop=True)
    bc.to_csv(os.path.join(T, "donor_level_by_class.csv"), index=False)
    out["F2b_by_class"] = bc.to_dict(orient="records")
    out["F2b_n_classes_tested"] = int(len(bc))

    json.dump(out, open(os.path.join(T, "donor_level_stats.json"), "w"), indent=2)

    print("Figure 1a, oligodendrocyte share per individual")
    for sp in species:
        v = summ[sp]
        print("  %-10s units %2d  individuals %2d  unit median %.4f  individual median %.4f"
              % (sp, v["n_units"], v["n_individuals"], v["unit_median"], v["individual_median"]))
    print("  Kruskal-Wallis, individuals: H = %.2f, p = %.3e" % (H, p))
    r = pw[(pw.a == "human") & (pw.b == "mouse")].iloc[0]
    print("  human vs mouse: U = %.0f, exact p = %.3e, BH q (10 pairs) = %.3e" % (r.U, r.exact_p, r.bh_q_10))
    print("\nFigure 1b, paired OPC to oligodendrocyte")
    print(ps[["paired_set", "n_units", "n_individuals", "individual_OPC_median", "individual_oligo_median",
              "individual_median_difference", "individuals_up", "wilcoxon_exact_p"]].round(5).to_string(index=False))
    print("\nFigure 2b, human donors against rodent animals (%d classes)" % len(bc))
    print(bc[["cell_class", "human_donors", "rodent_individuals", "gap", "AUC", "exact_p", "bh_q_12"]]
          .round(6).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
