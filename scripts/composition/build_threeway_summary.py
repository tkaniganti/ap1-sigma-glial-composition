#!/usr/bin/env python3
"""
Regenerate data/expression/threeway_ap1s3_and_per_ap1b1_summary.csv from the
archived donor-level tables.

Two distinct floors apply, and they select different donor sets on purpose.

  Cohort floor (pooled columns)
      >=100 mature oligodendrocytes AND >=20 summed sigma counts (AP1S1+AP1S2)
      per donor, the uniform floor used throughout the study.

  Reference floor (per-AP1B1 median columns)
      additionally >=20 AP1B1 counts, matching FLOOR/POS_FLOOR in
      scripts/composition/stoich_ratio.py, which writes the precomputed
      *_per_AP1B1 columns as NaN below that threshold. A per-donor ratio with a
      denominator of 5 to 18 counts is not informative, so those donors are
      excluded from the medians while remaining in the pooled sums.

Only Macaque M1 is affected by the reference floor: 7 of its 54 oligodendrocyte
donors carry AP1B1 counts of 5, 6, 8, 14, 15, 15 and 18. No donor in any other
cohort falls below it.

Run from the archive root:  python3 scripts/composition/build_threeway_summary.py
"""
import csv, os, sys
from statistics import median

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT  = os.path.join(ROOT, "data", "expression", "threeway_ap1s3_and_per_ap1b1_summary.csv")

NUCLEI_FLOOR = 100   # mature oligodendrocytes per donor
POS_FLOOR    = 20    # summed AP1S1 + AP1S2 counts per donor
REF_FLOOR    = 20    # AP1B1 counts per donor, for per-AP1B1 ratios only

GENERIC = dict(s1="AP1S1", s2="AP1S2", s3="AP1S3", b1="AP1B1", n="n_cells")
SEAAD   = dict(s1="AP1S1_odc", s2="AP1S2_odc", s3="AP1S3_odc", b1="AP1B1_odc", n="odc_nuclei")

COHORTS = [
    # label, path, column map, species filter, rows are keyed by cell_type
    ("Human SEA-AD (n=82)",             "data/expression/seaad_ap1_slot_composition_82donors.csv",      SEAAD,   None,      False),
    ("Human Allen MTG (n=3 >=100)",     "data/composition/report_tables/stoich_ratios.csv",             GENERIC, "human",   True),
    ("Macaque MTG (n=3)",               "data/composition/report_tables/stoich_ratios.csv",             GENERIC, "macaque", True),
    ("Macaque M1 (n=53 passing floor)", "data/composition/report_tables/results_macaque_m1_stoich.csv", GENERIC, None,      True),
    ("Mouse M1 (n=12)",                 "data/composition/report_tables/stoich_ratios.csv",             GENERIC, "mouse",   True),
    ("Mouse M2 (n=2 stoich)",           "data/composition/report_tables/stoich_ratios_mouse_m2.csv",    GENERIC, None,      True),
]

def load(path, k, species, by_cell_type=True):
    with open(os.path.join(ROOT, path), newline="") as fh:
        rows = list(csv.DictReader(fh))
    out = []
    for r in rows:
        if by_cell_type and r.get("cell_type") != "oligodendrocyte":
            continue
        if species is not None and r.get("species") != species:
            continue
        try:
            rec = {c: float(r[k[c]]) for c in ("s1", "s2", "s3", "b1", "n")}
        except (KeyError, ValueError):
            continue
        out.append(rec)
    return out

def passes_cohort_floor(r):
    return r["n"] >= NUCLEI_FLOOR and (r["s1"] + r["s2"]) >= POS_FLOOR

def passes_reference_floor(r):
    return passes_cohort_floor(r) and r["b1"] >= REF_FLOOR

def summarise(rows):
    pooled = [r for r in rows if passes_cohort_floor(r)]
    ratio  = [r for r in rows if passes_reference_floor(r)]
    if not pooled:
        return None
    T1 = sum(r["s1"] for r in pooled)
    T2 = sum(r["s2"] for r in pooled)
    T3 = sum(r["s3"] for r in pooled)
    TB = sum(r["b1"] for r in pooled)
    two, three = T1 + T2, T1 + T2 + T3
    return dict(
        n_donors=len(pooled),
        pooled_2way_s1b=T2 / two if two else float("nan"),
        pooled_3way_s1b=T2 / three if three else float("nan"),
        pooled_ap1s3_share=T3 / three if three else float("nan"),
        median_S2_per_AP1B1=median(r["s2"] / r["b1"] for r in ratio) if ratio else float("nan"),
        median_S1_per_AP1B1=median(r["s1"] / r["b1"] for r in ratio) if ratio else float("nan"),
        pooled_3way_sigma_per_AP1B1=three / TB if TB else float("nan"),
        n_ratio_donors=len(ratio),
    )

def controls():
    """Positive controls with known answers, including a zero case and both floors."""
    mk = lambda s1, s2, s3, b1, n: dict(s1=float(s1), s2=float(s2), s3=float(s3), b1=float(b1), n=float(n))
    out = {}

    g = summarise([mk(10, 30, 10, 25, 500), mk(10, 30, 10, 25, 500)])
    out["C1_known_answer"] = dict(
        got=[round(g["pooled_2way_s1b"], 6), round(g["pooled_3way_s1b"], 6),
             round(g["pooled_ap1s3_share"], 6), round(g["median_S2_per_AP1B1"], 6),
             round(g["median_S1_per_AP1B1"], 6), round(g["pooled_3way_sigma_per_AP1B1"], 6)],
        expected=[0.75, 0.6, 0.2, 1.2, 0.4, 2.0])
    out["C1_known_answer"]["pass"] = out["C1_known_answer"]["got"] == out["C1_known_answer"]["expected"]

    g = summarise([mk(40, 0, 0, 25, 500), mk(40, 0, 0, 25, 500)])
    out["C2_zero_case"] = dict(got=[g["pooled_2way_s1b"], g["median_S2_per_AP1B1"]], expected=[0.0, 0.0])
    out["C2_zero_case"]["pass"] = out["C2_zero_case"]["got"] == [0.0, 0.0]

    # a donor at AP1B1 = 19 leaves the medians but stays in the pooled sums
    g = summarise([mk(10, 30, 10, 25, 500), mk(10, 30, 10, 25, 500), mk(10, 30, 10, 19, 500)])
    out["C3_reference_floor"] = dict(n_ratio_donors=g["n_ratio_donors"], n_donors=g["n_donors"],
                                     expected_ratio=2, expected_pooled=3)
    out["C3_reference_floor"]["pass"] = (g["n_ratio_donors"] == 2 and g["n_donors"] == 3)

    # a donor with 19 summed sigma counts leaves both
    g = summarise([mk(10, 30, 10, 25, 500), mk(10, 30, 10, 25, 500), mk(9, 10, 10, 25, 500)])
    out["C4_position_floor"] = dict(n_donors=g["n_donors"], expected=2)
    out["C4_position_floor"]["pass"] = (g["n_donors"] == 2)

    # a donor below the nuclei floor leaves both
    g = summarise([mk(10, 30, 10, 25, 500), mk(10, 30, 10, 25, 500), mk(10, 30, 10, 25, 99)])
    out["C5_nuclei_floor"] = dict(n_donors=g["n_donors"], expected=2)
    out["C5_nuclei_floor"]["pass"] = (g["n_donors"] == 2)
    return out

def main():
    ctrl = controls()
    for name, c in ctrl.items():
        print(f"  control {name}: {'pass' if c['pass'] else 'FAIL'}  {c}")
    if not all(c["pass"] for c in ctrl.values()):
        sys.exit("estimator controls failed; summary not written")
    print("  all estimator controls pass\n")

    cols = ["cohort", "n_donors", "pooled_2way_s1b", "pooled_3way_s1b", "pooled_ap1s3_share",
            "median_S2_per_AP1B1", "median_S1_per_AP1B1", "pooled_3way_sigma_per_AP1B1"]
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for label, path, k, species, by_ct in COHORTS:
            g = summarise(load(path, k, species, by_ct))
            if g is None:
                continue
            w.writerow([label, g["n_donors"],
                        f"{g['pooled_2way_s1b']:.4f}", f"{g['pooled_3way_s1b']:.4f}",
                        f"{g['pooled_ap1s3_share']:.4f}", f"{g['median_S2_per_AP1B1']:.3f}",
                        f"{g['median_S1_per_AP1B1']:.3f}", f"{g['pooled_3way_sigma_per_AP1B1']:.3f}"])
            print(f"  {label:30s} pooled n={g['n_donors']:>3}  ratio n={g['n_ratio_donors']:>3}")
    print(f"\n  wrote {os.path.relpath(OUT, ROOT)}")

if __name__ == "__main__":
    main()
