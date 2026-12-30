#!/usr/bin/env python3
"""
Recompute every reported statistic in the manuscript from the archived donor-level
tables and assert exact agreement with the printed value.

Provenance is emitted here, at the moment each number is computed, as
(claim, printed value, recomputed value, source file, filter rule). It is not
reconstructed afterwards by matching printed values against the archive: across
roughly 227,000 numeric cells almost any three-decimal value occurs somewhere, so
post-hoc matching attributes numbers to unrelated files.

Writes data/verification/manuscript_claim_provenance.csv and exits non-zero if any
claim disagrees with the manuscript at the precision printed.

Run from the archive root:  python3 scripts/verify_manuscript_claims.py
"""
import csv, os, sys
from statistics import median

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUTDIR = os.path.join(ROOT, "data", "verification")
OUT = os.path.join(OUTDIR, "manuscript_claim_provenance.csv")

NUCLEI_FLOOR = 100   # mature oligodendrocytes per donor or unit
POS_FLOOR = 20       # summed AP1S1 + AP1S2 counts per donor or unit
REF_FLOOR = 20       # AP1B1 counts, for per-AP1B1 ratios only


def load(relpath):
    with open(os.path.join(ROOT, relpath), newline="") as fh:
        return list(csv.DictReader(fh))


def num(row, *names):
    for n in names:
        if n in row and row[n] not in ("", "NA", "NaN", None):
            try:
                return float(row[n])
            except ValueError:
                return None
    return None


def passes(row, n_key, s1_key, s2_key):
    n = num(row, n_key)
    a, b = num(row, s1_key), num(row, s2_key)
    if None in (n, a, b):
        return False
    return n >= NUCLEI_FLOOR and (a + b) >= POS_FLOOR


def shares(rows, n_key, s1_key, s2_key, share_key=None):
    out = []
    for r in rows:
        if not passes(r, n_key, s1_key, s2_key):
            continue
        v = num(r, share_key) if share_key else None
        if v is None:
            a, b = num(r, s1_key), num(r, s2_key)
            v = b / (a + b) if (a + b) else None
        if v is not None:
            out.append(v)
    return out


# --------------------------------------------------------------------------
# Estimator controls: constructed data whose true answer is known, including a
# zero case. These run before any claim is checked; a failure stops the script.
# --------------------------------------------------------------------------
def controls():
    res = {}
    mk = lambda n, s1, s2: {"n": n, "s1": s1, "s2": s2}
    rows = [mk(500, 10, 30), mk(500, 30, 10), mk(500, 20, 20)]
    got = shares(rows, "n", "s1", "s2")
    res["C1_known_shares"] = (sorted(round(x, 6) for x in got) == [0.25, 0.5, 0.75],
                              sorted(round(x, 6) for x in got), [0.25, 0.5, 0.75])
    res["C2_known_median"] = (round(median(got), 6) == 0.5, round(median(got), 6), 0.5)

    zero = shares([mk(500, 40, 0), mk(500, 40, 0)], "n", "s1", "s2")
    res["C3_zero_case"] = (zero == [0.0, 0.0], zero, [0.0, 0.0])

    below = shares([mk(99, 10, 30), mk(500, 10, 30)], "n", "s1", "s2")
    res["C4_nuclei_floor"] = (len(below) == 1, len(below), 1)

    thin = shares([mk(500, 9, 10), mk(500, 10, 30)], "n", "s1", "s2")
    res["C5_sigma_floor"] = (len(thin) == 1, len(thin), 1)
    return res


# --------------------------------------------------------------------------
# Claim registry. Each entry recomputes one printed value from one archived file
# under one stated filter rule.
# --------------------------------------------------------------------------
def mouse_census(ds_prefix):
    rows = [r for r in load("data/expression/mouse_census_10x_nuclear_odc.csv")
            if r["dataset_id"].startswith(ds_prefix)]
    return [r for r in rows
            if num(r, "nuclei") >= NUCLEI_FLOOR and num(r, "tot") >= POS_FLOOR]


def mc_stat(ds_prefix, stat):
    v = sorted(num(r, "share") for r in mouse_census(ds_prefix))
    return {"n": len(v), "median": median(v) if v else None,
            "min": v[0] if v else None, "max": v[-1] if v else None}[stat]


def master(species, region, stat):
    rows = [r for r in load("data/composition/report_tables/master_shares.csv")
            if r["cell_type"] == "oligodendrocyte" and r["species"] == species
            and (region is None or r["region"] == region)]
    v = sorted(shares(rows, "n_cells", "AP1S1", "AP1S2", "share_AP1S2"))
    return {"n": len(v), "median": median(v) if v else None,
            "min": v[0] if v else None, "max": v[-1] if v else None}[stat]


def sexrow(cohort_prefix, sex, field):
    for r in load("data/expression/sex_stratified_odc_summary.csv"):
        if r["cohort"].startswith(cohort_prefix) and r["sex"] == sex:
            return num(r, field)
    return None


def threeway(cohort_prefix, field):
    for r in load("data/expression/threeway_ap1s3_and_per_ap1b1_summary.csv"):
        if r["cohort"].startswith(cohort_prefix):
            return num(r, field)
    return None


def _figclass():
    """Tissue classifiers imported from the figure script, so panel a's region
    definition has exactly one definition in the archive."""
    import importlib.util
    sp = importlib.util.spec_from_file_location(
        "_bf3", os.path.join(ROOT, "scripts/figures/build_figure3_rev32.py"))
    mod = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(mod)
    return mod.classify_human_tissue, mod.classify_mouse_tissue


def href(stat):
    hc, _ = _figclass()
    rows = load("data/expression/census_nonseaad_nuclear_reference.csv")
    if stat == "n_all":
        return len(rows)
    if stat == "n_datasets":
        return len({r["dataset_id"] for r in rows})
    v = sorted(num(r, "sigma1b_share") for r in rows if hc(r["tissue"]) == "Cortex")
    return {"n": len(v), "min": v[0], "max": v[-1]}[stat]


def mref(stat):
    _, mc = _figclass()
    rows = [r for r in load("data/expression/mouse_census_10x_nuclear_odc.csv")
            if num(r, "tot") >= POS_FLOOR and num(r, "nuclei") >= NUCLEI_FLOOR]
    if stat == "n_all":
        return len(rows)
    if stat == "n_datasets":
        return len({r["dataset_id"] for r in rows})
    v = sorted(num(r, "share") for r in rows if mc(r["tissue"]) == "Cortex")
    return {"n": len(v), "min": v[0], "max": v[-1]}[stat]


MC = "data/expression/mouse_census_10x_nuclear_odc.csv"
MS = "data/composition/report_tables/master_shares.csv"
HR = "data/expression/census_nonseaad_nuclear_reference.csv"
MRF = "data/expression/mouse_census_10x_nuclear_odc.csv"
SX = "data/expression/sex_stratified_odc_summary.csv"
TW = "data/expression/threeway_ap1s3_and_per_ap1b1_summary.csv"
FLOOR_RULE = "cell_type == oligodendrocyte, n_cells >= 100, AP1S1 + AP1S2 >= 20"

CLAIMS = [
 # id, claim text, printed, decimals, source file, filter rule, compute
 ("M01", "Mouse cerebellum, units passing floor", 6, 0, MC,
  "dataset_id e0ed3c55; nuclei >= 100 and tot >= 20", lambda: mc_stat("e0ed3c55", "n")),
 ("M02", "Mouse cerebellum, median sigma1B share", 0.3951, 4, MC,
  "dataset_id e0ed3c55; " + FLOOR_RULE, lambda: mc_stat("e0ed3c55", "median")),
 ("M03", "Mouse cerebellum, minimum share", 0.3153, 4, MC,
  "dataset_id e0ed3c55", lambda: mc_stat("e0ed3c55", "min")),
 ("M04", "Mouse cerebellum, maximum share", 0.4595, 4, MC,
  "dataset_id e0ed3c55", lambda: mc_stat("e0ed3c55", "max")),
 ("M05", "Mouse whole brain, units", 4, 0, MC,
  "dataset_id 3bbb6cf9", lambda: mc_stat("3bbb6cf9", "n")),
 ("M06", "Mouse whole brain, median share", 0.5589, 4, MC,
  "dataset_id 3bbb6cf9; " + FLOOR_RULE, lambda: mc_stat("3bbb6cf9", "median")),
 ("M07", "Mouse whole brain, minimum share", 0.4521, 4, MC,
  "dataset_id 3bbb6cf9", lambda: mc_stat("3bbb6cf9", "min")),
 ("M08", "Mouse whole brain, maximum share", 0.5951, 4, MC,
  "dataset_id 3bbb6cf9", lambda: mc_stat("3bbb6cf9", "max")),
 ("M09", "Mouse hypothalamus, pooled unit share", 0.5585, 4, MC,
  "dataset_id dbb4e1ed", lambda: mc_stat("dbb4e1ed", "median")),
 ("M10", "Mouse cortical dataset 1229ecc2, units", 10, 0, MC,
  "dataset_id 1229ecc2", lambda: mc_stat("1229ecc2", "n")),
 ("M11", "Mouse cortical dataset 1229ecc2, median", 0.3244, 4, MC,
  "dataset_id 1229ecc2; " + FLOOR_RULE, lambda: mc_stat("1229ecc2", "median")),
 ("M12", "Mouse cortical dataset 12990215, units", 8, 0, MC,
  "dataset_id 12990215", lambda: mc_stat("12990215", "n")),
 ("M13", "Mouse cortical dataset 12990215, median", 0.3054, 4, MC,
  "dataset_id 12990215; " + FLOOR_RULE, lambda: mc_stat("12990215", "median")),
 ("M14", "Yao 2021 M1 clean 10x v3 constituent, units", 12, 0, MC,
  "dataset_id 35081d47 (the manuscript cites the same 12 donors as a9affc92)",
  lambda: mc_stat("35081d47", "n")),
 ("M15", "Yao 2021 M1 clean 10x v3 constituent, median", 0.3369, 4, MC,
  "dataset_id 35081d47; " + FLOOR_RULE, lambda: mc_stat("35081d47", "median")),

 ("S01", "Macaque temporal cortex ODC, donors", 3, 0, MS,
  "species macaque, region temporal cortex; " + FLOOR_RULE,
  lambda: master("macaque", "temporal cortex", "n")),
 ("S02", "Macaque temporal cortex ODC, median", 0.8678, 4, MS,
  "species macaque, region temporal cortex; " + FLOOR_RULE,
  lambda: master("macaque", "temporal cortex", "median")),
 ("S03", "Rat amygdala ODC, units", 19, 0, MS,
  "species rat, region amygdala; " + FLOOR_RULE,
  lambda: master("rat", "amygdala", "n")),
 ("S04", "Rat amygdala ODC, median", 0.2730, 4, MS,
  "species rat, region amygdala; " + FLOOR_RULE,
  lambda: master("rat", "amygdala", "median")),
 ("S05", "Mouse primary motor cortex ODC, units", 12, 0, MS,
  "species mouse, region primary motor cortex; " + FLOOR_RULE,
  lambda: master("mouse", "primary motor cortex", "median") and
          master("mouse", "primary motor cortex", "n")),
 ("S06", "Mouse primary motor cortex ODC, median", 0.3369, 4, MS,
  "species mouse, region primary motor cortex; " + FLOOR_RULE,
  lambda: master("mouse", "primary motor cortex", "median")),

 ("X01", "SEA-AD female donors", 50, 0, SX, "cohort Human SEA-AD aged, sex Female",
  lambda: sexrow("Human SEA-AD", "Female", "n_donors")),
 ("X02", "SEA-AD female median sigma1B", 0.9102, 4, SX, "cohort Human SEA-AD aged, sex Female",
  lambda: sexrow("Human SEA-AD", "Female", "median_sigma1b")),
 ("X03", "SEA-AD male donors", 32, 0, SX, "cohort Human SEA-AD aged, sex Male",
  lambda: sexrow("Human SEA-AD", "Male", "n_donors")),
 ("X04", "SEA-AD male median sigma1B", 0.8988, 4, SX, "cohort Human SEA-AD aged, sex Male",
  lambda: sexrow("Human SEA-AD", "Male", "median_sigma1b")),
 ("X05", "Macaque M1 female median", 0.8512, 4, SX, "cohort Macaque M1, sex Female",
  lambda: sexrow("Macaque M1", "Female", "median_sigma1b")),
 ("X06", "Macaque M1 male median", 0.8451, 4, SX, "cohort Macaque M1, sex Male",
  lambda: sexrow("Macaque M1", "Male", "median_sigma1b")),
 ("X07", "Mouse M1 female median", 0.3176, 4, SX, "cohort Mouse BICCN M1, sex Female",
  lambda: sexrow("Mouse BICCN M1", "Female", "median_sigma1b")),
 ("X08", "Mouse M1 male median", 0.3509, 4, SX, "cohort Mouse BICCN M1, sex Male",
  lambda: sexrow("Mouse BICCN M1", "Male", "median_sigma1b")),

 ("T01", "SEA-AD pooled two-way share", 0.9023, 4, TW, "cohort Human SEA-AD",
  lambda: threeway("Human SEA-AD", "pooled_2way_s1b")),
 ("T02", "SEA-AD pooled three-way share", 0.8272, 4, TW, "cohort Human SEA-AD",
  lambda: threeway("Human SEA-AD", "pooled_3way_s1b")),
 ("T03", "Allen MTG pooled two-way share", 0.8414, 4, TW, "cohort Human Allen MTG",
  lambda: threeway("Human Allen MTG", "pooled_2way_s1b")),
 ("T04", "Allen MTG pooled three-way share", 0.7802, 4, TW, "cohort Human Allen MTG",
  lambda: threeway("Human Allen MTG", "pooled_3way_s1b")),
 ("T05", "Allen MTG pooled sigma per AP1B1", 4.755, 3, TW, "cohort Human Allen MTG",
  lambda: threeway("Human Allen MTG", "pooled_3way_sigma_per_AP1B1")),
 ("T06", "Macaque M1 pooled two-way share", 0.8621, 4, TW, "cohort Macaque M1",
  lambda: threeway("Macaque M1", "pooled_2way_s1b")),
 ("T07", "Macaque M1 pooled three-way share", 0.8287, 4, TW, "cohort Macaque M1",
  lambda: threeway("Macaque M1", "pooled_3way_s1b")),
 ("T08", "Macaque M1 pooled sigma per AP1B1", 3.914, 3, TW, "cohort Macaque M1",
  lambda: threeway("Macaque M1", "pooled_3way_sigma_per_AP1B1")),
 ("T09", "Macaque M1 donors passing the floor", 53, 0, TW, "cohort Macaque M1",
  lambda: threeway("Macaque M1", "n_donors")),
 ("T10", "Mouse M1 pooled three-way share", 0.3396, 4, TW, "cohort Mouse M1",
  lambda: threeway("Mouse M1", "pooled_3way_s1b")),
 ("T11", "Mouse M1 pooled sigma per AP1B1", 1.870, 3, TW, "cohort Mouse M1",
  lambda: threeway("Mouse M1", "pooled_3way_sigma_per_AP1B1")),
 # Fig 2a caption (the dotted lines and the non-overlap statement)
 ("F01", "Human nuclear ODC reference units", 1982, 0, HR,
  "all rows of the cleaned reference", lambda: href("n_all")),
 ("F02", "Human reference datasets", 134, 0, HR,
  "distinct dataset_id", lambda: href("n_datasets")),
 ("F03", "Human cortical units", 1676, 0, HR,
  "classify_human_tissue == Cortex", lambda: href("n")),
 ("F04", "Human cortical minimum (upper dotted line)", 0.576, 3, HR,
  "classify_human_tissue == Cortex; minimum sigma1b_share", lambda: href("min")),
 ("F05", "Mouse 10x nuclear ODC units passing floors", 41, 0, MRF,
  "nuclei >= 100 and tot >= 20", lambda: mref("n_all")),
 ("F06", "Mouse datasets", 6, 0, MRF,
  "nuclei >= 100 and tot >= 20; distinct dataset_id", lambda: mref("n_datasets")),
 ("F07", "Mouse cortical units", 30, 0, MRF,
  "classify_mouse_tissue == Cortex; " + FLOOR_RULE, lambda: mref("n")),
 ("F08", "Mouse cortical minimum", 0.216, 3, MRF,
  "classify_mouse_tissue == Cortex; minimum share", lambda: mref("min")),
 ("F09", "Mouse cortical maximum (lower dotted line)", 0.449, 3, MRF,
  "classify_mouse_tissue == Cortex; maximum share", lambda: mref("max")),
]


def main():
    print("Estimator controls")
    ctrl = controls()
    for name, (ok, got, want) in ctrl.items():
        print("  %-18s %-4s got %s expected %s" % (name, "pass" if ok else "FAIL", got, want))
    if not all(ok for ok, _, _ in ctrl.values()):
        sys.exit("estimator controls failed; no claim was checked")

    os.makedirs(OUTDIR, exist_ok=True)
    bad = []
    print("\nClaims")
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["claim_id", "claim", "printed_value", "recomputed_value",
                    "source_file", "filter_rule", "agrees"])
        for cid, text, printed, nd, src, rule, fn in CLAIMS:
            try:
                got = fn()
            except Exception as exc:
                got, agrees = None, False
                print("  %-5s ERROR %s" % (cid, exc))
            if got is None:
                agrees = False
            else:
                agrees = round(float(got), nd) == round(float(printed), nd)
            w.writerow([cid, text, printed,
                        ("%%.%df" % nd) % got if got is not None else "",
                        src, rule, "yes" if agrees else "NO"])
            if not agrees:
                bad.append((cid, text, printed, got))
            print("  %-5s %-3s %-46s printed %-10s recomputed %s"
                  % (cid, "ok" if agrees else "NO", text[:46], printed,
                     ("%%.%df" % nd) % got if got is not None else "none"))

    print("\n%d of %d claims agree with the manuscript at the precision printed."
          % (len(CLAIMS) - len(bad), len(CLAIMS)))
    print("provenance written to %s" % os.path.relpath(OUT, ROOT))
    if bad:
        print("\nDISAGREEMENTS")
        for cid, text, printed, got in bad:
            print("  %s %s: manuscript %s, archive %s" % (cid, text, printed, got))
        sys.exit(1)


if __name__ == "__main__":
    main()
