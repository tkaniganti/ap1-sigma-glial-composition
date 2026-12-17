"""Reproduce the SEA-AD AP-1 slot composition analysis end to end.

Needs: cellxgene_census, pandas, numpy, scipy, and network access to CZ CELLxGENE Census.

Run:   python reproduce_seaad_ap1_composition.py [path/to/seaad_odc_per_donor_results.csv]

The optional argument is the author's deposited per-donor file (in the v1.1.7 Zenodo archive).
Given it, the script reproduces the exact 82-donor cohort and runs the published control,
which requires Mann-Whitney U = 776.0 and raises AssertionError otherwise. Without it the script
still runs, on a nuclei-floor cohort that may differ by a donor or two, and says so.
"""
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, wilcoxon
import cellxgene_census

CENSUS_VERSION = "2025-11-08"
ASSAY_FILTER = 'assay == "10x 3\' v3"'   # SEA-AD is 10x 3' v3 plus 10x multiome; keep v3 only
GENES = ["AP1B1", "AP1G1", "AP1G2", "AP1M1", "AP1M2", "AP1S1", "AP1S2", "AP1S3"]
YOUNG_ALLEN = {"H18.30.002", "H19.30.001", "H19.30.002"}
SIGMA = ["AP1S1", "AP1S2", "AP1S3"]


def share(a, b):
    """Paralog a as a fraction of the a+b pair. The numerator is the paralog named."""
    return a / (a + b)


def estimator_controls():
    assert share(1.0, 0.0) == 1.0, "share estimator failed the all-minor case"
    assert share(0.0, 1.0) == 0.0, "share estimator failed the zero case"
    assert abs(share(2.0, 2.0) - 0.5) < 1e-12, "share estimator failed the equal case"
    print("estimator controls (1.0 / 0.0 / 0.5): PASS")


def pull(census, dataset_ids, tag):
    ids = "', '".join(dataset_ids)
    adata = cellxgene_census.get_anndata(
        census,
        organism="Homo sapiens",
        X_name="raw",
        obs_value_filter="dataset_id in ['" + ids + "'] and " + ASSAY_FILTER,
        var_value_filter="feature_name in " + str(GENES),
        obs_column_names=["donor_id"],
        var_column_names=["feature_name"],
    )
    matrix = adata.X.tocsc() if sp.issparse(adata.X) else sp.csc_matrix(adata.X)
    frame = pd.DataFrame({"donor_id": adata.obs["donor_id"].values})
    for j, name in enumerate(adata.var["feature_name"].values):
        frame[name] = np.asarray(matrix[:, j].todense()).ravel()
    print("%s: %s nuclei pulled (every donor in these datasets, before the cohort restriction)"
          % (tag, format(adata.n_obs, ",")))
    agg = {g + "_" + tag: (g, "sum") for g in GENES}
    agg[tag + "_nuclei"] = ("donor_id", "size")
    return frame.groupby("donor_id", observed=True).agg(**agg).reset_index()


def main():
    deposit = sys.argv[1] if len(sys.argv) > 1 else None
    estimator_controls()

    census = cellxgene_census.open_soma(census_version=CENSUS_VERSION)
    datasets = census["census_info"]["datasets"].read().concat().to_pandas()
    sea = datasets[datasets["collection_name"].str.contains("SEA-AD", case=False, na=False)]

    def ids_for(pattern, expected=2):
        hit = sea["dataset_title"].str.contains(pattern, case=False, regex=True, na=False)
        ids = sea[hit].dataset_id.tolist()
        assert len(ids) == expected, (
            "expected %d SEA-AD datasets matching %r in Census %s, found %d: %s"
            % (expected, pattern, CENSUS_VERSION, len(ids), sea[hit].dataset_title.tolist()))
        return ids

    odc = pull(census, ids_for(r"^Oligodendrocyte"), "odc")
    opc = pull(census, ids_for(r"^OPC"), "opc")
    k = odc.merge(opc, on="donor_id")

    if deposit:
        ref = pd.read_csv(deposit)
        keep = set(ref.donor_id) - YOUNG_ALLEN
        k = k[k.donor_id.isin(keep)].merge(ref[["donor_id", "disease"]], on="donor_id")
        print("cohort: n = %d donors (deposit donor list, young-Allen donors removed)" % len(k))
    else:
        k = k[(~k.donor_id.isin(YOUNG_ALLEN)) & (k.odc_nuclei >= 50) & (k.opc_nuclei >= 50)]
        print("cohort: n = %d donors (nuclei floor; no deposit file, so disease labels are absent)" % len(k))

    print("cohort nuclei: odc %s | opc %s  (the counts reported in the manuscript Methods)"
          % (format(int(k.odc_nuclei.sum()), ","), format(int(k.opc_nuclei.sum()), ",")))

    for ct in ("opc", "odc"):
        sig = sum(k[g + "_" + ct] for g in SIGMA)
        for g in SIGMA:
            k[g + "_sigfrac_" + ct] = k[g + "_" + ct] / sig
        k["gamma1_" + ct] = share(k["AP1G1_" + ct], k["AP1G2_" + ct])   # AP1G1 encodes gamma-1
        k["mu1b_" + ct] = share(k["AP1M2_" + ct], k["AP1M1_" + ct])     # AP1M2 encodes mu-1B
        k["sigma1b_" + ct] = share(k["AP1S2_" + ct], k["AP1S1_" + ct])

    print("")
    print("=== OPC -> oligodendrocyte, paired ===")
    slots = [("sigma1B share AP1S2/(AP1S1+AP1S2)", "sigma1b_odc", "sigma1b_opc"),
             ("gamma1  share AP1G1/(AP1G1+AP1G2)", "gamma1_odc", "gamma1_opc"),
             ("mu1B    share AP1M2/(AP1M1+AP1M2)", "mu1b_odc", "mu1b_opc"),
             ("sigma1B 3-way AP1S2/(S1+S2+S3)   ", "AP1S2_sigfrac_odc", "AP1S2_sigfrac_opc")]
    for name, a, b in slots:
        d = k[a] - k[b]
        W, p = wilcoxon(k[a], k[b])
        print("  %s: %.4f -> %.4f  delta %+.4f  %d/%d up  W=%.0f p=%.2e"
              % (name, k[b].median(), k[a].median(), d.median(), int((d > 0).sum()), len(d), W, p))

    print("")
    print("=== sigma slot, three-way composition ===")
    for g in SIGMA:
        a, b = k[g + "_sigfrac_odc"], k[g + "_sigfrac_opc"]
        d = a - b
        W, p = wilcoxon(a, b)
        print("  %s: %.4f -> %.4f  delta %+.4f  %d/%d up  W=%.0f p=%.2e"
              % (g, b.median(), a.median(), d.median(), int((d > 0).sum()), len(d), W, p))

    if deposit:
        print("")
        print("=== published controls: aged normal vs dementia, oligodendrocyte ===")
        for label, col, pub in (("sigma1B", "sigma1b_odc", 776.0), ("gamma1 ", "gamma1_odc", 767.0)):
            normal = k[k.disease == "normal"][col]
            dementia = k[k.disease == "dementia"][col]
            U, p = mannwhitneyu(normal, dementia, alternative="two-sided")
            print("  %s: normal n=%d median %.4f | dementia n=%d median %.4f | U=%.1f p=%.4f"
                  % (label, len(normal), normal.median(), len(dementia), dementia.median(), U, p))
            assert abs(U - pub) < 1e-9, (
                "CONTROL FAILED for %s: expected the published U = %.1f, got %r" % (label, pub, U))
        print("  both controls PASSED (U = 776.0 and U = 767.0 as published)")
    else:
        print("")
        print("No deposit file given, so the published U = 776.0 and U = 767.0 controls did not run.")

    k.to_csv("seaad_ap1_slot_composition_reproduced.csv", index=False)
    print("")
    print("wrote seaad_ap1_slot_composition_reproduced.csv")


if __name__ == "__main__":
    main()
