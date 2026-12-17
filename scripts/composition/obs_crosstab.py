import sys, json
import anndata as ad
import pandas as pd

path = sys.argv[1]
label = sys.argv[2]
out = sys.argv[3]

A = ad.read_h5ad(path, backed='r')
obs = A.obs
print(f"[{label}] n_cells={A.n_obs} n_genes={A.n_vars}")
print(f"[{label}] obs columns: {list(obs.columns)}")

for c in ['donor_id','cell_type','assay','suspension_type','is_primary_data','sex','tissue','development_stage','disease']:
    if c in obs.columns:
        v = obs[c].astype(str)
        u = sorted(v.unique())
        print(f"[{label}] {c}: n={len(u)} -> {u[:25]}")

ct = pd.crosstab(obs['cell_type'].astype(str), obs['donor_id'].astype(str))
ct.to_csv(out)
print(f"\n[{label}] cell_type x donor cross-tab written to {out}")
print(ct.to_string())
