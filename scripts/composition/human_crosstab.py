import anndata as ad, pandas as pd
A = ad.read_h5ad('/home/claude/triage/data/human_mtg.h5ad', backed='r')
obs = A.obs
print("n_cells", A.n_obs, "n_genes", A.n_vars)
d = obs[['donor_id','cell_type','assay','suspension_type','sex','is_primary_data']].astype(str)
print("\nDonor table (assay x sex):")
print(d.groupby(['donor_id','assay','sex'], observed=True).size().to_string())
sub = d[d['assay']=="10x 3' v3"]
print(f"\n10x 3' v3 subset: {len(sub)} cells, {sub.donor_id.nunique()} donors")
ct = pd.crosstab(sub['cell_type'], sub['donor_id'])
ct.to_csv('/home/claude/triage/results_human_crosstab_10xv3.csv')
glia = [i for i in ct.index if any(k in i.lower() for k in ['oligodendrocyte','astrocyte'])]
inter = [i for i in ct.index if any(k in i.lower() for k in ['lamp5','vip','sncg','pvalb','sst','ganglionic'])]
print("\nGLIAL:"); print(ct.loc[glia].to_string())
print("\nINTERNEURON:"); print(ct.loc[inter].to_string())
