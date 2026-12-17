import sys, json
sys.path.insert(0,'/home/claude/triage/scripts')
import numpy as np, pandas as pd, anndata as ad
from sigma_share import (scan_csr, share_from_counts, c1_planted, c2_zero, c3_one,
                         c4_floor, c5_gene_completeness, c6_roundtrip, CONTROLS)
for fn in (c1_planted,c2_zero,c3_one,c4_floor):
    if not fn(): raise SystemExit(f"CONTROL FAIL {fn.__name__}")
P='/home/claude/triage/data/zebrahub.h5ad'
A=ad.read_h5ad(P,backed='r')
ok,g=c5_gene_completeness(A.raw.var,['AP1S1','ap1s2'],'zebrahub')
if not ok: raise SystemExit(f"C5 FAIL {CONTROLS['C5_gene_completeness_zebrahub']}")
cols=[g['AP1S1'],g['ap1s2']]
print('rows used:', list(A.raw.var.index[cols]))
pc=scan_csr(P,'raw/X',cols,A.n_obs)
if not c6_roundtrip(P,'raw/X',cols,pc,'zebrahub'): raise SystemExit("C6 FAIL")
obs=A.obs[['donor_id','cell_type','timepoint']].astype(str).copy()
obs['ap1s1']=pc[:,0]; obs['ap1s2']=pc[:,1]
tot=obs.groupby('cell_type').agg(n_cells=('ap1s1','size'),ap1s1=('ap1s1','sum'),ap1s2=('ap1s2','sum'))
tot['position_counts']=tot.ap1s1+tot.ap1s2
tot['share_pooled']=share_from_counts(tot.ap1s1.values,tot.ap1s2.values)
tot=tot.sort_values('position_counts',ascending=False)
print("\n=== pooled over all 40 donors, top 16 by position counts")
print(tot.head(16).round(4).to_string())
g2=obs.groupby(['donor_id','cell_type'],observed=True).agg(n_cells=('ap1s1','size'),ap1s1=('ap1s1','sum'),ap1s2=('ap1s2','sum')).reset_index()
g2['share_AP1S2']=share_from_counts(g2.ap1s1.values,g2.ap1s2.values)
g2.to_csv('/home/claude/triage/results_zebrahub_share.csv',index=False)
json.dump(CONTROLS,open('/home/claude/triage/controls_zebrahub.json','w'),indent=1)
print("\nALL CONTROLS PASS")
s=g2.groupby('cell_type').agg(donors_scored=('share_AP1S2',lambda x:x.notna().sum()),median=('share_AP1S2','median'))
print("\n=== donors clearing the 20-count floor")
print(s[s.donors_scored>0].sort_values('donors_scored',ascending=False).round(4).to_string())
