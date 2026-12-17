import sys, json
sys.path.insert(0,'/home/claude/triage/scripts')
import numpy as np, pandas as pd, anndata as ad
from sigma_share import (scan_csr, share_from_counts, c1_planted, c2_zero, c3_one,
                         c4_floor, c5_gene_completeness, c6_roundtrip, CONTROLS)
for fn in (c1_planted,c2_zero,c3_one,c4_floor):
    if not fn(): raise SystemExit("CONTROL FAIL")
P='/home/claude/triage/data/human_nonneuronal.h5ad'
A=ad.read_h5ad(P,backed='r')
ok,g=c5_gene_completeness(A.var,['AP1S1','AP1S2'],'human_amyg2')
if not ok: raise SystemExit("C5 FAIL")
cols=[g['AP1S1'],g['AP1S2']]
pc=scan_csr(P,'X',cols,A.n_obs)
if not c6_roundtrip(P,'X',cols,pc,'human_amyg2'): raise SystemExit("C6 FAIL")
o=A.obs[['donor_id','cell_type','tissue']].astype(str).copy(); o['s1']=pc[:,0]; o['s2']=pc[:,1]
amy=o[o.tissue.str.contains('amygdal',case=False,na=False)].copy()
print("amygdaloid nuclei used:", sorted(amy.tissue.unique()))
print("cells:", len(amy), "donors:", sorted(amy.donor_id.unique()))
t=amy.groupby(['donor_id','cell_type'],observed=True).agg(n_cells=('s1','size'),AP1S1=('s1','sum'),AP1S2=('s2','sum')).reset_index()
exp=set(map(tuple,amy[['donor_id','cell_type']].drop_duplicates().values)); got=set(map(tuple,t[['donor_id','cell_type']].values))
CONTROLS['C7_group_completeness_human_amyg2']={'n_expected':len(exp),'n_found':len(got),'n_missing':len(exp-got),'pass':not(exp-got)}
if exp-got: raise SystemExit("C7 FAIL")
t['share_AP1S2']=share_from_counts(t.AP1S1.values,t.AP1S2.values)
t.to_csv('/home/claude/triage/results_human_amygdala.csv',index=False)
json.dump(CONTROLS,open('/home/claude/triage/controls_amygdala.json','w'),indent=1)
print("\nALL CONTROLS PASS\n")
tab=t.groupby('cell_type').agg(donors=('share_AP1S2',lambda x:x.notna().sum()),median=('share_AP1S2','median'),cells=('n_cells','sum'))
print("=== HUMAN amygdala (Siletti, non-neuronal object)")
print(tab[tab.donors>0].sort_values('median',ascending=False).round(4).to_string())
p=t.pivot_table(index='donor_id',columns='cell_type',values='share_AP1S2')
OPC='oligodendrocyte precursor cell'; OLI='oligodendrocyte'
if OPC in p.columns and OLI in p.columns:
    d=p[[OPC,OLI]].dropna(); x=d[OLI]-d[OPC]
    print(f"\nOPC->oligo paired: {int((x>0).sum())}/{len(x)} positive, median {x.median():+.4f}")
    print(d.round(4).to_string())
