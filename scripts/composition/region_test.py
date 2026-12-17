import sys, json
sys.path.insert(0,'/home/claude/triage/scripts')
import numpy as np, pandas as pd, anndata as ad, h5py
from sigma_share import (scan_csr, share_from_counts, c1_planted, c2_zero, c3_one,
                         c4_floor, c5_gene_completeness, c6_roundtrip, CONTROLS)

for fn in (c1_planted, c2_zero, c3_one, c4_floor):
    if not fn(): raise SystemExit(f"CONTROL FAIL {fn.__name__}")

P='/home/claude/triage/data/human_nonneuronal.h5ad'
f=h5py.File(P,'r'); grp = 'raw/X' if 'raw' in f else 'X'
dat=f[grp]['data'][0:200000]
print(f"matrix {grp}: all_integer={np.allclose(dat,np.round(dat))} min={dat.min()} max={dat.max()}")
f.close()
A=ad.read_h5ad(P,backed='r')
var = A.raw.var if grp=='raw/X' else A.var
ok,g = c5_gene_completeness(var,['AP1S1','AP1S2'],'human_atlas')
if not ok: raise SystemExit(f"C5 FAIL: {CONTROLS['C5_gene_completeness_human_atlas']}")
cols=[g['AP1S1'],g['AP1S2']]
pc = scan_csr(P,grp,cols,A.n_obs)
if not c6_roundtrip(P,grp,cols,pc,'human_atlas'): raise SystemExit("C6 FAIL")

obs=A.obs[['donor_id','cell_type','tissue','sex']].astype(str).copy()
obs['AP1S1']=pc[:,0]; obs['AP1S2']=pc[:,1]
REG={'primary motor cortex':'M1','middle temporal gyrus':'MTG'}
sub=obs[obs.tissue.isin(REG)].copy(); sub['region']=sub.tissue.map(REG)
print(f"\ncells in M1 + MTG: {len(sub)}; donors {sorted(sub.donor_id.unique())}")
print(sub.groupby(['region','donor_id']).size().to_string())

t=sub.groupby(['region','donor_id','cell_type'],observed=True).agg(
    n_cells=('AP1S1','size'),AP1S1=('AP1S1','sum'),AP1S2=('AP1S2','sum'),sex=('sex','first')).reset_index()
# completeness: every (region,donor,cell_type) in the filtered obs must be present
exp=set(map(tuple,sub[['region','donor_id','cell_type']].drop_duplicates().values))
got=set(map(tuple,t[['region','donor_id','cell_type']].values))
CONTROLS['C7_group_completeness_human_atlas']={'n_expected':len(exp),'n_found':len(got),'n_missing':len(exp-got),'pass':len(exp-got)==0}
if exp-got: raise SystemExit("C7 FAIL")
t['share_AP1S2']=share_from_counts(t.AP1S1.values,t.AP1S2.values)
t.to_csv('/home/claude/triage/results_human_region.csv',index=False)
json.dump(CONTROLS,open('/home/claude/triage/controls_region.json','w'),indent=1)
print("\nALL CONTROLS PASS\n")

OPC='oligodendrocyte precursor cell'; COP='committed oligodendrocyte precursor'; OLI='oligodendrocyte'
for reg in ['M1','MTG']:
    p=t[t.region==reg].pivot_table(index=['donor_id','sex'],columns='cell_type',values='share_AP1S2')
    have=[c for c in [OPC,COP,OLI] if c in p.columns]
    print(f"=== {reg}"); print(p[have].round(4).to_string())
    if OPC in p.columns and OLI in p.columns:
        d=p[[OPC,OLI]].dropna(); x=d[OLI]-d[OPC]
        print(f"    OPC->oligo: {int((x>0).sum())}/{len(x)} positive, median {x.median():+.4f}")
    print()
