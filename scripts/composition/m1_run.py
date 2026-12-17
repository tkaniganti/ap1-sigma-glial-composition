import sys, json
sys.path.insert(0,'/home/claude/triage/scripts')
import numpy as np, pandas as pd, anndata as ad
from sigma_share import (scan_csr, share_from_counts, c1_planted, c2_zero, c3_one,
                         c4_floor, c5_gene_completeness, c6_roundtrip,
                         c7_group_completeness, CONTROLS)

for fn in (c1_planted, c2_zero, c3_one, c4_floor):
    if not fn(): raise SystemExit(f"CONTROL FAIL {fn.__name__}")

def run(path, label, symbols=('AP1S1','AP1S2')):
    s1,s2 = symbols
    A = ad.read_h5ad(path, backed='r')
    ok,g = c5_gene_completeness(A.raw.var, [s1,s2], label)
    if not ok: raise SystemExit(f"C5 FAIL {label}: {CONTROLS['C5_gene_completeness_'+label]}")
    cols=[g[s1],g[s2]]
    pc = scan_csr(path,'raw/X',cols,A.n_obs)
    if not c6_roundtrip(path,'raw/X',cols,pc,label): raise SystemExit(f"C6 FAIL {label}")
    obs = A.obs[['donor_id','cell_type','sex']].astype(str).copy()
    obs['s1']=pc[:,0]; obs['s2']=pc[:,1]
    t = obs.groupby(['donor_id','cell_type'],observed=True).agg(
        n_cells=('s1','size'), AP1S1=('s1','sum'), AP1S2=('s2','sum'), sex=('sex','first')).reset_index()
    if not c7_group_completeness(set(map(tuple,t[['donor_id','cell_type']].values)), obs, label):
        raise SystemExit(f"C7 FAIL {label}")
    t['share_AP1S2']=share_from_counts(t.AP1S1.values,t.AP1S2.values)
    t['dataset']=label
    return t

res = pd.concat([run('/home/claude/triage/data/macaque_m1.h5ad','macaque_M1'),
                 run('/home/claude/triage/data/human_m1.h5ad','human_M1')], ignore_index=True)
res.to_csv('/home/claude/triage/results_m1_share.csv', index=False)
json.dump(CONTROLS, open('/home/claude/triage/controls_m1.json','w'), indent=1)
print("ALL CONTROLS PASS\n")

OPC='oligodendrocyte precursor cell'; OLI='oligodendrocyte'
for lab in ['macaque_M1','human_M1']:
    s=res[res.dataset==lab]
    p=s.pivot_table(index=['donor_id','sex'],columns='cell_type',values='share_AP1S2')
    d=p[[OPC,OLI]].dropna(); d['diff']=d[OLI]-d[OPC]
    x=d['diff']
    print(f"=== {lab}: {len(x)} donors clear the floor for both labels")
    print(f"    {int((x>0).sum())}/{len(x)} positive, median {x.median():+.4f}, range {x.min():+.4f} to {x.max():+.4f}")
    print(f"    OPC median {d[OPC].median():.4f} | oligodendrocyte median {d[OLI].median():.4f}")
    if d.reset_index().sex.nunique()>1:
        print("    by sex:"); print(d.reset_index().groupby('sex')['diff'].agg(['count','median']).round(4).to_string().replace('\n','\n    '))
    print()
