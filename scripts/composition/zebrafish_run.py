import sys, json
sys.path.insert(0,'/home/claude/triage/scripts')
import numpy as np, pandas as pd, anndata as ad
from sigma_share import (scan_csr, share_from_counts, c1_planted, c2_zero, c3_one,
                         c4_floor, c6_roundtrip, CONTROLS)

for fn in (c1_planted,c2_zero,c3_one,c4_floor):
    if not fn(): raise SystemExit(f"CONTROL FAIL {fn.__name__}")

P='/home/claude/triage/data/zebrafish_atlas.h5ad'
A=ad.read_h5ad(P,backed='r')
v=A.var
# resolve by gene_short_name, and check completeness directly
gs=v['gene_short_name'].astype(str)
counts={t:int((gs==t).sum()) for t in ['ap1s1','ap1s2']}
CONTROLS['C5_gene_completeness_zebrafish']={'match_counts':counts,'pass':all(c==1 for c in counts.values())}
if not CONTROLS['C5_gene_completeness_zebrafish']['pass']:
    raise SystemExit(f"C5 FAIL {counts}")
cols=[int(np.flatnonzero((gs=='ap1s1').values)[0]), int(np.flatnonzero((gs=='ap1s2').values)[0])]
print('ENSDARG used:', list(A.var.index[cols]))
pc=scan_csr(P,'X',cols,A.n_obs)
if not c6_roundtrip(P,'X',cols,pc,'zebrafish'): raise SystemExit("C6 FAIL")

obs=A.obs[['embryo_ID','cell_type','perturbation','timepoint','expt']].astype(str).copy()
obs['ap1s1']=pc[:,0]; obs['ap1s2']=pc[:,1]
sub=obs[obs.perturbation.isin(['ctrl-uninj','ctrl-inj'])].copy()
print(f"\nunperturbed cells: {len(sub)} of {len(obs)}; embryos {sub.embryo_ID.nunique()}; expts {sorted(sub.expt.unique())}")

KEY=['premigratory neural crest cell','migratory neural crest cell','migratory cranial neural crest cell',
     'neural crest cell','Schwann cell','glial cell','enteric neuron','GABAergic neuron','glutamatergic neuron']
k=sub[sub.cell_type.isin(KEY)]
tot=k.groupby('cell_type').agg(n_cells=('ap1s1','size'),ap1s1=('ap1s1','sum'),ap1s2=('ap1s2','sum'))
tot['position_counts']=tot.ap1s1+tot.ap1s2
tot['share_pooled']=share_from_counts(tot.ap1s1.values,tot.ap1s2.values)
print("\n=== pooled over all unperturbed embryos")
print(tot.sort_values('position_counts',ascending=False).round(4).to_string())

# replicate units: random pools of embryos, seed fixed before inspection
rng=np.random.default_rng(20261130)
emb=np.array(sorted(sub.embryo_ID.unique())); rng.shuffle(emb)
NP=10
pool={e:f'pool{ i%NP }' for i,e in enumerate(emb)}
k=k.copy(); k['pool']=k.embryo_ID.map(pool)
g=k.groupby(['pool','cell_type'],observed=True).agg(n_cells=('ap1s1','size'),ap1s1=('ap1s1','sum'),ap1s2=('ap1s2','sum')).reset_index()
g['share_AP1S2']=share_from_counts(g.ap1s1.values,g.ap1s2.values)
g.to_csv('/home/claude/triage/results_zebrafish_share.csv',index=False)
json.dump(CONTROLS,open('/home/claude/triage/controls_zebrafish.json','w'),indent=1)
print("\nALL CONTROLS PASS")
print(f"\n=== {NP} random embryo pools (seed 20261130), groups clearing the 20-count floor")
print(g.groupby('cell_type').agg(pools_scored=('share_AP1S2',lambda s:s.notna().sum()),
                                 median_share=('share_AP1S2','median')).round(4).to_string())
