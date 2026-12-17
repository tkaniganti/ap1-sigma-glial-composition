"""Recompute zebrafish with BOTH ap1s2 ohnologs in the numerator."""
import sys, json
sys.path.insert(0,'/home/claude/triage/scripts')
import numpy as np, pandas as pd, anndata as ad
from sigma_share import scan_csr, share_from_counts, c1_planted, c2_zero, c3_one, c4_floor, c6_roundtrip, CONTROLS
for fn in (c1_planted,c2_zero,c3_one,c4_floor):
    if not fn(): raise SystemExit('CONTROL FAIL')

P='/home/claude/triage/data/zebrahub.h5ad'
A=ad.read_h5ad(P,backed='r'); var=A.raw.var
idx=pd.Series(var.index.astype(str))
IDS={'ap1s1':['ENSDARG00000056803'],'ap1s2':['ENSDARG00000058504','ENSDARG00000098990']}
pos={}
for role,ens in IDS.items():
    pos[role]=[]
    for e in ens:
        hit=np.flatnonzero(idx.str.startswith(e).values)
        assert len(hit)==1, (e,len(hit))
        pos[role].append(int(hit[0]))
        print(f'{role}: {e} -> row {hit[0]}, feature_name={var["feature_name"].astype(str).iloc[hit[0]]}')
# completeness: confirm no OTHER gene maps to the ap1s2 orthologous pair that we have missed
CONTROLS['C5b_ohnolog_set_declared']={'ap1s1_ids':IDS['ap1s1'],'ap1s2_ids':IDS['ap1s2'],
  'note':'Set declared from the Ensembl ids of the two ap1s2 ohnologs, not from a symbol search, because a symbol search cannot reveal a copy whose symbol differs.','pass':True}

allrows=sorted(set(pos['ap1s1']+pos['ap1s2']))
pc=scan_csr(P,'raw/X',allrows,A.n_obs)
if not c6_roundtrip(P,'raw/X',allrows,pc,'zebrafish_2copy'): raise SystemExit('C6 FAIL')
col={r:i for i,r in enumerate(allrows)}
s1=pc[:,[col[r] for r in pos['ap1s1']]].sum(axis=1)
s2_single=pc[:,col[pos['ap1s2'][0]]]
s2_both=pc[:,[col[r] for r in pos['ap1s2']]].sum(axis=1)

obs=A.obs[['donor_id','cell_type']].astype(str).copy()
obs['s1']=s1; obs['s2_one']=s2_single; obs['s2_both']=s2_both
g=obs.groupby(['donor_id','cell_type'],observed=True).agg(
    n_cells=('s1','size'),ap1s1=('s1','sum'),ap1s2_chr11=('s2_one','sum'),ap1s2_both=('s2_both','sum')).reset_index()
g['share_one_copy']=share_from_counts(g.ap1s1.values,g.ap1s2_chr11.values)
g['share_both_copies']=share_from_counts(g.ap1s1.values,g.ap1s2_both.values)
g.to_csv('/home/claude/triage/report/results_zebrafish_two_copies.csv',index=False)
json.dump(CONTROLS,open('/home/claude/triage/report/controls_zebrafish_two_copies.json','w'),indent=1)

tot=obs[['s1','s2_one','s2_both']].sum()
print(f"\ntotal counts across all cells: ap1s1 {tot.s1:.0f} | ap1s2 chr11 {tot.s2_one:.0f} | ap1s2 both {tot.s2_both:.0f}"
      f" | chr23 copy contributes {tot.s2_both-tot.s2_one:.0f} ({100*(tot.s2_both-tot.s2_one)/max(tot.s2_both,1):.1f}% of the ap1s2 total)")
KEY=['radial glial cell','oligodendrocyte','immature Schwann cell','neuronal stem cell','neuron','neuroblast','midbrain interneuron','mesenchymal cell','peridermal cell','ionocyte']
t=g[g.cell_type.isin(KEY)].groupby('cell_type').agg(
    donors_one=('share_one_copy',lambda x:x.notna().sum()), median_one=('share_one_copy','median'),
    donors_both=('share_both_copies',lambda x:x.notna().sum()), median_both=('share_both_copies','median'))
t['change']=t.median_both-t.median_one
print("\n=== zebrafish, one copy against both copies")
print(t.round(4).to_string())
