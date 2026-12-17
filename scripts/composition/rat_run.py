import sys, json
sys.path.insert(0,'/home/claude/triage/scripts')
import numpy as np, pandas as pd, anndata as ad, h5py
from sigma_share import (scan_csr, share_from_counts, c1_planted, c2_zero, c3_one,
                         c4_floor, c5_gene_completeness, c6_roundtrip, CONTROLS)
for fn in (c1_planted,c2_zero,c3_one,c4_floor):
    if not fn(): raise SystemExit(f"CONTROL FAIL {fn.__name__}")

OPC='oligodendrocyte precursor cell'; OLI='oligodendrocyte'

def load(P,label,symbols):
    f=h5py.File(P,'r'); grp='raw/X' if 'raw' in f else 'X'
    dat=f[grp]['data'][0:200000]
    assert np.allclose(dat,np.round(dat)), f"{label}: {grp} is not integer counts"
    f.close()
    A=ad.read_h5ad(P,backed='r')
    var=A.raw.var if grp=='raw/X' else A.var
    ok,g=c5_gene_completeness(var,list(symbols),label)
    if not ok: raise SystemExit(f"C5 FAIL {label}: {CONTROLS['C5_gene_completeness_'+label]}")
    cols=[g[symbols[0]],g[symbols[1]]]
    pc=scan_csr(P,grp,cols,A.n_obs)
    if not c6_roundtrip(P,grp,cols,pc,label): raise SystemExit(f"C6 FAIL {label}")
    return A,pc

# --- rat amygdala ---
A,pc = load('/home/claude/triage/data/rat_amygdala.h5ad','rat',('Ap1s1','Ap1s2'))
o=A.obs[['donor_id','cell_type','sex']].astype(str).copy(); o['s1']=pc[:,0]; o['s2']=pc[:,1]
rat=o.groupby(['donor_id','cell_type'],observed=True).agg(n_cells=('s1','size'),AP1S1=('s1','sum'),AP1S2=('s2','sum')).reset_index()
exp=set(map(tuple,o[['donor_id','cell_type']].drop_duplicates().values)); got=set(map(tuple,rat[['donor_id','cell_type']].values))
CONTROLS['C7_group_completeness_rat']={'n_expected':len(exp),'n_found':len(got),'n_missing':len(exp-got),'pass':not (exp-got)}
if exp-got: raise SystemExit("C7 FAIL rat")
rat['share_AP1S2']=share_from_counts(rat.AP1S1.values,rat.AP1S2.values); rat['species']='rat'; rat['region']='amygdala'

# --- human amygdala from the Siletti object already on disk ---
A2,pc2 = load('/home/claude/triage/data/human_nonneuronal.h5ad','human_amyg',('AP1S1','AP1S2'))
o2=A2.obs[['donor_id','cell_type','tissue','sex']].astype(str).copy(); o2['s1']=pc2[:,0]; o2['s2']=pc2[:,1]
amy=o2[o2.tissue.str.contains('amygdala',case=False,na=False)].copy()
print("human amygdala tissues matched:", sorted(amy.tissue.unique()), "| cells", len(amy))
hum=amy.groupby(['donor_id','cell_type'],observed=True).agg(n_cells=('s1','size'),AP1S1=('s1','sum'),AP1S2=('s2','sum')).reset_index()
exp=set(map(tuple,amy[['donor_id','cell_type']].drop_duplicates().values)); got=set(map(tuple,hum[['donor_id','cell_type']].values))
CONTROLS['C7_group_completeness_human_amyg']={'n_expected':len(exp),'n_found':len(got),'n_missing':len(exp-got),'pass':not (exp-got)}
if exp-got: raise SystemExit("C7 FAIL human amygdala")
hum['share_AP1S2']=share_from_counts(hum.AP1S1.values,hum.AP1S2.values); hum['species']='human'; hum['region']='amygdala'

res=pd.concat([rat,hum],ignore_index=True)
res.to_csv('/home/claude/triage/results_rat_human_amygdala.csv',index=False)
json.dump(CONTROLS,open('/home/claude/triage/controls_rat.json','w'),indent=1)
print("\nALL CONTROLS PASS\n")

for sp in ['rat','human']:
    s=res[res.species==sp]
    tab=s.groupby('cell_type').agg(donors=('share_AP1S2',lambda x:x.notna().sum()),median=('share_AP1S2','median'),cells=('n_cells','sum'))
    print(f"=== {sp.upper()} amygdala"); print(tab[tab.donors>0].sort_values('median',ascending=False).round(4).to_string())
    p=s.pivot_table(index='donor_id',columns='cell_type',values='share_AP1S2')
    if OPC in p.columns and OLI in p.columns:
        dd=p[[OPC,OLI]].dropna(); x=dd[OLI]-dd[OPC]
        print(f"    OPC->oligo paired: {int((x>0).sum())}/{len(x)} positive, median {x.median():+.4f}")
    print()
