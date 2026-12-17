"""AP1S2 share and stoichiometric ratios in adipocytes and preadipocytes,
human against mouse, Emont 2022 matched atlas. Does the mouse lipodystrophy
phenotype sit on an AP1S2-high adipose compartment, and is human different?"""
import json, sys
import numpy as np, pandas as pd, anndata as ad
from stoich_ratio import scan_csr, c6_roundtrip, CONTROLS

D='/home/claude/adipose/'
FLOOR=20
def share(s1,s2,floor=FLOOR):
    t=np.asarray(s1,float)+np.asarray(s2,float)
    return np.where(t>=floor, np.asarray(s2,float)/np.where(t==0,1.,t), np.nan)
def ratio(n,den,floor=FLOOR):
    n=np.asarray(n,float); den=np.asarray(den,float)
    return np.where(den>=floor, n/np.where(den==0,1.,den), np.nan)
assert np.allclose(share([25.,100.,0.],[75.,0.,100.]),[.75,0.,1.]), 'share planted/zero/unit'
assert np.isnan(share([10.],[9.])[0]), 'share floor'
assert np.allclose(ratio([50.,0.],[25.,25.]),[2.,0.]) and np.isnan(ratio([5.],[19.])[0])
print('controls pass: share planted 0.75, zero 0.0, unit 1.0, floor 19 -> NaN; '
      'ratio planted 2.0, zero 0.0, floor 19 -> NaN\n')

GEN=['AP1S1','AP1S2','AP1B1','AP1S3']
OUT=[]
for f,sp,state,up in [('human_adipocyte','human','adipocyte',True),
                      ('human_preadipocyte','human','preadipocyte',True),
                      ('mouse_adipocyte','mouse','adipocyte',False),
                      ('mouse_preadipocyte','mouse','preadipocyte',False)]:
    want=[g if up else g.capitalize() for g in GEN]
    A=ad.read_h5ad(D+f+'.h5ad',backed='r')
    grp='raw/X' if A.raw is not None else 'X'
    var=A.raw.var if grp=='raw/X' else A.var
    names=var['feature_name'].astype(str)
    counts={w:int((names==w).sum()) for w in want}
    CONTROLS[f'C5_gene_completeness_{f}']={'match_counts':counts,
                                           'pass':all(v==1 for v in counts.values())}
    if not all(v==1 for v in counts.values()): raise SystemExit(f'C5 FAIL {f}: {counts}')
    # open-ended sweep: an AP-1 subunit the gene list leaves out would show here
    fam=sorted(n for n in set(names) if len(n)>=5 and n[:2].upper()=='AP' and n[2].isdigit()
               and n[3].upper() in ('S','B','G','M') and n[4:].isdigit())
    CONTROLS[f'C5b_family_{f}']={'family_present':fam,'named':want}
    cols=[int(np.flatnonzero((names==w).values)[0]) for w in want]
    pc=scan_csr(D+f+'.h5ad',grp,cols,A.n_obs)
    if not c6_roundtrip(D+f+'.h5ad',grp,cols,pc,f): raise SystemExit(f'C6 FAIL {f}')
    don='donor_id' if 'donor_id' in A.obs.columns else A.obs.columns[0]
    o=A.obs[[don]].astype(str).copy(); o.columns=['donor_id']
    for k,w in enumerate(want): o[GEN[k]]=pc[:,k]
    g=o.groupby('donor_id',observed=True).agg(n_cells=('AP1S1','size'),
        **{x:(x,'sum') for x in GEN}).reset_index()
    g['species']=sp; g['state']=state
    OUT.append(g)
    print(f'{f}: {A.n_obs} cells, {g.donor_id.nunique()} donors, group {grp}')

d=pd.concat(OUT,ignore_index=True)
d['share_AP1S2']=share(d.AP1S1,d.AP1S2)
d['AP1S2_per_AP1B1']=ratio(d.AP1S2,d.AP1B1)
d['AP1S1_per_AP1B1']=ratio(d.AP1S1,d.AP1B1)
d.to_csv('/home/claude/triage/report/adipose_sigma.csv',index=False)
json.dump(CONTROLS,open('/home/claude/triage/report/controls_adipose.json','w'),indent=1)
pd.set_option('display.width',200)
print('\n# median across donors (groups below the 20-count floor are dropped)')
t=d.groupby(['species','state']).agg(donors=('donor_id','nunique'),
    cells=('n_cells','sum'), pass_floor=('share_AP1S2',lambda x:int(x.notna().sum())),
    share=('share_AP1S2','median'), S2_per_B1=('AP1S2_per_AP1B1','median'),
    S1_per_B1=('AP1S1_per_AP1B1','median'))
print(t.round(4).to_string())
print('\n# brain reference from this report, for scale')
M=pd.read_csv('/home/claude/triage/report/master_shares.csv')
print(M[M['class']=='oligodendrocyte'].groupby('species').share_AP1S2.median().round(4).to_string())
print('\nALL CONTROLS PASS')
