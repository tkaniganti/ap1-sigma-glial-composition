"""VIP against Pvalb specifically: sigma paralogs, VPS34 complex, and the Cdk5 axis."""
import json
import numpy as np, pandas as pd, anndata as ad
from stoich_ratio import scan_csr, c6_roundtrip, CONTROLS

G=['AP1S1','AP1S2','AP1B1','PIK3C3','PIK3R4','BECN1','UVRAG','ATG14',
   'CDK5','CDK5R1','CDK5R2','CAPN1','CAPN2','ACTB']
FLOOR=20
def ratio(n,r,floor=FLOOR):
    n=np.asarray(n,float); r=np.asarray(r,float)
    return np.where(r>=floor, n/np.where(r==0,1.,r), np.nan)
assert np.allclose(ratio([50.,0.],[25.,25.]),[2.,0.]) and np.isnan(ratio([5.],[19.])[0])
print('ratio controls pass: planted 2.0, zero case 0.0, floor 19 -> NaN\n')

OUT=[]
for path,grp,lab,up in [('data/human_mtg.h5ad','raw/X','human',True),
                        ('data/macaque_mtg.h5ad','X','macaque',True),
                        ('data/mouse_m2.h5ad','raw/X','mouse',False)]:
    want=[g if up else g.capitalize() for g in G]
    A=ad.read_h5ad('/home/claude/triage/'+path,backed='r')
    var=A.raw.var if grp=='raw/X' else A.var
    names=var['feature_name'].astype(str)
    present=[w for w in want if (names==w).sum()==1]
    CONTROLS[f'C5_presence_{lab}']={'absent':[w for w in want if w not in present]}
    cols=[int(np.flatnonzero((names==w).values)[0]) for w in present]
    pc=scan_csr('/home/claude/triage/'+path,grp,cols,A.n_obs)
    if not c6_roundtrip('/home/claude/triage/'+path,grp,cols,pc,lab): raise SystemExit('C6 FAIL')
    obs=A.obs[['donor_id','cell_type','assay']].astype(str).copy()
    for k,w in enumerate(present): obs[w.upper()]=pc[:,k]
    if lab=='human':
        # same filter the main analysis applies, so this table matches master_shares.csv
        obs=obs[obs.assay=="10x 3' v3"]
    if lab=='mouse':
        keep=(A.obs['THR'].astype(str).values=='WT-THR')&(A.obs['treatment'].astype(str).values=='C')
        obs=obs[keep]
    obs=obs[obs.cell_type.isin(['VIP GABAergic interneuron','pvalb GABAergic interneuron'])]
    cp=[w.upper() for w in present]
    g=obs.groupby(['donor_id','cell_type'],observed=True).agg(
        **{w:(w,'sum') for w in cp}, n_cells=(cp[0],'size')).reset_index()
    g['species']=lab; OUT.append(g)
D=pd.concat(OUT,ignore_index=True)
D.to_csv('/home/claude/triage/report/vip_pvalb_counts.csv',index=False)
D['grp']=np.where(D.cell_type.str.startswith('VIP'),'VIP','Pvalb')
print("# VIP against Pvalb, median across donors, counts per AP1B1 (and per ACTB)")
rows=[]
for sp in ['human','macaque','mouse']:
    s=D[D.species==sp]
    for gene in [x for x in G if x not in ('AP1B1','ACTB')]:
        if gene not in s.columns: continue
        for refg in ['AP1B1','ACTB']:
            if refg not in s.columns: continue
            t=s.assign(r=ratio(s[gene].values,s[refg].values))
            a=t[t.grp=='VIP'].r.dropna(); b=t[t.grp=='Pvalb'].r.dropna()
            if len(a)<2 or len(b)<2: continue
            rows.append(dict(species=sp,gene=gene,ref=refg,n_VIP=len(a),n_Pvalb=len(b),
                VIP=a.median(),Pvalb=b.median(),
                fold=a.median()/b.median() if b.median()>0 else np.nan))
r=pd.DataFrame(rows); pd.set_option('display.width',200)
for refg in ['AP1B1','ACTB']:
    print(f"\n--- per {refg} ---")
    print(r[r.ref==refg].pivot(index='gene',columns='species',values='fold').round(3).to_string())
r.to_csv('/home/claude/triage/report/vip_pvalb_folds.csv',index=False)
json.dump(CONTROLS,open('/home/claude/triage/report/controls_vip_pvalb.json','w'),indent=1)
print('\nALL CONTROLS PASS')
