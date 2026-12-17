"""Second rat dataset has no cell-type labels. Instead of clustering, gate cells on
markers with a fixed rule, and validate that rule on the labelled rat object first."""
import sys, json
sys.path.insert(0,'/home/claude/triage/scripts')
import numpy as np, pandas as pd, anndata as ad, h5py
from sigma_share import (scan_csr, share_from_counts, c1_planted, c2_zero, c3_one,
                         c4_floor, c6_roundtrip, CONTROLS)
for fn in (c1_planted,c2_zero,c3_one,c4_floor):
    if not fn(): raise SystemExit("CONTROL FAIL")

OLIGO=['Plp1','Mbp','Mog','Mag']; OPCM=['Pdgfra','Cspg4']
NEU=['Snap25','Syt1','Rbfox3']; ASTRO=['Aqp4','Gja1','Slc1a2']
SIG=['Ap1s1','Ap1s2']
MIN_MARK=3   # counts of the defining marker set
def resolve(names, wanted, label):
    idx={}; miss=[]
    for w in wanted:
        hit=np.flatnonzero((names==w).values)
        if len(hit)==1: idx[w]=int(hit[0])
        else: miss.append((w,len(hit)))
    CONTROLS[f'C5_marker_completeness_{label}']={'resolved':sorted(idx),'unresolved':miss,
        'pass': all(s in idx for s in SIG) and len([g for g in OLIGO if g in idx])>=2 and len([g for g in OPCM if g in idx])>=1}
    return idx

def gate_and_score(P, grp, names, label, group_cols, obs_extra):
    idx=resolve(names, SIG+OLIGO+OPCM+NEU+ASTRO, label)
    if not CONTROLS[f'C5_marker_completeness_{label}']['pass']:
        raise SystemExit(f"C5 FAIL {label}: {CONTROLS[f'C5_marker_completeness_{label}']}")
    A=ad.read_h5ad(P,backed='r')
    allg=sorted(set(idx.values()))
    pc=scan_csr(P,grp,allg,A.n_obs)
    if not c6_roundtrip(P,grp,allg,pc,label): raise SystemExit(f"C6 FAIL {label}")
    col={g:allg.index(idx[g]) for g in idx}
    def tot(gs): 
        gs=[g for g in gs if g in col]
        return pc[:,[col[g] for g in gs]].sum(axis=1)
    o_m, p_m, n_m, a_m = tot(OLIGO), tot(OPCM), tot(NEU), tot(ASTRO)
    df=A.obs[obs_extra].astype(str).copy()
    df['AP1S1']=pc[:,col['Ap1s1']]; df['AP1S2']=pc[:,col['Ap1s2']]
    df['gate']=np.select(
        [(o_m>=MIN_MARK)&(p_m==0)&(n_m==0),
         (p_m>=MIN_MARK)&(o_m==0)&(n_m==0),
         (a_m>=MIN_MARK)&(o_m==0)&(p_m==0)&(n_m==0),
         (n_m>=MIN_MARK)&(o_m==0)&(p_m==0)],
        ['oligodendrocyte','OPC','astrocyte','neuron'], default='unassigned')
    g=df[df.gate!='unassigned'].groupby(group_cols+['gate'],observed=True).agg(
        n_cells=('AP1S1','size'),AP1S1=('AP1S1','sum'),AP1S2=('AP1S2','sum')).reset_index()
    g['share_AP1S2']=share_from_counts(g.AP1S1.values,g.AP1S2.values)
    return df, g

# --- validate the gating on the LABELLED rat amygdala object ---
P1='/home/claude/triage/data/rat_amygdala.h5ad'
f=h5py.File(P1,'r'); g1='raw/X' if 'raw' in f else 'X'; f.close()
A1=ad.read_h5ad(P1,backed='r')
names1=(A1.raw.var if g1=='raw/X' else A1.var)['feature_name'].astype(str)
df1,gg1=gate_and_score(P1,g1,names1,'rat_amyg_gated',['donor_id'],['donor_id','cell_type'])
val=gg1.groupby('gate').agg(donors=('share_AP1S2',lambda x:x.notna().sum()),median=('share_AP1S2','median'))
print("=== VALIDATION: marker gating applied to the labelled rat amygdala object")
print(val.round(4).to_string())
print("\nagreement of gate against the deposited labels (cells gated, by deposited label):")
ct=pd.crosstab(df1.gate, df1.cell_type)
print(ct.loc[[i for i in ['oligodendrocyte','OPC','astrocyte','neuron'] if i in ct.index]].to_string())

# --- apply to the unlabelled second rat dataset ---
P2='/home/claude/triage/data/rat_ade.h5ad'
A2=ad.read_h5ad(P2,backed='r')
names2=pd.Series(A2.var.index.astype(str), index=A2.var.index)
df2,gg2=gate_and_score(P2,'X',names2,'rat_ade',['animals','conditionBR'],['animals','conditionBR','condition'])
gg2.to_csv('/home/claude/triage/results_rat2_gated.csv',index=False)
json.dump(CONTROLS,open('/home/claude/triage/controls_rat2.json','w'),indent=1)
print("\nALL CONTROLS PASS")
print("\n=== SECOND RAT DATASET (GSE330580, mPFC and NAcc, both sexes), gated")
print(gg2.groupby(['conditionBR','gate']).agg(units=('share_AP1S2',lambda x:x.notna().sum()),
      median=('share_AP1S2','median'),cells=('n_cells','sum')).round(4).to_string())
print("\npooled by gate:")
print(gg2.groupby('gate').agg(units=('share_AP1S2',lambda x:x.notna().sum()),median=('share_AP1S2','median'),cells=('n_cells','sum')).round(4).to_string())
