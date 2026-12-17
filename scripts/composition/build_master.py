"""Merge every result file into one tidy master table and compute the figure statistics."""
import json
import numpy as np, pandas as pd
from scipy import stats
from itertools import combinations

B='/home/claude/triage/'
OUT=B+'report/'
CTL={}

# ---- estimator positive control, kept in this pipeline too ----
def share(a,b,floor=20):
    tot=a+b
    return np.where(tot>=floor, np.divide(b,np.where(tot==0,1,tot)), np.nan)
CTL['C1_planted_0.75']={'got':list(share(np.array([25.,10.]),np.array([75.,30.]))),'pass':bool(np.allclose(share(np.array([25.]),np.array([75.])),0.75))}
CTL['C2_zero_case']={'got':float(share(np.array([100.]),np.array([0.]))[0]),'pass':bool(share(np.array([100.]),np.array([0.]))[0]==0.0)}
CTL['C3_unit_case']={'got':float(share(np.array([0.]),np.array([100.]))[0]),'pass':bool(share(np.array([0.]),np.array([100.]))[0]==1.0)}
CTL['C4_floor']={'pass':bool(np.isnan(share(np.array([10.]),np.array([9.]))[0]))}
assert all(v['pass'] for v in CTL.values()), CTL

CANON={'oligodendrocyte precursor cell':'OPC','oligodendrocyte':'oligodendrocyte',
       'astrocyte':'astrocyte','astrocyte of the cerebral cortex':'astrocyte',
       'radial glial cell':'astrocyte/radial glia','OPC':'OPC'}
frames=[]
def add(df, species, dataset, region, celltype_col='cell_type', unit_col='donor_id', s1='AP1S1', s2='AP1S2'):
    d=df.rename(columns={celltype_col:'cell_type', unit_col:'unit', s1:'AP1S1', s2:'AP1S2'}).copy()
    d['species']=species; d['dataset']=dataset
    if 'region' not in d.columns: d['region']=region
    d['class']=d['cell_type'].map(CANON).fillna(d['cell_type'])
    keep=['species','dataset','region','unit','cell_type','class','n_cells','AP1S1','AP1S2','share_AP1S2']
    for c in keep:
        if c not in d.columns: d[c]=np.nan
    frames.append(d[keep])

m=pd.read_csv(B+'results_sigma_share_percell.csv')
add(m[m.species=='human'],'human','Jorstad MTG','temporal cortex')
add(m[m.species=='macaque'],'macaque','Jorstad MTG','temporal cortex')
add(m[m.species=='mouse'],'mouse','BICCN M1','primary motor cortex')
add(pd.read_csv(B+'results_mouse_m2_share.csv'),'mouse','Thyroid WT control','cortex (M2)',s1='Ap1s1',s2='Ap1s2')
hr=pd.read_csv(B+'results_human_region.csv')
for reg,lab in [('M1','primary motor cortex'),('MTG','temporal cortex')]:
    add(hr[hr.region==reg].drop(columns=['region']),'human','Siletti',lab)
add(pd.read_csv(B+'results_human_amygdala.csv'),'human','Siletti','amygdala')
ra=pd.read_csv(B+'results_rat_human_amygdala.csv')
add(ra[ra.species=='rat'].drop(columns=['species','region']),'rat','Outbred rat amygdala','amygdala')
r2=pd.read_csv(B+'results_rat2_gated.csv')
r2=r2.rename(columns={'gate':'cell_type'}); r2['unit']=r2['animals'].astype(str)+'_'+r2['conditionBR'].astype(str)
add(r2.drop(columns=['animals']),'rat','GSE330580 gated','mPFC and NAcc',unit_col='unit')
add(pd.read_csv(B+'results_zebrahub_share.csv'),'zebrafish','Zebrahub','whole embryo',s1='ap1s1',s2='ap1s2')

M=pd.concat(frames,ignore_index=True)
M=M[M.share_AP1S2.notna()].copy()
M.to_csv(OUT+'master_shares.csv',index=False)
print('master rows (scored):',len(M))
print(M.groupby(['species','dataset']).size().to_string())

# ---------------- statistics ----------------
S={}
def signtest(x):
    x=np.asarray(x); n=len(x); k=int((x>0).sum())
    p=stats.binomtest(k,n,0.5,alternative='two-sided').pvalue
    return n,k,float(p)

# F2: paired OPC -> oligodendrocyte
pairs=[]
for (sp,ds,reg),g in M.groupby(['species','dataset','region']):
    p=g.pivot_table(index='unit',columns='class',values='share_AP1S2')
    if 'OPC' in p.columns and 'oligodendrocyte' in p.columns:
        d=p[['OPC','oligodendrocyte']].dropna()
        if len(d)<2: continue
        diff=(d['oligodendrocyte']-d['OPC']).values
        n,k,p_sign=signtest(diff)
        w = stats.wilcoxon(diff, alternative='two-sided').pvalue if n>=6 else np.nan
        floor = 2*(0.5**n)
        pairs.append(dict(species=sp,dataset=ds,region=reg,n_units=n,n_positive=k,
            OPC_median=float(np.median(d['OPC'])), oligo_median=float(np.median(d['oligodendrocyte'])),
            median_diff=float(np.median(diff)), min_diff=float(diff.min()), max_diff=float(diff.max()),
            sign_test_p=p_sign, sign_test_min_possible_p=float(floor),
            wilcoxon_p=float(w) if w==w else None))
F2=pd.DataFrame(pairs).sort_values(['species','region'])
S['F2_paired_OPC_to_oligodendrocyte']=F2.to_dict('records')

# F1 + F3: oligodendrocyte share by species; and the region-matched amygdala contrast
oli=M[M['class']=='oligodendrocyte']
F1=oli.groupby(['species','dataset','region'])['share_AP1S2'].agg(['count','median','min','max']).reset_index()
S['F1_oligodendrocyte_by_dataset']=F1.to_dict('records')
kw=stats.kruskal(*[g['share_AP1S2'].values for _,g in oli.groupby('species')])
S['F1_kruskal_across_species']={'H':float(kw.statistic),'p':float(kw.pvalue),
    'groups':{sp:int(len(g)) for sp,g in oli.groupby('species')}}
pw=[]
for a,b in combinations(sorted(oli.species.unique()),2):
    u=stats.mannwhitneyu(oli[oli.species==a].share_AP1S2, oli[oli.species==b].share_AP1S2, alternative='two-sided')
    pw.append(dict(a=a,b=b,n_a=int((oli.species==a).sum()),n_b=int((oli.species==b).sum()),U=float(u.statistic),p=float(u.pvalue)))
pv=[r['p'] for r in pw]
from scipy.stats import false_discovery_control
adj=stats.false_discovery_control(pv,method='bh') if hasattr(stats,'false_discovery_control') else pv
for r,q in zip(pw,adj): r['p_BH']=float(q)
S['F1_pairwise_mannwhitney']=pw

amy=M[(M.region=='amygdala')]
F3=[]
for cl in ['oligodendrocyte','astrocyte','OPC']:
    h=amy[(amy.species=='human')&(amy['class']==cl)].share_AP1S2.values
    r=amy[(amy.species=='rat')&(amy['class']==cl)].share_AP1S2.values
    if len(h)<2 or len(r)<2: continue
    u=stats.mannwhitneyu(h,r,alternative='two-sided')
    F3.append(dict(cell_class=cl,n_human=len(h),human_median=float(np.median(h)),
                   n_rat=len(r),rat_median=float(np.median(r)),difference=float(np.median(h)-np.median(r)),
                   U=float(u.statistic),mannwhitney_p=float(u.pvalue)))
S['F3_region_matched_amygdala']=F3

# F4: CGE vs MGE, subclass level
CGE=['lamp5 GABAergic interneuron','VIP GABAergic interneuron','sncg GABAergic interneuron','caudal ganglionic eminence derived interneuron']
MGE=['pvalb GABAergic interneuron','pvalb chandelier GABAergic interneuron','sst GABAergic interneuron']
F4=[]
for sp,ds in [('human','Jorstad MTG'),('macaque','Jorstad MTG'),('mouse','Thyroid WT control')]:
    g=M[(M.species==sp)&(M.dataset==ds)]
    c=g[g.cell_type.isin(CGE)].groupby('cell_type').share_AP1S2.median()
    mg=g[g.cell_type.isin(MGE)].groupby('cell_type').share_AP1S2.median()
    if len(c)==0 or len(mg)==0: continue
    u=stats.mannwhitneyu(c.values,mg.values,alternative='greater')
    F4.append(dict(species=sp,dataset=ds,n_CGE_subclasses=len(c),n_MGE_subclasses=len(mg),
        CGE_min=float(c.min()),CGE_max=float(c.max()),MGE_min=float(mg.min()),MGE_max=float(mg.max()),
        complete_separation=bool(c.min()>mg.max()),
        U=float(u.statistic),exact_one_sided_p=float(u.pvalue),
        min_possible_p=float(1/ (__import__("math").comb(len(c)+len(mg), len(mg))))))
    for k,v in c.items(): F4.append(dict(species=sp,lineage='CGE',subclass=k,median=float(v)))
    for k,v in mg.items(): F4.append(dict(species=sp,lineage='MGE',subclass=k,median=float(v)))
S['F4_CGE_vs_MGE']=F4

# F5: cell-type ordering within species
F5=M.groupby(['species','dataset','cell_type'])['share_AP1S2'].agg(['count','median']).reset_index()
S['F5_celltype_ordering']=F5.to_dict('records')
S['controls']=CTL

json.dump(S,open(OUT+'figure_stats.json','w'),indent=1,default=float)
F2.to_csv(OUT+'stats_F2.csv',index=False); F1.to_csv(OUT+'stats_F1.csv',index=False)
pd.DataFrame(F3).to_csv(OUT+'stats_F3.csv',index=False); F5.to_csv(OUT+'stats_F5.csv',index=False)
print('\n--- F2 paired')
print(F2.to_string(index=False))
print('\n--- F3 region-matched')
print(pd.DataFrame(F3).to_string(index=False))
print('\n--- F1 kruskal:',S['F1_kruskal_across_species'])
for r in pw: print('   ',r['a'],'vs',r['b'],'n',r['n_a'],r['n_b'],'p=%.3g'%r['p'],'q=%.3g'%r['p_BH'])
