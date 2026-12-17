"""Autosomal control for the X background test.
One full pass per object gives every gene's glial counts; everything after is arithmetic."""
import json, time, urllib.request, urllib.error
import numpy as np, pandas as pd, anndata as ad, h5py
from concurrent.futures import ThreadPoolExecutor
from scipy import stats

B='/home/claude/triage/'; BASE='https://rest.ensembl.org'
def get(path,tries=3):
    for t in range(tries):
        try:
            req=urllib.request.Request(BASE+path,headers={'Content-Type':'application/json'})
            with urllib.request.urlopen(req,timeout=60) as r: return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code in (429,503): time.sleep(2*(t+1)); continue
            return None
        except Exception: time.sleep(1+t)
    return None

# ---- estimator controls, kept in this script too ----
def share(a,b): return b/(a+b)
assert abs(share(25.,75.)-0.75)<1e-12
assert share(100.,0.)==0.0 and share(0.,100.)==1.0
print('estimator controls pass')

def glial_sums(path, group, mask, n_genes, chunk=20000):
    out=np.zeros(n_genes,dtype=np.float64)
    with h5py.File(path,'r') as f:
        g=f[group]; indptr=g['indptr'][:]; n=len(indptr)-1
        for s in range(0,n,chunk):
            e=min(s+chunk,n)
            if not mask[s:e].any(): continue
            lo,hi=indptr[s],indptr[e]
            idx=g['indices'][lo:hi]; dat=g['data'][lo:hi]
            rel=indptr[s:e+1]-lo
            rows=np.searchsorted(rel,np.arange(len(idx)),side='right')-1+s
            keep=mask[rows]
            np.add.at(out, idx[keep], dat[keep])
    return out

HU=B+'data/human_mtg.h5ad'; MO=B+'data/mouse_m1.h5ad'
Ah=ad.read_h5ad(HU,backed='r'); hv=Ah.raw.var
Am=ad.read_h5ad(MO,backed='r'); mv=Am.raw.var
GL_H=['oligodendrocyte','astrocyte of the cerebral cortex','oligodendrocyte precursor cell']
GL_M=['oligodendrocyte','astrocyte','oligodendrocyte precursor cell']
hg=Ah.obs['cell_type'].astype(str).isin(GL_H).values & (Ah.obs['assay'].astype(str)=="10x 3' v3").values
mg=Am.obs['cell_type'].astype(str).isin(GL_M).values
print('glial cells: human',int(hg.sum()),'mouse',int(mg.sum()))
print('summing all genes over glial cells ...')
HS=glial_sums(HU,'raw/X',hg,len(hv)); MS=glial_sums(MO,'raw/X',mg,len(mv))
np.save(B+'report/human_glial_sums.npy',HS); np.save(B+'report/mouse_glial_sums.npy',MS)

h_sym=hv['feature_name'].astype(str).values
h_ens=pd.Index(hv.index.astype(str)).str.split('.').str[0].values
m_sym=mv['feature_name'].astype(str).values
m_row={s:i for i,s in enumerate(m_sym)}
D=json.load(open(B+'x_paralogs.json')); XIDS=set(D['xids'])
yg=[]
for st in range(1,57227415,4000000):
    c=get(f'/overlap/region/human/Y:{st}-{min(st+3999999,57227415)}?feature=gene;biotype=protein_coding;content-type=application/json')
    if c: yg.extend(c)
SEX=XIDS|{g['gene_id'] for g in yg}

G=pd.DataFrame({'ens':h_ens,'sym':h_sym,'h_counts':HS})
G=G[~G.sym.str.startswith('MT-')]
G['m_sym']=G.sym.str.capitalize()
G['m_counts']=[MS[m_row[s]] if s in m_row else np.nan for s in G.m_sym]
G=G.dropna(subset=['m_counts']).drop_duplicates(subset='ens')
G['is_sex']=G.ens.isin(SEX)
ENS2={r.ens:(r.sym,r.h_counts,r.m_sym,r.m_counts,r.is_sex) for r in G.itertuples()}
print('genes usable in both objects:',len(G),'| autosomal:',int((~G.is_sex).sum()))

auto=G[(~G.is_sex)&(G.h_counts>=100)&(G.m_counts>=100)]
rng=np.random.default_rng(20261130)
seeds=list(rng.choice(auto.ens.values, size=min(800,len(auto)), replace=False))
print('autosomal seed genes for paralog fetch:',len(seeds))
def paralogs(gid):
    d=get(f'/homology/id/human/{gid}?type=paralogues;format=condensed;content-type=application/json')
    out=[]
    if d and d.get('data'):
        for h in d['data'][0].get('homologies',[]): out.append(h.get('id'))
    return gid,out
AP={}
with ThreadPoolExecutor(max_workers=8) as ex:
    for i,(gid,pl) in enumerate(ex.map(paralogs,seeds),1):
        AP[gid]=pl
        if i%200==0: print('  ',i,'of',len(seeds))

def build(pairs,label):
    rows=[]
    for a,b in pairs:
        if a not in ENS2 or b not in ENS2: continue
        sa,ha,ma_s,ma,_=ENS2[a]; sb,hb,mb_s,mb,_=ENS2[b]
        if ha+hb<100 or ma+mb<100: continue
        rows.append(dict(set=label,g1=sa,g2=sb,h1=ha,h2=hb,m1=ma,m2=mb,
                         share_human=share(ha,hb),share_mouse=share(ma,mb)))
    d=pd.DataFrame(rows)
    if len(d):
        d['abs_delta']=(d.share_human-d.share_mouse).abs()
        d['min_member']=d[['h1','h2','m1','m2']].min(axis=1)
    return d

xp=[(x,p) for x,pl in D['paralogs'].items() for p,_ in pl if p not in SEX]
X=build(xp,'X-autosome')
ap=[(a,p) for a,pl in AP.items() for p in pl if p not in SEX]
A=build(ap,'autosome-autosome')
def tier3(d):
    d=d[d.min_member>=50]
    return d[(d[['share_human','share_mouse']].max(axis=1)<=0.95)&(d[['share_human','share_mouse']].min(axis=1)>=0.05)]
X3,A3=tier3(X),tier3(A)
pd.concat([X3,A3]).to_csv(B+'report/x_vs_autosome_pairs.csv',index=False)

print(f"\nTIER 3 pairs: X-autosome {len(X3)}, autosome-autosome {len(A3)}")
print(f"median |delta|: X {X3.abs_delta.median():.4f} | autosomal {A3.abs_delta.median():.4f}")
u=stats.mannwhitneyu(X3.abs_delta,A3.abs_delta,alternative='two-sided')
print(f"Mann-Whitney U={u.statistic:.0f}, p={u.pvalue:.3g}")

# count-matched comparison: strata on log10 human pair counts
X3=X3.copy(); A3=A3.copy()
for d in (X3,A3): d['stratum']=pd.cut(np.log10(d.h1+d.h2),bins=[2,3,3.5,4,4.5,9])
print("\ncount-matched strata (median |delta|):")
mm=pd.DataFrame({'X':X3.groupby('stratum',observed=True).abs_delta.median(),
                 'nX':X3.groupby('stratum',observed=True).size(),
                 'auto':A3.groupby('stratum',observed=True).abs_delta.median(),
                 'nAuto':A3.groupby('stratum',observed=True).size()})
print(mm.round(4).to_string())

t=X3[(X3.g1=='AP1S2')&(X3.g2=='AP1S1')]
if len(t):
    v=t.iloc[0].abs_delta
    print(f"\nAP1S2 |delta| {v:.4f}")
    print(f"  percentile within X-autosome pairs : {100*(X3.abs_delta<v).mean():.1f}")
    print(f"  percentile within autosomal pairs  : {100*(A3.abs_delta<v).mean():.1f}")
