"""Does AP1S2 stand out among X-linked genes, or sit inside an X-wide distribution?
For every human X-linked gene with an autosomal paralog, compute the same two-member
share in human glia and mouse glia, and locate AP1S1/AP1S2 in the distribution."""
import json, time, urllib.request, urllib.error
import numpy as np, pandas as pd, anndata as ad, h5py
from concurrent.futures import ThreadPoolExecutor

B='/home/claude/triage/'
BASE='https://rest.ensembl.org'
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

D=json.load(open(B+'x_paralogs.json')); XIDS=D['xids']; PARA=D['paralogs']
yg=[]
for st in range(1,57227415,4000000):
    c=get(f'/overlap/region/human/Y:{st}-{min(st+3999999,57227415)}?feature=gene;biotype=protein_coding;content-type=application/json')
    if c: yg.extend(c)
SEX={g['gene_id'] for g in yg} | set(XIDS)
print('sex-chromosome protein-coding genes:', len(SEX))

# ---- gene sets present in the objects ----
HU=B+'data/human_mtg.h5ad'; MO=B+'data/mouse_m1.h5ad'
Ah=ad.read_h5ad(HU,backed='r'); hv=Ah.raw.var
h_ids=pd.Series(np.arange(len(hv)), index=pd.Index(hv.index.astype(str)).str.split('.').str[0])
h_sym=hv['feature_name'].astype(str).values
Am=ad.read_h5ad(MO,backed='r'); mv=Am.raw.var
m_sym_to_row={s:i for i,s in enumerate(mv['feature_name'].astype(str).values)}
sym_of={}
for gid,row in h_ids.items(): sym_of[gid]=h_sym[row]

pairs=[]
for xid, pl in PARA.items():
    for pid,ptype in pl:
        if pid in SEX: continue
        if xid not in h_ids.index or pid not in h_ids.index: continue
        sx, sa = sym_of.get(xid), sym_of.get(pid)
        mx, ma = sx.capitalize() if sx else None, sa.capitalize() if sa else None
        if mx not in m_sym_to_row or ma not in m_sym_to_row: continue
        pairs.append(dict(x_id=xid,a_id=pid,x_sym=sx,a_sym=sa,m_x=mx,m_a=ma,ptype=ptype))
P=pd.DataFrame(pairs).drop_duplicates(subset=['x_id','a_id'])
print('X-autosome paralog pairs usable in both objects:', len(P), 'covering', P.x_id.nunique(), 'X genes')
print('AP1S2 pair present:', bool(((P.x_sym=='AP1S2')&(P.a_sym=='AP1S1')).any()))

# ---- one vectorised pass per object ----
def scan(path, group, cols, n_rows, n_genes, mask, chunk=20000):
    """Total counts per gene over the masked rows only. Returns a 1-D vector."""
    want=np.full(n_genes,-1,dtype=np.int64)
    for k,c in enumerate(cols): want[c]=k
    out=np.zeros(len(cols),dtype=np.float64)
    with h5py.File(path,'r') as f:
        g=f[group]; indptr=g['indptr'][:]
        for s in range(0,n_rows,chunk):
            e=min(s+chunk,n_rows)
            if not mask[s:e].any(): continue
            lo,hi=indptr[s],indptr[e]
            idx=g['indices'][lo:hi]; dat=g['data'][lo:hi]
            w=want[idx]; m=w>=0
            if not m.any(): continue
            rel=indptr[s:e+1]-lo
            pos=np.flatnonzero(m)
            rows=np.searchsorted(rel,pos,side='right')-1+s
            keep=mask[rows]
            if not keep.any(): continue
            np.add.at(out,w[m][keep],dat[m][keep])
    return out

GL_H=['oligodendrocyte','astrocyte of the cerebral cortex','oligodendrocyte precursor cell']
GL_M=['oligodendrocyte','astrocyte','oligodendrocyte precursor cell']
hg=Ah.obs['cell_type'].astype(str).isin(GL_H).values & (Ah.obs['assay'].astype(str)=="10x 3' v3").values
mg=Am.obs['cell_type'].astype(str).isin(GL_M).values
print('glial cells: human',int(hg.sum()),'mouse',int(mg.sum()))

h_cols=sorted({int(h_ids[g]) for g in set(P.x_id)|set(P.a_id)})
m_cols=sorted({m_sym_to_row[s] for s in set(P.m_x)|set(P.m_a)})
print('scanning human ...'); H=scan(HU,'raw/X',h_cols,Ah.n_obs,len(hv),hg)
print('scanning mouse ...'); M=scan(MO,'raw/X',m_cols,Am.n_obs,len(mv),mg)
hc={c:i for i,c in enumerate(h_cols)}; mc={c:i for i,c in enumerate(m_cols)}

rows=[]
for _,r in P.iterrows():
    hx=H[hc[int(h_ids[r.x_id])]]; ha=H[hc[int(h_ids[r.a_id])]]
    mx=M[mc[m_sym_to_row[r.m_x]]]; ma=M[mc[m_sym_to_row[r.m_a]]]
    if hx+ha<100 or mx+ma<100: continue
    sh=hx/(hx+ha); sm=mx/(mx+ma)
    rows.append(dict(x_sym=r.x_sym,a_sym=r.a_sym,ptype=r.ptype,
                     hx=int(hx),ha=int(ha),mx=int(mx),ma=int(ma),
                     human_counts=int(hx+ha),mouse_counts=int(mx+ma),
                     share_human=sh,share_mouse=sm,delta=sh-sm,abs_delta=abs(sh-sm)))
R=pd.DataFrame(rows).sort_values('abs_delta',ascending=False).reset_index(drop=True)
R.to_csv(B+'report/x_background_pairs.csv',index=False)
print('\npairs with >=100 counts on both sides:',len(R))
def locate(df,label):
    t=df[(df.x_sym=='AP1S2')&(df.a_sym=='AP1S1')]
    if not len(t): print(f'{label}: AP1S2 pair filtered out'); return
    row=t.iloc[0]; rank=int((df.abs_delta>row.abs_delta).sum())+1
    pct=100*(df.abs_delta<row.abs_delta).mean()
    print(f"{label}: n={len(df):5d} pairs | AP1S2 |delta|={row.abs_delta:.4f} | rank {rank} | {pct:.1f}th percentile | median |delta| {df.abs_delta.median():.4f}")

print()
locate(R,'TIER 1 all pairs, pair total >=100         ')
# both members genuinely co-expressed
both=R[(R[['hx','ha','mx','ma']].min(axis=1)>=50)]
locate(both,'TIER 2 every member >=50 counts both species')
tier3=both[(both[['share_human','share_mouse']].max(axis=1)<=0.95)&(both[['share_human','share_mouse']].min(axis=1)>=0.05)]
locate(tier3,'TIER 3 plus neither share pinned past 0.05-0.95')
for nm,df in [('TIER1',R),('TIER2',both),('TIER3',tier3)]:
    df.to_csv(B+f'report/x_background_{nm}.csv',index=False)
print('\nTIER 3 distribution of |delta|:')
print(tier3.abs_delta.describe(percentiles=[.5,.75,.9,.95,.99]).round(4).to_string())
print('\nTIER 3 top 12:')
print(tier3.head(12)[['x_sym','a_sym','hx','ha','mx','ma','share_human','share_mouse','abs_delta']].round(4).to_string(index=False))
