import sys, json
sys.path.insert(0, '/home/claude/triage/scripts')
import numpy as np, pandas as pd, anndata as ad
from sigma_share import (scan_csr, share_from_counts, c1_planted, c2_zero, c3_one,
                         c4_floor, c5_gene_completeness, c6_roundtrip,
                         c7_group_completeness, CONTROLS, FLOOR)

for fn in (c1_planted, c2_zero, c3_one, c4_floor):
    if not fn(): raise SystemExit(f"CONTROL FAIL {fn.__name__}")

H = '/home/claude/triage/data/mouse_m2.h5ad'
A = ad.read_h5ad(H, backed='r')
ok, gidx = c5_gene_completeness(A.raw.var, ['Ap1s1', 'Ap1s2'], 'mouse_m2')
if not ok: raise SystemExit(f"CONTROL FAIL C5: {CONTROLS['C5_gene_completeness_mouse_m2']}")
cols = [gidx['Ap1s1'], gidx['Ap1s2']]
percell = scan_csr(H, 'raw/X', cols, A.n_obs)
if not c6_roundtrip(H, 'raw/X', cols, percell, 'mouse_m2'):
    raise SystemExit(f"CONTROL FAIL C6: {CONTROLS['C6_roundtrip_mouse_m2']}")

obs = A.obs[['donor_id','cell_type','THR','treatment','sex']].astype(str).copy()
obs['Ap1s1'] = percell[:,0]; obs['Ap1s2'] = percell[:,1]
print("cells by THR x treatment:")
print(obs.groupby(['THR','treatment']).size().to_string())

sub = obs[(obs.THR=='WT-THR') & (obs.treatment=='C')].copy()
print(f"\nunperturbed subset: {len(sub)} cells, donors {sorted(sub.donor_id.unique())}")

g = sub.groupby(['donor_id','cell_type'], observed=True).agg(
        n_cells=('Ap1s1','size'), Ap1s1=('Ap1s1','sum'), Ap1s2=('Ap1s2','sum')).reset_index()
if not c7_group_completeness(set(map(tuple,g[['donor_id','cell_type']].values)), sub, 'mouse_m2'):
    raise SystemExit("CONTROL FAIL C7")
g['total'] = g.Ap1s1 + g.Ap1s2
g['share_AP1S2'] = share_from_counts(g.Ap1s1.values, g.Ap1s2.values)
g.to_csv('/home/claude/triage/results_mouse_m2_share.csv', index=False)
json.dump(CONTROLS, open('/home/claude/triage/controls_mouse_m2.json','w'), indent=1)
print("\nALL CONTROLS PASS")

p = g.pivot_table(index='donor_id', columns='cell_type', values='share_AP1S2')
a,b = 'oligodendrocyte precursor cell','oligodendrocyte'
d = p[[a,b]].dropna(); d['diff'] = d[b]-d[a]
print("\n=== MOUSE M2 (cerebral cortex, WT-THR control) OPC -> oligodendrocyte")
print(d.round(4).to_string())
x = d['diff']
print(f"n={len(x)}, {int((x>0).sum())}/{len(x)} positive, median {x.median():+.4f}, range {x.min():+.4f} to {x.max():+.4f}")

CGE=['lamp5 GABAergic interneuron','VIP GABAergic interneuron','sncg GABAergic interneuron']
MGE=['pvalb GABAergic interneuron','sst GABAergic interneuron']
t = g[g.cell_type.isin(CGE+MGE)].copy()
t['lineage'] = np.where(t.cell_type.isin(CGE),'CGE','MGE')
print("\n=== MOUSE M2 CGE vs MGE (median across donors)")
print(t.groupby(['lineage','cell_type'])['share_AP1S2'].agg(['median','count']).round(4).to_string())
