"""Independent macaque object (M1, sci-RNA-seq3, 54 donors): sigma share and the
stoichiometric OPC -> oligodendrocyte contrast. Controls from stoich_ratio run too."""
import json, numpy as np, pandas as pd
from scipy import stats
from stoich_ratio import (run, ratio_from_counts, CONTROLS,
                          c1_planted, c2_zero_numerator, c3_zero_denominator, c4_floor,
                          c4b_numerator_floor)

FLOOR = 20
def share_from_counts(n_s1, n_s2, floor=FLOOR):
    tot = n_s1 + n_s2
    return np.where(tot >= floor, np.divide(n_s2, np.where(tot == 0, 1, tot)), np.nan)
# positive controls on the share estimator, including a zero case
assert np.allclose(share_from_counts(np.array([25.,100.,0.]), np.array([75.,0.,100.])), [0.75,0.0,1.0])
assert np.isnan(share_from_counts(np.array([10.]), np.array([9.]))[0])
print("share controls: planted 0.75, zero case 0.0, unit case 1.0, floor 19 -> NaN  pass")
for fn in (c1_planted, c2_zero_numerator, c3_zero_denominator, c4_floor,
                          c4b_numerator_floor):
    if not fn(): raise SystemExit(f"CONTROL FAIL {fn.__name__}")
print("ratio controls pass\n")

H = {g: g for g in ['AP1S1','AP1S2','AP1B1','AP1G1','AP1M1','AP1S3','AP1G2','AP1M2']}
g = run('/home/claude/triage/data/macaque_m1.h5ad', 'raw/X', 'macaque_m1', H)
g['share_AP1S2'] = share_from_counts(g.AP1S1.values, g.AP1S2.values)
g.to_csv('report/results_macaque_m1_stoich.csv', index=False)
json.dump(CONTROLS, open('report/controls_macaque_m1.json','w'), indent=1)

OPC, OLG = 'oligodendrocyte precursor cell', 'oligodendrocyte'
print("# sigma share by cell type (median across donors, floor 20)")
s = g.groupby('cell_type').agg(donors=('donor_id','nunique'), cells=('n_cells','sum'),
                               median_share=('share_AP1S2','median')).round(4)
print(s.to_string(), "\n")
def pair(col):
    a=g[g.cell_type==OPC].set_index('donor_id')[col]; b=g[g.cell_type==OLG].set_index('donor_id')[col]
    j=pd.concat([a.rename('o'),b.rename('g')],axis=1).dropna(); return j.g-j.o
print("# OPC -> oligodendrocyte, paired per donor")
for col in ['share_AP1S2','AP1S1_per_AP1B1','AP1S2_per_AP1B1','AP1S1_per_AP1G1',
            'AP1S2_per_AP1G1','AP1S1_per_AP1M1','AP1S2_per_AP1M1']:
    d=pair(col)
    if len(d)<2: print(f"  {col:18s} too few paired donors ({len(d)})"); continue
    pb=stats.binomtest(int((d>0).sum()), len(d), 0.5).pvalue
    w=stats.wilcoxon(d).pvalue
    print(f"  {col:18s} {int((d>0).sum()):2d}/{len(d):2d} positive  median delta {d.median():+.4f}  "
          f"sign p={pb:.2e}  wilcoxon p={w:.2e}")
print("\n# reference stability in this object")
for a,b in [('AP1M1','AP1B1'),('AP1G1','AP1B1')]:
    g[f'{a}_per_{b}']=ratio_from_counts(g[a].values, g[b].values, pos_total=(g['AP1S1']+g['AP1S2']).values)
    d=pair(f'{a}_per_{b}')
    print(f"  {a}/{b}: {int((d>0).sum())}/{len(d)} positive, median delta {d.median():+.4f}")
print("\n# whole-object totals per AP1B1 (compare with the MTG object)")
t=g[['AP1B1','AP1G1','AP1G2','AP1M1','AP1S1','AP1S2','AP1S3']].sum()
print({k: round(v/t.AP1B1,4) for k,v in t.items()})
print("\nwrote report/results_macaque_m1_stoich.csv")
