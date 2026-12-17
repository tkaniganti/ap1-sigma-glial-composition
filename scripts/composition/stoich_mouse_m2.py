"""AP-1 subunit counts for the mouse M2 object, WT-THR control subset, which is the
only mouse object annotating interneuron subclasses. Same estimator and controls."""
import json
import numpy as np, pandas as pd, anndata as ad
from stoich_ratio import (scan_csr, ratio_from_counts, c5_gene_completeness, c5b_family_sweep,
                          c6_roundtrip, c7_group_completeness, CONTROLS,
                          c1_planted, c2_zero_numerator, c3_zero_denominator, c4_floor,
                          c4b_numerator_floor, NUM, REF, DIAG)

for fn in (c1_planted, c2_zero_numerator, c3_zero_denominator, c4_floor, c4b_numerator_floor):
    if not fn(): raise SystemExit(f'CONTROL FAIL {fn.__name__}')

PATH='/home/claude/triage/data/mouse_m2.h5ad'; GRP='raw/X'; LAB='mouse_m2'
sym={g: g.capitalize() for g in NUM+REF+DIAG}
want=[sym[g] for g in NUM+REF+DIAG]
A=ad.read_h5ad(PATH, backed='r'); var=A.raw.var
c5b_family_sweep(var, want, LAB)
ok,gidx=c5_gene_completeness(var, want, LAB)
if not ok: raise SystemExit(f"CONTROL FAIL C5: {CONTROLS[f'C5_gene_completeness_{LAB}']}")
cols=[gidx[s] for s in want]
percell=scan_csr(PATH, GRP, cols, A.n_obs)
if not c6_roundtrip(PATH, GRP, cols, percell, LAB):
    raise SystemExit(f"CONTROL FAIL C6: {CONTROLS[f'C6_roundtrip_{LAB}']}")

obs=A.obs[['donor_id','cell_type','THR','treatment']].astype(str).copy()
for k,s in enumerate(want):
    canon=[g for g in NUM+REF+DIAG if sym[g]==s][0]
    obs[canon]=percell[:,k]
sub=obs[(obs.THR=='WT-THR')&(obs.treatment=='C')].copy()
print(f"WT-THR control subset: {len(sub)} cells, donors {sorted(sub.donor_id.unique())}")
cols_present=[g for g in NUM+REF+DIAG]
agg={g:(g,'sum') for g in cols_present}; agg['n_cells']=(cols_present[0],'size')
g=sub.groupby(['donor_id','cell_type'],observed=True).agg(**agg).reset_index()
if not c7_group_completeness(set(map(tuple,g[['donor_id','cell_type']].values)), sub, LAB):
    raise SystemExit('CONTROL FAIL C7')
for r in REF:
    for n in NUM:
        g[f'{n}_per_{r}']=ratio_from_counts(g[n].values, g[r].values,
                                            pos_total=(g['AP1S1']+g['AP1S2']).values)
g['species']='mouse'
g.to_csv('/home/claude/triage/report/stoich_ratios_mouse_m2.csv',index=False)
json.dump(CONTROLS, open('/home/claude/triage/report/controls_stoich_mouse_m2.json','w'), indent=1)
print('ALL CONTROLS PASS')
CGE=['VIP GABAergic interneuron','lamp5 GABAergic interneuron','sncg GABAergic interneuron']
MGE=['pvalb GABAergic interneuron','sst GABAergic interneuron']
t=g[g.cell_type.isin(CGE+MGE)].copy()
t['lineage']=np.where(t.cell_type.isin(CGE),'CGE','MGE')
print(t[['donor_id','cell_type','lineage','n_cells','AP1S1','AP1S2','AP1B1',
         'AP1S1_per_AP1B1','AP1S2_per_AP1B1']].round(4).to_string(index=False))
