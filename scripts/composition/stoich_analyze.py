"""Within-species OPC -> oligodendrocyte change in each stoichiometric ratio.
Reads report/stoich_ratios.csv. Controls on the paired-delta estimator run here too."""
import json
import numpy as np, pandas as pd
from scipy import stats

CTRL = {}
OPC, OLG = 'oligodendrocyte precursor cell', 'oligodendrocyte'
REF = ['AP1B1', 'AP1G1', 'AP1M1']
NUM = ['AP1S1', 'AP1S2']

def paired_delta(df, col):
    """Per-donor (oligodendrocyte - OPC) for one ratio column."""
    a = df[df.cell_type == OPC].set_index('donor_id')[col]
    b = df[df.cell_type == OLG].set_index('donor_id')[col]
    j = pd.concat([a.rename('opc'), b.rename('olg')], axis=1).dropna()
    return j.olg - j.opc

# --- controls with a set true answer, including a zero case ---
def controls():
    f = pd.DataFrame({'donor_id': ['d1','d1','d2','d2','d3','d3'],
                      'cell_type': [OPC,OLG]*3,
                      'r': [1.0,3.0, 2.0,2.0, 5.0,1.0]})
    d = paired_delta(f, 'r')
    CTRL['C1_planted_deltas'] = {'expected': {'d1':2.0,'d2':0.0,'d3':-4.0},
                                 'got': {k: float(v) for k, v in d.items()},
                                 'pass': bool(np.allclose(sorted(d.values), [-4.0,0.0,2.0]))}
    CTRL['C2_zero_case'] = {'note': 'donor d2 has an exactly zero delta',
                            'got': float(d['d2']), 'pass': bool(d['d2'] == 0.0)}
    g = pd.DataFrame({'donor_id': ['x','x'], 'cell_type': [OPC,OLG], 'r': [np.nan, 2.0]})
    CTRL['C3_nan_donor_dropped'] = {'n_pairs': int(len(paired_delta(g,'r'))), 'expected': 0,
                                    'pass': bool(len(paired_delta(g,'r')) == 0)}
    ok = all(v['pass'] for v in CTRL.values())
    if not ok:
        raise SystemExit(f"CONTROL FAIL: {json.dumps(CTRL, indent=1)}")
    print("paired-delta controls pass (planted +2/0/-4, zero case, NaN donor dropped)\n")

controls()
d = pd.read_csv('report/stoich_ratios.csv')
d = d[d.cell_type.isin([OPC, OLG])].copy()
print("groups found per species:")
print(d.groupby(['species','cell_type']).agg(donors=('donor_id','nunique'),
                                             cells=('n_cells','sum')).to_string(), "\n")

# --- reference-position diagnostic: does the reference's own position shift? ---
print("# reference-position diagnostic (minor paralog's share of its own position)")
dg = d.copy()
dg['gamma_AP1G2_frac'] = dg.AP1G2 / (dg.AP1G1 + dg.AP1G2).replace(0, np.nan)
dg['mu_AP1M2_frac']    = dg.AP1M2 / (dg.AP1M1 + dg.AP1M2).replace(0, np.nan)
print(dg.groupby(['species','cell_type'])[['gamma_AP1G2_frac','mu_AP1M2_frac']]
        .median().round(4).to_string(), "\n")

rows = []
for sp in ['human', 'macaque', 'mouse']:
    s = d[d.species == sp]
    for ref in REF:
        for num in NUM:
            col = f'{num}_per_{ref}'
            med_opc = s[s.cell_type == OPC][col].median()
            med_olg = s[s.cell_type == OLG][col].median()
            dl = paired_delta(s, col)
            if len(dl) >= 2:
                sgn = int((dl > 0).sum())
                pb = stats.binomtest(sgn, len(dl), 0.5).pvalue
                w = stats.wilcoxon(dl).pvalue if len(dl) >= 5 else np.nan
            else:
                sgn, pb, w = (int((dl > 0).sum()) if len(dl) else 0), np.nan, np.nan
            rows.append(dict(species=sp, reference=ref, paralog=num,
                             median_OPC=med_opc, median_oligo=med_olg,
                             n_donors=len(dl), median_delta=dl.median() if len(dl) else np.nan,
                             n_positive=sgn, p_sign=pb, p_wilcoxon=w))
r = pd.DataFrame(rows)
r.to_csv('report/stoich_opc_to_oligo.csv', index=False)
pd.set_option('display.width', 200)
print("# within-species OPC -> oligodendrocyte change, per reference, per paralog")
print(r.round(4).to_string(index=False))
json.dump(CTRL, open('report/controls_stoich_analyze.json','w'), indent=1)
print("\nwrote report/stoich_opc_to_oligo.csv")
