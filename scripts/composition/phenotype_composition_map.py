"""Map Ap1s2/AP1S2 phenotype classes onto the measured sigma1B share gap.

Positive controls on every derived statistic run here, in the pipeline,
not once at development time.
"""
import csv, json, collections, math, sys
import numpy as np

BASE = '/home/claude/triage/report/'

# ---------- estimator under test ----------
def median_share(values):
    """Median of a list of shares, NaN-safe. Returns (median, n_used)."""
    v = [float(x) for x in values if x not in ('', None) and not (isinstance(x, float) and math.isnan(float(x)))]
    v = [x for x in v if not math.isnan(x)]
    if not v:
        return float('nan'), 0
    return float(np.median(v)), len(v)

def gap(human_med, mouse_med):
    """Human minus mouse share. NaN if either side missing."""
    if math.isnan(human_med) or math.isnan(mouse_med):
        return float('nan')
    return human_med - mouse_med

# ---------- positive controls ----------
controls = {}

# C1: planted median, odd and even length, with a known answer
c1a = median_share([0.1, 0.5, 0.9])            # true median 0.5
c1b = median_share([0.0, 1.0, 5.0, 10.0])      # true median 3.0  (NOT 2.5)
controls['C1_median_odd']  = {'got': c1a[0], 'true': 0.5, 'pass': bool(abs(c1a[0]-0.5) < 1e-12)}
controls['C1_median_even'] = {'got': c1b[0], 'true': 3.0, 'pass': bool(abs(c1b[0]-3.0) < 1e-12)}

# C2: zero case — a cell type where every donor is zero must return exactly 0, not NaN
c2 = median_share([0.0, 0.0, 0.0, 0.0])
controls['C2_all_zero'] = {'got': c2[0], 'true': 0.0, 'n': c2[1], 'pass': bool(c2[0] == 0.0 and c2[1] == 4)}

# C3: empty / all-NaN input must return NaN and n=0, never 0.0
c3 = median_share([float('nan'), float('nan')])
controls['C3_all_nan'] = {'got': ('nan' if math.isnan(c3[0]) else c3[0]), 'n': c3[1],
                          'pass': bool(math.isnan(c3[0]) and c3[1] == 0)}

# C4: planted gap with a set true answer, including a zero gap
controls['C4_gap_planted'] = {'got': gap(0.85, 0.34), 'true': 0.51,
                              'pass': bool(abs(gap(0.85, 0.34) - 0.51) < 1e-12)}
controls['C4_gap_zero']    = {'got': gap(0.5, 0.5), 'true': 0.0,
                              'pass': bool(gap(0.5, 0.5) == 0.0)}
g_nan = gap(float('nan'), 0.3)
controls['C4_gap_missing'] = {'got': ('nan' if math.isnan(g_nan) else g_nan),
                              'pass': bool(math.isnan(g_nan))}

# C5: completeness — the set being checked must be the whole set, not a hand-written list.
#     Build the cell-type list FROM the file, then assert nothing in the file was dropped.
rows = list(csv.DictReader(open(BASE + 'master_shares.csv')))
all_ct_in_file = set(r['cell_type'].strip().lower() for r in rows)

by = collections.defaultdict(list)
for r in rows:
    by[(r['species'], r['cell_type'].strip().lower())].append(r['share_AP1S2'])

ct_seen = set(k[1] for k in by)
controls['C5_completeness'] = {'cell_types_in_file': len(all_ct_in_file),
                               'cell_types_grouped': len(ct_seen),
                               'pass': bool(all_ct_in_file == ct_seen)}

if not all(c['pass'] for c in controls.values()):
    json.dump(controls, open(BASE + 'controls_phenotype_map.json', 'w'), indent=1)
    print('CONTROL FAILURE', json.dumps(controls, indent=1))
    sys.exit(1)

# ---------- the measurement ----------
out = []
for ct in sorted(ct_seen):
    h, nh = median_share(by.get(('human', ct), []))
    m, nm = median_share(by.get(('mouse', ct), []))
    rt, nr = median_share(by.get(('rat', ct), []))
    mq, nq = median_share(by.get(('macaque', ct), []))
    out.append({'cell_type': ct,
                'human': h, 'n_human': nh,
                'macaque': mq, 'n_macaque': nq,
                'mouse': m, 'n_mouse': nm,
                'rat': rt, 'n_rat': nr,
                'gap_human_minus_mouse': gap(h, m)})

with open(BASE + 'phenotype_composition_map.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
    w.writeheader()
    for r in out:
        w.writerow(r)

json.dump(controls, open(BASE + 'controls_phenotype_map.json', 'w'), indent=1)

print('controls: all %d passed' % len(controls))
print()
print('%-58s %8s %8s %8s %8s %9s' % ('cell_type', 'human', 'macaq', 'mouse', 'rat', 'H-M gap'))
for r in out:
    def f(x, n):
        return ('%.4f(%d)' % (x, n)) if not math.isnan(x) else '   -    '
    g = r['gap_human_minus_mouse']
    print('%-58s %9s %9s %9s %9s %8s' % (
        r['cell_type'][:58], f(r['human'], r['n_human']), f(r['macaque'], r['n_macaque']),
        f(r['mouse'], r['n_mouse']), f(r['rat'], r['n_rat']),
        ('%+.4f' % g) if not math.isnan(g) else '  -'))
