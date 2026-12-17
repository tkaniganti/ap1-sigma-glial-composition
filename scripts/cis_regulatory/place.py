"""Place AP1S2 in the promoter-alignability background. Controls on the
percentile estimator run first, against planted data with a known answer."""
import csv, json, math, statistics as st

def pct_rank(values, x):
    """Percentile of x within values: fraction of values strictly below x,
    plus half the ties. Returns 0..100."""
    v = [y for y in values if y is not None and not math.isnan(y)]
    if not v: return float('nan')
    below = sum(1 for y in v if y < x)
    ties  = sum(1 for y in v if y == x)
    return 100.0 * (below + 0.5 * ties) / len(v)

C = {}
def _c(n, got, want):
    C[n] = {'got': got, 'expected': want, 'pass': bool(abs(got - want) < 1e-9)}

_c('C1_median_is_50', pct_rank([1, 2, 3, 4, 5], 3), 50.0)          # 2 below + 0.5 tie of 5
_c('C2_minimum', pct_rank([1, 2, 3], 1), 100.0 * 0.5 / 3)
_c('C3_maximum', pct_rank([1, 2, 3], 3), 100.0 * 2.5 / 3)
_c('C4_outside_above', pct_rank([1, 2, 3], 99), 100.0)
_c('C5_outside_below', pct_rank([1, 2, 3], -99), 0.0)
_c('C6_zero_value_case', pct_rank([0.0, 0.0, 1.0], 0.0), 100.0 * 1.0 / 3)
bad = {k: v for k, v in C.items() if not v['pass']}
if bad: raise SystemExit('CONTROL FAILURE %s' % bad)

R = list(csv.DictReader(open('/home/claude/cisbg/report/background_alignability.csv')))
def f(r, k):
    v = r.get(k, '')
    return float(v) if v not in ('', None) else None

errs = [r for r in R if r.get('error')]
rows = []
for r in R:
    if r.get('error'): continue
    mac, mus = f(r, 'frac_mac_fas'), f(r, 'frac_mus_mus')
    if mac is None or mus is None: continue
    rows.append({'symbol': r['symbol'], 'gene_id': r['gene_id'], 'chrom_class': r['chrom_class'],
                 'mac': mac, 'mus': mus, 'diff': mac - mus})

print('rows read %d | errors %d | usable %d' % (len(R), len(errs), len(rows)))
if errs:
    print('  error examples:', [e['symbol'] for e in errs][:6])

X   = [r for r in rows if r['chrom_class'] == 'X']
AUT = [r for r in rows if r['chrom_class'] == 'autosome']
print('  usable X %d, autosomal %d' % (len(X), len(AUT)))
print()

for name, grp in (('X-linked', X), ('autosomal', AUT)):
    if not grp: continue
    print('%-10s  macaque frac  median %.4f | mouse frac  median %.4f | diff median %.4f'
          % (name, st.median([r['mac'] for r in grp]), st.median([r['mus'] for r in grp]),
             st.median([r['diff'] for r in grp])))
print()

TARGETS = {'AP1S2': 'X', 'AP1S1': 'autosome'}
out = []
for sym, cls in TARGETS.items():
    hit = [r for r in rows if r['symbol'] == sym]
    if not hit:
        print('%-7s NOT MEASURED' % sym); continue
    r = hit[0]
    grp = X if cls == 'X' else AUT
    pm = pct_rank([g['mus'] for g in grp], r['mus'])
    pa = pct_rank([g['mac'] for g in grp], r['mac'])
    pd = pct_rank([g['diff'] for g in grp], r['diff'])
    print('%-7s  macaque %.4f (%.1f pct)  mouse %.4f (%.1f pct)  diff %+.4f (%.1f pct of %s set, n=%d)'
          % (sym, r['mac'], pa, r['mus'], pm, r['diff'], pd, cls, len(grp)))
    out.append({'symbol': sym, 'chrom_class': cls, 'frac_macaque': round(r['mac'], 4),
                'pct_macaque': round(pa, 1), 'frac_mouse': round(r['mus'], 4),
                'pct_mouse': round(pm, 1), 'diff_mac_minus_mus': round(r['diff'], 4),
                'pct_diff': round(pd, 1), 'background_n': len(grp)})

with open('/home/claude/cisbg/report/ap1s2_placement.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
json.dump(C, open('/home/claude/cisbg/report/controls_placement.json', 'w'), indent=1)
print('\n%d percentile controls, all pass' % len(C))
