"""Promoter alignability estimator for the cis-regulatory background.

The statistic, per gene and per non-human species:
    frac = (human bases in the promoter window covered by any alignment block)
           / (window length)

The union is the point. Alignment blocks overlap, so summing block lengths
inflates coverage above 1.0. Every control below exists because of that.
"""
import math

def union_coverage(blocks, win_start, win_end):
    """blocks: iterable of (start, end) inclusive human coordinates.
    Returns bases of the window covered by the union of the blocks."""
    L = win_end - win_start + 1
    if L <= 0:
        raise ValueError('empty window')
    iv = []
    for s, e in blocks:
        if s > e:
            s, e = e, s
        s = max(s, win_start)
        e = min(e, win_end)
        if s <= e:
            iv.append((s, e))
    if not iv:
        return 0
    iv.sort()
    tot = 0
    cs, ce = iv[0]
    for s, e in iv[1:]:
        if s <= ce + 1:          # overlapping or exactly adjacent
            ce = max(ce, e)
        else:
            tot += ce - cs + 1
            cs, ce = s, e
    tot += ce - cs + 1
    return tot

def frac(blocks, win_start, win_end):
    return union_coverage(blocks, win_start, win_end) / (win_end - win_start + 1)

# ----------------------------- positive controls -----------------------------
CONTROLS = {}

def _c(name, got, want, ok=None):
    ok = (abs(got - want) < 1e-12) if ok is None else ok
    CONTROLS[name] = {'got': got, 'expected': want, 'pass': bool(ok)}
    return ok

# C1 two disjoint blocks of 100 and 200 bp in a 1000 bp window -> 0.300
_c('C1_disjoint', frac([(1000, 1099), (1500, 1699)], 1000, 1999), 0.300)

# C2 THE BUG GUARD: two blocks overlapping by 50 bp. Summing lengths gives
#    (100+100)/1000 = 0.200; the union is 150 bp -> 0.150.
_c('C2_overlap_is_union_not_sum', frac([(1000, 1099), (1050, 1149)], 1000, 1999), 0.150)

# C3 zero case: no blocks at all must be exactly 0.0, never NaN
_z = frac([], 1000, 1999)
_c('C3_zero_case', _z, 0.0, ok=(_z == 0.0 and not math.isnan(_z)))

# C4 full coverage -> exactly 1.0, and cannot exceed it
_c('C4_full', frac([(500, 2500)], 1000, 1999), 1.0)
_c('C4_cannot_exceed_one', frac([(0, 9999), (0, 9999), (0, 9999)], 1000, 1999), 1.0)

# C5 blocks entirely outside the window contribute nothing
_c('C5_outside_window', frac([(1, 99), (5000, 6000)], 1000, 1999), 0.0)

# C6 adjacent-but-not-overlapping blocks must merge, not double count the join
_c('C6_adjacent', frac([(1000, 1099), (1100, 1199)], 1000, 1999), 0.200)

# C7 reversed coordinates are normalised, not silently dropped
_c('C7_reversed_input', frac([(1099, 1000)], 1000, 1999), 0.100)

def check():
    bad = {k: v for k, v in CONTROLS.items() if not v['pass']}
    if bad:
        raise SystemExit('CONTROL FAILURE: %s' % bad)
    return CONTROLS

if __name__ == '__main__':
    check()
    for k, v in CONTROLS.items():
        print('%-32s got %-8s expected %-8s PASS' % (k, round(v['got'], 6), v['expected']))
    print('\n%d controls, all pass' % len(CONTROLS))
