"""Stoichiometric normalisation of the AP-1 sigma paralogs.

Each sigma paralog's summed counts are divided by a single AP-1 reference
subunit, three references used SEPARATELY (never pooled) so that disagreement
between them stays visible:
    AP1B1  beta  position  (single-member position in AP-1)
    AP1G1  gamma position  (paralog AP1G2 reported as a diagnostic)
    AP1M1  mu    position  (paralog AP1M2 reported as a diagnostic)

Primary readout is the WITHIN-species OPC -> oligodendrocyte change in each
ratio, which is immune to cross-species differences in per-gene capture.

Controls run on every execution; the script exits non-zero if any fails.
"""
import sys, json
import numpy as np, pandas as pd, h5py
import anndata as ad

FLOOR = 20        # minimum summed reference counts per group
POS_FLOOR = 20    # minimum summed AP1S1+AP1S2 counts per group (same floor as the share)
CHUNK = 20000
CONTROLS = {}

# ---------------- estimator ----------------
def ratio_from_counts(n_num, n_ref, pos_total=None, floor=FLOOR, pos_floor=POS_FLOOR):
    """Paralog counts per reference-subunit count.

    NaN unless BOTH hold: the reference clears `floor`, and the sigma position
    (AP1S1+AP1S2) clears `pos_floor`. The second guard is the one that matters:
    a floor on the reference alone admits groups whose numerator is single
    digits, and a tiny numerator over an abundant denominator yields a small
    ratio almost regardless of biology, so a group with more cells wins by
    construction. pos_total must be supplied for real data; it is optional only
    so the arithmetic controls below can exercise the reference guard alone.
    """
    n_num = np.asarray(n_num, dtype=np.float64)
    n_ref = np.asarray(n_ref, dtype=np.float64)
    ok = n_ref >= floor
    if pos_total is not None:
        ok = ok & (np.asarray(pos_total, dtype=np.float64) >= pos_floor)
    safe = np.where(n_ref == 0, 1.0, n_ref)
    return np.where(ok, n_num / safe, np.nan)

def scan_csr(h5path, group, col_idx, n_rows):
    """Sum counts for the given gene columns, per cell, by chunked CSR scan."""
    out = np.zeros((n_rows, len(col_idx)), dtype=np.float64)
    want = {c: k for k, c in enumerate(col_idx)}
    with h5py.File(h5path, 'r') as f:
        g = f[group]
        indptr = g['indptr'][:]
        for start in range(0, n_rows, CHUNK):
            stop = min(start + CHUNK, n_rows)
            lo, hi = indptr[start], indptr[stop]
            idx = g['indices'][lo:hi]
            dat = g['data'][lo:hi]
            rel = indptr[start:stop + 1] - lo
            for c, k in want.items():
                m = idx == c
                if not m.any():
                    continue
                pos = np.flatnonzero(m)
                rows = np.searchsorted(rel, pos, side='right') - 1
                np.add.at(out[:, k], rows + start, dat[pos])
    return out

# ---------------- controls ----------------
def c1_planted():
    got = ratio_from_counts([50.0, 100.0], [25.0, 25.0])
    ok = np.allclose(got, [2.0, 4.0])
    CONTROLS['C1_planted_2.0_and_4.0'] = {'expected': [2.0, 4.0], 'got': got.tolist(), 'pass': bool(ok)}
    return ok

def c2_zero_numerator():
    got = ratio_from_counts([0.0], [100.0])
    ok = np.allclose(got, [0.0])
    CONTROLS['C2_zero_numerator'] = {'expected': [0.0], 'got': got.tolist(), 'pass': bool(ok)}
    return ok

def c3_zero_denominator():
    got = ratio_from_counts([100.0], [0.0])
    ok = bool(np.isnan(got[0]))
    CONTROLS['C3_zero_denominator_is_nan'] = {'got': None if ok else float(got[0]), 'pass': ok}
    return ok

def c4_floor():
    got = ratio_from_counts([38.0, 40.0], [19.0, 20.0])
    ok = bool(np.isnan(got[0])) and np.isclose(got[1], 2.0)
    CONTROLS['C4_floor'] = {'ref19_is_nan': bool(np.isnan(got[0])),
                            'ref20_value': None if np.isnan(got[1]) else float(got[1]),
                            'pass': bool(ok)}
    return ok

def c4b_numerator_floor():
    """The guard C4 did not test: an abundant reference must NOT rescue a group
    whose sigma position is below the floor."""
    got = ratio_from_counts([5.0, 40.0], [500.0, 500.0], pos_total=[19.0, 20.0])
    ok = bool(np.isnan(got[0])) and bool(np.isclose(got[1], 0.08))
    CONTROLS['C4b_position_floor_not_rescued_by_reference'] = {
        'pos19_abundant_ref_is_nan': bool(np.isnan(got[0])),
        'pos20_value': None if np.isnan(got[1]) else float(got[1]), 'pass': bool(ok)}
    return ok

def c5_gene_completeness(var, targets, label):
    """A loop over genes found cannot reveal a gene the table lacks: check directly."""
    names = var['feature_name'].astype(str)
    counts = {t: int((names == t).sum()) for t in targets}
    ok = all(v == 1 for v in counts.values())
    CONTROLS[f'C5_gene_completeness_{label}'] = {'match_counts': counts, 'pass': bool(ok)}
    if not ok:
        return False, None
    return True, {t: int(np.flatnonzero((names == t).values)[0]) for t in targets}

def c5b_family_sweep(var, named, label):
    """Open-ended: every adaptor-family symbol in the object, so a subunit the
    gene list leaves out is visible instead of silently absent."""
    names = var['feature_name'].astype(str)
    hit = sorted(n for n in set(names) if
                 len(n) >= 5 and n[:2].upper() == 'AP' and n[2].isdigit()
                 and n[3].upper() in ('S', 'B', 'G', 'M') and n[4:].isdigit())
    CONTROLS[f'C5b_family_sweep_{label}'] = {'family_symbols_in_object': hit,
                                             'named_by_this_script': sorted(named),
                                             'present_but_not_named': sorted(set(hit) - set(named))}
    return True

def c6_roundtrip(h5path, group, col_idx, percell, label, seed=0):
    rng = np.random.default_rng(seed)
    n = percell.shape[0]
    pick = np.sort(rng.choice(n, size=min(400, n), replace=False))
    A = ad.read_h5ad(h5path, backed='r')
    M = A.raw[pick, :].X if group == 'raw/X' else A[pick, :].X
    M = np.asarray(M[:, col_idx].todense())
    ok = np.allclose(M, percell[pick, :])
    CONTROLS[f'C6_roundtrip_{label}'] = {'n_cells_checked': int(len(pick)),
                                         'max_abs_diff': float(np.abs(M - percell[pick, :]).max()),
                                         'pass': bool(ok)}
    return ok

def c7_group_completeness(found, obs, label):
    expected = set(map(tuple, obs[['donor_id', 'cell_type']].astype(str).drop_duplicates().values))
    missing = expected - found
    ok = len(missing) == 0
    CONTROLS[f'C7_group_completeness_{label}'] = {'n_expected': len(expected), 'n_found': len(found),
                                                  'n_missing': len(missing),
                                                  'missing_examples': sorted(missing)[:5], 'pass': bool(ok)}
    return ok

# ---------------- main ----------------
NUM = ['AP1S1', 'AP1S2']
REF = ['AP1B1', 'AP1G1', 'AP1M1']
DIAG = ['AP1S3', 'AP1G2', 'AP1M2']

def run(h5path, group, label, sym, assay_filter=None):
    """sym maps the canonical names above onto this object's symbols."""
    want = [sym[g] for g in NUM + REF + DIAG if sym.get(g)]
    A = ad.read_h5ad(h5path, backed='r')
    var = A.raw.var if group == 'raw/X' else A.var
    c5b_family_sweep(var, want, label)
    ok, gidx = c5_gene_completeness(var, want, label)
    if not ok:
        raise SystemExit(f"CONTROL FAIL C5 {label}: {CONTROLS[f'C5_gene_completeness_{label}']}")
    cols = [gidx[s] for s in want]
    percell = scan_csr(h5path, group, cols, A.n_obs)
    if not c6_roundtrip(h5path, group, cols, percell, label):
        raise SystemExit(f"CONTROL FAIL C6 {label}: {CONTROLS[f'C6_roundtrip_{label}']}")

    obs = A.obs[['donor_id', 'cell_type', 'assay']].astype(str).copy()
    for k, s in enumerate(want):
        canon = [g for g in NUM + REF + DIAG if sym.get(g) == s][0]
        obs[canon] = percell[:, k]
    if assay_filter is not None:
        obs = obs[obs['assay'] == assay_filter].copy()

    cols_present = [g for g in NUM + REF + DIAG if g in obs.columns]
    agg = {g: (g, 'sum') for g in cols_present}
    agg['n_cells'] = (cols_present[0], 'size')
    g = obs.groupby(['donor_id', 'cell_type'], observed=True).agg(**agg).reset_index()
    if not c7_group_completeness(set(map(tuple, g[['donor_id', 'cell_type']].values)), obs, label):
        raise SystemExit(f"CONTROL FAIL C7 {label}")

    for r in REF:
        if r not in g.columns:
            continue
        for n in NUM:
            g[f'{n}_per_{r}'] = ratio_from_counts(g[n].values, g[r].values,
                                                  pos_total=(g['AP1S1'] + g['AP1S2']).values)
    g['species'] = label
    return g

if __name__ == '__main__':
    for fn in (c1_planted, c2_zero_numerator, c3_zero_denominator, c4_floor, c4b_numerator_floor):
        if not fn():
            raise SystemExit(f"CONTROL FAIL: {fn.__name__} -> {CONTROLS}")
    H = {g: g for g in NUM + REF + DIAG}
    M = {g: g.capitalize() for g in NUM + REF + DIAG}
    out = []
    out.append(run('/home/claude/triage/data/human_mtg.h5ad', 'raw/X', 'human', H,
                   assay_filter="10x 3' v3"))
    out.append(run('/home/claude/triage/data/macaque_mtg.h5ad', 'X', 'macaque', H))
    out.append(run('/home/claude/triage/data/mouse_m1.h5ad', 'raw/X', 'mouse', M))
    res = pd.concat(out, ignore_index=True)
    res.to_csv('/home/claude/triage/report/stoich_ratios.csv', index=False)
    json.dump(CONTROLS, open('/home/claude/triage/report/controls_stoich.json', 'w'), indent=1)
    print("ALL CONTROLS PASS")
    for k, v in CONTROLS.items():
        print(' ', k, '->', json.dumps(v)[:220])
    print("\nwrote report/stoich_ratios.csv and report/controls_stoich.json")
