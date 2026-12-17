"""Per-donor AP1S2/(AP1S1+AP1S2) share from raw counts.
Controls run on every execution; script exits non-zero if any control fails."""
import sys, json
import numpy as np, pandas as pd, h5py
import anndata as ad

FLOOR = 20           # minimum summed counts across the two members per group
CHUNK = 20000
CONTROLS = {}

# ---------------- estimator ----------------
def share_from_counts(n_s1, n_s2, floor=FLOOR):
    """AP1S2 share of the AP1S1+AP1S2 position. NaN below the count floor."""
    tot = n_s1 + n_s2
    out = np.where(tot >= floor, np.divide(n_s2, np.where(tot == 0, 1, tot)), np.nan)
    return out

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
    s1 = np.array([25.0, 10.0]); s2 = np.array([75.0, 30.0])
    got = share_from_counts(s1, s2)
    ok = np.allclose(got, [0.75, 0.75])
    CONTROLS['C1_planted_0.75'] = {'expected': [0.75, 0.75], 'got': got.tolist(), 'pass': bool(ok)}
    return ok

def c2_zero():
    got = share_from_counts(np.array([100.0]), np.array([0.0]))
    ok = np.allclose(got, [0.0])
    CONTROLS['C2_zero_case'] = {'expected': [0.0], 'got': got.tolist(), 'pass': bool(ok)}
    return ok

def c3_one():
    got = share_from_counts(np.array([0.0]), np.array([100.0]))
    ok = np.allclose(got, [1.0])
    CONTROLS['C3_unit_case'] = {'expected': [1.0], 'got': got.tolist(), 'pass': bool(ok)}
    return ok

def c4_floor():
    got = share_from_counts(np.array([10.0, 10.0]), np.array([9.0, 10.0]))
    ok = np.isnan(got[0]) and np.isclose(got[1], 0.5)
    CONTROLS['C4_floor'] = {'tot19_is_nan': bool(np.isnan(got[0])),
                            'tot20_value': None if np.isnan(got[1]) else float(got[1]),
                            'pass': bool(ok)}
    return ok

def c5_gene_completeness(var, targets, label):
    """A loop over found genes cannot reveal a gene the table lacks: check directly."""
    names = var['feature_name'].astype(str)
    counts = {t: int((names == t).sum()) for t in targets}
    ok = all(v == 1 for v in counts.values())
    CONTROLS[f'C5_gene_completeness_{label}'] = {'match_counts': counts, 'pass': bool(ok)}
    return ok, {t: int(np.flatnonzero((names == t).values)[0]) for t in targets} if ok else None

def c6_roundtrip(h5path, group, col_idx, percell, label, seed=0):
    """Chunked scan vs a direct anndata read on a random subset of cells."""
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

def c7_group_completeness(found_groups, obs, label):
    """Every (donor, cell_type) present in obs must appear in the result table."""
    expected = set(map(tuple, obs[['donor_id', 'cell_type']].astype(str).drop_duplicates().values))
    missing = expected - found_groups
    ok = len(missing) == 0
    CONTROLS[f'C7_group_completeness_{label}'] = {'n_expected': len(expected),
                                                  'n_found': len(found_groups),
                                                  'n_missing': len(missing),
                                                  'missing_examples': sorted(missing)[:5],
                                                  'pass': bool(ok)}
    return ok

# ---------------- main ----------------
def run(h5path, group, label, symbols, assay_filter=None):
    s1, s2 = symbols
    A = ad.read_h5ad(h5path, backed='r')
    var = A.raw.var if group == 'raw/X' else A.var
    ok, gidx = c5_gene_completeness(var, [s1, s2], label)
    if not ok:
        raise SystemExit(f"CONTROL FAIL C5 {label}: {CONTROLS[f'C5_gene_completeness_{label}']}")
    cols = [gidx[s1], gidx[s2]]
    percell = scan_csr(h5path, group, cols, A.n_obs)
    if not c6_roundtrip(h5path, group, cols, percell, label):
        raise SystemExit(f"CONTROL FAIL C6 {label}: {CONTROLS[f'C6_roundtrip_{label}']}")

    obs = A.obs[['donor_id', 'cell_type', 'assay', 'sex']].astype(str).copy()
    obs['AP1S1'] = percell[:, 0]; obs['AP1S2'] = percell[:, 1]
    if assay_filter is not None:
        obs = obs[obs['assay'] == assay_filter].copy()

    g = obs.groupby(['donor_id', 'cell_type'], observed=True).agg(
        n_cells=('AP1S1', 'size'), AP1S1=('AP1S1', 'sum'), AP1S2=('AP1S2', 'sum'),
        sex=('sex', 'first')).reset_index()
    if not c7_group_completeness(set(map(tuple, g[['donor_id', 'cell_type']].values)), obs, label):
        raise SystemExit(f"CONTROL FAIL C7 {label}")
    g['total'] = g.AP1S1 + g.AP1S2
    g['share_AP1S2'] = share_from_counts(g.AP1S1.values, g.AP1S2.values)
    g['species'] = label
    return g

if __name__ == '__main__':
    for fn in (c1_planted, c2_zero, c3_one, c4_floor):
        if not fn():
            raise SystemExit(f"CONTROL FAIL: {fn.__name__} -> {CONTROLS}")
    mac = run('/home/claude/triage/data/macaque_mtg.h5ad', 'X', 'macaque', ('AP1S1','AP1S2'))
    hum = run('/home/claude/triage/data/human_mtg.h5ad', 'raw/X', 'human', ('AP1S1','AP1S2'), assay_filter="10x 3' v3")
    mou = run('/home/claude/triage/data/mouse_m1.h5ad', 'raw/X', 'mouse', ('Ap1s1','Ap1s2'))
    res = pd.concat([mac, hum, mou], ignore_index=True)
    res.to_csv('/home/claude/triage/results_sigma_share_percell.csv', index=False)
    json.dump(CONTROLS, open('/home/claude/triage/controls.json', 'w'), indent=1)
    print("ALL CONTROLS PASS")
    print(json.dumps(CONTROLS, indent=1))
    print("\nwrote results_sigma_share_percell.csv and controls.json")
