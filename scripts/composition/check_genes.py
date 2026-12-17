import sys
import anndata as ad
path, label = sys.argv[1], sys.argv[2]
A = ad.read_h5ad(path, backed='r')
var = A.var
print(f"[{label}] n_vars={A.n_vars}; var columns: {list(var.columns)}")
namecols = [c for c in var.columns if 'name' in c.lower() or 'symbol' in c.lower() or 'feature' in c.lower()]
print(f"[{label}] candidate symbol columns: {namecols}")
targets = ['AP1S1','AP1S2','AP1S3','AP1M1','AP1G1','AP1B1','SOX10','PLP1']
for col in namecols + ['<index>']:
    s = var.index.astype(str) if col=='<index>' else var[col].astype(str)
    hits = {t: list(s[s.str.upper()==t]) for t in targets}
    found = {k:v for k,v in hits.items() if v}
    print(f"[{label}] via {col}: found {sorted(found.keys())}")
