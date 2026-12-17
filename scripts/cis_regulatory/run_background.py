"""Promoter alignability background: where does AP1S2 sit among X-linked genes?

Statistic per gene, in a TSS +/- 5 kb window:
    f_mac  = fraction of human window bases alignable to Macaca fascicularis
    f_mus  = fraction alignable to Mus musculus
    retained_minus_lost = f_mac - f_mus

High values mean primate-retained and rodent-diverged, which is the shape the
AP1S2 expression result would predict if it has a cis-regulatory basis.
Controls from cov.py run before any network call.
"""
import csv, json, os, random, sys, threading, time, urllib.error, urllib.parse, urllib.request
from queue import Queue
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov import frac, check as control_check, CONTROLS

E = 'https://rest.ensembl.org'
WIN = 5000
SPECIES = ['macaca_fascicularis', 'mus_musculus']
NX, NAUT = 300, 200
THREADS = 6
OUT = '/home/claude/cisbg/report/background_alignability.csv'

control_check()
print('estimator controls: %d, all pass' % len(CONTROLS), flush=True)

def get(path, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(E + path), timeout=180) as r:
                return json.load(r)
        except urllib.error.HTTPError as ex:
            if ex.code in (429, 500, 502, 503, 504) and i < tries - 1:
                time.sleep(float(ex.headers.get('Retry-After') or (3 * (i + 1)))); continue
            if ex.code == 400:
                return None          # no alignment defined for this region
            if i == tries - 1: raise
            time.sleep(3 * (i + 1))
        except Exception:
            if i == tries - 1: raise
            time.sleep(3 * (i + 1))

def align_frac(chrom, tss, sp):
    a, b = tss - WIN, tss + WIN
    q = urllib.parse.urlencode([('method', 'LASTZ_NET'), ('species_set', 'homo_sapiens'),
                                ('species_set', sp), ('content-type', 'application/json')])
    d = get('/alignment/region/homo_sapiens/%s:%d..%d?%s' % (chrom, a, b, q))
    if d is None:
        return None
    if isinstance(d, dict) and 'error' in d:
        return None
    blocks = []
    for blk in (d if isinstance(d, list) else [d]):
        for al in blk.get('alignments', []):
            if al['species'] == 'homo_sapiens':
                blocks.append((int(al['start']), int(al['end'])))
    return frac(blocks, a, b)

# ---------------- gene set ----------------
G = json.load(open('/home/claude/cisbg/report/genes_X.json'))
Xg = G['X']
random.seed(11)
sampleX = random.sample(Xg, min(NX, len(Xg)))
# completeness: the gene the analysis is about must be in the set that is measured
ids = {g['gene_id'] for g in sampleX}
if 'ENSG00000182287' not in ids:
    sampleX.append([g for g in Xg if g['gene_id'] == 'ENSG00000182287'][0])
assert any(g['gene_id'] == 'ENSG00000182287' for g in sampleX), 'AP1S2 missing from the measured set'

aut = []
for ch in ('7', '11'):
    L = get('/info/assembly/homo_sapiens/%s?content-type=application/json' % ch)['length']
    for a in range(1, L + 1, 4_000_000):
        b = min(a + 4_000_000 - 1, L)
        for g in get('/overlap/region/homo_sapiens/%s:%d-%d?feature=gene;biotype=protein_coding;'
                     'content-type=application/json' % (ch, a, b)) or []:
            if g.get('biotype') == 'protein_coding':
                st = int(g['strand'])
                aut.append({'gene_id': g['id'], 'symbol': g.get('external_name') or g['id'],
                            'chrom': str(g['seq_region_name']), 'strand': st,
                            'tss': int(g['start']) if st == 1 else int(g['end'])})
aut = {g['gene_id']: g for g in aut}
sampleA = random.sample(list(aut.values()), min(NAUT, len(aut)))
if 'ENSG00000106367' not in {g['gene_id'] for g in sampleA} and 'ENSG00000106367' in aut:
    sampleA.append(aut['ENSG00000106367'])          # AP1S1, the paralog, as a named comparator

jobs = [dict(g, chrom_class='X') for g in sampleX] + [dict(g, chrom_class='autosome') for g in sampleA]
print('genes to measure: %d X, %d autosomal, %d total' % (len(sampleX), len(sampleA), len(jobs)), flush=True)

# ---------------- run ----------------
q = Queue()
for j in jobs: q.put(j)
rows, lock, done = [], threading.Lock(), [0]

def worker():
    while True:
        try: g = q.get_nowait()
        except Exception: return
        try:
            r = {'gene_id': g['gene_id'], 'symbol': g['symbol'], 'chrom': g['chrom'],
                 'chrom_class': g['chrom_class'], 'tss': g['tss'], 'window_bp': 2 * WIN + 1}
            for sp in SPECIES:
                r['frac_' + sp.split('_')[0][:3] + ('_' + sp.split('_')[1][:3])] = align_frac(g['chrom'], g['tss'], sp)
            with lock:
                rows.append(r); done[0] += 1
                if done[0] % 25 == 0:
                    print('  %d/%d' % (done[0], len(jobs)), flush=True)
        except Exception as ex:
            with lock:
                rows.append({'gene_id': g['gene_id'], 'symbol': g['symbol'], 'chrom': g['chrom'],
                             'chrom_class': g['chrom_class'], 'tss': g['tss'],
                             'window_bp': 2 * WIN + 1, 'error': str(ex)[:120]})
                done[0] += 1
        finally:
            q.task_done()

ts = [threading.Thread(target=worker, daemon=True) for _ in range(THREADS)]
[t.start() for t in ts]; [t.join() for t in ts]

cols = ['gene_id', 'symbol', 'chrom', 'chrom_class', 'tss', 'window_bp',
        'frac_mac_fas', 'frac_mus_mus', 'error']
with open(OUT, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore'); w.writeheader()
    for r in rows: w.writerow(r)
json.dump(CONTROLS, open('/home/claude/cisbg/report/controls_background.json', 'w'), indent=1)
print('wrote %d rows to %s' % (len(rows), OUT), flush=True)
