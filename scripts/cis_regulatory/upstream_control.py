"""Control for the coding-exon confound: repeat the background on a strand-aware
window lying strictly 5' of the TSS, so no gene body is included."""
import csv, json, os, random, sys, threading, time, urllib.error, urllib.parse, urllib.request
from queue import Queue
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov import frac, check as control_check

E='https://rest.ensembl.org'; WIN=5000; THREADS=6; N=150
control_check()

def upstream_window(tss, strand):
    """Strictly 5' of the TSS, no gene body. Returns (a, b) with a < b."""
    return (tss - WIN, tss - 1) if strand == 1 else (tss + 1, tss + WIN)

# control on the window rule itself, both strands, known answers
assert upstream_window(1000,  1) == (-4000, 999),  'plus-strand upstream window'
assert upstream_window(1000, -1) == (1001, 6000),  'minus-strand upstream window'
# AP1S2 is minus strand with TSS 15855705, so upstream is ABOVE the TSS
assert upstream_window(15855705, -1) == (15855706, 15860705), 'AP1S2 upstream window'

def get(path, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(E+path), timeout=180) as r:
                return json.load(r)
        except urllib.error.HTTPError as ex:
            if ex.code == 400: return None
            if i == tries-1: raise
            time.sleep(float(ex.headers.get('Retry-After') or 3*(i+1)))
        except Exception:
            if i == tries-1: raise
            time.sleep(3*(i+1))

def af(chrom, a, b, sp):
    q=urllib.parse.urlencode([('method','LASTZ_NET'),('species_set','homo_sapiens'),
                              ('species_set',sp),('content-type','application/json')])
    d=get('/alignment/region/homo_sapiens/%s:%d..%d?%s'%(chrom,a,b,q))
    if d is None or (isinstance(d,dict) and 'error' in d): return None
    bl=[(int(x['start']),int(x['end'])) for blk in (d if isinstance(d,list) else [d])
        for x in blk.get('alignments',[]) if x['species']=='homo_sapiens']
    return frac(bl,a,b)

G=json.load(open('/home/claude/cisbg/report/genes_X.json'))['X']
random.seed(23)
samp=random.sample(G, N)
if not any(g['gene_id']=='ENSG00000182287' for g in samp):
    samp.append([g for g in G if g['gene_id']=='ENSG00000182287'][0])
assert any(g['gene_id']=='ENSG00000182287' for g in samp), 'AP1S2 missing'
print('upstream-only control on %d X genes'%len(samp), flush=True)

q=Queue(); [q.put(g) for g in samp]; rows=[]; lock=threading.Lock(); n=[0]
def w():
    while True:
        try: g=q.get_nowait()
        except Exception: return
        a,b=upstream_window(g['tss'], g['strand'])
        try:
            r={'symbol':g['symbol'],'gene_id':g['gene_id'],'strand':g['strand'],
               'win_start':a,'win_end':b,
               'mac':af(g['chrom'],a,b,'macaca_fascicularis'),
               'mus':af(g['chrom'],a,b,'mus_musculus')}
        except Exception as ex:
            r={'symbol':g['symbol'],'gene_id':g['gene_id'],'error':str(ex)[:100]}
        with lock:
            rows.append(r); n[0]+=1
            if n[0]%25==0: print('  %d/%d'%(n[0],len(samp)), flush=True)
        q.task_done()
ts=[threading.Thread(target=w,daemon=True) for _ in range(THREADS)]
[t.start() for t in ts]; [t.join() for t in ts]

with open('/home/claude/cisbg/report/upstream_only.csv','w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=['symbol','gene_id','strand','win_start','win_end','mac','mus','error'],
                      extrasaction='ignore'); wr.writeheader(); wr.writerows(rows)
print('wrote %d rows'%len(rows), flush=True)
