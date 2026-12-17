"""Fetch human X-linked genes and their paralogs from Ensembl REST (GET only)."""
import json, time, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor

BASE='https://rest.ensembl.org'
def get(path, tries=3):
    for t in range(tries):
        try:
            req=urllib.request.Request(BASE+path, headers={'Content-Type':'application/json'})
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code in (429,503): time.sleep(2*(t+1)); continue
            return None
        except Exception:
            time.sleep(1+t)
    return None

print('fetching protein-coding genes on chromosome X ...')
xg=[]
for st in range(1,156040895,4000000):
    en=min(st+3999999,156040895)
    chunk=get(f'/overlap/region/human/X:{st}-{en}?feature=gene;biotype=protein_coding;content-type=application/json')
    if chunk: xg.extend(chunk)
seen=set(); xg=[g for g in xg if g.get('biotype')=='protein_coding' and not (g['gene_id'] in seen or seen.add(g['gene_id']))]
print('X protein-coding genes:', len(xg))
xids={g['gene_id']:g.get('external_name') or g['gene_id'] for g in xg}

def paralogs(gid):
    d=get(f'/homology/id/human/{gid}?type=paralogues;format=condensed;content-type=application/json')
    out=[]
    if d and d.get('data'):
        for h in d['data'][0].get('homologies',[]):
            out.append((h.get('id'), h.get('type')))
    return gid, out

res={}
ids=list(xids)
with ThreadPoolExecutor(max_workers=8) as ex:
    for i,(gid,pl) in enumerate(ex.map(paralogs, ids),1):
        res[gid]=pl
        if i%150==0: print('  ',i,'of',len(ids))
json.dump({'xids':xids,'paralogs':res}, open('/home/claude/triage/x_paralogs.json','w'))
n_with=sum(1 for v in res.values() if v)
print(f'X genes with at least one paralog: {n_with} of {len(res)}')
