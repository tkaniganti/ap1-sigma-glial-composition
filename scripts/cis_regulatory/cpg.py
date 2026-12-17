"""CpG class at the AP1S2 promoter, human against mouse.

CpG decay by deamination changes single bases. It preserves alignability and
destroys CpG-island character, so it is exactly the mechanism the alignability
result cannot see. Gardiner-Garden and Frommer: an island needs GC > 0.50 and
observed/expected CpG > 0.60.
"""
import json, re, sys, time, urllib.request

E='https://rest.ensembl.org'
def get(path, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(
                    E+path, headers={'Content-Type':'application/json'}), timeout=120) as r:
                return json.load(r)
        except Exception:
            if i==tries-1: raise
            time.sleep(2*(i+1))

def stats(seq):
    s=seq.upper()
    n=len(s)
    g=s.count('G'); c=s.count('C')
    cg=s.count('CG')
    gc=(g+c)/n if n else float('nan')
    exp=(c*g)/n if n else 0
    oe=(cg/exp) if exp else float('nan')
    return {'len':n,'gc':gc,'cpg_count':cg,'obs_exp':oe,
            'island':bool(gc>0.50 and oe>0.60)}

# ---------------- controls, planted sequences with known answers ----------------
C={}
def _c(k,got,want,tol=1e-9):
    C[k]={'got':got,'expected':want,'pass':bool(abs(got-want)<tol)}
# 'CG' x 50 : GC = 1.0, C=50 G=50 n=100, CpG obs=50, exp=50*50/100=25 -> o/e = 2.0
s1=stats('CG'*50); _c('C1_pure_CG_gc',s1['gc'],1.0); _c('C1_pure_CG_oe',s1['obs_exp'],2.0)
# 'AT' x 50 : GC = 0, no CpG. o/e must be NaN (0/0), not 0 or a crash
s2=stats('AT'*50); _c('C2_no_GC_gc',s2['gc'],0.0)
C['C2_no_GC_oe_is_nan']={'got':str(s2['obs_exp']),'expected':'nan',
                         'pass':bool(s2['obs_exp']!=s2['obs_exp'])}
# zero CpG but GC present. NOTE: 'GC'*50 does NOT work, it has 49 CpGs at the
# repeat junctions (..G|C G|C..). 'G'*50+'C'*50 has one junction, G|C, so zero CpG.
# C=50, G=50, n=100, expected = 25, observed = 0, so o/e is exactly 0.0.
s3=stats('G'*50+'C'*50)
assert s3['cpg_count']==0, 'planted zero-CpG sequence is not CpG-free'
assert stats('GC'*50)['cpg_count']==49, 'junction CpGs not counted as expected'
_c('C3_zero_cpg_case',s3['obs_exp'],0.0)
C['C3_zero_not_island']={'got':s3['island'],'expected':False,'pass':bool(s3['island'] is False)}
# island threshold: must be False just under and True just over
C['C4_threshold']={'pass':bool(stats('CG'*50)['island'] is True and stats('AT'*50)['island'] is False)}
if not all(v['pass'] for v in C.values()): raise SystemExit('CONTROL FAIL %s'%json.dumps(C,indent=1))

def tss_of(species, symbol):
    d=get('/lookup/symbol/%s/%s?expand=1;content-type=application/json'%(species,symbol))
    strand=int(d['strand'])
    tss=int(d['start']) if strand==1 else int(d['end'])
    tsss=sorted({(int(t['start']) if int(t['strand'])==1 else int(t['end']))
                 for t in d.get('Transcript',[]) if t.get('biotype')=='protein_coding'})
    return d, strand, tss, tsss

def promoter_seq(species, chrom, tss, strand, up=1000, down=500):
    a,b=(tss-up, tss+down) if strand==1 else (tss-down, tss+up)
    d=get('/sequence/region/%s/%s:%d..%d?content-type=application/json'%(species,chrom,a,b))
    return d['seq'], (a,b)

out={}
for sp,sym in (('homo_sapiens','AP1S2'),('mus_musculus','Ap1s2'),
               ('homo_sapiens','AP1S1'),('mus_musculus','Ap1s1')):
    d,strand,tss,tsss=tss_of(sp,sym)
    seq,win=promoter_seq(sp,str(d['seq_region_name']),tss,strand)
    st=stats(seq)
    out['%s|%s'%(sp,sym)]={'chrom':str(d['seq_region_name']),'strand':strand,'tss':tss,
                           'n_coding_tss':len(tsss),'tss_spread_bp':(max(tsss)-min(tsss)) if tsss else 0,
                           'window':win, **st}
    print('%-16s %-6s  chrom %-3s strand %+d  TSS %-10d  coding TSSs %d (spread %d bp)'%(
        sp.split('_')[0], sym, d['seq_region_name'], strand, tss, len(tsss),
        (max(tsss)-min(tsss)) if tsss else 0))
    print('                        GC %.3f  CpG count %-4d  obs/exp %.3f  CpG island: %s'%(
        st['gc'], st['cpg_count'], st['obs_exp'], st['island']))

json.dump({'controls':C,'results':out}, open('/home/claude/cisbg/report/cpg_promoter.json','w'), indent=1)
print('\n%d controls, all pass'%len(C))

# ---------------- robustness: window size and threshold convention ----------------
print('\n=== robustness of the island call')
print('%-22s %-14s %6s %6s  %-14s %-14s'%('gene','window(up/down)','GC','o/e','Gardiner-Garden','Takai-Jones'))
rob={}
for sp,sym in (('homo_sapiens','AP1S2'),('mus_musculus','Ap1s2'),
               ('homo_sapiens','AP1S1'),('mus_musculus','Ap1s1')):
    d,strand,tss,_=tss_of(sp,sym)
    for up,down in ((500,200),(1000,500),(1500,1500),(2000,1000)):
        seq,_w=promoter_seq(sp,str(d['seq_region_name']),tss,strand,up,down)
        st=stats(seq)
        gg = st['gc']>0.50 and st['obs_exp']>0.60                 # Gardiner-Garden & Frommer
        tj = st['gc']>0.55 and st['obs_exp']>0.65                 # Takai & Jones, stricter
        rob['%s|%s|%d_%d'%(sp,sym,up,down)]={'gc':st['gc'],'oe':st['obs_exp'],'GG':gg,'TJ':tj}
        print('%-22s %-14s %6.3f %6.3f  %-14s %-14s'%(
            '%s %s'%(sp.split('_')[0],sym),'%d/%d'%(up,down),st['gc'],st['obs_exp'],gg,tj))
json.dump(rob, open('/home/claude/cisbg/report/cpg_robustness.json','w'), indent=1)
