"""Pull protein-coding genes with their TSS for chromosome X and an autosomal
contrast set, from the Ensembl REST API. Completeness is checked by requiring
the gene of interest to be present in the list the query returned, not assumed."""
import json, sys, time, urllib.request, urllib.parse

E='https://rest.ensembl.org'
def get(path, tries=4):
    for i in range(tries):
        try:
            req=urllib.request.Request(E+path, headers={'Content-Type':'application/json'})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception as ex:
            if i==tries-1: raise
            time.sleep(2*(i+1))

CHUNK=4_000_000      # the overlap endpoint caps region size
def chrom_length(chrom):
    d=get('/info/assembly/homo_sapiens/%s?content-type=application/json'%chrom)
    return int(d['length'])

def genes_on(chrom):
    L=chrom_length(chrom)
    d=[]
    for a in range(1, L+1, CHUNK):
        b=min(a+CHUNK-1, L)
        d += get('/overlap/region/homo_sapiens/%s:%d-%d?feature=gene;biotype=protein_coding;'
                 'content-type=application/json'%(chrom,a,b))
    out=[]
    for g in d:
        if g.get('biotype')!='protein_coding': continue
        strand=int(g['strand'])
        tss=int(g['start']) if strand==1 else int(g['end'])
        out.append({'gene_id':g['id'],'symbol':g.get('external_name') or g['id'],
                    'chrom':str(g['seq_region_name']),'strand':strand,
                    'start':int(g['start']),'end':int(g['end']),'tss':tss})
    # one entry per gene id
    seen={}; 
    for g in out: seen[g['gene_id']]=g
    return sorted(seen.values(), key=lambda g:g['tss'])

if __name__=='__main__':
    X=genes_on('X')
    print('X protein-coding genes:',len(X))
    # completeness check: the gene the whole analysis is about must be in the set
    ap1s2=[g for g in X if g['gene_id']=='ENSG00000182287']
    assert len(ap1s2)==1, 'AP1S2 (ENSG00000182287) not in the X gene list: %r'%ap1s2
    print('AP1S2 present:', ap1s2[0])
    ap1s1=[g for g in genes_on('7') if g['gene_id']=='ENSG00000106367']
    print('AP1S1 (chr7) present:', bool(ap1s1), ap1s1[0] if ap1s1 else None)
    json.dump({'X':X,'AP1S1':ap1s1}, open('/home/claude/cisbg/report/genes_X.json','w'))
    print('written')
