"""Figure: where AP1S2 sits in the promoter-alignability background."""
import csv, json, sys, os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'axes.labelsize':7,
    'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':6.5,
    'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':0.6,'savefig.dpi':300,'figure.dpi':150})
B='/home/claude/cisbg/report/'
CTRL={}

def pct_rank(v, x):
    v=[y for y in v if y is not None and not np.isnan(y)]
    return 100.0*(sum(1 for y in v if y<x)+0.5*sum(1 for y in v if y==x))/len(v)

CTRL['C1_pct_median']={'got':pct_rank([1,2,3,4,5],3),'expected':50.0,'pass':bool(pct_rank([1,2,3,4,5],3)==50.0)}
CTRL['C2_pct_zero_case']={'got':pct_rank([0.0,0.0,1.0],0.0),'expected':100/3,
                          'pass':bool(abs(pct_rank([0.0,0.0,1.0],0.0)-100/3)<1e-9)}

def load(fn, mack='mac', musk='mus', only_X=True):
    out=[]
    for r in csv.DictReader(open(B+fn)):
        if r.get('error'): continue
        if only_X and 'chrom_class' in r and r['chrom_class']!='X': continue
        a,b=r.get(mack,''), r.get(musk,'')
        if a in ('',None) or b in ('',None): continue
        out.append({'s':r['symbol'],'mac':float(a),'mus':float(b),'diff':float(a)-float(b)})
    return out

wide=load('background_alignability.csv','frac_mac_fas','frac_mus_mus')
up  =load('upstream_only.csv')
CTRL['C3_sets_nonempty']={'wide':len(wide),'upstream':len(up),'pass':bool(wide and up)}
CTRL['C4_target_present']={'pass':bool(any(r['s']=='AP1S2' for r in wide) and
                                       any(r['s']=='AP1S2' for r in up))}
if not all(v['pass'] for v in CTRL.values()): raise SystemExit('CONTROL FAIL %s'%CTRL)

fig,axes=plt.subplots(1,2,figsize=(7.0,2.9))
fig.subplots_adjust(left=0.085,right=0.985,top=0.86,bottom=0.19,wspace=0.28)
PANELS=[('A  mouse-alignable fraction','mus','Mouse-alignable fraction of the window'),
        ('B  macaque minus mouse','diff','Macaque fraction minus mouse fraction')]
for ax,(title,key,xlab) in zip(axes,PANELS):
    for data,col,lab in ((wide,'#9ecae1','TSS +/- 5 kb'),(up,'#2166ac','upstream only')):
        v=[r[key] for r in data]
        ax.hist(v,bins=np.linspace(-0.2 if key=='diff' else 0,1.0,33),
                color=col,alpha=0.62,label='%s (n=%d)'%(lab,len(v)),edgecolor='none')
    r=[x for x in up if x['s']=='AP1S2'][0]
    p=pct_rank([x[key] for x in up], r[key])
    ax.axvline(r[key],color='#d6604d',lw=1.6,zorder=6)
    ax.annotate('AP1S2\n%.2f  (%.0fth pct)'%(r[key],p),xy=(r[key],ax.get_ylim()[1]*0.78),
                xytext=(-6 if key=='diff' else 6,0),textcoords='offset points',
                ha='right' if key=='diff' else 'left',va='top',fontsize=6.4,
                color='#d6604d',fontweight='bold',linespacing=1.05)
    ax.set_title(title,loc='left',fontweight='bold'); ax.set_xlabel(xlab)
    ax.set_ylabel('X-linked genes'); ax.spines[['top','right']].set_visible(False)
    ax.legend(frameon=False,loc='upper left' if key=='diff' else 'upper center')
fig.savefig(B+'figs_ap1s2_background.png',bbox_inches='tight')
fig.savefig(B+'figs_ap1s2_background.pdf',bbox_inches='tight')
json.dump(CTRL,open(B+'controls_figure_background.json','w'),indent=1)
print('controls %d, all pass'%len(CTRL))
for nm,data in (('TSS +/- 5 kb',wide),('upstream only',up)):
    r=[x for x in data if x['s']=='AP1S2'][0]
    print('%-14s n=%3d  AP1S2 mouse %.4f (%.1f pct)  diff %+.4f (%.1f pct)'%(
        nm,len(data),r['mus'],pct_rank([x['mus'] for x in data],r['mus']),
        r['diff'],pct_rank([x['diff'] for x in data],r['diff'])))
