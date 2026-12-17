"""AP1S1 and AP1S2, each per AP1B1, in CGE- against MGE-derived interneurons.
Same plotting format as the Figure 4 second version. Controls run every execution."""
import json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats
from math import comb

B='/home/claude/triage/'; OUT=B+'report/figs/'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'axes.labelsize':7,
    'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':6.5,
    'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':0.6,'xtick.major.width':0.6,
    'ytick.major.width':0.6,'savefig.dpi':300,'figure.dpi':150})
LCOL={'CGE':'#2166ac','MGE':'#d6604d'}
ORDER=['human','macaque','mouse']
CGE=['VIP GABAergic interneuron','lamp5 GABAergic interneuron','sncg GABAergic interneuron',
     'caudal ganglionic eminence derived interneuron']
MGE=['pvalb GABAergic interneuron','pvalb chandelier GABAergic interneuron',
     'sst GABAergic interneuron']
EXCLUDED={'GABAergic interneuron':'unresolved parent label',
          'GABAergic neuron':'unresolved parent label',
          'midbrain interneuron':'zebrafish, not cortical'}
CTRL={}; src=[]; statsout={}

R=pd.concat([pd.read_csv(B+'report/stoich_ratios.csv'),
             pd.read_csv(B+'report/stoich_ratios_mouse_m2.csv')], ignore_index=True)

def c1_map_completeness():
    gaba={c for c in set(R.cell_type.dropna().astype(str))
          if ('GABA' in c) or ('interneuron' in c)}
    missing=sorted(gaba-(set(CGE)|set(MGE)|set(EXCLUDED)))
    CTRL['C1_lineage_map_completeness']={'n_gabaergic_labels':len(gaba),
        'unaccounted':missing,'pass':bool(not missing)}
    return not missing
def c2_fold(): 
    got=float(np.median([2.0,2.0,2.0])/np.median([1.0,1.0,1.0]))
    zero=float(np.median([0.0,0.0])/np.median([4.0,4.0]))
    CTRL['C2_planted_fold']={'expected':2.0,'got':got,'zero_case_expected':0.0,
                             'zero_case_got':zero,'pass':bool(got==2.0 and zero==0.0)}
    return got==2.0 and zero==0.0
def c3_two_sided_floor():
    """With complete separation the two-sided exact p is 2/C(n1+n2,n1)."""
    out={}
    for n1,n2 in [(4,3),(3,2)]:
        p=stats.mannwhitneyu(np.arange(n1)+100.,np.arange(n2)+0.,alternative='two-sided').pvalue
        out[f'{n1}v{n2}']={'scipy':float(p),'formula':2/comb(n1+n2,n1),
                           'match':bool(abs(p-2/comb(n1+n2,n1))<1e-12)}
    CTRL['C3_two_sided_floor']={**out,'pass':bool(all(v['match'] for v in out.values()))}
    return all(v['match'] for v in out.values())
for fn in (c1_map_completeness,c2_fold,c3_two_sided_floor):
    if not fn(): raise SystemExit('CONTROL FAIL: '+json.dumps(CTRL,indent=1))
print('controls pass: lineage map complete; planted fold 2.0 with a zero case; '
      'two-sided floor equals 2/C(n1+n2,n1)\n')

R['lineage']=np.where(R.cell_type.isin(CGE),'CGE',np.where(R.cell_type.isin(MGE),'MGE',None))
S=R[R.lineage.notna()&R.species.isin(ORDER)].copy()

fig,axes=plt.subplots(1,2,figsize=(6.9,3.0),gridspec_kw={'wspace':0.26})
rng=np.random.default_rng(0)
PAN=[('AP1S1_per_AP1B1','A  AP1S1 per AP1B1'),('AP1S2_per_AP1B1','B  AP1S2 per AP1B1')]
for pi,(col,ttl) in enumerate(PAN):
    ax=axes[pi]
    for i,sp in enumerate(ORDER):
        tops=[]
        for k,ln in enumerate(['CGE','MGE']):
            v=S[(S.species==sp)&(S.lineage==ln)][col].dropna().values
            if len(v)==0: continue
            x=i+(k-0.5)*0.36
            bp=ax.boxplot([v],positions=[x],widths=0.28,showfliers=False,patch_artist=True,
                          medianprops=dict(color='k',lw=1.0),whiskerprops=dict(lw=0.6),
                          capprops=dict(lw=0.6),boxprops=dict(lw=0.6))
            bp['boxes'][0].set_facecolor(LCOL[ln]); bp['boxes'][0].set_alpha(0.35)
            bp['boxes'][0].set_edgecolor(LCOL[ln])
            ax.scatter(x+rng.uniform(-0.075,0.075,len(v)),v,s=5.5,c=LCOL[ln],alpha=.9,
                       linewidths=0,zorder=4)
            ax.text(x,0.055,f'{len(v)}',ha='center',fontsize=5.8,color='0.35')
            tops.append(v.max())
            for val in v:
                src.append(dict(figure='10A' if pi==0 else '10B',species=sp,lineage=ln,
                                paralog=col.split('_')[0],value=float(val)))
        # bracket: fold difference of subclass medians, with the two-sided exact test under it
        sub=S[S.species==sp].groupby(['lineage','cell_type'])[col].median().reset_index()
        a=sub[sub.lineage=='CGE'][col].dropna().values
        b=sub[sub.lineage=='MGE'][col].dropna().values
        if len(a)==0 or len(b)==0: continue
        fold=float(np.median(a)/np.median(b))
        u,p=stats.mannwhitneyu(a,b,alternative='two-sided')
        minp=2/comb(len(a)+len(b),len(a))
        statsout[f'{col}_{sp}']={'n_CGE_subclasses':int(len(a)),'n_MGE_subclasses':int(len(b)),
            'median_CGE':float(np.median(a)),'median_MGE':float(np.median(b)),
            'fold_CGE_over_MGE':fold,'U':float(u),'two_sided_p':float(p),
            'min_possible_p':float(minp),'complete_separation':bool(min(a)>max(b) or max(a)<min(b))}
        h=max(tops)*1.55; t=h*0.12
        ax.plot([i-0.18,i-0.18,i+0.18,i+0.18],[h-t,h,h,h-t],lw=0.7,c='0.25',zorder=6)
        ax.text(i,h*1.12,f'{fold:.1f}×',ha='center',va='bottom',fontsize=6.6,
                color='0.15',zorder=6,fontweight='bold')
        ax.text(i,h*1.12,f'\np = {p:.3f}',ha='center',va='top',fontsize=5.7,color='0.45',zorder=6)
    ax.set_yscale('log'); ax.set_ylim(0.045,60)
    ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER)
    ax.set_xlim(-0.62,2.5)
    ax.set_ylabel('summed counts per AP1B1 count')
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.text(-0.56,0.055,'n =',ha='left',va='center',fontsize=5.8,color='0.35')
    ax.set_title(ttl,loc='left',fontweight='bold',fontsize=7.5)
fig.legend(handles=[Line2D([],[],marker='s',color=LCOL[l],ls='',ms=5,label=f'{l}-derived')
                    for l in ['CGE','MGE']],loc='lower center',bbox_to_anchor=(0.5,-0.07),
           ncol=2,frameon=False,handletextpad=0.3,columnspacing=1.6)
axes[0].text(0.0,-0.26,'Bold value is the ratio of CGE to MGE subclass medians. p is a two-sided exact Mann-Whitney on those\n'
    'medians; with 4 against 3 subclasses its smallest possible value is 0.057 and with 3 against 2 it is 0.200, so no\n'
    'comparison here can reach 0.05 and the fold difference is what to read. Per-gene capture differs between species,\n'
    'so compare CGE with MGE within a species and not a species with a species.',
    transform=axes[0].transAxes,fontsize=6.0,color='0.25',va='top')
fig.savefig(OUT+'Figure10_interneuron_stoichiometry.png',bbox_inches='tight')
fig.savefig(OUT+'Figure10_interneuron_stoichiometry.pdf',bbox_inches='tight')
plt.close(fig); print('wrote Figure10_interneuron_stoichiometry')
json.dump({'controls':CTRL,'stats':statsout},open(B+'report/figure10_stats.json','w'),indent=1)
pd.DataFrame(src).to_csv(B+'report/source_data_F10.csv',index=False)
print('ALL CONTROLS PASS\n')
for k,v in statsout.items():
    print(f"  {k}: fold {v['fold_CGE_over_MGE']:.2f}x  (CGE {v['median_CGE']:.3f} vs MGE "
          f"{v['median_MGE']:.3f})  p={v['two_sided_p']:.3f} floor={v['min_possible_p']:.3f}")
