"""Figure 4, second version: box-whisker of donor x subclass values (A) beside a
column plot of the subclass medians that the test actually uses (B).
Controls run on every execution; the script exits non-zero if any fails."""
import json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats

B='/home/claude/triage/'; OUT=B+'report/figs/'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'axes.labelsize':7,
    'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':6.5,
    'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':0.6,'xtick.major.width':0.6,
    'ytick.major.width':0.6,'savefig.dpi':300,'figure.dpi':150})
W2=6.9
LCOL={'CGE':'#2166ac','MGE':'#d6604d'}
ORDER=['human','macaque','mouse','rat']
CTRL={}; src=[]; statsout={}

CGE=['VIP GABAergic interneuron','lamp5 GABAergic interneuron','sncg GABAergic interneuron',
     'caudal ganglionic eminence derived interneuron']
MGE=['pvalb GABAergic interneuron','pvalb chandelier GABAergic interneuron',
     'sst GABAergic interneuron']
# every GABAergic label deliberately left out of the lineage map, with its reason
EXCLUDED={'GABAergic interneuron':'unresolved parent label, lineage not determined',
          'GABAergic neuron':'unresolved parent label, lineage not determined',
          'midbrain interneuron':'zebrafish, not a cortical interneuron'}

def despine(ax):
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
def save(fig,name):
    fig.savefig(OUT+name+'.png',bbox_inches='tight'); fig.savefig(OUT+name+'.pdf',bbox_inches='tight')
    plt.close(fig); print('wrote',name)

M=pd.read_csv(B+'report/master_shares.csv')

# --- control: the lineage map must cover every GABAergic label in the table ---
def c1_map_completeness():
    lab=set(M['class'].dropna().astype(str))
    gaba={c for c in lab if ('GABA' in c) or ('interneuron' in c)}
    covered=set(CGE)|set(MGE)|set(EXCLUDED)
    missing=sorted(gaba-covered)
    CTRL['C1_lineage_map_completeness']={'n_gabaergic_labels':len(gaba),
        'assigned_CGE':len(CGE),'assigned_MGE':len(MGE),'explicitly_excluded':len(EXCLUDED),
        'unaccounted':missing,'pass':bool(not missing)}
    return not missing
def c2_planted_median():
    f=pd.Series([0.2,0.4,0.6]); got=float(f.median())
    z=float(pd.Series([0.0,0.0,0.0]).median())
    CTRL['C2_planted_median']={'expected':0.4,'got':got,'zero_case':z,
                               'pass':bool(got==0.4 and z==0.0)}
    return got==0.4 and z==0.0
def c3_mannwhitney_known():
    u,p=stats.mannwhitneyu([4,5,6],[1,2,3],alternative='greater')
    CTRL['C3_mannwhitney_complete_separation']={'U':float(u),'expected_U':9.0,
        'p':float(p),'min_possible_p':0.05,'pass':bool(u==9.0)}
    return u==9.0
for fn in (c1_map_completeness,c2_planted_median,c3_mannwhitney_known):
    if not fn(): raise SystemExit('CONTROL FAIL: '+json.dumps(CTRL,indent=1))
print('controls pass: lineage map covers every GABAergic label; planted median 0.4 with a zero case; '
      'Mann-Whitney complete separation returns U=9\n')

M['lineage']=np.where(M['class'].isin(CGE),'CGE',np.where(M['class'].isin(MGE),'MGE',None))
S=M[M.lineage.notna()&M.share_AP1S2.notna()].copy()

fig,axes=plt.subplots(1,2,figsize=(W2,2.8),gridspec_kw={'wspace':0.28})

# ---- A: box-whisker over donor x subclass values ----
ax=axes[0]; rng=np.random.default_rng(0)
for i,sp in enumerate(ORDER):
    for k,ln in enumerate(['CGE','MGE']):
        v=S[(S.species==sp)&(S.lineage==ln)].share_AP1S2.values
        if len(v)==0: continue
        x=i+(k-0.5)*0.34
        bp=ax.boxplot([v],positions=[x],widths=0.26,showfliers=False,patch_artist=True,
                      medianprops=dict(color='k',lw=1.0),whiskerprops=dict(lw=0.6),
                      capprops=dict(lw=0.6),boxprops=dict(lw=0.6))
        bp['boxes'][0].set_facecolor(LCOL[ln]); bp['boxes'][0].set_alpha(0.35)
        bp['boxes'][0].set_edgecolor(LCOL[ln])
        ax.scatter(x+rng.uniform(-0.07,0.07,len(v)),v,s=5,c=LCOL[ln],alpha=.9,
                   linewidths=0,zorder=4)
        for val in v:
            src.append(dict(figure='4v2-A',species=sp,lineage=ln,value=float(val)))
        statsout[f'F4v2A_{sp}_{ln}']={'n_donor_subclass_values':int(len(v)),
            'median':float(np.median(v)),'n_subclasses':int(S[(S.species==sp)&(S.lineage==ln)]['class'].nunique())}
ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER,rotation=20,ha='right')
ax.set_ylabel('AP1S2 / (AP1S1 + AP1S2)'); ax.set_ylim(0,1); despine(ax)
ax.set_title('A  every donor-by-subclass value',loc='left',fontweight='bold',fontsize=7.5)
ax.text(3,0.93,'no CGE\nsubclasses\nannotated',fontsize=5.8,ha='center',color='0.35')

# ---- B: column plot of the subclass medians, the units the test uses ----
ax=axes[1]
sub=S.groupby(['species','lineage','class']).share_AP1S2.median().reset_index()
for i,sp in enumerate(ORDER):
    for k,ln in enumerate(['CGE','MGE']):
        v=sub[(sub.species==sp)&(sub.lineage==ln)].share_AP1S2.values
        if len(v)==0: continue
        x=i+(k-0.5)*0.34
        ax.bar(x,np.median(v),width=0.26,color=LCOL[ln],alpha=0.35,
               edgecolor=LCOL[ln],lw=0.6,zorder=2)
        ax.scatter(x+rng.uniform(-0.06,0.06,len(v)),v,s=14,c=LCOL[ln],alpha=.95,
                   linewidths=0,zorder=4)
        for val in v:
            src.append(dict(figure='4v2-B',species=sp,lineage=ln,value=float(val)))
for i,sp in enumerate(ORDER):
    a=sub[(sub.species==sp)&(sub.lineage=='CGE')].share_AP1S2.values
    b=sub[(sub.species==sp)&(sub.lineage=='MGE')].share_AP1S2.values
    if len(a)==0 or len(b)==0: continue
    u,p=stats.mannwhitneyu(a,b,alternative='greater')
    minp=stats.mannwhitneyu(np.arange(len(a))+100,np.arange(len(b)),alternative='greater')[1]
    statsout[f'F4v2B_{sp}']={'n_CGE_subclasses':int(len(a)),'n_MGE_subclasses':int(len(b)),
        'U':float(u),'one_sided_p':float(p),'min_possible_p':float(minp),
        'complete_separation':bool(min(a)>max(b))}
    ax.text(i,0.025,f'p={p:.3f}',ha='center',fontsize=5.8,color='0.25',
            bbox=dict(boxstyle='square,pad=0.15',fc='white',ec='none'))
ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER,rotation=20,ha='right')
ax.set_ylabel('AP1S2 / (AP1S1 + AP1S2)'); ax.set_ylim(0,1); despine(ax)
ax.set_title('B  subclass medians, the units tested',loc='left',fontweight='bold',fontsize=7.5)
fig.legend(handles=[Line2D([],[],marker='s',color=LCOL[l],ls='',ms=5,label=f'{l}-derived')
                    for l in ['CGE','MGE']],
           loc='lower center',bbox_to_anchor=(0.5,-0.10),ncol=2,frameon=False)
save(fig,'Figure4v2_box_and_column')

json.dump({'controls':CTRL,'stats':statsout},open(B+'report/figure4v2_stats.json','w'),indent=1)
pd.DataFrame(src).to_csv(B+'report/source_data_F4v2.csv',index=False)
print('ALL CONTROLS PASS')
print(json.dumps(statsout,indent=1))
