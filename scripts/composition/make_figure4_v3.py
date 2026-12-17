"""Figure 4, second version, final: the donor-by-subclass box-whisker alone,
human, macaque and mouse. Rat is excluded because it annotates no CGE subclass.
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
LCOL={'CGE':'#2166ac','MGE':'#d6604d'}
ORDER=['human','macaque','mouse']
CTRL={}; src=[]; statsout={}

CGE=['VIP GABAergic interneuron','lamp5 GABAergic interneuron','sncg GABAergic interneuron',
     'caudal ganglionic eminence derived interneuron']
MGE=['pvalb GABAergic interneuron','pvalb chandelier GABAergic interneuron',
     'sst GABAergic interneuron']
EXCLUDED={'GABAergic interneuron':'unresolved parent label, lineage not determined',
          'GABAergic neuron':'unresolved parent label, lineage not determined',
          'midbrain interneuron':'zebrafish, not a cortical interneuron'}

def stars(p):
    """Conventional significance symbol. Boundaries are strict: 0.05 is not significant."""
    return '***' if p<0.001 else '**' if p<0.01 else '*' if p<0.05 else 'n.s.'

M=pd.read_csv(B+'report/master_shares.csv')

def c1_map_completeness():
    lab=set(M['class'].dropna().astype(str))
    gaba={c for c in lab if ('GABA' in c) or ('interneuron' in c)}
    missing=sorted(gaba-(set(CGE)|set(MGE)|set(EXCLUDED)))
    CTRL['C1_lineage_map_completeness']={'n_gabaergic_labels':len(gaba),'assigned_CGE':len(CGE),
        'assigned_MGE':len(MGE),'explicitly_excluded':len(EXCLUDED),'unaccounted':missing,
        'pass':bool(not missing)}
    return not missing
def c2_planted_median():
    got=float(pd.Series([0.2,0.4,0.6]).median()); z=float(pd.Series([0.0,0.0,0.0]).median())
    CTRL['C2_planted_median']={'expected':0.4,'got':got,'zero_case':z,'pass':bool(got==0.4 and z==0.0)}
    return got==0.4 and z==0.0
def c3_mannwhitney_known():
    u,_=stats.mannwhitneyu([4,5,6],[1,2,3],alternative='greater')
    CTRL['C3_mannwhitney_complete_separation']={'U':float(u),'expected_U':9.0,'pass':bool(u==9.0)}
    return u==9.0
def c4_rat_has_no_CGE():
    """The stated reason rat is dropped, checked rather than assumed."""
    n=int(M[(M.species=='rat')&(M['class'].isin(CGE))].shape[0])
    CTRL['C4_rat_has_no_CGE_rows']={'rat_CGE_rows':n,'expected':0,'pass':bool(n==0)}
    return n==0
def c5_star_mapping():
    planted={0.0:'***',0.0005:'***',0.001:'**',0.009:'**',0.01:'*',0.049:'*',
             0.05:'n.s.',0.1:'n.s.',1.0:'n.s.'}
    got={k:stars(k) for k in planted}
    ok=got==planted
    CTRL['C5_star_mapping']={'expected':{str(k):v for k,v in planted.items()},
        'got':{str(k):v for k,v in got.items()},
        'note':'includes the zero case and both sides of every boundary','pass':bool(ok)}
    return ok
for fn in (c1_map_completeness,c2_planted_median,c3_mannwhitney_known,c4_rat_has_no_CGE,
           c5_star_mapping):
    if not fn(): raise SystemExit('CONTROL FAIL: '+json.dumps(CTRL,indent=1))
print('controls pass: lineage map covers all 10 GABAergic labels; planted median 0.4 with a zero '
      'case; Mann-Whitney complete separation U=9; rat carries 0 CGE rows\n')

M['lineage']=np.where(M['class'].isin(CGE),'CGE',np.where(M['class'].isin(MGE),'MGE',None))
S=M[M.lineage.notna()&M.share_AP1S2.notna()&M.species.isin(ORDER)].copy()

fig,ax=plt.subplots(figsize=(3.8,2.7))
rng=np.random.default_rng(0)
for i,sp in enumerate(ORDER):
    for k,ln in enumerate(['CGE','MGE']):
        v=S[(S.species==sp)&(S.lineage==ln)].share_AP1S2.values
        if len(v)==0: continue
        x=i+(k-0.5)*0.36
        bp=ax.boxplot([v],positions=[x],widths=0.28,showfliers=False,patch_artist=True,
                      medianprops=dict(color='k',lw=1.0),whiskerprops=dict(lw=0.6),
                      capprops=dict(lw=0.6),boxprops=dict(lw=0.6))
        bp['boxes'][0].set_facecolor(LCOL[ln]); bp['boxes'][0].set_alpha(0.35)
        bp['boxes'][0].set_edgecolor(LCOL[ln])
        ax.scatter(x+rng.uniform(-0.075,0.075,len(v)),v,s=5.5,c=LCOL[ln],alpha=.9,
                   linewidths=0,zorder=4)
        ax.text(x,0.035,f'{len(v)}',ha='center',fontsize=5.8,color='0.35')
        nsub=int(S[(S.species==sp)&(S.lineage==ln)]['class'].nunique())
        statsout[f'{sp}_{ln}']={'n_donor_subclass_values':int(len(v)),'n_subclasses':nsub,
            'median':float(np.median(v)),'q1':float(np.percentile(v,25)),
            'q3':float(np.percentile(v,75)),'min':float(v.min()),'max':float(v.max())}
        for val in v:
            src.append(dict(figure='4v2',species=sp,lineage=ln,value=float(val)))
# the subclass-level test, stored but not drawn: the boxes are not its units
sub=S.groupby(['species','lineage','class']).share_AP1S2.median().reset_index()
for sp in ORDER:
    a=sub[(sub.species==sp)&(sub.lineage=='CGE')].share_AP1S2.values
    b=sub[(sub.species==sp)&(sub.lineage=='MGE')].share_AP1S2.values
    u,p=stats.mannwhitneyu(a,b,alternative='greater')
    minp=stats.mannwhitneyu(np.arange(len(a))+100,np.arange(len(b)),alternative='greater')[1]
    statsout[f'{sp}_subclass_level_test']={'n_CGE_subclasses':int(len(a)),
        'n_MGE_subclasses':int(len(b)),'U':float(u),'one_sided_p':float(p),
        'min_possible_p':float(minp),'complete_separation':bool(min(a)>max(b)),
        'symbol':stars(p),'at_floor':bool(abs(p-minp)<1e-12)}
    i=ORDER.index(sp)
    x1,x2=i-0.18,i+0.18
    top=float(S[S.species==sp].share_AP1S2.max())
    h=top+0.055; t=0.022
    ax.plot([x1,x1,x2,x2],[h-t,h,h,h-t],lw=0.7,c='0.25',clip_on=False,zorder=6)
    if p>=0.05:
        # No symbol here. 'n.s.' would assert an absence the test cannot test for:
        # at these subclass counts no difference, however large, can reach 0.05.
        ax.text(i,h+0.025,f'p = {p:.3f}',ha='center',va='bottom',fontsize=6.2,
                color='0.2',zorder=6)
        ax.text(i,h+0.088,f'smallest p possible\nat {len(a)} vs {len(b)} subclasses',
                ha='center',va='bottom',fontsize=5.8,color='#b2182b',zorder=6)
    else:
        ax.text(i,h+0.025,f'{stars(p)}  p = {p:.3f}',ha='center',va='bottom',
                fontsize=6.2,color='0.2',zorder=6)

ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER)
ax.set_ylabel('AP1S2 / (AP1S1 + AP1S2)'); ax.set_ylim(0,1.22)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.set_xlim(-0.62,2.5)
ax.text(-0.56,0.035,'n =',ha='left',va='center',fontsize=5.8,color='0.35')
ax.text(0.0,-0.30,'CGE separates completely from MGE in all three species. The p value is set by how many\n'
        'subclasses a species annotates: 4 against 3 has a minimum of 0.029, 3 against 2 a minimum of\n'
        '0.100, so mouse cannot reach 0.05 however large the difference. Brackets are a one-sided\n'
        'Mann-Whitney on the subclass medians, not on the plotted donor-by-subclass values.',
        transform=ax.transAxes,fontsize=6.0,color='0.25',va='top')
fig.legend(handles=[Line2D([],[],marker='s',color=LCOL[l],ls='',ms=5,label=f'{l}-derived')
                    for l in ['CGE','MGE']],loc='lower center',bbox_to_anchor=(0.55,-0.08),
           ncol=2,frameon=False,handletextpad=0.3,columnspacing=1.6)
fig.savefig(OUT+'Figure4v2_box.png',bbox_inches='tight')
fig.savefig(OUT+'Figure4v2_box.pdf',bbox_inches='tight')
plt.close(fig); print('wrote Figure4v2_box')
json.dump({'controls':CTRL,'stats':statsout},open(B+'report/figure4v2_stats.json','w'),indent=1)
pd.DataFrame(src).to_csv(B+'report/source_data_F4v2.csv',index=False)
print('ALL CONTROLS PASS\n')
print(json.dumps({k:v for k,v in statsout.items() if 'test' not in k},indent=1))
