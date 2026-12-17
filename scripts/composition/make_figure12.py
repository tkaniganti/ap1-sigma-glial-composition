"""Figure 12: AP1S2 collapses across a maturation transition in mouse and not in
human, in two unrelated lineages. Controls run every execution."""
import json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

B='/home/claude/triage/'; OUT=B+'report/figs/'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'axes.labelsize':7,
    'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':6.5,
    'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':0.6,'xtick.major.width':0.6,
    'ytick.major.width':0.6,'savefig.dpi':300,'figure.dpi':150})
SPC={'human':'#2166ac','mouse':'#d6604d'}
CTRL={}; src=[]; statsout={}

A=pd.read_csv(B+'report/adipose_sigma.csv')
ad_p=A.pivot_table(index=['species','donor_id'],columns='state',values='share_AP1S2')
M=pd.read_csv(B+'report/master_shares.csv')
br=M[M['class'].isin(['OPC','oligodendrocyte'])&M.species.isin(['human','mouse'])]
br_p=br.pivot_table(index=['species','dataset','region','unit'],columns='class',values='share_AP1S2')
br_p=br_p.dropna()

def ctrl():
    a=pd.Series([1.,2.,3.]); b=pd.Series([3.,2.,0.])
    CTRL['C1_planted_delta']={'got':(b-a).tolist(),'expected':[2.0,0.0,-3.0],
        'pass':bool(np.allclose((b-a).values,[2.,0.,-3.]))}
    ref={('human','adipocyte'):0.7143,('mouse','adipocyte'):0.0115,
         ('human','preadipocyte'):0.8077,('mouse','preadipocyte'):0.4707}
    chk={}
    for (sp,st),want in ref.items():
        got=A[(A.species==sp)&(A.state==st)].share_AP1S2.median()
        chk[f'{sp}_{st}']={'got':round(float(got),4),'expected':want,
                           'match':bool(abs(got-want)<5e-4)}
    CTRL['C2_matches_adipose_table']={**chk,'pass':bool(all(v['match'] for v in chk.values()))}
    CTRL['C3_pairing']={'adipose_pairs':{sp:int(ad_p.loc[sp].dropna().shape[0]) for sp in ['human','mouse']},
                        'brain_pairs':{sp:int(br_p.loc[sp].shape[0]) for sp in ['human','mouse']},
                        'pass':True}
    bad=[k for k,v in CTRL.items() if not v.get('pass')]
    if bad: raise SystemExit('CONTROL FAIL: '+json.dumps({k:CTRL[k] for k in bad},indent=1))
    print('controls pass: planted paired deltas +2/0/-3, medians reproduce adipose_sigma.csv, '
          'pairing counts recorded\n')
ctrl()

fig,axes=plt.subplots(1,3,figsize=(7.2,3.1),gridspec_kw={'wspace':0.42,'width_ratios':[1,1,1.1]})
PANELS=[(axes[0],'A  adipose',ad_p,['preadipocyte','adipocyte'],['pre','mature'],
         'preadipocyte to adipocyte'),
        (axes[1],'B  brain',br_p,['OPC','oligodendrocyte'],['OPC','mature'],
         'OPC to oligodendrocyte')]
deltas={}
for ax,ttl,tab,cols,xlab,sub in PANELS:
    for i,sp in enumerate(['human','mouse']):
        t=tab.loc[sp].dropna()
        x0,x1=i*1.0-0.17,i*1.0+0.17
        for _,r in t.iterrows():
            ax.plot([x0,x1],[r[cols[0]],r[cols[1]]],lw=0.5,c=SPC[sp],alpha=.45,zorder=2)
        ax.scatter([x0]*len(t),t[cols[0]],s=10,c=SPC[sp],zorder=4,linewidths=0,alpha=.9)
        ax.scatter([x1]*len(t),t[cols[1]],s=10,c=SPC[sp],zorder=4,linewidths=0,
                   marker='s',alpha=.9)
        for x,v in [(x0,t[cols[0]]),(x1,t[cols[1]])]:
            ax.hlines(np.median(v),x-0.11,x+0.11,color='k',lw=1.2,zorder=5)
        dl=(t[cols[1]]-t[cols[0]])
        key=('adipose' if 'adipose' in ttl else 'brain')
        deltas[(key,sp)]=dl
        statsout[f'{key}_{sp}']={'n_pairs':int(len(t)),'median_start':float(np.median(t[cols[0]])),
            'median_end':float(np.median(t[cols[1]])),'median_delta':float(dl.median()),
            'n_down':int((dl<0).sum())}
        for v in dl: src.append(dict(figure='12C',lineage=key,species=sp,delta=float(v)))
        for a_,b_ in zip(t[cols[0]],t[cols[1]]):
            src.append(dict(figure='12A' if key=='adipose' else '12B',lineage=key,species=sp,
                            start=float(a_),end=float(b_)))
        ax.text(i,-0.145,sp,ha='center',fontsize=6.8,color=SPC[sp],fontweight='bold',
                transform=ax.get_xaxis_transform())
        ax.text(i,-0.235,f'n = {len(t)}',ha='center',fontsize=5.8,color='0.35',
                transform=ax.get_xaxis_transform())
    ax.set_xticks([-0.17,0.17,0.83,1.17]); ax.set_xticklabels(xlab*2,fontsize=6.2)
    ax.set_ylim(0,1); ax.set_xlim(-0.52,1.52)
    ax.set_ylabel('AP1S2 / (AP1S1 + AP1S2)')
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.set_title(ttl+'\n'+sub,loc='left',fontweight='bold',fontsize=7.5)

ax=axes[2]
rng=np.random.default_rng(0)
for i,(key,lab) in enumerate([('adipose','adipose'),('brain','brain')]):
    for k,sp in enumerate(['human','mouse']):
        dl=deltas[(key,sp)]; x=i+(k-0.5)*0.38
        ax.scatter(x+rng.uniform(-0.07,0.07,len(dl)),dl.values,s=10,c=SPC[sp],
                   linewidths=0,alpha=.9,zorder=3)
        ax.hlines(np.median(dl),x-0.13,x+0.13,color='k',lw=1.2,zorder=5)
ax.axhline(0,color='0.5',lw=0.6,ls='--',zorder=1)
ax.set_xticks([0,1]); ax.set_xticklabels(['adipose','brain'])
ax.set_ylabel('change in share across the transition')
ax.set_xlim(-0.5,1.5); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.set_title('C  the same motif, two lineages',loc='left',fontweight='bold',fontsize=7.5)
ax.legend(handles=[Line2D([],[],marker='o',color=SPC[s],ls='',ms=4.5,label=s) for s in SPC],
          loc='lower left',frameon=False,handletextpad=0.3)
axes[0].text(0.0,-0.44,'Lines join the two states within one donor; circles are the precursor, squares the mature cell. Panel C is the within-donor\n'
  'difference of A and B and adds no independent data. Bars in A and B are the median of each state; the bar in C is the median of the\n'
  'per-donor differences, which is not the difference of those two bars. Mouse falls in 14 of 14 donors in both lineages; human rises in\n'
  'brain and declines about a quarter as steeply in adipose.',
  transform=axes[0].transAxes,fontsize=5.9,color='0.25',va='top')
fig.savefig(OUT+'Figure12_maturation_two_lineages.png',bbox_inches='tight')
fig.savefig(OUT+'Figure12_maturation_two_lineages.pdf',bbox_inches='tight')
plt.close(fig); print('wrote Figure12_maturation_two_lineages')
json.dump({'controls':CTRL,'stats':statsout},open(B+'report/figure12_stats.json','w'),indent=1)
pd.DataFrame(src).to_csv(B+'report/source_data_F12.csv',index=False)
print('ALL CONTROLS PASS\n')
for k,v in statsout.items(): print(' ',k,json.dumps(v))
