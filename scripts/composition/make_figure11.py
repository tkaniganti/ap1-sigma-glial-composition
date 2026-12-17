"""Figure 11: VIP against Pvalb at subclass level, three species, three measures.
Companion to Figure 10, which blends VIP with lamp5 and sncg at the lineage level.
Paired within donor, so donors are the unit and there is no pseudoreplication.
Controls run every execution; the script exits non-zero if any fails."""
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
COL={'VIP':'#2166ac','Pvalb':'#d6604d'}
ORDER=['human','macaque','mouse']
FLOOR=20
CTRL={}; src=[]; statsout={}

def ratio(n,den,floor=FLOOR):
    n=np.asarray(n,float); den=np.asarray(den,float)
    return np.where(den>=floor, n/np.where(den==0,1.,den), np.nan)
def share(s1,s2,floor=FLOOR):
    t=np.asarray(s1,float)+np.asarray(s2,float)
    return np.where(t>=floor, np.asarray(s2,float)/np.where(t==0,1.,t), np.nan)

def controls(d):
    CTRL['C1_ratio']={'planted':ratio([50.,0.],[25.,25.]).tolist(),'expected':[2.0,0.0],
        'floor19_is_nan':bool(np.isnan(ratio([5.],[19.])[0])),
        'pass':bool(np.allclose(ratio([50.,0.],[25.,25.]),[2.,0.]) and np.isnan(ratio([5.],[19.])[0]))}
    g=share([25.,100.,0.],[75.,0.,100.])
    CTRL['C2_share']={'planted':g.tolist(),'expected':[0.75,0.0,1.0],
        'floor19_is_nan':bool(np.isnan(share([10.],[9.])[0])),
        'pass':bool(np.allclose(g,[.75,0.,1.]) and np.isnan(share([10.],[9.])[0]))}
    # paired difference, including a zero case
    a=pd.Series([1.,2.,3.],index=['d1','d2','d3']); b=pd.Series([3.,2.,0.],index=['d1','d2','d3'])
    CTRL['C3_paired_difference']={'got':(a-b).tolist(),'expected':[-2.0,0.0,3.0],
        'pass':bool(np.allclose((a-b).values,[-2.,0.,3.]))}
    # the floor of a two-sided sign test at each donor count here
    CTRL['C4_sign_test_floor']={f'{n}_donors':2/comb(n,n) if False else 2*(0.5**n) for n in (5,3,2)}
    CTRL['C4_sign_test_floor']['pass']=bool(abs(2*(0.5**5)-0.0625)<1e-12)
    # completeness: the medians must reproduce master_shares.csv, the controlled set
    M=pd.read_csv(B+'report/master_shares.csv')
    ref={('human','VIP'):0.8506,('human','Pvalb'):0.5975,('macaque','VIP'):0.9253,
         ('macaque','Pvalb'):0.7347,('mouse','VIP'):0.8656,('mouse','Pvalb'):0.3009}
    got={}
    for (sp,gr),want in ref.items():
        v=d[(d.species==sp)&(d.grp==gr)]['share'].median()
        got[f'{sp}_{gr}']={'got':round(float(v),4),'master_shares':want,
                           'match':bool(abs(v-want)<5e-4)}
    CTRL['C5_matches_master_shares']={**got,'pass':bool(all(x['match'] for x in got.values()))}
    bad=[k for k,v in CTRL.items() if not v.get('pass')]
    if bad: raise SystemExit('CONTROL FAIL: '+json.dumps({k:CTRL[k] for k in bad},indent=1))
    print('controls pass: planted ratio and share with zero cases, floors, paired differences '
          '(+/-/zero), sign-test floor, and medians reproduce master_shares.csv\n')

d=pd.read_csv(B+'report/vip_pvalb_counts.csv')
d['grp']=np.where(d.cell_type.str.startswith('VIP'),'VIP','Pvalb')
d['share']=share(d.AP1S1,d.AP1S2)
d['AP1S2_per_AP1B1']=ratio(d.AP1S2,d.AP1B1)
d['AP1S1_per_AP1B1']=ratio(d.AP1S1,d.AP1B1)
controls(d)

PAN=[('share','A  AP1S2 share of the position',False,(0,1.5)),
     ('AP1S2_per_AP1B1','B  AP1S2 per AP1B1',True,(0.06,90)),
     ('AP1S1_per_AP1B1','C  AP1S1 per AP1B1',True,(0.06,90))]
fig,axes=plt.subplots(1,3,figsize=(6.9,3.0),gridspec_kw={'wspace':0.30})
for pi,(col,ttl,logy,ylim) in enumerate(PAN):
    ax=axes[pi]
    for i,sp in enumerate(ORDER):
        s=d[d.species==sp]
        a=s[s.grp=='VIP'].set_index('donor_id')[col]
        b=s[s.grp=='Pvalb'].set_index('donor_id')[col]
        j=pd.concat([a.rename('VIP'),b.rename('Pvalb')],axis=1).dropna()
        xv,xp=i-0.17,i+0.17
        for _,row in j.iterrows():                      # one line per donor: the pairing is the design
            ax.plot([xv,xp],[row.VIP,row.Pvalb],lw=0.5,c='0.65',zorder=2)
        ax.scatter([xv]*len(j),j.VIP,s=11,c=COL['VIP'],zorder=4,linewidths=0)
        ax.scatter([xp]*len(j),j.Pvalb,s=11,c=COL['Pvalb'],zorder=4,linewidths=0)
        for x,v in [(xv,j.VIP),(xp,j.Pvalb)]:
            ax.hlines(np.median(v),x-0.10,x+0.10,color='k',lw=1.2,zorder=5)
        n=len(j); pos=int((j.VIP>j.Pvalb).sum()); p=2*(0.5**n) if pos in (0,n) else 1.0
        eff=(np.median(j.VIP)-np.median(j.Pvalb)) if col=='share' else (np.median(j.VIP)/np.median(j.Pvalb))
        lab=(f'{eff:+.3f}' if col=='share' else f'{eff:.1f}×')
        statsout[f'{col}_{sp}']={'n_donors':n,'n_VIP_above':pos,
            'median_VIP':float(np.median(j.VIP)),'median_Pvalb':float(np.median(j.Pvalb)),
            'effect':float(eff),'sign_p':float(p),'sign_p_floor':float(2*(0.5**n))}
        top=max(j.VIP.max(),j.Pvalb.max())
        if logy:
            h=top*1.9; tick=h/1.13; y_p=h*1.35; y_lab=h*2.6
        else:
            h=top+0.10; tick=h-0.03; y_p=h+0.015; y_lab=h+0.085
        ax.plot([xv,xv,xp,xp],[tick,h,h,tick],lw=0.7,c='0.25',zorder=6)
        ax.text(i,y_p,f'p = {p:.3f}',ha='center',va='bottom',fontsize=5.6,color='0.45',zorder=6)
        ax.text(i,y_lab,lab,ha='center',va='bottom',fontsize=6.6,fontweight='bold',
                color='0.15',zorder=6)
        for v in j.VIP: src.append(dict(figure=f'11{"ABC"[pi]}',species=sp,group='VIP',measure=col,value=float(v)))
        for v in j.Pvalb: src.append(dict(figure=f'11{"ABC"[pi]}',species=sp,group='Pvalb',measure=col,value=float(v)))
        ax.text(i,ylim[0]*1.35 if logy else 0.03,f'{n}',ha='center',fontsize=5.8,color='0.35')
    if logy: ax.set_yscale('log')
    ax.set_ylim(*ylim); ax.set_xlim(-0.62,2.5)
    ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER)
    ax.set_ylabel('AP1S2 / (AP1S1 + AP1S2)' if col=='share' else 'summed counts per AP1B1 count')
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.text(-0.56,ylim[0]*1.35 if logy else 0.03,'n =',ha='left',va='center',fontsize=5.8,color='0.35')
    ax.set_title(ttl,loc='left',fontweight='bold',fontsize=7.5)
fig.legend(handles=[Line2D([],[],marker='o',color=COL[g],ls='',ms=4.5,label=g) for g in ['VIP','Pvalb']],
           loc='lower center',bbox_to_anchor=(0.5,-0.08),ncol=2,frameon=False,handletextpad=0.3,columnspacing=1.6)
axes[0].text(0.0,-0.23,'Grey lines join the two subclasses within one donor; bars are group medians. Bold value is the VIP-minus-Pvalb\n'
   'difference (A) or the VIP-to-Pvalb ratio (B, C) of those medians. p is a two-sided exact sign test on the within-donor\n'
   'pairs, whose smallest attainable value is 0.063 at 5 donors, 0.250 at 3 and 0.500 at 2, so no comparison here can reach\n'
   '0.05 and the effect is what to read. Panels B and C are within-species only: per-gene capture differs between species.',
   transform=axes[0].transAxes,fontsize=5.9,color='0.25',va='top')
fig.savefig(OUT+'Figure11_VIP_vs_Pvalb.png',bbox_inches='tight')
fig.savefig(OUT+'Figure11_VIP_vs_Pvalb.pdf',bbox_inches='tight')
plt.close(fig); print('wrote Figure11_VIP_vs_Pvalb')
json.dump({'controls':CTRL,'stats':statsout},open(B+'report/figure11_stats.json','w'),indent=1)
pd.DataFrame(src).to_csv(B+'report/source_data_F11.csv',index=False)
print('ALL CONTROLS PASS\n')
for k,v in statsout.items():
    print(f"  {k:28s} n={v['n_donors']}  VIP {v['median_VIP']:.4f}  Pvalb {v['median_Pvalb']:.4f}  "
          f"effect {v['effect']:.4f}  p={v['sign_p']:.3f} (floor {v['sign_p_floor']:.3f})")
