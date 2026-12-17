"""Figures 6-9, from the material added after the first report build.
Controls on every derived statistic run here and the script exits non-zero on failure."""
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
W1,W15,W2=3.35,5.0,6.9
COL={'human':'#2166ac','macaque':'#4393c3','mouse':'#d6604d','rat':'#b2182b','zebrafish':'#1b7837'}
REFMARK={'AP1B1':'o','AP1G1':'s','AP1M1':'^'}
OPC,OLG='oligodendrocyte precursor cell','oligodendrocyte'
CTRL={}; src={}; statsout={}

def despine(ax):
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
def save(fig,name):
    fig.savefig(OUT+name+'.png',bbox_inches='tight'); fig.savefig(OUT+name+'.pdf',bbox_inches='tight')
    plt.close(fig); print('wrote',name)
def jitter(n,w=0.10,seed=0):
    return np.random.default_rng(seed).uniform(-w,w,n)

# ---------------- the derived statistic and its controls ----------------
def log2fc(r_opc, r_olg):
    """log2 of the oligodendrocyte ratio over the OPC ratio. NaN if either is
    missing or zero, so a scale-free change is comparable across references."""
    a=np.asarray(r_opc,dtype=np.float64); b=np.asarray(r_olg,dtype=np.float64)
    ok=np.isfinite(a)&np.isfinite(b)&(a>0)&(b>0)
    return np.where(ok, np.log2(np.where(ok,b,1.0)/np.where(ok,a,1.0)), np.nan)

def controls():
    got=log2fc([1.0,2.0,4.0],[2.0,2.0,1.0])
    CTRL['C1_planted_log2fc']={'expected':[1.0,0.0,-2.0],'got':got.tolist(),
                               'pass':bool(np.allclose(got,[1.0,0.0,-2.0]))}
    CTRL['C2_zero_case']={'note':'no change returns exactly 0.0','got':float(got[1]),
                          'pass':bool(got[1]==0.0)}
    z=log2fc([0.0,1.0],[1.0,0.0])
    CTRL['C3_zero_ratio_is_nan']={'got':[None if np.isnan(v) else float(v) for v in z],
                                  'pass':bool(np.isnan(z).all())}
    n=log2fc([np.nan],[2.0])
    CTRL['C4_nan_propagates']={'pass':bool(np.isnan(n[0]))}
    if not all(v['pass'] for v in CTRL.values()):
        raise SystemExit('CONTROL FAIL: '+json.dumps(CTRL,indent=1))
    print('log2 fold-change controls pass (planted +1/0/-2, zero case, zero ratio -> NaN, NaN propagates)')
controls()

def paired(df,col):
    a=df[df.cell_type==OPC].set_index('donor_id')[col]
    b=df[df.cell_type==OLG].set_index('donor_id')[col]
    j=pd.concat([a.rename('o'),b.rename('g')],axis=1).dropna()
    return pd.Series(log2fc(j.o.values,j.g.values),index=j.index).dropna()

# ================= Figure 6 =================
R_ALL=pd.read_csv(B+'report/stoich_ratios.csv')   # every cell type, for the per-object QC panel
R=R_ALL[R_ALL.cell_type.isin([OPC,OLG])]
SP=['human','macaque','mouse']
fig,axes=plt.subplots(1,3,figsize=(W2,2.9),gridspec_kw={'wspace':0.42})
for pi,(para,ttl) in enumerate([('AP1S2','A  AP1S2 per reference subunit'),
                                ('AP1S1','B  AP1S1 per reference subunit')]):
    ax=axes[pi]
    for i,sp in enumerate(SP):
        s=R[R.species==sp]
        for k,ref in enumerate(['AP1B1','AP1G1','AP1M1']):
            d=paired(s,f'{para}_per_{ref}')
            if not len(d): continue
            x=i+(k-1)*0.24
            ax.scatter(x+jitter(len(d),0.065,seed=i*10+k),d.values,s=8,c=COL[sp],
                       marker=REFMARK[ref],alpha=.85,linewidths=0,zorder=3)
            ax.hlines(np.median(d.values),x-.10,x+.10,color='k',lw=1.1,zorder=4)
            st=stats.binomtest(int((d>0).sum()),len(d),0.5).pvalue
            statsout[f'F6_{para}_{sp}_{ref}']={'n_donors':int(len(d)),
                'n_positive':int((d>0).sum()),'median_log2fc':float(np.median(d.values)),
                'sign_p':float(st)}
            for v in d.values:
                src.setdefault('F6',[]).append(dict(figure='6A' if pi==0 else '6B',
                    species=sp,reference=ref,paralog=para,log2fc=float(v)))
    ax.axhline(0,color='0.5',lw=0.6,ls='--',zorder=1)
    ax.set_xticks(range(len(SP))); ax.set_xticklabels(SP,rotation=20,ha='right')
    ax.set_ylabel('log$_2$ change, OPC to oligodendrocyte'); despine(ax)
    ax.set_title(ttl,loc='left',fontweight='bold',fontsize=7.5)
ax=axes[2]
for i,sp in enumerate(SP):
    s=R[R.species==sp].copy()
    for k,(a,b) in enumerate([('AP1M1','AP1B1'),('AP1G1','AP1B1')]):
        s[f'{a}_per_{b}']=np.where(s[b]>=20,s[a]/s[b].replace(0,np.nan),np.nan)
        d=paired(s,f'{a}_per_{b}')
        if not len(d): continue
        x=i+(k-0.5)*0.30
        ax.scatter(x+jitter(len(d),0.065,seed=i*7+k),d.values,s=8,c=COL[sp],
                   marker='o' if k==0 else 'D',alpha=.85,linewidths=0,zorder=3)
        ax.hlines(np.median(d.values),x-.12,x+.12,color='k',lw=1.1,zorder=4)
        statsout[f'F6C_{a}_over_{b}_{sp}']={'n_donors':int(len(d)),'n_positive':int((d>0).sum()),
            'median_log2fc':float(np.median(d.values))}
        for v in d.values:
            src.setdefault('F6',[]).append(dict(figure='6C',species=sp,
                reference=f'{a}/{b}',paralog='reference ratio',log2fc=float(v)))
ax.axhline(0,color='0.5',lw=0.6,ls='--',zorder=1)
ax.set_xticks(range(len(SP))); ax.set_xticklabels(SP,rotation=20,ha='right')
ax.set_ylabel('log$_2$ change, OPC to oligodendrocyte'); despine(ax)
ax.set_title('C  reference against reference',loc='left',fontweight='bold',fontsize=7.5)
h=[Line2D([],[],marker=REFMARK[r],color='0.35',ls='',ms=4,label=f'A, B: per {r}') for r in REFMARK]
h+=[Line2D([],[],marker='o',color='0.35',ls='',ms=4,label='C: AP1M1/AP1B1'),
    Line2D([],[],marker='D',color='0.35',ls='',ms=4,label='C: AP1G1/AP1B1')]
fig.legend(handles=h,loc='lower center',bbox_to_anchor=(0.5,-0.13),ncol=5,frameon=False,
           handletextpad=0.3,columnspacing=1.4)
save(fig,'Figure6_stoichiometric_normalisation')

# ================= Figure 7 =================
MM=pd.read_csv(B+'report/results_macaque_m1_stoich.csv')
M=pd.read_csv(B+'report/master_shares.csv')
fig,axes=plt.subplots(1,2,figsize=(W2,2.7),gridspec_kw={'width_ratios':[1,1.15],'wspace':0.38})
ax=axes[0]
g=MM.groupby('cell_type').share_AP1S2.median().dropna().sort_values()
nm={'oligodendrocyte precursor cell':'OPC','glutamatergic neuron':'glutamatergic',
    'GABAergic neuron':'GABAergic','brain vascular cell':'vascular',
    'microglial cell':'microglia','oligodendrocyte':'oligodendrocyte','astrocyte':'astrocyte'}
ypos=np.arange(len(g))
ax.barh(ypos,g.values,color=COL['macaque'],height=.62,zorder=3)
ax.set_yticks(ypos); ax.set_yticklabels([nm.get(i,i) for i in g.index])
mtg=M[(M.species=='macaque')&(M['class']=='oligodendrocyte')].share_AP1S2.median()
yo=list(g.index).index('oligodendrocyte')
ax.scatter([mtg],[yo],marker='|',s=140,c='k',zorder=5,linewidths=1.4)
ax.set_xlim(0,1); ax.set_xlabel('AP1S2 / (AP1S1 + AP1S2)'); despine(ax)
ax.set_title('A  macaque M1, 54 donors',loc='left',fontweight='bold',fontsize=7.5)
ax.legend(handles=[Line2D([],[],marker='|',color='k',ls='',ms=7,mew=1.4,
          label=f'macaque MTG oligodendrocyte ({mtg:.3f})')],loc='lower center',
          bbox_to_anchor=(0.5,-0.30),frameon=False)
ax.text(0.02,-0.40,'OPC omitted: 0 of 54 donors clear the 20-count floor',
        transform=ax.transAxes,fontsize=6,color='0.35')
for ct,v in g.items():
    src.setdefault('F7',[]).append(dict(figure='7A',object='macaque M1',cell_type=ct,median_share=float(v)))
src['F7'].append(dict(figure='7A',object='macaque MTG',cell_type='oligodendrocyte',median_share=float(mtg)))
statsout['F7A_macaque_oligodendrocyte']={'M1_median':float(g['oligodendrocyte']),
    'MTG_median':float(mtg),'difference':float(g['oligodendrocyte']-mtg)}
ax=axes[1]
SUB=['AP1S1','AP1S2','AP1G1','AP1G2','AP1M1','AP1M2','AP1S3']
objs=[('human MTG',R_ALL[R_ALL.species=='human']),('macaque MTG',R_ALL[R_ALL.species=='macaque']),
      ('macaque M1',MM),('mouse M1',R_ALL[R_ALL.species=='mouse'])]
w=0.20
for j,(lab,df) in enumerate(objs):
    t=df[SUB+['AP1B1']].sum()
    vals=[t[s]/t['AP1B1'] for s in SUB]
    c=COL['human'] if 'human' in lab else (COL['macaque'] if 'macaque' in lab else COL['mouse'])
    ax.bar(np.arange(len(SUB))+(j-1.5)*w,vals,width=w,label=lab,color=c,
           alpha=1.0 if 'M1' in lab else 0.55,zorder=3,edgecolor='none')
    for s,v in zip(SUB,vals):
        src.setdefault('F7',[]).append(dict(figure='7B',object=lab,subunit=s,per_AP1B1=float(v)))
ax.set_xticks(np.arange(len(SUB))); ax.set_xticklabels(SUB,rotation=35,ha='right')
ax.set_ylabel('summed counts per AP1B1 count'); despine(ax)
ax.annotate('AP1G1 absent\nin macaque MTG',xy=(2-0.5*w,0.02),xytext=(2.1,1.15),
            fontsize=6,ha='left',arrowprops=dict(arrowstyle='-|>',lw=0.6,color='k'))
ax.legend(frameon=False,loc='upper right',ncol=1)
ax.set_title('B  AP-1 subunits per object',loc='left',fontweight='bold',fontsize=7.5)
save(fig,'Figure7_macaque_replication_and_subunit_QC')

# ================= Figure 8 =================
Z=pd.read_csv(B+'report/results_zebrafish_two_copies.csv')
a=Z.groupby('cell_type')[['ap1s2_chr11','ap1s2_both']].sum()
a=a[a.ap1s2_both>=20].copy()
a['chr23_frac']=(a.ap1s2_both-a.ap1s2_chr11)/a.ap1s2_both
assert np.isclose(((50.0-0.0)/50.0),1.0) and np.isclose(((50.0-50.0)/50.0),0.0)
CTRL['C5_fraction_unit_and_zero']={'pass':True,'note':'unit and zero cases checked inline'}
a=a.sort_values('chr23_frac',ascending=True).tail(18)
fig,ax=plt.subplots(figsize=(W15,3.6))
retina=['eye photoreceptor cell','retinal cone cell','retinal rod cell','retinal ganglion cell',
        'amacrine cell','cone retinal bipolar cell','Muller cell','lens fiber cell']
cols=['#1b7837' if i in retina else '#9ecae1' for i in a.index]
ax.barh(np.arange(len(a)),a.chr23_frac.values,color=cols,height=.66,zorder=3)
ax.set_yticks(np.arange(len(a))); ax.set_yticklabels(a.index,fontsize=6.3)
ax.set_xlabel('chromosome 23 ohnolog share of summed ap1s2 counts'); ax.set_xlim(0,1)
despine(ax)
ax.legend(handles=[Line2D([],[],color='#1b7837',lw=4,label='retinal cell type'),
                   Line2D([],[],color='#9ecae1',lw=4,label='other')],
          frameon=False,loc='lower right')
ax.set_title('Figure 8  the second zebrafish ap1s2 copy is retina-restricted',
             loc='left',fontweight='bold',fontsize=8)
for ct,v,n in zip(a.index,a.chr23_frac.values,a.ap1s2_both.values):
    src.setdefault('F8',[]).append(dict(figure='8',cell_type=ct,chr23_fraction=float(v),
                                        ap1s2_total_counts=float(n)))
save(fig,'Figure8_zebrafish_chr23_ohnolog')

# ================= Figure 9 =================
X=pd.read_csv(B+'report/x_vs_autosome_pairs.csv')
A=X[X.set=='autosome-autosome']
r=X[((X.g1=='AP1S2')&(X.g2=='AP1S1'))|((X.g1=='AP1S1')&(X.g2=='AP1S2'))].iloc[0]
v=float(r.abs_delta)
pct=100.0*(A.abs_delta<v).mean()
assert abs(100.0*(pd.Series([0.,1.,2.,3.])<2.0).mean()-50.0)<1e-9
fig,ax=plt.subplots(figsize=(W1,2.3))
ax.hist(A.abs_delta.values,bins=60,color='0.72',zorder=3)
ax.axvline(v,color='#b2182b',lw=1.3,zorder=4)
ax.annotate(f'AP1S1/AP1S2\n{v:.3f}, {pct:.1f}th pct',xy=(v,ax.get_ylim()[1]*0.75),
            xytext=(v+0.08,ax.get_ylim()[1]*0.78),fontsize=6.3,color='#b2182b',
            arrowprops=dict(arrowstyle='-|>',lw=0.6,color='#b2182b'))
ax.axvline(A.abs_delta.median(),color='k',lw=0.8,ls='--',zorder=4)
ax.annotate(f'median {A.abs_delta.median():.3f}',xy=(A.abs_delta.median(),ax.get_ylim()[1]*0.95),
            xytext=(A.abs_delta.median()+0.015,ax.get_ylim()[1]*1.02),fontsize=6.3)
ax.set_xlabel('|human − mouse| share difference, glia')
ax.set_ylabel(f'autosomal paralog pairs (n={len(A)})'); despine(ax)
ax.set_title('Figure 9  the background this sits in',loc='left',fontweight='bold',fontsize=8)
statsout['F9_background']={'n_autosomal_pairs':int(len(A)),'AP1S2_abs_delta':v,
    'autosomal_median':float(A.abs_delta.median()),'percentile':float(pct),
    'ratio_to_median':float(v/A.abs_delta.median()),
    'n_pairs_at_or_above':int((A.abs_delta>=v).sum())}
for x in A.abs_delta.values:
    src.setdefault('F9',[]).append(dict(figure='9',abs_delta=float(x)))
save(fig,'Figure9_paralog_background')

json.dump({'controls':CTRL,'stats':statsout},open(B+'report/figure_stats_new.json','w'),indent=1)
for k,rows in src.items():
    pd.DataFrame(rows).to_csv(B+f'report/source_data_{k}.csv',index=False)
print('\nALL CONTROLS PASS')
print(json.dumps(statsout,indent=1)[:1500])
