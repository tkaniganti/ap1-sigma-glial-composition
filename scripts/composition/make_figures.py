import json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

B='/home/claude/triage/'; OUT=B+'report/figs/'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'axes.labelsize':7,
    'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':6.5,
    'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':0.6,'xtick.major.width':0.6,
    'ytick.major.width':0.6,'savefig.dpi':300,'figure.dpi':150})
W1,W15,W2=3.35,5.0,6.9
COL={'human':'#2166ac','macaque':'#4393c3','mouse':'#d6604d','rat':'#b2182b','zebrafish':'#1b7837'}
ORDER=['human','macaque','zebrafish','mouse','rat']

def despine(ax):
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)

def save(fig,name):
    fig.savefig(OUT+name+'.png',bbox_inches='tight')
    fig.savefig(OUT+name+'.pdf',bbox_inches='tight')
    plt.close(fig); print('wrote',name)

M=pd.read_csv(B+'report/master_shares.csv')
S=json.load(open(B+'report/figure_stats.json'))
src={}

def jitter(n,w=0.12,seed=0):
    return np.random.default_rng(seed).uniform(-w,w,n)

# ---------------- Figure 1 ----------------
fig,axes=plt.subplots(1,2,figsize=(W2,2.5),gridspec_kw={'width_ratios':[1,1.5]})
ax=axes[0]
oli=M[M['class']=='oligodendrocyte']
rows=[]
for i,sp in enumerate(ORDER):
    v=oli[oli.species==sp].share_AP1S2.values
    if len(v)==0: continue
    ax.scatter(i+jitter(len(v),seed=i), v, s=9, c=COL[sp], alpha=.8, linewidths=0, zorder=3)
    ax.hlines(np.median(v), i-.28, i+.28, color='k', lw=1.2, zorder=4)
    for x in v: rows.append(dict(figure='1A',species=sp,value=float(x)))
ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER,rotation=30,ha='right')
ax.set_ylabel('AP1S2 / (AP1S1 + AP1S2)\nin oligodendrocytes'); ax.set_ylim(0,1); despine(ax)
ax.set_title('A  Oligodendrocyte',loc='left',fontweight='bold')

ax=axes[1]
classes=['OPC','astrocyte','oligodendrocyte']
wdt=0.26
for j,cl in enumerate(classes):
    for i,sp in enumerate(ORDER):
        v=M[(M.species==sp)&(M['class'].isin([cl,'astrocyte/radial glia'] if cl=='astrocyte' else [cl]))].share_AP1S2.values
        if len(v)==0: continue
        x=j+(i-2)*wdt/1.6
        ax.scatter(np.full(len(v),x)+jitter(len(v),.05,seed=i+j), v, s=6, c=COL[sp], alpha=.75, linewidths=0, zorder=3)
        ax.hlines(np.median(v), x-.06, x+.06, color='k', lw=1.0, zorder=4)
        for q in v: rows.append(dict(figure='1B',species=sp,cell_class=cl,value=float(q)))
ax.set_xticks(range(len(classes))); ax.set_xticklabels(['OPC','astrocyte /\nradial glia','oligodendrocyte'])
ax.set_ylabel('AP1S2 share of the sigma pair'); ax.set_ylim(0,1); despine(ax)
ax.set_title('B  By glial class',loc='left',fontweight='bold')
ax.legend(handles=[Line2D([],[],marker='o',ls='',color=COL[s],label=s,ms=3.5) for s in ORDER],
          frameon=False,loc='upper center',bbox_to_anchor=(0.5,-0.22),ncol=5,
          handletextpad=.2,columnspacing=1.0)
save(fig,'Figure1_species_glia'); src['1']=rows

# ---------------- Figure 2 ----------------
F2=pd.DataFrame(S['F2_paired_OPC_to_oligodendrocyte'])
panels=[('human','Siletti','temporal cortex'),('macaque','Jorstad MTG','temporal cortex'),
        ('human','Siletti','primary motor cortex'),('mouse','BICCN M1','primary motor cortex'),
        ('human','Siletti','amygdala'),('rat','Outbred rat amygdala','amygdala')]
fig,axes=plt.subplots(1,6,figsize=(W2,2.2),sharey=True)
rows=[]
for ax,(sp,ds,reg) in zip(axes,panels):
    g=M[(M.species==sp)&(M.dataset==ds)&(M.region==reg)]
    p=g.pivot_table(index='unit',columns='class',values='share_AP1S2')[['OPC','oligodendrocyte']].dropna()
    for u,r in p.iterrows():
        ax.plot([0,1],[r['OPC'],r['oligodendrocyte']],'-o',color=COL[sp],ms=2.5,lw=.7,alpha=.8)
        rows.append(dict(figure='2',species=sp,dataset=ds,region=reg,unit=u,
                         OPC=float(r['OPC']),oligodendrocyte=float(r['oligodendrocyte']),
                         difference=float(r['oligodendrocyte']-r['OPC'])))
    st=F2[(F2.species==sp)&(F2.dataset==ds)&(F2.region==reg)].iloc[0]
    ax.set_xticks([0,1]); ax.set_xticklabels(['OPC','Oligo'],rotation=45,ha='right')
    ax.set_xlim(-.35,1.35); ax.set_ylim(0,1); despine(ax)
    ax.set_title(f"{sp}\n{reg.replace(' cortex','')}\n{st.n_positive}/{st.n_units} up",fontsize=6.3)
axes[0].set_ylabel('AP1S2 share of the sigma pair')
fig.suptitle('OPC to oligodendrocyte, paired within donor',fontsize=8,fontweight='bold',x=.02,ha='left',y=1.22)
save(fig,'Figure2_paired_OPC_oligo'); src['2']=rows

# ---------------- Figure 3 ----------------
F3=pd.DataFrame(S['F3_region_matched_amygdala'])
fig,ax=plt.subplots(figsize=(W1,2.3))
rows=[]
for j,cl in enumerate(['OPC','astrocyte','oligodendrocyte']):
    for k,sp in enumerate(['human','rat']):
        v=M[(M.region=='amygdala')&(M.species==sp)&(M['class']==cl)].share_AP1S2.values
        x=j+(k-0.5)*0.32
        ax.scatter(np.full(len(v),x)+jitter(len(v),.045,seed=j*2+k),v,s=9,c=COL[sp],alpha=.8,linewidths=0,zorder=3)
        ax.hlines(np.median(v),x-.1,x+.1,color='k',lw=1.2,zorder=4)
        for q in v: rows.append(dict(figure='3',cell_class=cl,species=sp,value=float(q)))
    st=F3[F3.cell_class==cl].iloc[0]
    ax.text(j,1.02,f"p = {st.mannwhitney_p:.3g}",ha='center',fontsize=6)
ax.set_xticks(range(3)); ax.set_xticklabels(['OPC','astrocyte','oligodendrocyte'],rotation=20,ha='right')
ax.set_ylabel('AP1S2 share of the sigma pair'); ax.set_ylim(0,1.1); despine(ax)
ax.set_title('Amygdala, human against rat',loc='left',fontweight='bold',fontsize=8)
ax.legend(handles=[Line2D([],[],marker='o',ls='',color=COL[s],label=s,ms=3.5) for s in ['human','rat']],
          frameon=False,loc='lower right')
save(fig,'Figure3_amygdala_matched'); src['3']=rows

# ---------------- Figure 4 ----------------
F4=[r for r in S['F4_CGE_vs_MGE'] if 'subclass' in r]
d4=pd.DataFrame(F4)
fig,ax=plt.subplots(figsize=(W15,2.3))
rows=[]
for i,sp in enumerate(['human','macaque','mouse']):
    for k,lin in enumerate(['CGE','MGE']):
        sub=d4[(d4.species==sp)&(d4.lineage==lin)]
        x=i+(k-0.5)*0.34
        mk='o' if lin=='CGE' else 's'
        ax.scatter(np.full(len(sub),x)+jitter(len(sub),.05,seed=i+k),sub['median'],s=16,marker=mk,
                   facecolors=COL[sp] if lin=='CGE' else 'none',edgecolors=COL[sp],linewidths=.8,zorder=3)
        for _,r in sub.iterrows(): rows.append(dict(figure='4',species=sp,lineage=lin,subclass=r.subclass,median=float(r['median'])))
ax.set_xticks(range(3)); ax.set_xticklabels(['human','macaque','mouse'])
ax.set_ylabel('AP1S2 share of the sigma pair\n(subclass median)'); ax.set_ylim(0,1); despine(ax)
ax.set_title('CGE-derived against MGE-derived interneurons',loc='left',fontweight='bold',fontsize=8)
ax.legend(handles=[Line2D([],[],marker='o',ls='',color='k',label='CGE-derived',ms=4),
                   Line2D([],[],marker='s',ls='',mfc='none',mec='k',label='MGE-derived',ms=4)],frameon=False,loc='lower left')
save(fig,'Figure4_CGE_vs_MGE'); src['4']=rows

# ---------------- Figure 5 ----------------
fig,axes=plt.subplots(2,2,figsize=(W2,5.4))
fig.subplots_adjust(wspace=1.15,hspace=0.55)
rows=[]
for ax,(sp,ds) in zip(axes.ravel(),[('human','Jorstad MTG'),('macaque','Jorstad MTG'),('mouse','BICCN M1'),('zebrafish','Zebrahub')]):
    g=M[(M.species==sp)&(M.dataset==ds)]
    t=g.groupby('cell_type').agg(n=('share_AP1S2','size'),med=('share_AP1S2','median'))
    t=t[t.n>=3].sort_values('med')
    if len(t)>12: t=pd.concat([t.head(6),t.tail(6)])
    SHORT={'caudal ganglionic eminence derived interneuron':'CGE-derived interneuron',
           'L2/3-6 intratelencephalic projecting glutamatergic neuron':'L2/3-6 IT glutamatergic',
           'corticothalamic-projecting glutamatergic cortical neuron':'corticothalamic glutamatergic',
           'near-projecting glutamatergic cortical neuron':'near-projecting glutamatergic',
           'L6b glutamatergic cortical neuron':'L6b glutamatergic',
           'L5 extratelencephalic projecting glutamatergic cortical neuron':'L5 ET glutamatergic',
           'oligodendrocyte precursor cell':'OPC','astrocyte of the cerebral cortex':'astrocyte',
           'pvalb chandelier GABAergic interneuron':'pvalb chandelier','lamp5 GABAergic interneuron':'lamp5',
           'sncg GABAergic interneuron':'sncg','VIP GABAergic interneuron':'VIP',
           'pvalb GABAergic interneuron':'pvalb','sst GABAergic interneuron':'sst',
           'vascular leptomeningeal cell':'leptomeningeal','cerebral cortex endothelial cell':'endothelial'}
    ax.barh(range(len(t)),t['med'],color=COL[sp],height=.68,linewidth=0)
    ax.set_yticks(range(len(t)))
    ax.set_yticklabels([SHORT.get(x,x)[:24] for x in t.index],fontsize=6)
    ax.set_xlim(0,1); despine(ax); ax.set_title(f'{sp}',fontsize=8,fontweight='bold')
    ax.set_xlabel('AP1S2 share')
    for ct,r in t.iterrows(): rows.append(dict(figure='5',species=sp,cell_type=ct,n_units=int(r['n']),median=float(r['med'])))
save(fig,'Figure5_celltype_ordering'); src['5']=rows

json.dump(src,open(B+'report/figure_source_data.json','w'),indent=1)
print('\nsource-data rows per figure:',{k:len(v) for k,v in src.items()})
