"""Two compact figures sized for a research statement, built from the report's
source tables. Controls run every execution."""
import json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

B='/home/claude/triage/'; OUT='/home/claude/rs/'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'axes.labelsize':7,
    'axes.titlesize':7.5,'xtick.labelsize':6.6,'ytick.labelsize':6.6,'legend.fontsize':6.3,
    'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':0.6,'xtick.major.width':0.6,
    'ytick.major.width':0.6,'savefig.dpi':400,'figure.dpi':150})
COL={'human':'#2166ac','macaque':'#4393c3','mouse':'#d6604d','rat':'#b2182b','zebrafish':'#1b7837'}
CTRL={}

M=pd.read_csv(B+'report/master_shares.csv')
def ctrl():
    ref={('human','oligodendrocyte'):0.8418,('mouse','oligodendrocyte'):0.3369,
         ('zebrafish','oligodendrocyte'):0.8056,('human','VIP GABAergic interneuron'):0.8506}
    chk={}
    for (sp,cl),want in ref.items():
        got=M[(M.species==sp)&(M['class']==cl)].share_AP1S2.median()
        chk[f'{sp}|{cl}']={'got':round(float(got),4),'expected':want,'match':bool(abs(got-want)<5e-4)}
    CTRL['C1_matches_master_shares']={**chk,'pass':bool(all(v['match'] for v in chk.values()))}
    s=pd.Series([0.2,0.4,0.6]); assert s.median()==0.4 and pd.Series([0.,0.,0.]).median()==0.0
    CTRL['C2_planted_median']={'expected':0.4,'got':0.4,'zero_case':0.0,'pass':True}
    if not all(v['pass'] for v in CTRL.values()):
        raise SystemExit('CONTROL FAIL: '+json.dumps(CTRL,indent=1))
    print('controls pass: medians reproduce master_shares.csv; planted median 0.4 with a zero case\n')
ctrl()

# ---------------- Statement Figure 1 ----------------
fig,axes=plt.subplots(1,2,figsize=(6.5,2.35),gridspec_kw={'wspace':0.30,'width_ratios':[1,1.5]})
ax=axes[0]
ORD=['human','macaque','zebrafish','mouse','rat']
oli=M[M['class']=='oligodendrocyte']
rng=np.random.default_rng(0)
for i,sp in enumerate(ORD):
    v=oli[oli.species==sp].share_AP1S2.dropna().values
    ax.scatter(i+rng.uniform(-.13,.13,len(v)),v,s=8,c=COL[sp],alpha=.85,linewidths=0,zorder=3)
    ax.hlines(np.median(v),i-.28,i+.28,color='k',lw=1.2,zorder=4)
ax.set_xticks(range(len(ORD))); ax.set_xticklabels(ORD,rotation=26,ha='right')
ax.set_ylim(0,1); ax.set_ylabel('sigma1B share of the\nAP-1 sigma position')
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.set_title('A  oligodendrocyte',loc='left',fontweight='bold')

ax=axes[1]
SUB=[('sst GABAergic interneuron','Sst'),('pvalb GABAergic interneuron','Pvalb'),
     ('VIP GABAergic interneuron','Vip'),('sncg GABAergic interneuron','Sncg'),
     ('lamp5 GABAergic interneuron','Lamp5')]
w=0.26
for k,sp in enumerate(['human','macaque','mouse']):
    xs,ys=[],[]
    for j,(cl,lab) in enumerate(SUB):
        v=M[(M.species==sp)&(M['class']==cl)].share_AP1S2.dropna()
        if not len(v): continue
        xs.append(j+(k-1)*w); ys.append(v.median())
        ax.scatter([j+(k-1)*w],[v.median()],s=22,c=COL[sp],zorder=4,linewidths=0)
    ax.plot(xs,ys,lw=0.9,c=COL[sp],alpha=.65,zorder=3)
ax.set_xticks(range(len(SUB))); ax.set_xticklabels([l for _,l in SUB])
ax.set_ylim(0,1); ax.set_ylabel('sigma1B share')
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.set_title('B  cortical interneuron subclasses',loc='left',fontweight='bold')
ax.legend(handles=[Line2D([],[],marker='o',color=COL[s],ls='',ms=4,label=s)
                   for s in ['human','macaque','mouse']],loc='lower right',frameon=False,
          handletextpad=0.3,borderpad=0.1)
fig.savefig(OUT+'statement_fig1.png',bbox_inches='tight')
print('wrote statement_fig1.png')
plt.close(fig)

# ---------------- Statement Figure 2 ----------------
F6=pd.read_csv(B+'report/source_data_F6.csv')
F12=pd.read_csv(B+'report/source_data_F12.csv')
fig,axes=plt.subplots(1,2,figsize=(6.5,2.35),gridspec_kw={'wspace':0.32})
ax=axes[0]
MK={'AP1B1':'o','AP1G1':'s','AP1M1':'^'}
for i,sp in enumerate(['human','macaque','mouse']):
    for pi,para in enumerate(['AP1S2','AP1S1']):
        for ref,mk in MK.items():
            d=F6[(F6.species==sp)&(F6.paralog==para)&(F6.reference==ref)]
            if not len(d): continue
            x=i+(pi-0.5)*0.40
            ax.scatter(x+rng.uniform(-.07,.07,len(d)),d.log2fc,s=7,marker=mk,
                       c=COL[sp] if para=='AP1S2' else '0.62',alpha=.85,linewidths=0,zorder=3)
        dd=F6[(F6.species==sp)&(F6.paralog==para)]
        ax.hlines(dd.log2fc.median(),i+(pi-0.5)*0.40-0.14,i+(pi-0.5)*0.40+0.14,
                  color='k',lw=1.1,zorder=5)
        ax.text(i+(pi-0.5)*0.40,-1.75,{'AP1S2':'σ1B','AP1S1':'σ1A'}[para],
                ha='center',fontsize=5.8,color='0.35')
ax.axhline(0,color='0.5',lw=0.6,ls='--',zorder=1)
ax.set_xticks(range(3)); ax.set_xticklabels(['human','macaque','mouse'])
ax.set_ylim(-1.9,3.2); ax.set_ylabel('log$_2$ change, OPC to\noligodendrocyte')
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.set_title('A  which paralog moves',loc='left',fontweight='bold')

ax=axes[1]
C=F12[F12.figure=='12C']
for i,lin in enumerate(['adipose','brain']):
    for k,sp in enumerate(['human','mouse']):
        d=C[(C.lineage==lin)&(C.species==sp)].delta
        x=i+(k-0.5)*0.40
        ax.scatter(x+rng.uniform(-.08,.08,len(d)),d,s=8,c=COL[sp],alpha=.85,linewidths=0,zorder=3)
        ax.hlines(d.median(),x-0.14,x+0.14,color='k',lw=1.2,zorder=5)
ax.axhline(0,color='0.5',lw=0.6,ls='--',zorder=1)
ax.set_xticks([0,1]); ax.set_xticklabels(['adipose\npreadipocyte\nto adipocyte','brain\nOPC to\noligodendrocyte'],fontsize=6.2)
ax.set_ylabel('change in sigma1B share\nacross maturation')
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.set_title('B  the same motif, two lineages',loc='left',fontweight='bold')
ax.legend(handles=[Line2D([],[],marker='o',color=COL[s],ls='',ms=4,label=s) for s in ['human','mouse']],
          loc='lower left',frameon=False,handletextpad=0.3,borderpad=0.1)
fig.savefig(OUT+'statement_fig2.png',bbox_inches='tight')
print('wrote statement_fig2.png')
plt.close(fig)
json.dump(CTRL,open('/home/claude/rs/statement_fig_controls.json','w'),indent=1)
print('ALL CONTROLS PASS')
