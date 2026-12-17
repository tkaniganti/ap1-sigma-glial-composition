"""Figure 13: the Ap1s2 mouse phenotype record set against the measured
human-minus-mouse sigma1B share gap, cell type by cell type.

Phenotype domains and their MP terms are transcribed from the MGI Ap1s2
record (MGI:1889383). The assignment of a domain to a cell type is a
literature judgement and is flagged as such in the output table; the share
values are measurements. Controls run every execution.
"""
import json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

B='/home/claude/triage/'; OUT=B+'report/figs/'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'axes.labelsize':7,
    'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':6.5,
    'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':0.6,'xtick.major.width':0.6,
    'ytick.major.width':0.6,'savefig.dpi':300,'figure.dpi':150})
CTRL={}

G=pd.read_csv(B+'report/phenotype_composition_map.csv')
G=G.dropna(subset=['gap_human_minus_mouse']).sort_values('gap_human_minus_mouse')
A=pd.read_csv(B+'report/adipose_sigma.csv')

# ---- domain -> cell type assignment (judgement), and concordance call (from MGI + clinical) ----
# status: 'both'      = mouse annotation present AND human clinical feature present
#         'human_only'= human clinical feature present, no mouse annotation on the record
#         'mouse_only'= mouse annotation present, not a reported human feature
DOMAINS=[
 dict(domain='Learning, response to novelty', cell='vip gabaergic interneuron',
      status='both',       mp='MP:0012307, MP:0003107'),
 dict(domain='Seizures',                      cell='pvalb gabaergic interneuron',
      status='human_only', mp='(none)'),
 dict(domain='Basal ganglia mineralization',  cell='astrocyte',
      status='human_only', mp='(none)'),
 dict(domain='Hydrocephalus, corpus callosum',cell='oligodendrocyte',
      status='human_only', mp='(none)'),
]
ASSIGN={d['cell']:d for d in DOMAINS}

def ctrl():
    # C1 planted gap with a set true answer, including the zero case
    a=np.array([0.85,0.50,0.30]); b=np.array([0.34,0.50,0.80])
    CTRL['C1_planted_gap']={'got':(a-b).tolist(),'expected':[0.51,0.0,-0.50],
        'pass':bool(np.allclose(a-b,[0.51,0.0,-0.50]))}
    # C2 the plotted values must equal the table they claim to come from
    ref={'oligodendrocyte':0.5049,'vip gabaergic interneuron':-0.0150,
         'pvalb gabaergic interneuron':0.2966,'astrocyte':0.3644}
    chk={}
    for ct,want in ref.items():
        got=float(G.loc[G.cell_type==ct,'gap_human_minus_mouse'].iloc[0])
        chk[ct]={'got':round(got,4),'expected':want,'match':bool(abs(got-want)<5e-4)}
    CTRL['C2_matches_source_table']={**chk,'pass':bool(all(v['match'] for v in chk.values()))}
    # C3 every assigned cell type must exist in the measured table (no silent drop)
    missing=[c for c in ASSIGN if c not in set(G.cell_type)]
    CTRL['C3_assignments_resolve']={'missing':missing,'pass':bool(not missing)}
    # C4 completeness: the bars must be the whole both-species set, not a chosen subset
    full=pd.read_csv(B+'report/phenotype_composition_map.csv')
    n_both=int(full['gap_human_minus_mouse'].notna().sum())
    CTRL['C4_completeness']={'rows_plotted':int(len(G)),'rows_with_both_species':n_both,
                             'pass':bool(len(G)==n_both)}
    # C5 adipose medians must match the adipose table, zero-ish case included
    aref={('mouse','adipocyte'):0.0115,('human','adipocyte'):0.7143,
          ('mouse','preadipocyte'):0.4707,('human','preadipocyte'):0.8077}
    ac={}
    for (sp,st),want in aref.items():
        got=A[(A.species==sp)&(A.state==st)].share_AP1S2.median()
        ac[f'{sp}_{st}']={'got':round(float(got),4),'expected':want,'match':bool(abs(got-want)<5e-4)}
    CTRL['C5_adipose']={**ac,'pass':bool(all(v['match'] for v in ac.values()))}
    bad=[k for k,v in CTRL.items() if not v.get('pass')]
    if bad: raise SystemExit('CONTROL FAIL: '+json.dumps({k:CTRL[k] for k in bad},indent=1))
ctrl()

COL={'both':'#2166ac','human_only':'#d6604d','mouse_only':'#808080',None:'#c8c8c8'}
LBL={'vip gabaergic interneuron':'learning,\nnovelty',
     'pvalb gabaergic interneuron':'seizures',
     'astrocyte':'basal ganglia\nmineralization',
     'oligodendrocyte':'hydrocephalus,\ncorpus callosum'}

fig=plt.figure(figsize=(7.2,3.9))
gs=fig.add_gridspec(1,2,width_ratios=[1.75,1],wspace=0.52,left=0.225,right=0.975,
                    top=0.90,bottom=0.26)

# ---------------- Panel A ----------------
ax=fig.add_subplot(gs[0,0])
y=np.arange(len(G))
cols=[COL[ASSIGN[c]['status']] if c in ASSIGN else COL[None] for c in G.cell_type]
ax.barh(y,G.gap_human_minus_mouse,color=cols,height=0.68,edgecolor='none')
ax.axvline(0,color='k',lw=0.6)
names=[c.replace(' gabaergic interneuron',' interneuron')
        .replace(' glutamatergic cortical neuron',' neuron')
        .replace('oligodendrocyte precursor cell','OPC') for c in G.cell_type]
ax.set_yticks(y); ax.set_yticklabels(names)
for i,(c,g,nh,nm) in enumerate(zip(G.cell_type,G.gap_human_minus_mouse,G.n_human,G.n_mouse)):
    ax.text(g+(0.012 if g>=0 else -0.012),i,'%d/%d'%(nh,nm),va='center',
            ha='left' if g>=0 else 'right',fontsize=5.6,color='#555555')
    if c in LBL:
        ax.text(g+0.125,i,LBL[c],va='center',ha='left',fontsize=6,
                color=COL[ASSIGN[c]['status']],fontweight='bold',linespacing=0.95)
ax.set_xlim(-0.14,0.98)
ax.set_xlabel('sigma1B share, human minus mouse')
ax.set_title('A  where the mouse has kept the human composition',loc='left',fontweight='bold')
ax.spines[['top','right']].set_visible(False)
leg=[Patch(facecolor=COL['both'],label='mouse phenotype present, human feature present'),
     Patch(facecolor=COL['human_only'],label='human feature present, no mouse annotation'),
     Patch(facecolor=COL[None],label='no phenotype domain assigned')]
ax.legend(handles=leg,loc='upper left',frameon=False,bbox_to_anchor=(-0.02,-0.135),
          handlelength=1.1,handleheight=0.9,labelspacing=0.45,borderpad=0)

# ---------------- Panel B ----------------
ax2=fig.add_subplot(gs[0,1])
SPC={'human':'#2166ac','mouse':'#d6604d'}
xs={'preadipocyte':0,'adipocyte':1}
for sp in ('human','mouse'):
    piv=A[A.species==sp].pivot_table(index='donor_id',columns='state',values='share_AP1S2').dropna()
    for _,r in piv.iterrows():
        ax2.plot([0,1],[r['preadipocyte'],r['adipocyte']],color=SPC[sp],lw=0.5,alpha=0.33)
    med=[A[(A.species==sp)&(A.state==s)].share_AP1S2.median() for s in ('preadipocyte','adipocyte')]
    ax2.plot([0,1],med,color=SPC[sp],lw=2.1,marker='o',ms=5,zorder=5,label=sp)
    ax2.text(1.06,med[1],'%.2f'%med[1],color=SPC[sp],fontsize=6.8,va='center',fontweight='bold')
ax2.set_xticks([0,1]); ax2.set_xticklabels(['preadipocyte','adipocyte'])
ax2.set_xlim(-0.22,1.32); ax2.set_ylim(-0.03,1.0)
ax2.set_ylabel('sigma1B share of the AP-1 sigma position')
ax2.set_title('B  white adipose maturation',loc='left',fontweight='bold')
ax2.spines[['top','right']].set_visible(False)
ax2.legend(frameon=False,loc='upper right',bbox_to_anchor=(1.10,1.03),handlelength=1.1)

fig.savefig(OUT+'Figure13.png',bbox_inches='tight')
fig.savefig(OUT+'Figure13.pdf',bbox_inches='tight')

# ---------------- source data + table ----------------
G.to_csv(B+'report/source_data_F13A.csv',index=False)
A.to_csv(B+'report/source_data_F13B.csv',index=False)
rows=[]
for d in DOMAINS:
    g=G[G.cell_type==d['cell']].iloc[0]
    rows.append({'phenotype_domain':d['domain'],'mgi_terms':d['mp'],
                 'assigned_cell_type':d['cell'],'assignment_basis':'literature judgement',
                 'human_share':round(float(g.human),4),'n_human_donors':int(g.n_human),
                 'mouse_share':round(float(g.mouse),4),'n_mouse_donors':int(g.n_mouse),
                 'gap_human_minus_mouse':round(float(g.gap_human_minus_mouse),4),
                 'concordance':d['status']})
pd.DataFrame(rows).to_csv(B+'report/phenotype_domain_concordance.csv',index=False)
json.dump(CTRL,open(B+'report/controls_figure13.json','w'),indent=1)
print('controls: all %d passed'%len(CTRL))
print(pd.DataFrame(rows).to_string(index=False))
