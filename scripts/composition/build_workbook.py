import json
import pandas as pd, numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter

B='/home/claude/triage/report/'
src=json.load(open(B+'figure_source_data.json'))
S=json.load(open(B+'figure_stats.json'))
NEW=json.load(open(B+'figure_stats_new.json'))['stats']
S4V2=json.load(open(B+'figure4v2_stats.json'))['stats']
S10=json.load(open(B+'figure10_stats.json'))['stats']
S11=json.load(open(B+'figure11_stats.json'))['stats']
S12=json.load(open(B+'figure12_stats.json'))['stats']
F2=pd.DataFrame(S['F2_paired_OPC_to_oligodendrocyte'])
F3=pd.DataFrame(S['F3_region_matched_amygdala'])

wb=Workbook(); HDR=Font(name='Arial',bold=True,color='FFFFFF'); FILL=PatternFill('solid',fgColor='1F3864')
BODY=Font(name='Arial'); TITLE=Font(name='Arial',bold=True,size=12)

def sheet(name, df, title, note=None):
    ws=wb.create_sheet(name)
    ws['A1']=title; ws['A1'].font=TITLE
    r=3
    if note:
        ws.cell(row=2,column=1,value=note).font=Font(name='Arial',italic=True,size=9)
    for j,c in enumerate(df.columns,1):
        cell=ws.cell(row=r,column=j,value=str(c)); cell.font=HDR; cell.fill=FILL
        cell.alignment=Alignment(horizontal='center',wrap_text=True)
    for i,(_,row) in enumerate(df.iterrows(),r+1):
        for j,c in enumerate(df.columns,1):
            v=row[c]
            cell=ws.cell(row=i,column=j,value=(float(v) if isinstance(v,(np.floating,float)) and v==v else (int(v) if isinstance(v,(np.integer,)) else (None if v!=v else v))))
            cell.font=BODY
            if isinstance(v,(float,np.floating)) and v==v: cell.number_format='0.0000'
    for j,c in enumerate(df.columns,1):
        w=max(11,min(34,int(df[c].astype(str).str.len().max() if len(df) else 10)+3,34))
        ws.column_dimensions[get_column_letter(j)].width=max(w,len(str(c))+2)
    ws.freeze_panes=ws.cell(row=r+1,column=1)
    return ws,r

# README
ws=wb.active; ws.title='README'
ws['A1']='AP1S1:AP1S2 composition across species — figure source data'; ws['A1'].font=Font(name='Arial',bold=True,size=14)
readme=[('Purpose','Every number plotted in each figure of the preliminary data report, with the statistical test used. Sheets Fig1A to Fig12 follow that report\'s figure numbers; sheets prefixed MS_ follow the manuscript\'s Figures 1 to 3.'),
        ('Quantity','AP1S2 / (AP1S1 + AP1S2), computed per (donor, cell type) from summed raw counts. Blank below a 20-count floor on the position.'),
        ('Units','A row is one unit in one cell type: one donor in one dataset and one region (or one gated replicate unit for the GSE330580 rat set, or one embryo-pool for zebrafish). Human donors recur across datasets and regions, so the 13 human oligodendrocyte units are 4 donors; in every other species a unit is one individual. The MS_ sheets hold one value per individual.'),
        ('Sheet Fig1A','Oligodendrocyte share, every unit, five species. Plotted as Figure 1A.'),
        ('Sheet Fig1B','OPC, astrocyte/radial glia and oligodendrocyte, every unit, five species. Figure 1B.'),
        ('Sheet Fig2','Paired OPC and oligodendrocyte values per unit, with the within-unit difference. Figure 2.'),
        ('Sheet Fig3','Human and rat amygdala, region matched. Figure 3.'),
        ('Sheet Fig4','CGE-derived and MGE-derived interneuron subclass medians. Figure 4.'),
        ('Sheet Fig5','Cell-type ordering within each species. Figure 5.'),
        ('Sheet Fig6','Per-donor log2 change in each paralog per reference subunit, OPC to oligodendrocyte. Figure 6.'),
        ('Sheet Fig7','Macaque M1 share by cell type (7A) and AP-1 subunit counts per AP1B1 in each object (7B). Figure 7.'),
        ('Sheet Fig8','Chromosome 23 ap1s2 ohnolog share of summed ap1s2 counts, per zebrafish cell type. Figure 8.'),
        ('Sheet Fig9','Absolute human-minus-mouse share difference for every autosomal paralog pair in glia. Figure 9.'),
        ('Sheet Fig4v2','Every donor-by-subclass value behind the second version of Figure 4, CGE against MGE.'),
        ('Sheet Fig10','Per-donor-by-subclass paralog counts divided by AP1B1, CGE against MGE, three species. Figure 10.'),
        ('Sheet Fig11','Per-donor VIP and Pvalb values for three measures, three species. Figure 11.'),
        ('Sheet Fig12','Precursor and mature values for the adipose and brain maturation transitions. Adipose rows are one per donor; the 12 human brain rows are units from 4 donors. Figure 12.'),
        ('Sheet MS_Fig1a','Manuscript Figure 1a. Oligodendrocyte share, one value per individual (median of its units), five species.'),
        ('Sheet MS_Fig1b','Manuscript Figure 1b. Paired OPC and oligodendrocyte share, one row per individual per paired set.'),
        ('Sheet MS_Fig2b','Manuscript Figure 2b. Human donors against rodent animals for all 12 classes tested.'),
        ('Sheet MS_Fig3d_null','Manuscript Figure 3d. MA0596.1 composition-matched null at the element length (1,001 bp, reported) and at 750 bp (releases up to v1.1.10).'),
        ('Sheet Statistics','One row per test: which figure, what was compared, n, the test, the statistic and p.'),
        ('p values','Computed in Python (scipy.stats), not in this workbook. Group medians on the Statistics sheet are live MEDIAN formulas over the data sheets.'),
        ('Source','Public single-cell datasets, listed on the Statistics sheet and in the report Methods.')]
for i,(k,v) in enumerate(readme,3):
    ws.cell(row=i,column=1,value=k).font=Font(name='Arial',bold=True)
    ws.cell(row=i,column=2,value=v).font=BODY
ws.column_dimensions['A'].width=18; ws.column_dimensions['B'].width=110

d1=pd.DataFrame([r for r in src['1'] if r['figure']=='1A'])[['species','value']]
d1=d1.sort_values('species').reset_index(drop=True)
_ws,_r=sheet('Fig1A',d1,'Figure 1A — AP1S2 share in oligodendrocytes, per unit',
             'Sorted by species so each species occupies a contiguous block, which the Statistics sheet references. The 13 human rows are units from 4 donors; see MS_Fig1a for one value per individual.')
SPAN={}
for sp,g in d1.groupby('species', sort=True):
    SPAN[sp]=(_r+1+int(g.index.min()), _r+1+int(g.index.max()))
d1b=pd.DataFrame([r for r in src['1'] if r['figure']=='1B'])[['species','cell_class','value']]
sheet('Fig1B',d1b,'Figure 1B — AP1S2 share by glial class, per unit')
d2=pd.DataFrame(src['2'])[['species','dataset','region','unit','OPC','oligodendrocyte','difference']]
sheet('Fig2',d2,'Figure 2 — paired OPC and oligodendrocyte, per unit','Difference = oligodendrocyte minus OPC, computed within unit. The 9 human rows are units from 4 donors; see MS_Fig1b for one row per individual.')
d3=pd.DataFrame(src['3'])[['cell_class','species','value']]
sheet('Fig3',d3,'Figure 3 — amygdala, human against rat, per donor')
d4=pd.DataFrame(src['4'])[['species','lineage','subclass','median']]
sheet('Fig4',d4,'Figure 4 — interneuron subclass medians','One row per subclass. Each value is the median across donors for that subclass.')
d5=pd.DataFrame(src['5'])[['species','cell_type','n_units','median']]
sheet('Fig5',d5,'Figure 5 — cell-type ordering within species')

d6=pd.read_csv(B+'source_data_F6.csv')[['figure','species','reference','paralog','log2fc']]
sheet('Fig6',d6,'Figure 6 — log2 change from OPC to oligodendrocyte, per donor',
      'One row per donor per reference subunit. Positive means the quantity is higher in the mature oligodendrocyte. Panel C rows are reference against reference, the control.')
d7=pd.read_csv(B+'source_data_F7.csv')
sheet('Fig7A',d7[d7.figure=='7A'][['object','cell_type','median_share']].dropna(axis=1,how='all'),
      'Figure 7A — macaque M1 share by cell type, median across 54 donors',
      'OPC is absent because 0 of 54 donors clear the 20-count floor on the position.')
sheet('Fig7B',d7[d7.figure=='7B'][['object','subunit','per_AP1B1']].dropna(axis=1,how='all'),
      'Figure 7B — AP-1 subunit summed counts per AP1B1 count, whole object',
      'AP1G1 is exactly 0 in the macaque MTG object. The same gene is normal in macaque M1, so this is a quantification failure in that object and not subunit usage.')
d8=pd.read_csv(B+'source_data_F8.csv')[['cell_type','chr23_fraction','ap1s2_total_counts']]
sheet('Fig8',d8,'Figure 8 — chromosome 23 ap1s2 ohnolog share, per zebrafish cell type',
      'Fraction of summed ap1s2 counts carried by ENSDARG00000098990 (zgc:162858). Cell types with fewer than 20 summed ap1s2 counts are excluded.')
d9=pd.read_csv(B+'source_data_F9.csv')[['abs_delta']]
sheet('Fig9',d9,'Figure 9 — |human minus mouse| share difference, autosomal paralog pairs in glia',
      'One row per paralog pair. The AP1S1/AP1S2 value is given on the Statistics sheet.')

d4v2=pd.read_csv(B+'source_data_F4v2.csv')[['species','lineage','value']]
sheet('Fig4v2',d4v2,'Figure 4, second version — AP1S2 share, every donor-by-subclass value',
      'Rat is excluded because it annotates no CGE subclass, which the script checks rather than assumes.')
d10=pd.read_csv(B+'source_data_F10.csv')[['figure','species','lineage','paralog','value']]
sheet('Fig10',d10,'Figure 10 — paralog counts per AP1B1 count, CGE against MGE',
      'One row per donor-by-subclass. Panel A is AP1S1, panel B is AP1S2. Within-species comparisons only.')
d11=pd.read_csv(B+'source_data_F11.csv')[['figure','species','group','measure','value']]
sheet('Fig11',d11,'Figure 11 — VIP against Pvalb, per donor',
      'One row per donor per subclass. A is the share, B is AP1S2 per AP1B1, C is AP1S1 per AP1B1. '
      'Donors are the statistical unit and the test is paired within donor.')

d12=pd.read_csv(B+'source_data_F12.csv')
sheet('Fig12',d12[['figure','lineage','species','start','end','delta']],
      'Figure 12 — AP1S2 share across two maturation transitions, per donor (adipose) and per unit (brain)',
      'Panels A and B give the paired start and end values; panel C gives the within-row change. '
      'Adipose is preadipocyte to adipocyte, brain is OPC to oligodendrocyte. The 12 human brain rows are units from 4 donors.')

# ---- v1.1.11: manuscript Figures 1a, 1b, 2b and 3d, one value per individual ----
DL=json.load(open(B+'donor_level_stats.json'))
dA=pd.read_csv(B+'donor_level_F1a_values.csv')[['species','unit','n_units','share_AP1S2']]
sheet('MS_Fig1a',dA,'Manuscript Figure 1a — oligodendrocyte AP1S2 share, one value per individual',
      'Value = median of the individual\'s units; n_units counts them. Human: 13 units from 4 donors.')
dB=pd.read_csv(B+'individual_level_paired_opc_oligo.csv')
sheet('MS_Fig1b',dB,'Manuscript Figure 1b — paired OPC and oligodendrocyte, one row per individual per paired set',
      'Figure 1b plots primate_all, mouse_BICCN_M1 and rat_amygdala. Difference = oligodendrocyte minus OPC, median over the individual\'s units.')
dC=pd.read_csv(B+'donor_level_by_class.csv')
sheet('MS_Fig2b',dC,'Manuscript Figure 2b — human donors against rodent animals, all 12 classes tested',
      'Figure 2b shows six of the 12 classes. exact_p is the exact two-sided Mann-Whitney p and bh_q_12 its Benjamini-Hochberg q across the 12 classes.')
dnull=pd.read_csv(B+'../../cis_regulatory/sre1_ma0596_null_summary.csv')
sheet('MS_Fig3d_null',dnull,'Manuscript Figure 3d — MA0596.1 composition-matched null for human Element 2',
      'One row per window length; reported = 1 marks the null on the figure. frac_ge columns give the fraction of null windows scoring at or above each 10-mer.')

# Statistics sheet
rows=[]
for _,r in F2.iterrows():
    rows.append(dict(figure='2',comparison=f"{r.species} {r.dataset} ({r.region}): OPC vs oligodendrocyte, paired within donor",
        n=f"{int(r.n_units)} donors", test='Exact binomial sign test (two-sided)',
        statistic=f"{int(r.n_positive)}/{int(r.n_units)} positive", p=r.sign_test_p,
        note=f"Smallest p this n can return is {r.sign_test_min_possible_p:.4g}." + ("" if r.n_units>3 else " At n=3 the test cannot reach 0.05; read direction, not p.")))
    if r.wilcoxon_p is not None and r.wilcoxon_p==r.wilcoxon_p:
        rows.append(dict(figure='2',comparison=f"{r.species} {r.dataset} ({r.region}): same contrast",
            n=f"{int(r.n_units)} donors", test='Wilcoxon signed-rank (two-sided)', statistic='', p=r.wilcoxon_p,
            note='Uses the size of each within-donor change as well as its sign.'))
k=S['F1_kruskal_across_species']
rows.append(dict(figure='1A',comparison='Oligodendrocyte share across five species',
    n='; '.join(f"{a}={b}" for a,b in k['groups'].items()), test='Kruskal-Wallis', statistic=f"H={k['H']:.3f}", p=k['p'],
    note='Unit level: units pooled across datasets within a species, and the 13 human units are 4 donors, so this test overstates n. See the MS 1a rows for one value per individual.'))
for r in S['F1_pairwise_mannwhitney']:
    rows.append(dict(figure='1A',comparison=f"Oligodendrocyte: {r['a']} vs {r['b']}", n=f"{r['n_a']} vs {r['n_b']}",
        test='Mann-Whitney U (two-sided), Benjamini-Hochberg across the 10 pairs',
        statistic=f"U={r['U']:.1f}", p=r['p'], note=f"BH-adjusted q = {r['p_BH']:.3g}. Unit level, asymptotic p; see the MS 1a rows for one value per individual."))
for _,r in F3.iterrows():
    rows.append(dict(figure='3',comparison=f"Amygdala {r.cell_class}: human vs rat", n=f"{int(r.n_human)} vs {int(r.n_rat)}",
        test='Mann-Whitney U (two-sided)', statistic=f"U={r.U:.1f}", p=r.mannwhitney_p,
        note=f"Medians {r.human_median:.4f} vs {r.rat_median:.4f}; U is the maximum possible for these n, i.e. complete separation."))
for r in S['F4_CGE_vs_MGE']:
    if 'complete_separation' in r:
        rows.append(dict(figure='4',comparison=f"{r['species']}: CGE-derived vs MGE-derived subclasses",
            n=f"{r['n_CGE_subclasses']} vs {r['n_MGE_subclasses']} subclasses",
            test='Mann-Whitney U (one-sided, exact), subclass level', statistic=f"U={r['U']:.1f}", p=r['exact_one_sided_p'],
            note=f"Complete separation: {r['complete_separation']}. Smallest p these n can return is {r['min_possible_p']:.4g}. Subclass level is used because one donor contributes several subclasses."))
rows.append(dict(figure='5',comparison='Cell-type ordering within species', n='varies', test='None — descriptive',
    statistic='', p=None, note='Medians only. No test is reported for this figure.'))
for k,v in NEW.items():
    if not k.startswith('F6_'): continue
    _,para,sp,ref=k.split('_')
    rows.append(dict(figure='6A' if para=='AP1S2' else '6B',
        comparison=f"{sp}: {para} per {ref}, OPC vs oligodendrocyte, paired within donor",
        n=f"{v['n_donors']} donors", test='Exact binomial sign test (two-sided)',
        statistic=f"{v['n_positive']}/{v['n_donors']} positive", p=v['sign_p'],
        note=f"Median log2 change {v['median_log2fc']:+.4f}." + (" At n=3 the smallest p is 0.25; read direction, not p." if v['n_donors']<=3 else "")))
for k,v in NEW.items():
    if not k.startswith('F6C_'): continue
    parts=k.split('_')
    rows.append(dict(figure='6C', comparison=f"{parts[-1]}: {parts[1]}/{parts[3]}, OPC vs oligodendrocyte",
        n=f"{v['n_donors']} donors", test='None — control panel, direction only',
        statistic=f"{v['n_positive']}/{v['n_donors']} positive", p=None,
        note=f"Median log2 change {v['median_log2fc']:+.4f}. The references do not hold still, so the reading in 6A rests on direction-consistency across references."))
a=NEW['F7A_macaque_oligodendrocyte']
rows.append(dict(figure='7A',comparison='Macaque oligodendrocyte share, M1 object against MTG object',
    n='54 donors vs 3 donors', test='None — replication of a median across objects',
    statistic=f"{a['M1_median']:.4f} vs {a['MTG_median']:.4f}", p=None,
    note=f"Difference {a['difference']:+.4f}. Different cohort, region and assay."))
rows.append(dict(figure='7B',comparison='AP-1 subunit counts per AP1B1, four objects', n='whole objects',
    test='None — quality control', statistic='', p=None,
    note='AP1G1 is 0 in macaque MTG and 2.1702 in macaque M1 for the same Ensembl identifier ENSMMUG00000010878.'))
rows.append(dict(figure='8',comparison='Chromosome 23 ap1s2 ohnolog share by zebrafish cell type',
    n='cell types with at least 20 summed ap1s2 counts', test='None — descriptive', statistic='', p=None,
    note='Retinal types occupy the top of the ordering; oligodendrocyte is 0.1287 and primary neuron 0.0139.'))
b=NEW['F9_background']
rows.append(dict(figure='9',comparison='AP1S1/AP1S2 against all autosomal paralog pairs, human vs mouse glia',
    n=f"{b['n_autosomal_pairs']} pairs", test='Percentile within the empirical distribution',
    statistic=f"|delta| = {b['AP1S2_abs_delta']:.4f}", p=None,
    note=f"{b['percentile']:.1f}th percentile; {b['ratio_to_median']:.2f}x the autosomal median of {b['autosomal_median']:.4f}; {b['n_pairs_at_or_above']} pairs move at least as much."))
for k,v in S4V2.items():
    if not k.endswith('_subclass_level_test'): continue
    sp=k.split('_')[0]
    rows.append(dict(figure='4v2',comparison=f'{sp}: CGE-derived against MGE-derived subclass medians',
        n=f"{v['n_CGE_subclasses']} vs {v['n_MGE_subclasses']} subclasses",
        test='Mann-Whitney U (one-sided, exact), subclass level',statistic=f"U={v['U']:.1f}",
        p=v['one_sided_p'],
        note=f"Complete separation {v['complete_separation']}. Smallest p this design can return is "
             f"{v['min_possible_p']:.3f}, and the observed p equals it, so the symbol reports separation "
             f"and not effect size. Boxes in the figure are donor-by-subclass values and carry no test."))
for k,v in S10.items():
    para,sp=k.rsplit('_',1); para=para.replace('_per_AP1B1','')
    rows.append(dict(figure='10A' if para=='AP1S1' else '10B',
        comparison=f'{sp}: {para} per AP1B1, CGE against MGE subclass medians',
        n=f"{v['n_CGE_subclasses']} vs {v['n_MGE_subclasses']} subclasses",
        test='Mann-Whitney U (two-sided, exact), subclass level',statistic=f"U={v['U']:.1f}",
        p=v['two_sided_p'],
        note=f"CGE-to-MGE ratio of medians {v['fold_CGE_over_MGE']:.2f}x. Smallest p possible "
             f"{v['min_possible_p']:.3f}, so nothing here can reach 0.05; read the ratio."))
for k,v in S11.items():
    meas,sp=k.rsplit('_',1)
    eff=(f"VIP minus Pvalb {v['effect']:+.4f}" if meas=='share'
         else f"VIP-to-Pvalb ratio {v['effect']:.2f}x")
    rows.append(dict(figure={'share':'11A','AP1S2_per_AP1B1':'11B','AP1S1_per_AP1B1':'11C'}[meas],
        comparison=f'{sp}: {meas}, VIP against Pvalb, paired within donor',
        n=f"{v['n_donors']} donors",test='Exact sign test (two-sided), paired within donor',
        statistic=f"{v['n_VIP_above']}/{v['n_donors']} VIP above",p=v['sign_p'],
        note=f"Medians {v['median_VIP']:.4f} against {v['median_Pvalb']:.4f}; {eff}. Smallest p this "
             f"donor count allows is {v['sign_p_floor']:.3f}."))
for k,v in S12.items():
    lin,sp=k.split('_')
    _hb=(lin=='brain' and sp=='human')   # the human brain rows are units, not donors
    _hs={r['paired_set']:r for r in DL['F1b_paired_sets']}['human_all']
    assert not _hb or (v['n_pairs']==_hs['n_units'] and _hs['n_individuals']==4)
    rows.append(dict(figure='12A' if lin=='adipose' else '12B',
        comparison=f"{sp}: {lin} precursor against mature cell, paired within {'unit' if _hb else 'donor'}",
        n=(f"{v['n_pairs']} units from {_hs['n_individuals']} donors" if _hb else f"{v['n_pairs']} donors"),
        test='Direction only, no test reported',
        statistic=(f"{v['n_down']}/{v['n_pairs']} units down" if _hb else f"{v['n_down']}/{v['n_pairs']} donors down"),p=None,
        note=f"Medians {v['median_start']:.4f} to {v['median_end']:.4f}, median change "
             f"{v['median_delta']:+.4f}. Adipose and brain come from different studies, so the "
             f"two lineages are compared on direction and not on magnitude."
             + (f" Per donor, {_hs['individuals_up']} of {_hs['n_individuals']} go up." if _hb else "")))
# ---- v1.1.11: individual-level tests behind manuscript Figures 1a, 1b, 2b and the Figure 3d null ----
k=DL['F1a_kruskal_individual_level']
rows.append(dict(figure='MS 1a',comparison='Oligodendrocyte share across five species, one value per individual',
    n='; '.join(f"{a}={b}" for a,b in k['groups'].items()),test='Kruskal-Wallis',statistic=f"H={k['H']:.3f}",p=k['p'],
    note='Individual = donor, animal or embryo pool; value = median of its units. Human: 13 units from 4 donors.'))
for r in DL['F1a_pairwise_individual_level']:
    rows.append(dict(figure='MS 1a',comparison=f"Oligodendrocyte: {r['a']} vs {r['b']}, one value per individual",
        n=f"{r['n_a']} vs {r['n_b']}",test='Mann-Whitney U (two-sided, exact), Benjamini-Hochberg across the 10 pairs',
        statistic=f"U={r['U']:.1f}",p=r['exact_p'],
        note=f"BH-adjusted q = {r['bh_q_10']:.3g}. Smallest p these n can return is {r['min_possible_p']:.4g}."))
for r in DL['F1b_paired_sets']:
    rows.append(dict(figure='MS 1b',comparison=f"{r['paired_set']}: OPC vs oligodendrocyte, paired within individual",
        n=f"{r['n_individuals']} individuals ({r['n_units']} units)",test='Wilcoxon signed-rank (two-sided, exact)',
        statistic=f"{r['individuals_up']}/{r['n_individuals']} individuals up",p=r['wilcoxon_exact_p'],
        note=f"Per-individual medians {r['individual_OPC_median']:.4f} to {r['individual_oligo_median']:.4f}, median change "
             f"{r['individual_median_difference']:+.4f}. Unit-level medians {r['unit_OPC_median']:.4f} to {r['unit_oligo_median']:.4f}. "
             f"Smallest p this n can return is {r['min_possible_p']:.4g}."))
for r in DL['F2b_by_class']:
    rows.append(dict(figure='MS 2b',comparison=f"{r['cell_class']}: human donors vs rodent animals",
        n=f"{r['human_donors']} vs {r['rodent_individuals']}",
        test='Mann-Whitney U (two-sided, exact), Benjamini-Hochberg across the 12 classes',
        statistic=f"AUC={r['AUC']:.3f}",p=r['exact_p'],
        note=f"BH-adjusted q = {r['bh_q_12']:.3g}. Human-donor median minus rodent median {r['gap']:+.4f}; "
             f"{r['human_units']} human units from {r['human_donors']} donor{'' if r['human_donors']==1 else 's'}. Smallest p these n can return is {r['min_possible_p']:.4g}."))
for _,r in dnull.iterrows():
    rows.append(dict(figure='MS 3d',comparison=f"MA0596.1 composition-matched null, {int(r['window_bp'])}-bp windows"
            + (' (reported)' if int(r['reported'])==1 else ' (releases up to v1.1.10)'),
        n=f"{int(r['n_draws'])} windows, seed {int(r['seed'])}",test='Empirical null: best score per window, either strand',
        statistic=f"median {r['median']:.2f}, 95th {r['p95']:.2f}, 99th {r['p99']:.2f} bits",
        p=float(r['frac_ge_human_AP1S2_Element_2']),
        note='The p column holds the fraction of null windows scoring at or above human AP1S2 Element 2 (14.89 bits).'))
st=pd.DataFrame(rows)[['figure','comparison','n','test','statistic','p','note']]
ws,r0=sheet('Statistics',st,'Statistical tests, one row per comparison',
            'p values were computed in Python with scipy.stats and are reported here. Columns I and J hold live MEDIAN formulas over the Fig1A sheet as a check.')
for i in range(r0+1,r0+1+len(st)): ws.cell(row=i,column=6).number_format='0.000000'
ws.cell(row=r0,column=9,value='Species').font=HDR
ws.cell(row=r0,column=10,value='Median oligodendrocyte share (live formula over Fig1A)').font=HDR
for i,(sp,(a,b)) in enumerate(sorted(SPAN.items()),1):
    ws.cell(row=r0+i,column=9,value=sp).font=BODY
    c=ws.cell(row=r0+i,column=10,value=f'=MEDIAN(Fig1A!B{a}:B{b})')
    c.number_format='0.0000'; c.font=BODY
ws.column_dimensions['I'].width=14; ws.column_dimensions['J'].width=46
ws.column_dimensions['B'].width=62; ws.column_dimensions['D'].width=46; ws.column_dimensions['G'].width=70

out='/home/claude/triage/report/figure_source_data_and_statistics.xlsx'
wb.save(out); print('saved',out)
