import sys, runpy, math, json, csv, hashlib
from pathlib import Path
sys.path.insert(0, r'@PYTHON_EXTRA_LIB@')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
g=runpy.run_path('@AD8_ROOT@/Submission_Rebuild_20261130/audit/build_result6_audit.py')
globals().update({k:g[k] for k in ['OUT','MOUSE','P21','P22','P23','P24','P25','FINAL','DATA','MOD','SEA','read','f','mouse','long','paired','hits','path_int_models']})
F=OUT/'figures'; F.mkdir(exist_ok=True)
SD=F/'SourceData_Result6';SD.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white'})
blue='#176B9C';orange='#B76A00';gray='#777777';ink='#242D35'
source_records=[]
def source(p,role):
    dest=SD/p.name
    if dest.exists() and dest.read_bytes()!=p.read_bytes():dest=SD/(p.parent.name+'_'+p.name)
    dest.write_bytes(p.read_bytes())
    source_records.append({'source':str(p),'copy':str(dest),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'role':role})
def export(fig,name):
    fig.savefig(F/(name+'.png'),dpi=300)
    fig.savefig(F/(name+'.pdf'))
    plt.close(fig)
def panel(fig,label,x,y):fig.text(x,y,label,fontweight='bold',fontsize=12,va='top')
def fmtq(x):
    x=f(x)
    return f'{x:.2g}' if x<.001 else f'{x:.3f}' if x<.1 else f'{x:.2f}'

# Figure 6A: all eight recorded MS1 redox candidates, no post hoc omission.
fig=plt.figure(figsize=(7,7.5),facecolor='white')
panel(fig,'A',.025,.975)
fig.text(.09,.967,'Mouse brain: 25 versus 3 months; 10 animals per group',fontsize=9)
ax=fig.add_axes([.315,.660,.42,.250])
for i,r in enumerate(mouse):
    y=7-i;lo=f(r['CI95_log2FC_low']);hi=f(r['CI95_log2FC_high']);est=f(r['log2FC_aged_vs_young'])
    shape=int(f(r['bio_shape_supported_n']));good=shape>=18;col=blue if good else orange
    ax.errorbar(est,y,xerr=[[est-lo],[hi-est]],fmt='o' if good else '^',color=col,ecolor=col,capsize=2,markersize=4.5,lw=1)
    ax.text(1.08,y,fmtq(r['welch_FDR_BH_54']),transform=blended_transform_factory(ax.transAxes,ax.transData),fontsize=9,ha='center',va='center')
    ax.text(1.42,y,f'{shape}/20',transform=blended_transform_factory(ax.transAxes,ax.transData),fontsize=9,ha='center',va='center')
ax.axvline(0,color=gray,lw=.7,ls='--');ax.set_xlim(-.45,2.95);ax.set_ylim(-.6,7.6)
ax.set_yticks(range(8),[f"{r['feature_id']}  {r['analyte']} {r['adducts']}" for r in mouse[::-1]],fontsize=8.5)
ax.set_xlabel('Aged / young log$_2$ fold change (95% CI)',fontsize=9)
ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
fig.text(.77,.928,'Welch q',ha='center',fontsize=9);fig.text(.912,.928,'Shape',ha='center',fontsize=9)
fig.text(.09,.595,'MS1 candidates; circles: ≥18/20 shape support; triangles: <18/20.',fontsize=8.5)

# Figure 6B: every available donor observation in three explicitly selected genes.
panel(fig,'B',.025,.562)
pseudo=read(P23/'02_pseudobulk/02_TARGET_COUNTS_LOGCPM.csv')
genes=['NAMPT','TXNRD1','GPX3']; times=['4h','24h','72h']; donor_ids=sorted(set(r['donor_id'] for r in pseudo if r['condition']=='Trauma'))
for j,gene in enumerate(genes):
    a=fig.add_axes([.095+j*.305,.325,.24,.18])
    for donor in donor_ids:
        rr={r['timepoint']:r for r in pseudo if r['condition']=='Trauma' and r['celltype']=='Monocytes' and r['gene_symbol']==gene and r['donor_id']==donor and int(r['n_cells'])>=20}
        vals=[f(rr[t]['log_expression']) if t in rr else np.nan for t in times]
        a.plot(range(3),vals,'o-',color=gray,alpha=.55,lw=.6,ms=2.8)
    a.set_xticks(range(3),['<4 h','24 h','72 h']);a.set_xlim(-.15,2.15)
    a.set_title(gene+'\nMonocytes',fontsize=9,pad=7)
    if j==0:a.set_ylabel('log$_2$(CPM + 1)',fontsize=10)
    hit=next(r for r in long if r['gene_symbol']==gene and r['celltype']=='Monocytes' and r['contrast']=='24h_minus_4h')
    a.text(.5,-.26,'24 h − <4 h: q$_t$ = '+fmtq(hit['q_paired_t_primary']),transform=a.transAxes,fontsize=8.5,ha='center')
fig.text(.095,.247,'10 / 10 / 8 donors; paired Wilcoxon q = 0.143 for these contrasts.',fontsize=8.5)

# Figure 6C distinguishes tested-null, skipped and unlinked contexts.
panel(fig,'C',.025,.225)
a=fig.add_axes([.085,.025,.875,.185]);a.axis('off')
rows=[
 ['GSE11375','178 samples','Age × injury','0/58 target genes¹'],
 ['GSE162806','10 donors','Age × paired change','0/708 gene tests'],
 ['DATA614','212 participants','Age × diagnosis','0/607 features'],
 ['SEA-AD','33 donor pairs','Age × pathology','0/2 estimable²'],
]
tbl=a.table(cellText=rows,colLabels=['Dataset','Independent units','Interaction tested','BH q < 0.05'],colWidths=[.23,.24,.29,.24],cellLoc='left',colLoc='left',bbox=[0,.1,1,.9])
tbl.auto_set_font_size(False);tbl.set_fontsize(8.2)
for (r,c),cell in tbl.get_celld().items():
    cell.set_edgecolor('#d4d9de');cell.set_linewidth(.4);cell.PAD=.05
    if r==0:cell.set_facecolor('#edf2f5');cell.get_text().set_fontweight('bold')
a.text(0,-.06,'¹ q from 21,813 genes; 1/59 target genes unmapped.  ² 3 planned; 1 skipped.',fontsize=8,transform=a.transAxes)
export(fig,'Figure6')

# Figure S6A: corrected pathways and the alternative correlation assumptions.
fig=plt.figure(figsize=(7,7.5),facecolor='white')
panel(fig,'A',.025,.975)
labels={
'GOBP_ATP_BIOSYNTHETIC_PROCESS':'ATP biosynthesis',
'GOBP_ATP_SYNTHESIS_COUPLED_ELECTRON_TRANSPORT':'ATP synthesis-coupled electron transport',
'GOBP_OXIDATIVE_PHOSPHORYLATION':'Oxidative phosphorylation (GO)',
'REACTOME_FORMATION_OF_THE_NON_CANONICAL_BAF_NCBAF_COMPLEX':'Non-canonical BAF complex formation',
'GOBP_ELECTRON_TRANSPORT_CHAIN':'Electron transport chain',
'GOBP_PROTON_MOTIVE_FORCE_DRIVEN_ATP_SYNTHESIS':'Proton-driven ATP synthesis',
'HALLMARK_OXIDATIVE_PHOSPHORYLATION':'Oxidative phosphorylation (Hallmark)',
'GOBP_ATP_METABOLIC_PROCESS':'ATP metabolism',
'GOBP_MITOCHONDRIAL_ELECTRON_TRANSPORT_CYTOCHROME_C_TO_OXYGEN':'Cytochrome c-to-oxygen electron transport',
'GOBP_NUCLEOSIDE_TRIPHOSPHATE_BIOSYNTHETIC_PROCESS':'Nucleoside triphosphate biosynthesis',
'GOBP_G0_TO_G1_TRANSITION':'G0-to-G1 transition',
'REACTOME_FORMATION_OF_THE_POLYBROMO_BAF_PBAF_COMPLEX':'Polybromo BAF complex formation',
'REACTOME_NEUTROPHIL_DEGRANULATION':'Neutrophil degranulation'}
ax=fig.add_axes([.47,.650,.48,.268])
models=[('corrected_primary','Fixed 0.01',blue,'o',.17),('fixed_005','Fixed 0.05',orange,'^',0),('estimated_cor','Estimated',ink,'s',-.17)]
for model,label,col,marker,off in models:
    rr={r['pathway_id']:r for r in read(P21/('03_pathways/'+model+'.csv'))}
    xs=[-math.log10(max(1e-300,f(rr[r['pathway_id']]['q']))) for r in hits]
    ax.scatter(xs,np.arange(13)[::-1]+off,c=col,marker=marker,s=15,label=label,zorder=3)
ax.axvline(-math.log10(.05),color=gray,lw=.8,ls='--');ax.set_xlim(-.06,3.65);ax.set_ylim(-.65,12.65)
ax.set_yticks(range(13),[labels[r['pathway_id'].split('::')[1]] for r in hits[::-1]],fontsize=8.1)
ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
ax.set_xlabel('−log$_{10}$(BH q)',fontsize=10)
ax.legend(loc='lower left',bbox_to_anchor=(-.78,1.04),ncol=3,frameon=False,fontsize=8.5,columnspacing=1.1,handletextpad=.35)
fig.text(.09,.578,'GSE11375 age associations: 158 trauma samples; all 13 corrected primary hits shown.',fontsize=8.5)

# Figure S6B: complete interaction-model hit-count sensitivity, including positive models.
panel(fig,'B',.025,.546)
ax=fig.add_axes([.12,.362,.83,.15])
short=['r=.01','r=.05','r=.10','Estimated','Rank','Mean\nprobe','Full\nrange','Age\n20–50','Male\noverlap']
vals=[int(r['n_q05']) for r in path_int_models]
ax.bar(range(len(vals)),vals,color=[blue if x else '#d4d9de' for x in vals],width=.6)
for i,v in enumerate(vals):ax.text(i,v+22,str(v),fontsize=8,ha='center')
ax.set_xticks(range(len(vals)),short,fontsize=8.2);ax.set_ylim(0,1170);ax.set_yticks([0,500,1000]);ax.set_ylabel('BH-positive sets',fontsize=9)
fig.text(.12,.305,'GSE11375 age × injury: 6,455 sets per model; primary common-age n = 178.',fontsize=8.5)

# Figure S6C: all nine dual-nominal age-modifier candidates with HC3 intervals.
panel(fig,'C',.025,.276)
candidates=[r for r in long if r['age_modifier_nominal_dual_method']=='TRUE']
pairkey=lambda r:(r['gene_symbol'],r['celltype'],r['contrast'])
pm={pairkey(r):r for r in paired}
cellshort={'B_cells':'B','T_cells':'T','Monocytes':'Mono','NK_cells':'NK'}
conshort={'24h_minus_4h':'24−<4 h','72h_minus_4h':'72−<4 h','72h_minus_24h':'72−24 h'}
ax=fig.add_axes([.37,.065,.58,.17])
for i,r in enumerate(candidates):
    rr=pm[pairkey(r)];est=f(rr['age_beta_per_10y']);lo=f(rr['age_beta_HC3_low']);hi=f(rr['age_beta_HC3_high'])
    ax.errorbar(est,8-i,xerr=[[est-lo],[hi-est]],fmt='o',color=orange,ms=3,capsize=2,lw=.8)
ax.axvline(0,color=gray,ls='--',lw=.7);ax.set_ylim(-.6,8.6)
ax.set_yticks(range(9),[f"{r['gene_symbol']} / {cellshort[r['celltype']]} / {conshort[r['contrast']]}" for r in candidates[::-1]],fontsize=8.5)
ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
ax.set_xlabel('Age slope per decade, Δlog$_2$(CPM + 1) (95% HC3 CI)',fontsize=8.5)
fig.text(.09,.252,'GSE162806: nominal candidates only; no permutation or HC3 BH support.',fontsize=8.5)
export(fig,'FigureS6')

for p,role in [
(MOUSE/'01_age_candidate_evidence/01_DIRECT_REDOX_MS1_CANDIDATE_EVIDENCE.csv','Figure 6A: all eight MS1 candidates'),
(MOUSE/'01_age_candidate_evidence/02_ALL_54_FROZEN_CANDIDATES.csv','Full candidate testing family'),
(P23/'02_pseudobulk/02_TARGET_COUNTS_LOGCPM.csv','Figure 6B: donor observations, monocytes MIN20'),
(FINAL/'03_human_trauma_age_evidence/03_GSE162806_LONGITUDINAL_AND_AGE_MODIFIER_LEDGER.csv','Figure 6B/C and S6C: tests and multiplicity'),
(P24/'02_paired_DE/01_PRIMARY_GENE_PAIRED_DE.csv','Figure S6C: HC3 confidence intervals'),
(P21/'03_pathways/corrected_primary.csv','Figure S6A: corrected GSE11375 primary age pathways'),
(P21/'03_pathways/fixed_005.csv','Figure S6A: correlation sensitivity'),
(P21/'03_pathways/estimated_cor.csv','Figure S6A: correlation sensitivity'),
(P22/'03_pathways/MODEL_HIT_COUNTS.csv','Figure S6B: all interaction model counts'),
(DATA/'01_primary_all607/01_AGE_BY_DIAGNOSIS_HC3_607FEATURES.csv','Figure 6C: actual DATA614 primary interactions'),
(SEA/'05_report/01_ALL_MODEL_GATE_AND_HC3_SUMMARY.csv','Figure 6C: actual SEA-AD primary interactions')]: source(p,role)
with (F/'Figure6_FigureS6_source_manifest.csv').open('w',newline='',encoding='utf-8-sig') as fh:
    w=csv.DictWriter(fh,fieldnames=['source','copy','sha256','role']);w.writeheader();w.writerows(source_records)
legends={
'Figure6_title':'Selective age-associated mouse-brain signals and limits of human age modification',
'Figure6_legend':'(A) Aged-versus-young log2 fold changes and 95% Welch confidence intervals for all eight NAD/NADP-redox-class MS1 candidates in mouse brain (10 animals aged 25 months versus 10 aged 3 months). Welch q values use the planned 54-candidate family, of which 40 features were testable. The right column reports the number of biological samples meeting the archived chromatographic shape criteria; circles indicate at least 18/20 and triangles fewer than 18/20. These are relative ion signals without authentic-standard or diagnostic MS/MS confirmation. (B) Individual donor trajectories for three selected monocyte genes in GSE162806. Each grey line connects observations from one donor; missing 72-h observations are left absent. Expression is log2(CPM + 1), with full-transcriptome library totals. Ten donors contributed <4-h and 24-h observations and eight contributed 72-h observations. The displayed q_t values are paired-t BH results for 24 h minus <4 h within the 708-test primary gene–cell-type–contrast family; paired Wilcoxon q was 0.142917 for all three displayed contrasts. These genes illustrate pathway-related and redox changes; the complete set of 20 paired-t-positive contrasts is in Supplementary Table S28. (C) Primary human age-modification analyses. GSE11375 target-gene q values derive from a 21,813-gene genome-wide interaction family; 58/59 panel genes were mapped. The GSE162806 row summarizes 708 age-modified gene trajectories. DATA614 used 607 HC3 two-degree-of-freedom age-by-diagnosis tests. SEA-AD had three planned targets, two estimable at MIN20 and one skipped for sparse pathology categories. Neither a nonsignificant test nor an unestimable model establishes absence of an age effect. Full sensitivity results are in Supplementary Tables S26–S29 and S34.',
'FigureS6_title':'Sensitivity of human age-related transcriptomic evidence to model specification',
'FigureS6_legend':'(A) All 13 GSE11375 age-associated pathways passing BH q < 0.05 under the corrected primary CAMERA model (fixed inter-gene correlation 0.01), with their q values under fixed correlation 0.05 and estimated correlation. The x axis is −log10(q); the dashed line marks q = 0.05. Models used 158 correctly identified trauma samples, adjusted for sex and enrollment group, with BH correction across 6,455 sets. Shortened pathway labels map to full identifiers in the source data and Supplementary Table S33. Earlier results based on exchanged trauma/control labels were superseded and are not plotted. (B) Numbers of BH-positive age-by-injury pathways in all nine archived sensitivity specifications, each testing 6,455 sets. The principal interaction sample comprised 152 trauma samples and 26 controls within age support 17–54 years. The fixed 0.01, 0.05 and 0.10 labels refer to CAMERA inter-gene correlation; Estimated uses an estimated correlation, Rank uses CAMERA-PR, Mean probe changes probe summarization, and the last three bars alter the sample subset. FDR-positive counts under some specifications coexist with no hits under others, limiting robust pathway inference. (C) All nine GSE162806 MIN20 candidates meeting nominal P < 0.05 by both permutation-based Spearman and HC3 age-slope tests. Points and lines show the HC3 coefficient per decade and its 95% confidence interval for within-donor expression change. B, T, Mono and NK indicate B cells, T cells, monocytes and NK cells. Contrasts involving 72 h used eight donor pairs; 24 h minus <4 h used 10. None passed either corresponding 708-test BH family; these nominal candidates are shown as exploratory rather than validated age modifiers.',
'Figure6_alt':'Mouse NADP+-compatible FT13109 increases with age while the main NAD+-compatible signal is unchanged. Donor monocyte transcripts change over time, but human age-modification tests yield no primary FDR-positive NAD-related result.',
'FigureS6_alt':'Corrected human age-pathway significance depends on assumed inter-gene correlation; age-by-injury pathway hit counts range from zero to 1010 across specifications. Nine nominal donor age-modifier estimates have no family-wise FDR support.'}
(F/'Figure6_FigureS6_legends.json').write_text(json.dumps(legends,indent=2,ensure_ascii=False),encoding='utf-8')
from PIL import Image
report={name:{'pixels':list(Image.open(F/(name+'.png')).size),'dpi':Image.open(F/(name+'.png')).info.get('dpi'),'inches':[7,7.5]} for name in ['Figure6','FigureS6']}
report['matplotlib_version']=matplotlib.__version__;report['new_statistical_fits']=False
(F/'Figure6_FigureS6_export_QA.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
