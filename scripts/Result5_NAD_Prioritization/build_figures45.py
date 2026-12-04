from pathlib import Path
import csv,json,sys,collections,hashlib,math,textwrap
sys.path.insert(0,r'@PYTHON_EXTRA_LIB@')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import spearmanr

ROOT=Path('@AD8_ROOT@'); AUD=ROOT/'Submission_Rebuild_20261130/audit'; OUT=AUD/'figures';OUT.mkdir(exist_ok=True)
R4=ROOT/'Result4_CellType_BrainRegion_Contextualization'
ROB=R4/'Stage4_2_4_5_1_Leverage_Robust_Inference_Pathology_Decomposition_v1_0'
ORD=R4/'Stage4_2_4_3_MethodAware_HIP_LEC_NAD_Neuropathology_Interaction_v1_0_1'
S5=ROOT/'Stage5_3_3_Final_Review_and_Figure5_Package_v1_0/Stage5_3_3_Final_Review_and_Figure5_v1_0'
PAIRDIR=ROOT/'Stage5_4_CellType_CrossDisease_Convergence_v1_0/07_local_R_reproduction'
sources={};qa={}
def read(p):
    sources[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def n(v):
    try:return float(v)
    except:return float('nan')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':9,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white','figure.facecolor':'white','axes.linewidth':.6,'lines.linewidth':1.2})
BLUE='#0072B2';ORANGE='#D55E00';GREEN='#009E73';GREY='#707070';PURPLE='#8054A8'
def panel(ax,label,title):ax.set_title(f'{label}  '+textwrap.fill(title,width=28 if len(ax.figure.axes)>1 else 75),loc='left',weight='bold',pad=9,fontsize=8.5)
def finish(fig,name):
    fig.canvas.draw();renderer=fig.canvas.get_renderer();fw,fh=fig.canvas.get_width_height();outside=[]
    for obj in fig.findobj(matplotlib.text.Text):
        if not obj.get_visible() or not obj.get_text():continue
        b=obj.get_window_extent(renderer)
        if b.x0 < -1 or b.y0 < -1 or b.x1 > fw+1 or b.y1 > fh+1:outside.append(obj.get_text())
    qa[name]={'text_outside_canvas':outside,'figure_inches':list(fig.get_size_inches()),'source_data_plotted':True}
    fig.savefig(OUT/(name+'.png'),dpi=300,facecolor='white')
    fig.savefig(OUT/(name+'.pdf'),facecolor='white')
    plt.close(fig)
def zero(ax):ax.axhline(0,color='#a8a8a8',linestyle='--',linewidth=.7,zorder=0)
def subset(rows,**kwargs):return [r for r in rows if all(r.get(k)==v for k,v in kwargs.items())]
means=read(ROB/'10_GENE_ADJUSTED_PATHOLOGY_CATEGORY_MEANS.csv')
mods=read(ROB/'12_MODULE_ADJUSTED_PATHOLOGY_CATEGORY_MEANS.csv')
g=read(ROB/'02_GENE_ROBUST_OMNIBUS_HC0_HC5.csv')
m=read(ROB/'03_MODULE_ROBUST_OMNIBUS_HC0_HC5.csv')
flow=read(ORD/'02_METHOD_MATCHED_HIP_LEC_COHORT_FLOW.csv')
loo=read(ROB/'14_TARGETED_LEAVE_ONE_FLAGGED_DONOR_OUT.csv')
immune='Immune subclass (Micro-PVM-containing taxonomy)'
def meanpanel(ax,data,feature,celltype,path='CERAD',both=True):
    for th,col,mark,offset in [('MIN20',BLUE,'o',-.07),('MIN50',ORANGE,'s',.07)][:2 if both else 1]:
        rr=sorted(subset(data,feature=feature,analysis_celltype=celltype,pathology=path,vcov_type='HC3',threshold=th),key=lambda r:n(r['pathology_level']))
        yy=np.array([n(r['adjusted_mean']) for r in rr]); lo=np.array([n(r['CI95_low']) for r in rr]); hi=np.array([n(r['CI95_high']) for r in rr])
        ax.errorbar(np.arange(len(rr))+offset,yy,yerr=[yy-lo,hi-yy],fmt=mark,color=col,ms=4,capsize=2,lw=1,label=th,zorder=3)
    zero(ax);ax.set_xticks(range(len(rr)),[r['pathology_level_label'].replace('Moderate','Moder.').replace('Frequent','Freq.').replace('Braak ','') for r in rr]);ax.set_ylabel('Adjusted LEC − HIP expression')
    ax.set_xlim(-.5,len(rr)-.5)

fig,axs=plt.subplots(2,2,figsize=(7,6.5));fig.subplots_adjust(left=.20,right=.97,bottom=.14,top=.91,wspace=.85,hspace=.65)
ax=axs[0,0]; order=['Astrocyte',immune,'Oligodendrocyte','OPC','Neuronal: Glutamatergic','Neuronal: GABAergic']; short=['Astrocyte','Immune (Micro-PVM)','Oligodendrocyte','OPC','Glutamatergic','GABAergic']
for th,col,mark,off in [('MIN20',BLUE,'o',-.1),('MIN50',ORANGE,'s',.1)]:
    xx=[int(subset(flow,threshold=th,analysis_celltype=ct)[0]['n_complete_HIP_LEC_pairs']) for ct in order]
    ax.scatter(xx,np.arange(6)+off,color=col,marker=mark,s=24,label=th)
ax.set_yticks(range(6),short);ax.invert_yaxis();ax.set_xlim(0,36);ax.set_xticks([0,10,20,30]);ax.set_xlabel('Donors with paired HIP and LEC');ax.legend(frameon=False,fontsize=7,loc='lower left');panel(ax,'A','Method-matched donor coverage')
ax=axs[0,1];meanpanel(ax,means,'TXNRD1','Astrocyte');panel(ax,'B','Astrocytic TXNRD1 / CERAD');ax.text(.03,.94,'Global q = 0.00232 at both thresholds',transform=ax.transAxes,va='top',size=6.6);ax.set_ylim(-.5,1.0);ax.legend(frameon=False,fontsize=7,loc='lower right')
ax=axs[1,0];meanpanel(ax,means,'HAAO',immune);panel(ax,'C','Immune HAAO / CERAD');ax.text(.03,.96,'MIN20 q = 0.0106; MIN50 q = 0.243',transform=ax.transAxes,va='top',size=6.6);ax.set_ylim(-1.15,.85);ax.legend(frameon=False,fontsize=7,loc='lower right')
ax=axs[1,1];hits=[r for r in g if r['vcov_type']=='HC3' and n(r['FDR_global_planned_family'])<.05]
labs=[]
for i,r in enumerate(hits):
    q=n(r['FDR_global_planned_family']);qq=n(r['FDR_global_min_category_n_ge3']);th=r['threshold'];co=BLUE if th=='MIN20' else ORANGE
    ax.scatter(-math.log10(q),i,s=26,facecolor=co if math.isfinite(qq) else 'white',edgecolor=co,marker='o' if th=='MIN20' else 's')
    ct='Ast' if r['analysis_celltype']=='Astrocyte' else 'Imm' if r['analysis_celltype']==immune else 'Glut'
    labs.append(f"{r['feature']} / {ct} / {th[-2:]}")
ax.set_yticks(range(len(labs)),labs,size=6.7);ax.invert_yaxis();ax.axvline(-math.log10(.05),ls='--',color=GREY,lw=.8);ax.set_xlim(0,3);ax.set_xlabel('−log₁₀(global HC3 q)');panel(ax,'D','Gene-level categorical associations')
finish(fig,'Figure4')

fig,axs=plt.subplots(2,2,figsize=(7,6.5));fig.subplots_adjust(left=.11,right=.97,bottom=.11,top=.91,wspace=.52,hspace=.65)
ax=axs[0,0]
for dat,cl,col,marker in [(g,'Genes',BLUE,'o'),(m,'Modules',ORANGE,'s')]:
    for th,ls in [('MIN20','-'),('MIN50','--')]:
        vals=[sum(r['threshold']==th and r['vcov_type']==hc and n(r['FDR_global_planned_family'])<.05 for r in dat) for hc in ['HC0','HC1','HC2','HC3','HC4','HC5']]
        ax.plot(range(6),vals,color=col,marker=marker,ls=ls,ms=3,label=f'{cl}, {th}')
ax.set_xticks(range(6),['HC0','HC1','HC2','HC3','HC4','HC5']);ax.set_ylabel('Global q < 0.05 models');ax.set_ylim(0,290);ax.legend(frameon=False,fontsize=6.5);panel(ax,'A','Covariance-estimator sensitivity')
ax=axs[0,1]
for feature,ct,col,marker in [('TXNRD1','Astrocyte',BLUE,'o'),('HAAO',immune,ORANGE,'s')]:
    rr=[r for r in loo if r['model_key']==f'GENE|MIN20|{ct}|{feature}|CERAD'];pv=sorted(n(r['HC3_P_after']) for r in rr)
    ax.plot(range(1,len(pv)+1),pv,marker=marker,color=col,label=feature,ms=3)
ax.axhline(.05,ls='--',color=GREY,lw=.8);ax.set_yscale('log');ax.set_xlabel('Flagged-donor deletion (sorted by P)');ax.set_ylabel('Refitted HC3 omnibus P');ax.legend(frameon=False,fontsize=7);panel(ax,'B','Targeted influence checks')
ax=axs[1,0];meanpanel(ax,means,'NMNAT3','Neuronal: Glutamatergic','Braak',False);panel(ax,'C','Glutamatergic NMNAT3');ax.set_xlabel('Braak stage; category n = 2, 3, 4, 8, 9, 7');ax.text(.03,.95,'MIN20 global q = 0.0106\nSmallest category n = 2',transform=ax.transAxes,va='top',size=7);ax.set_ylim(-1.05,.8)
ax=axs[1,1];meanpanel(ax,mods,'M5_NAD_CONSUMPTION','Astrocyte');panel(ax,'D','Astrocytic NAD-consumption module');ax.set_ylabel('Adjusted LEC − HIP module score');ax.text(.03,.95,'Global q = 0.0329 / 0.0349\nCategory-size-adjusted q = 0.0789',transform=ax.transAxes,va='top',size=6.7);ax.legend(frameon=False,fontsize=7,loc='lower right');ax.margins(y=.30)
finish(fig,'FigureS4')

evid=read(S5/'01_tables/Figure5A_Direction_Compartment_Evidence_Matrix_v1_0.csv')
scores=read(AUD/'Module_Scores_Exploratory.csv')
pair=read(PAIRDIR/'01_CrossCellType_DonorLevel_Associations_R.csv')
xy=read(PAIRDIR/'02_HAAO_TXNRD1_PairedDonor_Data_R.csv')
fig=plt.figure(figsize=(7,6.6));gs=fig.add_gridspec(2,2,left=.20,right=.97,bottom=.12,top=.94,wspace=.48,hspace=.65,height_ratios=[1.20,1])
ax=fig.add_subplot(gs[0,:]);rows=list(dict.fromkeys(r['analyte_or_module'] for r in evid));cols=list(dict.fromkeys(r['source_compartment'] for r in evid));classes=list(dict.fromkeys(r['evidence_class'] for r in evid));print('EVID',rows,cols,classes)
colors={'none':'#f2f2f2','quant':'#0072B2','published':'#56B4E9','list':'#E69F00','candidate':'#8054A8','transcript':'#009E73'}
codes={'none':'—','quant':'I','published':'P','list':'L','candidate':'C','transcript':'T'}
for i,row in enumerate(rows):
    for j,col in enumerate(cols):
        r=next(z for z in evid if z['analyte_or_module']==row and z['source_compartment']==col);cl=r['evidence_class']
        ax.add_patch(plt.Rectangle((j-.48,i-.47),.96,.94,facecolor=colors.get(cl,'#dddddd'),edgecolor='white'))
        ax.text(j,i,codes.get(cl,cl[0]),ha='center',va='center',color='white' if cl in ['quant','candidate','transcript'] else '#222222',fontsize=8)
ax.set_xlim(-.5,len(cols)-.5);ax.set_ylim(len(rows)-.5,-.5);ax.set_yticks(range(len(rows)),['NAD⁺ pool','Tryptophan','Kynurenine / ratio','3-Hydroxykynurenine','Kynurenic acid','NAM salvage / turnover','HAAO / 3-HAA','NAD-consumption proteins','Redox / TXNRD1']);ax.set_xticks(range(7),['COMBAT\nplasma','PAMPer\nplasma','AD blood','AD brain\nsubtypes','AD CSF','TgF344\nbrain','SEA-AD']);ax.tick_params(length=0);ax.spines[['left','bottom']].set_visible(False);panel(ax,'A','Evidence modalities across sources and compartments');ax.text(.5,-.28,'I: project inference   P: published quantitative   L: list / nominal\nC: unconfirmed MS1 candidate   T: transcript–pathology association   —: no comparable evidence',transform=ax.transAxes,ha='center',size=6.4)
ax=fig.add_subplot(gs[1,0]);ss=sorted(scores,key=lambda r:n(r['base_rank']));names=['Trp–kynurenine','NAM salvage','Direct NAD pool','Redox context','NAD consumption']
for scenario,col,mark,off in [('strict_score',BLUE,'o',-.15),('base_score',GREY,'s',0),('permissive_score',ORANGE,'^',.15)]:
    ax.scatter([n(r[scenario]) for r in ss],np.arange(5)+off,s=21,c=col,marker=mark,label=scenario.split('_')[0].capitalize())
ax.set_yticks(range(5),names);ax.invert_yaxis();ax.set_xlim(0,13);ax.set_xlabel('Evidence-weighted score');panel(ax,'B','Five evidence branches');ax.legend(frameon=False,fontsize=6.4,loc='lower right');ax.text(.0,-.30,'Exploratory scores; no statistical-test interpretation.',transform=ax.transAxes,size=6.2)
ax=fig.add_subplot(gs[1,1]);d=subset(xy,threshold='MIN20');xx=np.array([n(r['x']) for r in d]);yy=np.array([n(r['y']) for r in d]);rho,p=spearmanr(xx,yy);ax.scatter(xx,yy,s=18,color=BLUE,alpha=.8,edgecolor='white',linewidth=.4);ax.axhline(0,color='#cccccc',lw=.6);ax.axvline(0,color='#cccccc',lw=.6);ax.set_xlabel('Immune HAAO (LEC − HIP)');ax.set_ylabel('Astrocyte TXNRD1 (LEC − HIP)');ax.set_ylim(-1.3,1.65);panel(ax,'C','Cross-cell-type association');ax.text(.03,.98,f'n = 33; ρ = {rho:.3f}; P = {p:.3f}\nBootstrap 95% CI −0.459 to 0.274\nSix-pair BH q = 0.695',transform=ax.transAxes,va='top',fontsize=6.3)
finish(fig,'Figure5')

nodes=read(AUD/'Network_Node_Registry.csv');edges=read(AUD/'Network_Edge_Registry.csv');coverage=read(PAIRDIR/'05_Result4_59Gene_Trauma_Proteomics_Strict_Coverage_R.csv')
fig,axs=plt.subplots(2,2,figsize=(7,6.8));fig.subplots_adjust(left=.25,right=.97,bottom=.14,top=.91,wspace=.80,hspace=.55)
ax=axs[0,0];cnt=collections.Counter(r['node_type'] for r in nodes);labs=list(cnt);vals=list(cnt.values());ax.barh(labs,vals,color=BLUE);ax.set_xlim(0,72);ax.invert_yaxis();ax.set_xlabel('Nodes');panel(ax,'A','194 typed graph nodes');[ax.text(v+1,i,str(v),va='center',size=7) for i,v in enumerate(vals)]
ax=axs[0,1];cnt=collections.Counter(r['evidence_layer'] for r in edges);mapping={'canonical_topology':'Canonical topology','crosswalk_mapping':'Pathway crosswalk','evidence_provenance':'Provenance','Result3_evidence_harmonization':'R3 evidence mapping','Result4_inferential_association':'R4 association / support','Result4_panel_definition':'R4 panel definition'}; labs=[mapping.get(k,k) for k in cnt]; vals=list(cnt.values());ax.barh(labs,vals,color=GREEN);ax.set_xlim(0,165);ax.set_xticks([0,50,100,150]);ax.invert_yaxis();ax.set_xlabel('Edges');panel(ax,'B','312 typed graph edges');[ax.text(v+2,i,str(v),va='center',size=7) for i,v in enumerate(vals)]
ax=axs[1,0]
for th,col,mark,off in [('MIN20',BLUE,'o',-.12),('MIN50',ORANGE,'s',.12)]:
    rr=subset(pair,threshold=th); est=np.array([n(r['raw_spearman_rho']) for r in rr]);lo=np.array([n(r['bootstrap_ci_lower']) for r in rr]);hi=np.array([n(r['bootstrap_ci_upper']) for r in rr]);ax.errorbar(est,np.arange(6)+off,xerr=[est-lo,hi-est],fmt=mark,color=col,ms=3,capsize=2,lw=.8,label=th)
ax.axvline(0,color=GREY,ls='--',lw=.7);ax.set_yticks(range(6),[r['gene_A']+' → '+r['gene_B'] for r in subset(pair,threshold='MIN20')]);ax.invert_yaxis();ax.set_xlim(-.65,.65);ax.set_xticks([-.5,0,.5]);ax.set_xlabel('Spearman ρ (bootstrap 95% CI)');panel(ax,'C','Immune → astrocyte pairs');ax.text(0,-.27,'Blue circles: MIN20; orange squares: MIN50.\nNo pair passes BH q < 0.05.',transform=ax.transAxes,size=6.1)
ax=axs[1,1];mods_order=list(dict.fromkeys(r['module'] for r in coverage));labels=['Trp–kynurenine','NAM salvage','Mito. transport','NADP synthesis','NAD consumption','Redox context'];totals=[sum(r['module']==md for r in coverage) for md in mods_order];mapped=[sum(r['module']==md and (r['COMBAT_measured']=='TRUE' or r['PAMPer_measured']=='TRUE') for r in coverage) for md in mods_order];ax.barh(range(6),totals,color='#dddddd',label='Panel genes');ax.barh(range(6),mapped,color=ORANGE,label='Protein match');ax.set_yticks(range(6),labels);ax.invert_yaxis();ax.set_xlim(0,29);ax.set_xlabel('Genes');panel(ax,'D','Exact trauma-protein coverage');[ax.text(t+.5,i,f'{a}/{t}',va='center',size=6.5) for i,(a,t) in enumerate(zip(mapped,totals))];ax.legend(frameon=False,fontsize=6.5)
finish(fig,'FigureS5')

manifest={'figures':{name:{'png':str(OUT/(name+'.png')),'pdf':str(OUT/(name+'.pdf')),'width_in':7,'height_in':6.8 if name=='FigureS5' else 6.6 if name=='Figure5' else 6.5,'dpi':300,'font':'DejaVu Sans'} for name in ['Figure4','FigureS4','Figure5','FigureS5']},'source_sha256':sources,'transformations':['CSV selection by model, threshold and HC3 covariance','Point positions are stored adjusted means, 95% confidence intervals, q values, donor-level differences, or registry counts','No model estimates were changed; category displays are unconnected points','Spearman correlation in Figure5C independently recalculated from paired-donor values','Graph shown as typed composition counts, not a causal diagram'],'raw_H5AD_reprocessed':False}
(OUT/'figure45_source_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
(OUT/'figure45_quality_check.json').write_text(json.dumps(qa,indent=2),encoding='utf-8')
print('WROTE FIGURES',OUT,'rho',rho,'p',p)
