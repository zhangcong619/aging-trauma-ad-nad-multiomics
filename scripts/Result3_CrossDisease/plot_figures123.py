from pathlib import Path
import sys,json,textwrap
sys.path.insert(0,r'@PYTHON_EXTRA_LIB@')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

A=Path(__file__).parent; O=A/'figures';O.mkdir(exist_ok=True)
P='Stage3_5_Final_CrossDisease_Evidence_Synthesis_SourceWorkbook__'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white'})
blue='#0072B2';orange='#D55E00';green='#007D65';grey='#666666'
sources={}
def data(n):
 p=A/(P+n+'.json');sources[n]=str(p);r=json.loads(p.read_text(encoding='utf-8'));return pd.DataFrame(r[1:],columns=r[0])
def label(ax,l,title): ax.set_title(l+'   '+title,loc='left',fontweight='bold',pad=10)
def save(fig,n):
 fig.savefig(O/(n+'.png'),dpi=300);fig.savefig(O/(n+'.pdf'));plt.close(fig)
def wrap(s,w=22):return '\n'.join(textwrap.wrap(s,w))

path=data('Trauma_Global_Pathway_Rank');com=data('COMBAT_NAD_Contrasts');pam=data('PAMPer_NAD_Targets')
fig,axs=plt.subplots(2,2,figsize=(7.4,7.6),layout='constrained')
ax=axs[0,0];y=np.arange(len(path))
ax.scatter(-np.log10(path.min_q_rank_enrichment.astype(float)),y,c=blue,s=25,label='Rank enrichment')
ax.scatter(-np.log10(path.min_q_ORA.astype(float)),y,c=orange,s=24,marker='s',label='Over-representation')
ax.axvline(-np.log10(.05),color=grey,ls='--',lw=.8);ax.set_yticks(y,[wrap(x,19) for x in path.pathway_name]);ax.invert_yaxis();ax.set_xlabel('−log10(minimum BH q)\nacross source tests');label(ax,'A','Global pathway screen');ax.legend(fontsize=7,loc='lower right',frameon=False)
times=['ED','Hour2','Hour4','Hour6','Hour12','Hour24','Hour48','Hour72','Hour120','Hour168']
for ax,features,l in [(axs[0,1],['L_Tryptophan','Nicotinamide'],'B'),(axs[1,0],['Kynurenine','N__Formylkynurenine'],'C')]:
 for k,f in enumerate(features):
  sub=com[com.internal_feature_id==f].copy()
  if sub.empty: sub=com[com.internal_feature_id.str.lower().str.replace('-','_')==f.lower()].copy()
  sub=sub.set_index('comparison_timepoint').reindex(times);c=[blue,orange][k];x=np.arange(10)+(k-.5)*.13
  est=sub.estimate.astype(float);lo=sub['lower.CL'].astype(float);hi=sub['upper.CL'].astype(float)
  ax.errorbar(x,est,yerr=[est-lo,hi-est],fmt='none',ecolor=c,elinewidth=.8,capsize=1.5)
  sig=sub.q_BH_global.astype(float)<.05
  ax.scatter(x,est,c=[c if s else 'white' for s in sig],edgecolors=c,s=23,marker=['o','s'][k],label=f.replace('_',' '),zorder=3)
 ax.axhline(0,color=grey,lw=.8);ax.set_xticks(range(10),['ED','2','4','6','12','24','48','72','120','168'],rotation=45);ax.set_xlabel('Hours after injury (ED separately labelled)');ax.set_ylabel('Log2 abundance difference versus Field');label(ax,l,'COMBAT longitudinal contrasts');ax.legend(fontsize=7,frameon=False)
ax=axs[1,1];genes=['NAMPT','HAAO','KYNU','BST1','SIRT2','CD38']
for k,t in enumerate(['24h','72h']):
 s=pam[pam.comparison_timepoint==t].set_index('target_gene').reindex(genes);y=np.arange(6)+(k-.5)*.25;c=[blue,orange][k];b=s.estimate.astype(float)
 ax.errorbar(b,y,xerr=[b-s['lower.CL'].astype(float),s['upper.CL'].astype(float)-b],fmt='none',ecolor=c,capsize=2,lw=1)
 ax.scatter(b,y,c=[c if q<.05 else 'white' for q in s.q_BH_global.astype(float)],edgecolors=c,s=25,marker=['o','s'][k],label=t)
ax.axvline(0,color=grey,lw=.8);ax.set_yticks(range(6),genes);ax.invert_yaxis();ax.set_xlabel('Difference on normalized assay scale');label(ax,'D','PAMPer proteins versus ED');ax.legend(frameon=False,fontsize=8)
save(fig,'Figure1')

fig,axs=plt.subplots(1,2,figsize=(7.4,4.0),layout='constrained')
ax=axs[0];names=['COMBAT\nall map rows','PAMPer SOMA\nmodel rows','PAMPer metabolomics\nall map rows'];total=[856,331,503]
ax.barh(range(3),total,color=[blue,green,grey]);ax.set_yticks(range(3),names);ax.invert_yaxis();ax.set_xlim(0,1000)
for i,v in enumerate(total):ax.text(v+10,i,str(v),va='center')
ax.set_xlabel('Assay observations, not independent people');label(ax,'A','Assay accounting')
ax=axs[1]; vals=[196,144,144,2,17];ns=['0 h','24 h','72 h','Unresolved\ntrauma time','Healthy\ncontrols'];ax.bar(range(5),vals,color=[blue,blue,blue,grey,green]);ax.set_xticks(range(5),ns,rotation=35,ha='right');ax.set_ylim(0,225)
for i,v in enumerate(vals):ax.text(i,v+5,str(v),ha='center')
ax.set_ylabel('PAMPer metabolomic observations');label(ax,'B','503 observations by category');save(fig,'FigureS1')

pos=data('AD_Periph_Pos_Features');neg=data('AD_Periph_Neg_Features');brain=data('AD_Brain_Features_FDR');clp=data('AD_Periph_Pos_Class_ADHC');cln=data('AD_Periph_Neg_Class_ADHC')
fig=plt.figure(figsize=(7.4,7.4),layout='constrained');gs=fig.add_gridspec(3,2,width_ratios=[1.3,1]);ax=fig.add_subplot(gs[:,0]);df=pd.concat([pos.assign(mode='Positive'),neg.assign(mode='Negative')],ignore_index=True)
for i,r in df.iterrows():
 c=blue if r['mode']=='Positive' else orange;b=r.log2_difference;ax.errorbar(b,i,xerr=[[b-r.ci95_low],[r.ci95_high-b]],fmt='o' if c==blue else 's',color=c,capsize=2,ms=4,lw=.9)
ax.axvline(0,color=grey,lw=.8);ax.set_yticks(range(len(df)),[x.replace('Tetradecanoyl-L-carnitine, C14','Acylcarnitine C14') for x in df.feature]);ax.invert_yaxis();ax.set_xlabel('Log2 difference, AD versus control');label(ax,'A','Peripheral lipid features')
ax=fig.add_subplot(gs[0,1]);r=brain.iloc[0];ax.errorbar(r.log2_difference,0,xerr=[[r.log2_difference-r.ci95_low],[r.ci95_high-r.log2_difference]],fmt='o',color=blue,capsize=4);ax.axvline(0,color=grey,lw=.8);ax.set_yticks([0],['LPE(22:6)']);ax.set_ylim(-.7,.7);ax.set_xlim(-.65,.1);ax.set_xlabel('Log2 difference\nsymptomatic AD − control');ax.text(.03,.08,'147 versus 92 donors\nGlobal q = 0.0143',transform=ax.transAxes,fontsize=8);label(ax,'B','Brain lipidomics')
ax=fig.add_subplot(gs[1,1]);inter=pd.read_csv(A/'verified_DATA614_interaction_summary.csv');q=inter['min_FDR_within_marker'].tolist();names=['MMSE','CSF amyloid','Total tau','p-tau'];ax.scatter(q,range(4),c=blue,s=26,label='Within marker');ax.axvline(.05,color=grey,ls='--',lw=.8);ax.set_xscale('log');ax.set_xlim(.015,1.2);ax.set_yticks(range(4),names);ax.invert_yaxis();ax.set_xlabel('Minimum within-marker\ninteraction BH q');label(ax,'C','DATA614 interactions');ax.text(.38,.55,'CSF amyloid\nglobal q = 0.1009',transform=ax.transAxes,fontsize=8)
ax=fig.add_subplot(gs[2,1]);ax.barh(range(3),[0,166,11],color=[grey,blue,green]);ax.set_yticks(range(3),['7-month AD–WT','22-month AD–WT','Genotype × age']);ax.invert_yaxis();ax.set_xlim(0,210)
for i,v in enumerate([0,166,11]):ax.text(v+4,i,str(v),va='center')
ax.set_xlabel('Features supported by\nboth normalizations');label(ax,'D','TgF344-AD hippocampus');save(fig,'Figure2')

fig,axs=plt.subplots(2,1,figsize=(7.4,7.3),layout='constrained');ax=axs[0];cl=pd.concat([clp.assign(mode='Positive'),cln.assign(mode='Negative')],ignore_index=True)
for i,r in cl.iterrows():
 b=r.log2_difference;c=blue if r['mode']=='Positive' else orange;ax.errorbar(b,i,xerr=[[b-r.ci95_low],[r.ci95_high-b]],fmt='o' if c==blue else 's',color=c,capsize=2)
ax.set_yticks(range(len(cl)),[f"{r.feature} ({r['mode'].lower()})" for _,r in cl.iterrows()]);ax.invert_yaxis();ax.axvline(0,color=grey,lw=.8);ax.set_xlabel('AD minus control difference in standardized class score');label(ax,'A','Peripheral lipid class contrasts')
ax=axs[1];cand=data('TgF_HILIC_Sensitivity')
for k,(c,col) in enumerate([(blue,'logFC_PQN'),(orange,'logFC_Median')]):ax.scatter(cand[col].astype(float),np.arange(len(cand))+(k-.5)*.15,c=c,marker=['o','s'][k],s=20,label=['PQN','Median scaling'][k])
ax.axvline(0,color=grey,lw=.8);ax.set_yticks(range(len(cand)),[f'{r.feature_id}  {r.compound}' for _,r in cand.iterrows()]);ax.invert_yaxis();ax.set_xlabel('Log2 signal difference, 22-month AD versus WT');label(ax,'B','Mass-compatible HILIC candidates');ax.legend(frameon=False,fontsize=8,loc='lower right');save(fig,'FigureS2')

scores=data('Module_Scores_Updated');loso=data('Leave_One_Source_Out');units=data('Evidence_Units_Updated');short={'M0_NAD_pool':'Direct NAD pool','M1_Salvage_NAM':'NAM salvage / turnover','M2_Trp_Kyn':'Tryptophan–kynurenine','M3_NAD_consumption':'NAD consumption','M4_Redox_context':'Redox / mitochondrial context'}
fig,axs=plt.subplots(2,1,figsize=(7.4,6.7),layout='constrained');ax=axs[0];scores=scores.sort_values('rank_base')
for k,scenario in enumerate(['strict','base','permissive']):ax.scatter(scores['score_'+scenario],np.arange(5)+(k-1)*.16,c=[grey,blue,orange][k],marker=['s','o','^'][k],s=35,label=scenario.capitalize())
ax.set_yticks(range(5),[short[x] for x in scores.module]);ax.invert_yaxis();ax.set_xlim(0,13);ax.set_xlabel('Descriptive evidence score');ax.legend(frameon=False,ncol=3,fontsize=8);label(ax,'A','Five evidence branches')
ax=axs[1];s=loso[loso.module.isin(['M1_Salvage_NAM','M2_Trp_Kyn'])];src=list(dict.fromkeys(s.omitted_source));names={'AD_CSF_PLASMA_2019':'2019 plasma–CSF study','MSV000097345_TgF344_AD':'TgF344-AD','PLOS_AD_2024':'Complete 2024 brain study'}
for k,m in enumerate(['M1_Salvage_NAM','M2_Trp_Kyn']):
 d=s[s.module==m].set_index('omitted_source').reindex(src);ax.plot(d.internal_score_after_omission,np.arange(len(src)),color=[blue,orange][k],marker=['o','s'][k],label=short[m],lw=.8)
ax.set_yticks(range(len(src)),[names.get(x,x) for x in src]);ax.invert_yaxis();ax.set_xlim(0,10);ax.set_xlabel('Internal base score after omitting one source');ax.legend(frameon=False,fontsize=8,loc='lower left');label(ax,'B','Dependence on source availability');save(fig,'Figure3')

fig,axs=plt.subplots(2,1,figsize=(7.4,6.4),layout='constrained');ax=axs[0];pivot=loso.pivot(index='omitted_source',columns='module',values='internal_score_after_omission');mods=list(scores.module);pivot=pivot[mods];im=ax.imshow(pivot.values.astype(float),aspect='auto',cmap='Blues',vmin=0,vmax=10)
ax.set_xticks(range(5),[wrap(short[m],16) for m in mods]);ax.set_yticks(range(len(pivot)),[names.get(x,x) for x in pivot.index]);
for i in range(len(pivot)):
 for j in range(5):ax.text(j,i,f'{pivot.iloc[i,j]:.2f}',ha='center',va='center',fontsize=8,color='white' if pivot.iloc[i,j]>6 else 'black')
fig.colorbar(im,ax=ax,label='Internal base score',shrink=.75);label(ax,'A','All five branches after source omission')
ax=axs[1];count=units.groupby('module').size().reindex(mods);ax.barh(range(5),count,color=blue);ax.set_yticks(range(5),[short[m] for m in mods]);ax.invert_yaxis();ax.set_xlim(0,max(count)+1)
for i,n in enumerate(count):ax.text(n+.1,i,str(n),va='center')
ax.set_xlabel('Evidence records (19 total; sources can recur across branches)');label(ax,'B','Evidence-record allocation');save(fig,'FigureS3')

(O/'figures123_sources.json').write_text(json.dumps(sources,indent=2),encoding='utf-8')
print('Figures 1–3 and S1–S3 generated')
