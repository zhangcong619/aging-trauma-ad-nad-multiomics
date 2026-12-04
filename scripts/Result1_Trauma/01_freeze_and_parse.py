"""Byte-preserving freeze and format-specific parsing only. Numerical QC is in R."""
from pathlib import Path
import shutil,hashlib,json,sys,gzip,io,re,zipfile,datetime
import pandas as pd,numpy as np
S=Path(__file__).resolve().parents[1];R=S.parent;Z=R/'stage0';F=S/'00_admin/frozen_inputs';ADM=S/'00_admin'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def csv(d,p):
 p=S/p;p.parent.mkdir(exist_ok=True,parents=True);d.to_csv(p,index=False,encoding='utf-8',lineterminator='\n')
prior=pd.read_csv(Z/'00_Admin/sha256_manifest.csv');checks=[]
for row in prior.itertuples():
 p=R/row.path;checks.append(dict(path=row.path,exists=p.exists(),matches=p.exists() and sha(p)==row.sha256))
csv(pd.DataFrame(checks),'00_admin/stage0_integrity_before.csv')
assert all(x['matches'] for x in checks),'Stage0 content changed; inspect verification before proceeding'
inputs=[]
for row in pd.read_csv(Z/'00_Admin/local_file_inventory.csv').itertuples():inputs.append(R/row.path)
for folder in ['01_RawData','02_Audits','03_Reports','00_Admin']:
 for p in (Z/folder).rglob('*'):
  if p.is_file() and 'render_review' not in p.parts and not p.name.endswith('.inspect.ndjson'):inputs.append(p)
inputs+=[R/'Stage1_Cross_Disease_Research_Outline_and_Codex_Master_Instructions.docx']
inputs+=list((Z/'04_Scripts').glob('*.py'))
rows=[]
for p in sorted(set(inputs)):
 rel=p.relative_to(R);target=F/rel;target.parent.mkdir(exist_ok=True,parents=True)
 if not target.exists():shutil.copyfile(p,target)
 digest=sha(p);assert sha(target)==digest,str(p)
 dataset=next((x for x in ['COMBAT','PAMPer','DATA614','MSV000096802','PR002628','Allen','GSE64711','GSE316928','Brain_Cell','MTBLS'] if x.lower() in str(p).lower()),'project_evidence')
 license={'COMBAT':'CC0','PAMPer':'CC BY 4.0','DATA614':'CC BY-NC-ND 4.0'}.get(dataset,'not independently verified; local use only')
 rows.append(dict(source_file=str(p),frozen_path=str(target.relative_to(S)),bytes=p.stat().st_size,sha256=digest,dataset=dataset,version='Stage0 snapshot 2026-11-09',license_status=license,role='source/audit/annotation evidence'))
# Only versioned pathway files from the attachment directory; no previous results imported.
for name in ['c2.cp.reactome.v2026.1.Hs.symbols.gmt','c5.go.bp.v2026.1.Hs.symbols.gmt','h.all.v2026.1.Hs.symbols.gmt']:
 p=Path('@PREPROCESS_EXTERNAL_01_0@')/name;target=F/'pathway_sets'/name;target.parent.mkdir(exist_ok=True,parents=True)
 if not target.exists():shutil.copyfile(p,target)
 assert sha(p)==sha(target)
 rows.append(dict(source_file=str(p),frozen_path=str(target.relative_to(S)),bytes=p.stat().st_size,sha256=sha(p),dataset='MSigDB',version='v2026.1.Hs filename; exact membership pinned by hash',license_status='MSigDB terms; frozen locally only',role='predefined reference memberships, not prior study results'))
csv(pd.DataFrame(rows),'00_admin/input_hash_manifest.csv')
(ADM/'freeze_record.json').write_text(json.dumps(dict(freeze_date='2026-11-09',input_count=len(rows),plan_sha256=sha(ADM/'analysis_plan_frozen.md'),manifest_sha256=sha(ADM/'input_hash_manifest.csv'),scope='freeze annotation QC only',disease_effects_inspected=False),indent=2),encoding='utf-8')
print('INPUTS FROZEN',len(rows),flush=True)
Z=F/'stage0';reg=[]
def export(tag,x,meta,annotation,unit,role='quantitative_candidate',normalization=''):
 x=x.apply(pd.to_numeric,errors='raise');x.index=x.index.astype(str);x.columns=x.columns.astype(str)
 assert x.index.is_unique and x.columns.is_unique,tag
 assert meta.sample_id.astype(str).is_unique and set(meta.sample_id.astype(str))==set(x.index),tag
 meta=meta.assign(sample_id=meta.sample_id.astype(str)).set_index('sample_id').loc[x.index]
 meta.index.name='sample_id';meta=meta.reset_index()
 folder=S/'01_processed'/tag;folder.mkdir(exist_ok=True,parents=True)
 (folder/'feature_ids.json').write_text(json.dumps(list(x.columns),ensure_ascii=False),encoding='utf-8')
 x.index.name='sample_id'
 # deterministic gzip timestamp ensures reruns can be compared by SHA256.
 with (folder/'source_matrix.csv.gz').open('wb') as raw:
  with gzip.GzipFile(fileobj=raw,mode='wb',mtime=0) as gz:
   with io.TextIOWrapper(gz,encoding='utf-8',newline='') as text:x.to_csv(text,lineterminator='\n')
 meta.to_csv(folder/'sample_map.csv',index=False,encoding='utf-8',lineterminator='\n')
 annotation.to_csv(folder/'source_annotation.csv',index=False,encoding='utf-8',lineterminator='\n')
 reg.append(dict(assay=tag,samples=len(x),features=x.shape[1],unit=unit,role=role,normalization=normalization,matrix=str((folder/'source_matrix.csv.gz').relative_to(S))))
 print('PARSED',tag,x.shape,flush=True)
# COMBAT
d=pd.read_excel(F/'COMBAT/Data.file.S1.data_COMBAT.xlsx',sheet_name='data');meta=pd.read_csv(Z/'02_Audits/COMBAT/sample_inventory.csv');meta['subject_id']=meta.patient_id;meta['subject_key_verified']=True;meta['is_qc']=False
assert set(d.Name.astype(str))==set(meta.sample_id)
for tag,start,end in [('COMBAT_proteomics','IGKV3_7','COLEC10'),('COMBAT_metabolomics','D_Glucose','Caffeoylglucose')]:
 x=d.loc[:,start:end];x.index=d.Name.astype(str);export(tag,x,meta,pd.DataFrame({'feature':x.columns}),'relative MS intensity',normalization='source searched intensity; zeros <=LOD')
# PAMPer
p=pd.read_excel(F/'PAMPer/Metabolomics layer of PAMPer.xlsx',header=None);ann=p.iloc[2:,:13].copy();ann.columns=list(p.iloc[1,:12])+['HMDB'];x=p.iloc[2:,13:].T;x.index=p.iloc[0,13:].astype(str);x.columns=ann.BIOCHEMICAL.astype(str)
meta=pd.read_csv(Z/'02_Audits/PAMPer_metabolomics/sample_inventory.csv');meta['group']=meta.cohort;meta['subject_id']='';meta['subject_key_verified']=False;meta['is_qc']=False;meta['timepoint']=meta.timepoint_raw;meta['ambiguous_token_time']=meta.duplicated(['participant_token','timepoint_raw'],keep=False)&meta.cohort.eq('PAMPer');meta['missing_time']=meta.timepoint_raw.isna();meta['sensitivity_sample_eligible']=~(meta.ambiguous_token_time|meta.missing_time)
export('PAMPer_metabolomics',x,meta,ann,'relative abundance','descriptive_prepared_only','source run-day median per metabolite; previous imputation not recoverable')
for sheet,start in [('SOMA Non-Normalized',9),('SOMA Normalized',10),('SOMA Timepoint Normalized',10)]:
 d=pd.read_excel(F/'PAMPer/Protome layer of PAMPer.xlsx',sheet_name=sheet);meta=d.iloc[:,:start].copy();meta.columns=[str(c).replace('\n',' ') for c in meta];meta['sample_id']=meta.Barcode.astype(str);meta['subject_id']=meta['Subject ID'].astype(str);meta['subject_key_verified']=True;meta['timepoint']=meta.Timepoint;meta['group']='trauma';meta['is_qc']=False;meta['qc_flag']=meta.get('Row Check for Acceptance','not supplied');x=d.iloc[:,start:];x.index=meta.sample_id
 export('PAMPer_proteomics_'+sheet.replace(' ','_'),x,meta,pd.DataFrame({'feature':x.columns}),'SOMAscan RFU',normalization=sheet)
ann=pd.read_excel(F/'PAMPer/mmc6.xlsx',header=2);csv(ann,'00_admin/source_evidence/PAMPer_Table_S5_annotation.csv')
# DATA614
d=pd.read_csv(Z/'01_RawData/EtherLipi_AD_MCI_RawData.tab',sep='\t');meta=d.iloc[:,:11].copy();meta['sample_id']=meta.Sample.astype(str);meta['subject_id']=meta.sample_id;meta['subject_key_verified']=True;meta['group']=meta.Diagnostic;meta['is_qc']=False;meta['age_overlap_60_80']=meta.Age.between(60,80);x=d.iloc[:,11:];x.index=meta.sample_id
export('DATA614',x,meta,pd.read_csv(Z/'02_Audits/DATA614/feature_annotation.csv'),'relative preprocessed signal',normalization='LOESS source; units/instrument conflict retained')
# MSV
for mode in ['neg','pos']:
 d=pd.read_excel(F/f'AD/MSV000096802/Lipidomics_{mode}_preproc_BIACEM.xlsx');meta=d.iloc[:,:3].copy();meta['sample_id']=meta.id.astype(str);meta['subject_id']='';meta['subject_key_verified']=False;meta['is_qc']=meta.group.eq('QC');x=d.iloc[:,3:];x.index=meta.sample_id
 export('MSV000096802_'+mode,x,meta,pd.DataFrame({'feature':x.columns,'ion_mode':mode}),'unspecified preprocessed signal','support_only',normalization='preproc workbook; provenance not fully verified')
# PR002628
data=json.loads((Z/'01_RawData/PR002628/ST004168_data.json').read_text(encoding='utf-8'));x=pd.DataFrame({r['metabolite_name']:r['DATA'] for r in data.values()});meta=pd.read_csv(Z/'02_Audits/PR002628/sample_inventory.csv');mp=pd.read_csv(Z/'02_Audits/PR002628/subject_sample_mapping.csv');meta=meta.merge(mp[['Sample ID','Subject ID']],left_on='local_sample_id',right_on='Sample ID',validate='one_to_one');meta['sample_id']=meta.local_sample_id;meta['subject_id']=meta['Subject ID'];meta['subject_key_verified']=True;meta['group']=meta.diagnosis;meta['is_qc']=False
export('PR002628',x,meta,pd.read_csv(Z/'02_Audits/PR002628/annotation_join_audit.csv'),'peak area',normalization='LipidSearch source; no inferred batch correction')
# Allen zipped source only parsed here; selection/transformation in R.
meta=pd.read_csv(Z/'02_Audits/Allen_samples/sample_inventory.csv');meta['sample_id']=meta.rnaseq_profile_id.astype(str);meta['subject_id']=meta.donor_id.astype(str);meta['subject_key_verified']=True;meta['group']=meta.dsm_iv_clinical_diagnosis;meta['is_qc']=False
with zipfile.ZipFile(Z/'01_RawData/Allen_Aging_Brain/RNAseq_FPKM.zip') as z:
 ann=pd.read_csv(z.open('rows-genes.csv'))
 for layer in ['normalized','unnormalized']:
  x=pd.read_csv(z.open(f'fpkm_table_{layer}.csv'),index_col=0).T
  export('Allen_RNA_'+layer,x,meta,ann,'corrected FPKM' if layer=='normalized' else 'FPKM',normalization='RIN/batch corrected within region' if layer=='normalized' else 'RSEM FPKM')
metrics=pd.read_csv(Z/'01_RawData/Allen_Aging_Brain/metrics.csv');keys=meta[['donor_id','structure_id','sample_id','subject_id','subject_key_verified','group','is_qc']];metrics=metrics.merge(keys,on=['donor_id','structure_id'],validate='one_to_one');x=metrics.iloc[:,4:33].copy();x.index=metrics.sample_id
export('Allen_metrics',x,metrics.drop(columns=list(x.columns)),pd.read_csv(Z/'01_RawData/Allen_Aging_Brain/dictionary.csv'),'field-specific units',normalization='source quantifications')
csv(pd.DataFrame(reg),'00_admin/assay_registry.csv')
# Preserve explicit excluded/context records; no new inferential matrices.
excluded=[['GSE64711','coverage/descriptive only','unverified participant independence/time'],['BrainCell','No-Go quantitative','correction/payload/animal keys unresolved'],['GSE316928','No-Go quantitative','p30/P40/aliases unresolved'],['MTBLS72','not selected','not in current five-Results primary/support list'],['MTBLS4554/9583/8045','No-Go','anonymous access failed'],['SEA-AD/GSE318549/GSE36809','not selected','previous work; no new discovery substitution']]
csv(pd.DataFrame(excluded,columns=['dataset','status','reason']),'00_admin/excluded_branches.csv')
print('FORMAT PARSING COMPLETE',flush=True)
