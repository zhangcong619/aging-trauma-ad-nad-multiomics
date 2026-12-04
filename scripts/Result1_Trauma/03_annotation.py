"""Annotation-only ETL. Preserve source identifiers and unresolved identities; no effects."""
from pathlib import Path
import pandas as pd,numpy as np,re,json,hashlib,gzip,io,urllib.request,datetime,sys
S=Path(__file__).resolve().parents[1];F=S/'00_admin/frozen_inputs';Z=F/'stage0'
def read(p):return pd.read_csv(p,dtype=str).fillna('')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(d,p):
 p=S/p;p.parent.mkdir(parents=True,exist_ok=True)
 if p.suffix=='.gz':
  with p.open('wb') as f:
   with gzip.GzipFile(fileobj=f,mode='wb',mtime=0) as z:
    with io.TextIOWrapper(z,encoding='utf-8',newline='') as t:d.to_csv(t,index=False,lineterminator='\n')
 else:d.to_csv(p,index=False,encoding='utf-8-sig',lineterminator='\n')
def norm(x):return re.sub('[^a-z0-9]','',str(x).lower())
def rname(x):
 x=str(x).strip();prefix=not re.match(r'^[A-Za-z]|^\.(?!\d)',x)
 x=re.sub('[^A-Za-z0-9_.]','.',x)
 return ('X'+x) if prefix else x
reg=read(S/'00_admin/assay_registry.csv');rows=[];joins=[]
s5=read(S/'00_admin/source_evidence/PAMPer_Table_S5_annotation.csv');s5['key']=s5.Proteins.map(norm)
s5groups={k:g for k,g in s5.groupby('key')}
s5exact={k:g for k,g in s5.groupby(s5.Proteins.str.strip())}
cols=['assay','feature','source_name','measurement_layer','source_id','hmdb','kegg','pubchem','cas','refmet','lipidmaps','gene_symbol','entrez','uniprot','formula','inchikey','mass','mass_semantics','retention_time','retention_time_unit','retention_index','adduct','ion_mode','platform','unit','annotation_confidence','measurement_identity_confirmed','structure_reference_only','source_path','note']
for r in reg.to_dict('records'):
 tag=r['assay'];a=read(S/f'01_processed/{tag}/source_annotation.csv')
 if tag=='PAMPer_metabolomics':features=a.BIOCHEMICAL.tolist()
 elif tag=='PR002628':features=a.metabolite_name.tolist()
 elif tag.startswith('Allen_RNA'):features=a.gene_id.tolist()
 elif tag=='Allen_metrics':
  features=pd.read_csv(S/f'01_processed/{tag}/source_matrix.csv.gz',nrows=0).columns[1:].tolist();a=a.set_index('internal_name').loc[features].reset_index()
 else:features=a.feature.tolist()
 for i,feature in enumerate(features):
  v=a.iloc[i];d=dict.fromkeys(cols,'');d.update(assay=tag,feature=feature,source_name=feature,unit=r['unit'],source_path=f'01_processed/{tag}/source_annotation.csv',measurement_identity_confirmed=False,structure_reference_only=False)
  if tag=='PAMPer_metabolomics':
   d.update(measurement_layer='metabolite',source_id=v['CHEMICAL ID'],hmdb=v.HMDB,kegg=v.KEGG,pubchem=v.PUBCHEM,cas=v.CAS,mass=v.MASS,mass_semantics='source MASS; no mass-error tolerance inferred',retention_index=v.RI,platform=v.PLATFORM,ion_mode='negative' if 'Neg' in v.PLATFORM else 'positive' if 'Pos' in v.PLATFORM else '',annotation_confidence='source_named_with_ID' if v.HMDB or v.KEGG or v.PUBCHEM else 'source_name_only',note='RI is retention index, not minutes; MSI level 1 not independently verified; source asterisks/isomer alternatives retained')
  elif tag=='COMBAT_metabolomics':d.update(measurement_layer='metabolite',annotation_confidence='name_only_unresolved',note='No independent stable chemical ID/formula/adduct/RT; NMN label not asserted')
  elif tag=='COMBAT_proteomics':d.update(measurement_layer='protein',gene_symbol=feature,annotation_confidence='source_gene_label_unverified_alias',note='Source gene label retained exactly; underscore aliases not rewritten to HGNC')
  elif tag.startswith('PAMPer_proteomics'):
   g=s5exact.get(rname(feature));rule='R syntactic-name exact correspondence'
   if g is None:g=s5groups.get(norm(feature));rule='punctuation/case normalized unique correspondence'
   status='unmatched' if g is None else 'unique' if len(g)==1 else 'ambiguous'
   d.update(measurement_layer='protein',platform='SOMAscan 1.3k',annotation_confidence='unresolved_SOMAmer_name')
   if status=='unique':
    z=g.iloc[0];d.update(gene_symbol=z['Entrez.Gene.Name'],entrez=z['Entrez.Gene.ID'],uniprot=z['UniProt.ID'],annotation_confidence='source_Table_S5_target_mapping',note=rule+'; annotation names only; significance columns not used; compound targets retained as source multi-ID strings')
   joins.append(dict(assay=tag,feature=feature,normalized_name=rname(feature),n_candidates=0 if g is None else len(g),status=status,match_rule=rule,annotation_name='' if g is None else ';'.join(g.Proteins)))
  elif tag=='DATA614':d.update(measurement_layer='metabolite_feature',mass=v.reported_mass,mass_semantics='source mass_RT label; m/z definition unresolved',retention_time=v.retention_time,retention_time_unit='source label; supplementary RT in min',ion_mode=v.ion_mode,annotation_confidence='unknown_mass_RT_feature',note='Candidate supplement links kept separately; no confirmed chemical identity')
  elif tag.startswith('MSV'):d.update(measurement_layer='lipid_feature',ion_mode=v.ion_mode,annotation_confidence='source_lipid_label_putative',note='No stable chemical ID/adduct/RT; modes kept separate')
  elif tag=='PR002628':
   d.update(measurement_layer='lipid_feature',source_id=v.metabolite_id,refmet=v.refmet_name,mass=v['Calculated mass'],mass_semantics='source Calculated mass',retention_time=v['Base RT (min)'],retention_time_unit='min',adduct=v.Adduct,ion_mode='API POSITIVE; mixed-adduct metadata conflict unresolved',annotation_confidence='source_RefMet_putative_lipid',note='Class='+v['Class']+'; exact metabolite-name join; isomers and repeated species retained')
  elif tag.startswith('Allen_RNA'):d.update(measurement_layer='transcript',source_name=v.gene_name,source_id=v.gene_id,gene_symbol=v.gene_symbol,entrez=v.gene_entrez_id,annotation_confidence='source_gene_annotation',note='Allen gene_id retained; chromosome='+v.chromosome+'; transcript abundance not enzyme activity')
  else:d.update(measurement_layer='tissue_metric',source_name=v.full_name,gene_symbol='',annotation_confidence='source_metric_dictionary',note=v.description+'; method='+v.method,unit='source field-specific: '+feature)
  rows.append(d)
D=pd.DataFrame(rows,columns=cols);write(pd.DataFrame(joins),'05_tables/PAMPer_protein_annotation_join.csv')
# A bounded public-reference lookup: only public IDs already present in candidate annotations.
cross=read(Z/'02_Audits/cross_dataset_harmonization/PAMPer_COMBAT_candidate_matches.csv')
pa=D[D.assay.eq('PAMPer_metabolomics')].set_index('feature')
names=set(cross.PAMPer)|{'1-methylnicotinamide','nicotinamide','nicotinamide riboside','quinolinate'}
cids=sorted({str(pa.loc[n,'pubchem']) for n in names if n in pa.index and re.fullmatch(r'\d+',str(pa.loc[n,'pubchem']))},key=int)
props={};lookup=[];evidence=S/'00_admin/source_evidence/pubchem';evidence.mkdir(exist_ok=True)
for start in range(0,len(cids),30):
 ids=cids[start:start+30];url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/'+','.join(ids)+'/property/MolecularFormula,InChIKey,IUPACName/JSON';p=evidence/f'properties_{start:03d}.json';record=p.with_suffix('.provenance.json')
 if not p.exists() and not record.exists():
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Stage1LocalAnnotation/1.0'}),timeout=45) as response:body=response.read()
   parsed=json.loads(body);assert 'PropertyTable' in parsed;p.write_bytes(body);status='retrieved'
  except Exception as exc:status='unavailable: '+str(exc)
  record.write_text(json.dumps(dict(url=url,retrieved_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),status=status),indent=2),encoding='utf-8')
 if p.exists():
  for v in json.loads(p.read_text())['PropertyTable']['Properties']:props[str(v['CID'])]=v
 info=json.loads(record.read_text());lookup.append(dict(**info,file=str(p.relative_to(S)),sha256=sha(p) if p.exists() else '',requested_IDs=';'.join(ids)))
for ix,d in D[D.assay.eq('PAMPer_metabolomics')].iterrows():
 if d.pubchem in props:
  v=props[d.pubchem];D.loc[ix,['formula','inchikey','structure_reference_only']]=[v.get('MolecularFormula',''),v.get('InChIKey',''),True]
write(pd.DataFrame(lookup),'00_admin/public_annotation_lookup_log.csv')
write(D,'00_admin/feature_dictionary.csv.gz');write(pd.DataFrame(columns=cols),'00_admin/feature_dictionary_template.csv')
write(D.groupby(['assay','annotation_confidence'],dropna=False).size().reset_index(name='features'),'05_tables/annotation_coverage.csv')
pa=D[D.assay.eq('PAMPer_metabolomics')].set_index('feature');co=D[D.assay.eq('COMBAT_metabolomics')].set_index('feature');cw=[]
for v in cross.to_dict('records'):
 a=pa.loc[v['PAMPer']];b=co.loc[v['COMBAT']];row=dict(v)
 for f in ['hmdb','kegg','pubchem','formula','inchikey','mass','retention_time','retention_index','adduct','ion_mode','unit','annotation_confidence']:row['PAMPer_'+f]=a[f];row['COMBAT_'+f]=b[f]
 row.update(confirmed_shared_analyte=False,final_status='unresolved: COMBAT independent structure ID absent',isomer_status='not established',unit_compatibility='both relative intensity; no common calibration',eligible_for_quantitative_meta=False)
 cw.append(row)
write(pd.DataFrame(cw),'05_tables/PAMPer_COMBAT_73_candidate_crosswalk.csv')
write(read(Z/'02_Audits/DATA614/annotation_candidates_from_supplement.csv'),'05_tables/DATA614_supplement_candidate_links.csv')
# Freeze exact curated GMT memberships without scores or enrichment.
sets={
 'REACTOME_NICOTINATE_METABOLISM':'NAD metabolism',
 'REACTOME_TRYPTOPHAN_CATABOLISM':'tryptophan kynurenine',
 'REACTOME_CITRIC_ACID_CYCLE_TCA_CYCLE':'mitochondrial energy',
 'REACTOME_RESPIRATORY_ELECTRON_TRANSPORT':'mitochondrial energy',
 'REACTOME_GLUTATHIONE_SYNTHESIS_AND_RECYCLING':'redox',
 'REACTOME_SPHINGOLIPID_METABOLISM':'lipid sphingolipid',
 'REACTOME_INNATE_IMMUNE_SYSTEM':'innate immune',
 'HALLMARK_OXIDATIVE_PHOSPHORYLATION':'mitochondrial energy',
 'HALLMARK_INFLAMMATORY_RESPONSE':'inflammation',
 'GOBP_DE_NOVO_NADPLUS_BIOSYNTHETIC_PROCESS_FROM_L_TRYPTOPHAN':'de novo NAD',
 'GOBP_NADPLUS_BIOSYNTHETIC_PROCESS':'NAD biosynthesis',
 'GOBP_NADPLUS_CATABOLIC_PROCESS':'NAD consumption',
 'GOBP_NADPPLUS_BIOSYNTHETIC_PROCESS':'NADP biosynthesis'}
members=[]
for p in sorted((F/'pathway_sets').glob('*.gmt')):
 for line in p.read_text().splitlines():
  f=line.split('\t');name=f[0]
  if name in sets:
   for gene in f[2:]:members.append(dict(set_id=name,module=sets[name],gene_symbol=gene,source_url=f[1],version='MSigDB v2026.1.Hs',evidence_type='curated_reference_membership',source_file=str(p.relative_to(S)),source_sha256=sha(p)))
assert set(sets)=={x['set_id'] for x in members},'missing predefined set'
project={
 'PROJECT_NAD_SALVAGE':['NAMPT','NMRK1','NMRK2','NMNAT1','NMNAT2','NMNAT3'],
 'PROJECT_NAD_DE_NOVO':['IDO1','IDO2','TDO2','AFMID','KMO','KYNU','HAAO','ACMSD','QPRT','NADSYN1','NMNAT1','NMNAT2','NMNAT3'],
 'PROJECT_NAD_CONSUMPTION':['CD38','BST1','SARM1','PARP1','PARP2','SIRT1','SIRT2','SIRT3','SIRT4','SIRT5','SIRT6','SIRT7']}
for name,genes in project.items():
 for gene in genes:members.append(dict(set_id=name,module=name.removeprefix('PROJECT_'),gene_symbol=gene,source_url='https://reactome.org/content/query?q=nicotinate',version='project curation v1.0; 2026-11-09',evidence_type='project_prespecified_target_panel_not_database_pathway',source_file='02_scripts/03_annotation.py',source_sha256=sha(Path(__file__))))
M=pd.DataFrame(members);write(M,'00_admin/pathway_module_membership_frozen.csv')
coverage=[]
for tag in ['COMBAT_proteomics','PAMPer_proteomics_SOMA_Normalized','Allen_RNA_normalized']:
 data=D[D.assay.eq(tag)]
 for name,mem in M.groupby('set_id'):
  genes=set(mem.gene_symbol);hit=data[data.gene_symbol.isin(genes)]
  coverage.append(dict(assay=tag,set_id=name,set_genes=len(genes),source_exact_symbol_features=len(hit),covered_symbols=hit.gene_symbol.nunique(),features=';'.join(hit.feature),gene_symbols=';'.join(sorted(set(hit.gene_symbol))),mapping_rule='exact source gene symbol only; no alias inference'))
write(pd.DataFrame(coverage),'05_tables/module_source_coverage.csv')
# NAD evidence tier and identity certainty are intentionally separate.
met_targets={'nicotinamide':'salvage substrate','nicotinamide riboside':'salvage precursor','1-methylnicotinamide':'nicotinamide methylation product','quinolinate':'de novo precursor','kynurenine':'upstream kynurenine context','tryptophan':'upstream tryptophan context','Nicotinamide':'salvage name candidate','Nicotinamide.D_ribonucleotide':'NMN name candidate, unresolved','L_Tryptophan':'upstream name candidate','Kynurenine':'upstream name candidate','X3_Hydroxy_L_kynurenine':'upstream name candidate','N__Formylkynurenine':'upstream name candidate'}
target_genes=set(sum(project.values(),[]));nad=[]
for d in D.to_dict('records'):
 if d['assay'] in ['COMBAT_metabolomics','PAMPer_metabolomics'] and d['feature'] in met_targets:
  nad.append(dict(**d,tier='A_direct_metabolite_feature',role_in_axis=met_targets[d['feature']],inference_boundary='measured relative signal; no absolute NAD pool or redox-ratio inference',eligible_identity_scope='within-assay source-labelled feature' if d['assay']=='PAMPer_metabolomics' else 'unresolved source-name signal; no confirmed chemical identity'))
 elif d['gene_symbol'] in target_genes and d['assay'] in ['COMBAT_proteomics','PAMPer_proteomics_SOMA_Normalized','Allen_RNA_normalized']:
  nad.append(dict(**d,tier='B_protein' if d['measurement_layer']=='protein' else 'C_transcript',role_in_axis=';'.join(n for n,g in project.items() if d['gene_symbol'] in g),inference_boundary='abundance, not enzyme activity or metabolite pool',eligible_identity_scope=d['annotation_confidence']))
for name,g in M.groupby('set_id'):
 if any(x in name for x in ['NAD','NICOTINATE','TRYPTOPHAN']):nad.append(dict(assay='reference_only',feature=name,measurement_layer='pathway_definition',tier='D_pathway_inference',role_in_axis=g.module.iloc[0],annotation_confidence='definition_only_no_score_computed',measurement_identity_confirmed=False,inference_boundary='reference membership is not measured pathway activity',eligible_identity_scope='future assay-specific coverage-dependent analysis'))
write(pd.DataFrame(nad),'05_tables/NAD_evidence_dictionary.csv')
# Explicit absent-direct-analyte register, rather than treating absent coverage as a null result.
write(pd.DataFrame([dict(analyte=a,status='no independently confirmed direct measurement identified in current selected feature annotations',ratio_permitted=False) for a in ['NAD+','NADH','NADP+','NADPH','NMN (COMBAT name candidate unresolved)']]),'05_tables/NAD_direct_coverage_gaps.csv')
write(read(Z/'02_Audits/GSE64711/platform_annotation_from_SOFT.csv'),'05_tables/GSE64711_source_platform_annotation_context_only.csv')
print('ANNOTATION COMPLETE',len(D),'features;',len(cw),'unconfirmed crosswalk rows;',len(M),'module members;',len(nad),'NAD evidence rows',flush=True)
