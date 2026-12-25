from pathlib import Path
import csv,json,hashlib,math
root=Path.cwd();out=root/'outputs/sex_manuscript_supplement/S6_build'
sources=[];sheets=[]
def read(path,label):
 p=root/path
 sources.append([label,p.name,hashlib.sha256(p.read_bytes()).hexdigest()])
 with p.open() as f:return list(csv.DictReader(f))
def clean(v,key):
 if v is None or v in ('','NA','NaN'):return None
 if key in ('Gene','SYMBOL','ENTREZID','ID','Module','Context','Source_context'):return str(v)
 if v in ('TRUE','FALSE'):return v=='TRUE'
 try:
  n=float(v)
  return int(n) if n.is_integer() else n
 except (ValueError,TypeError):return v
def sheet(name,rows):
 cols=list(rows[0]);matrix=[cols]+[[clean(r.get(k),k) for k in cols] for r in rows]
 sheets.append(dict(name=name,data=matrix))
for name in ['Modules','Module_associations','Candidate_associations','Gene_modules']:
 rows=read(f'outputs/sex_manuscript_supplement/S6_build/{name}.csv','48-animal network '+name)
 if name in ('Module_associations','Candidate_associations'):
  for r in rows:r['Trait']={'Sex_Male':'Sex (Male)','sPLSDA_comp1':'All genes component 1','sPLSDA_comp2':'All genes component 2'}.get(r['Trait'],r['Trait'])
 sheet(name,rows)
contexts=read('manuscript_final_revision_2026-11-25/Function_contexts.csv','Fourteen predictive-list contexts')
assert len(contexts)==28
sheet('ORA_summary',[{k:v for k,v in r.items() if k not in ('Source','Trial')} for r in contexts])
go=[];kegg=[];genes=[];backgrounds=[];mapping=[]
seen=set()
for c in contexts:
 rows=read(c['Source'],c['Context']+' '+c['AnnotationType'])
 assert len(rows)==int(c['TestedTerms'])
 if rows:
  assert abs(min(float(r['p.adjust']) for r in rows)-float(c['MinimumFDR']))<1e-12
  assert sum(float(r['p.adjust'])<.05 for r in rows)==int(c['SignificantTerms'])==0
 for r in rows:
  d={'Context':c['Context'],'Context_label':c['ContextLabel'],'Configuration':c['Analysis'],'List_definition':c['Scope']}
  d.update(r)
  (go if c['AnnotationType']=='GO Biological Process' else kegg).append(d)
 if c['Context'] not in seen:
  seen.add(c['Context']);folder=str(Path(c['Source']).parent)
  sf='selected_genes.csv' if (root/folder/'selected_genes.csv').exists() else 'selection_frequency.csv'
  selected=read(folder+'/'+sf,c['Context']+' selected genes')
  assert len(selected)==int(c['Genes'])
  for r in selected:genes.append({'Context':c['Context'],'Context_label':c['ContextLabel'],'Configuration':c['Analysis'],'Gene':r['Gene'],'List_definition':c['Scope']})
  for r in read(folder+'/human_proxy_annotations.csv',c['Context']+' human proxy identifiers'):
   mapping.append({'Context':c['Context'],'Configuration':c['Analysis'],**r})
  bf='eligible_gene_universe.csv' if (root/folder/'eligible_gene_universe.csv').exists() else 'mapped_eligibility_background.csv'
  b=read(folder+'/'+bf,c['Context']+' background records')
  backgrounds.append({'Context':c['Context'],'Configuration':c['Analysis'],'Background_record_rows':len(b),'Recorded_eligible_background':int(c['EligibleBackground'])})
assert len(seen)==14
sheet('GO_BP_results',go);sheet('KEGG_results',kegg);sheet('Selected_genes',genes)
sheet('Gene_annotations',mapping)
sheet('Sources',[dict(zip(['Source_description','Source_file','SHA256'],x)) for x in sources])
guide=[
['Table S6. WGCNA and functional context',''],
['Cohort','48 wild known-sex Morelet’s crocodiles.'],
['Network','Signed bicor WGCNA network; soft-threshold power 18; 14,795 genes; 28 modules including unassigned.'],
['Candidate modules','18 modules with 26 component associations meeting absolute r ≥ 0.30 and nominal P < 0.05.'],
['Configuration labels','All genes is the primary configuration; ZP1 excluded is the sensitivity configuration. Context identifiers preserve internal T2/T3 codes.'],
['Association scope','The shared descriptive network is used by both configurations. Module associations here use Sex and the All genes components; predictive training-fold networks are distinct.'],
['Multiple testing','FDR_within_trait is BH correction across all 28 modules for each trait. FDR_global is retained as an additional source measure. Candidate nomination used nominal P, not FDR.'],
['Functional scope','GO Biological Process and KEGG tests for the 14 predictive-gene-list contexts displayed in Figure 4F. Lists include outer-fit unions and final adult panels.'],
['Annotation meaning','Human-symbol mappings provide annotation proxies, not validated crocodilian orthologues. Membership can be documented without significant enrichment.'],
['Scope boundary','The GO/KEGG tables test predictive gene lists, not each of the 28 WGCNA modules. The separate ten-final-panel GO BP/MF/CC and KEGG analysis is in Table S13.'],
['Module labels','Module identifiers and colors are local to the shared 48-animal network. ME0 denotes unassigned genes.'],
['Results','No GO Biological Process or KEGG term passes FDR < 0.05 in these 14 contexts. Full recorded tested-term rows are retained.'],
['Preparation','Existing results were consolidated and network assignments exported. No predictive models, networks or enrichment tests were refitted.'],
['Sheet','Contents'],
['Modules','All 28 modules, sizes, candidate status and unassigned status.'],
['Module_associations','All 84 module associations with Sex and the two primary supervised components.'],
['Candidate_associations','The 26 candidate module–component associations.'],
['Gene_modules','All 14,795 gene-to-module assignments, including LOC identifiers.'],
['ORA_summary','28 summaries: two configurations × seven list definitions × two databases.'],
['GO_BP_results','Full recorded GO Biological Process tested-term tables for all contexts.'],
['KEGG_results','Full recorded KEGG tested-term tables for all contexts.'],
['Selected_genes','Exact gene lists associated with the enrichment contexts.'],
['Gene_annotations','Recorded human-symbol to Entrez mappings and gene names for the selected lists.'],
['Sources','Source descriptions, filenames and SHA-256 checksums.']]
sheets.insert(0,{'name':'Read_me','data':guide})
(out/'data.json').write_text(json.dumps(sheets,ensure_ascii=False,allow_nan=False))
(out/'validation.json').write_text(json.dumps({'sheet_rows':{s['name']:len(s['data'])-1 for s in sheets},'contexts':len(seen),'all_recorded_term_counts_and_minimum_FDR_match':True,'background_counts':backgrounds},indent=2))
print(json.dumps({s['name']:len(s['data'])-1 for s in sheets}))
