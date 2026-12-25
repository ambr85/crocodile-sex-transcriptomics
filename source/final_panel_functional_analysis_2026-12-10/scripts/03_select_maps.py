from pathlib import Path
import pandas as pd
import urllib.request,json,hashlib,datetime,time,sys
out=Path(sys.argv[1]).resolve();table=out/'tables';maps=out/'maps'
d=pd.read_csv(table/'pathway_coverage_ranked.csv');rows=[];chosen=[]
for cohort,run in [('All-age models','final48_v2'),('Adults only','adult24_local_v1'),('Subadults and adults','mature37_v1')]:
 x=d[d.Panel.str.startswith(run+'_')].copy();x['Display_eligible']=~x.Pathway.isin(['hsa01100','hsa01110','hsa01200'])
 x['Rule']='At least two final-panel genes; exclude global metabolic overviews; rank by gene count then pathway ID'
 x=x.sort_values(['Panel','Panel_gene_count','Pathway'],ascending=[True,False,True]);rows.append(x)
 for panel in [run+'_T2',run+'_T3']:
  z=x[(x.Panel==panel)&x.Display_eligible&(x.Panel_gene_count>=2)]
  if len(z):r=z.iloc[0];chosen.append({'Panel':panel,'Cohort':cohort,'Pathway':r.Pathway,'Description':r.Description,'Genes':r.Genes,'Panel_gene_count':int(r.Panel_gene_count)})
pd.concat(rows).to_csv(table/'pathway_display_ranking.csv',index=False)
pd.DataFrame(chosen).to_csv(table/'selected_supplementary_maps.csv',index=False)
primary=d[d.Panel.str.startswith('final48_v2_')];assert primary.Panel_gene_count.max()==1
policy={'Primary_map_decision':'No primary KEGG map has more than one selected gene. Use matched pathway membership matrices in main panels B-C.','Rule':'Ranking established before retrieval: >=2 genes in each individual panel, omit global metabolic overviews hsa01100/hsa01110/hsa01200, descending gene coverage then ascending pathway ID; one map per informative exploratory panel.','Uninformative_configurations':[p for p in ['adult24_local_v1_T2','adult24_local_v1_T3','mature37_v1_T2','mature37_v1_T3'] if p not in {r['Panel'] for r in chosen}],'Secondary_maps':chosen,'Attribution':'KEGG pathway diagrams copyright Kanehisa Laboratories; academic access. Permission for publication of original map images should be requested using the official KEGG copyright form.','Sources':['https://www.kegg.jp/kegg/legal.html','https://www.kegg.jp/feedback/copyright.html','https://www.kegg.jp/kegg/xml/docs/']}
(maps/'map_selection_policy.json').write_text(json.dumps(policy,indent=2))
previous=json.loads((maps/'retrieval_manifest.json').read_text()) if (maps/'retrieval_manifest.json').exists() else []
previous={r['File']:r for r in previous}
retrieved=[]
for pathway in sorted({r['Pathway'] for r in chosen}):
 for suffix,ext in [('kgml','xml'),('image','png')]:
  url=f'https://rest.kegg.jp/get/{pathway}/{suffix}';dest=maps/f'{pathway}.{ext}'
  if not dest.exists():
   print('Retrieving official KEGG map:',url,flush=True)
   request=urllib.request.Request(url,headers={'User-Agent':'Academic transcriptomic study; Python urllib'})
   with urllib.request.urlopen(request,timeout=25) as response:payload=response.read()
   if not payload:raise RuntimeError('Empty KEGG response')
   if ext=='xml' and b'<pathway' not in payload:raise RuntimeError('Invalid KGML')
   if ext=='png' and not payload.startswith(b'\x89PNG'):raise RuntimeError('Invalid pathway image')
   dest.write_bytes(payload);time.sleep(.4)
  retrieved.append(previous.get(str(dest.relative_to(out))) or {'Pathway':pathway,'File':str(dest.relative_to(out)),'URL':url,'Accessed_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'SHA256':hashlib.sha256(dest.read_bytes()).hexdigest()})
(maps/'retrieval_manifest.json').write_text(json.dumps(retrieved,indent=2))
print('Primary fallback documented; retrieved',len(retrieved),'official supplementary map resources',flush=True)
