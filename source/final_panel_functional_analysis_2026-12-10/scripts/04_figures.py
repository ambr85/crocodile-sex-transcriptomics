from pathlib import Path
import sys,json,textwrap,xml.etree.ElementTree as ET
import os
os.environ.setdefault('MPLCONFIGDIR',str(Path(sys.argv[1]).resolve()/'cache/matplotlib'))
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors,cm
from matplotlib.patches import Rectangle
from matplotlib.backends.backend_pdf import PdfPages
from PIL import Image
out=Path(sys.argv[1]).resolve();tab=out/'tables';figdir=out/'figures';figdir.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'Arial','font.size':9,'axes.titlesize':11,'axes.labelsize':9,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white'})
d=pd.read_csv(tab/'integrated_gene_expression_model_function.csv');go=pd.read_csv(tab/'final_panel_gene_GO_memberships_complete.csv',dtype={'ENTREZID':str});kg=pd.read_csv(tab/'final_panel_gene_KEGG_memberships_complete.csv',dtype={'ENTREZID':str});cov=pd.read_csv(tab/'mapping_annotation_coverage.csv');en=pd.read_csv(tab/'enrichment_summary.csv');paths=pd.read_csv(tab/'pathway_coverage_ranked.csv');mapping=pd.read_csv(tab/'gene_mapping_audit.csv',dtype={'ENTREZID':str})
cols={'All genes':'#0F6B78','ZP1 excluded':'#B65C3A'};cmap=plt.get_cmap('RdBu_r');limit=max(1,np.ceil(np.nanmax(np.abs(d.Expression_log2FC))));norm=colors.Normalize(-limit,limit)
order=[f'{run}_{t}' for run in ['final48_v2','genes_maturity_local_v1','genes_size_local_v1','adult24_local_v1','mature37_v1'] for t in ['T2','T3']]
short={'final48_v2':'Genes only','genes_maturity_local_v1':'Including maturity','genes_size_local_v1':'Including size','adult24_local_v1':'Adults only','mature37_v1':'Subadults and adults'}
def label(panel):
 r=d[d.Panel==panel].iloc[0];return short[r.Run]+' | '+r.Configuration

def save(fig,name,dpi=300):
 for ext in ['pdf','svg','png']:fig.savefig(figdir/(name+'.'+ext),dpi=dpi,bbox_inches='tight',pad_inches=.16)
 plt.close(fig)

def fcolor(x):return '#bdbdbd' if pd.isna(x) else cmap(norm(x))
# Specificity for display is based on the primary broad eligible background, independent of enrichment P values.
bga=pd.read_csv(tab/'all_background_GO_memberships.csv',dtype={'ENTREZID':str});term_size=bga.groupby('GO_ID').ENTREZID.nunique().to_dict()
displays=[]
def network(ax,panel,letter='',title=None):
 rows=d[d.Panel==panel].sort_values('Gene');genes=list(rows.Gene);sub=go[(go.Panel==panel)&(go.Ontology=='BP')&go.GO_ID.notna()]
 sets={term:set(z.Gene)&set(genes) for term,z in sub.groupby('GO_ID')};desc=sub.drop_duplicates('GO_ID').set_index('GO_ID').Description.to_dict()
 candidates=[t for t,g in sets.items() if len(g)>=2 and 10<=term_size.get(t,0)<=500]
 chosen=[];covered=set()
 while candidates and len(chosen)<6:
  t=sorted(candidates,key=lambda t:(-len(sets[t]-covered),-len(sets[t]),term_size.get(t,999999),t))[0]
  if not (sets[t]-covered):break
  chosen.append(t);covered|=sets[t]
  candidates=[x for x in candidates if len(sets[x]&sets[t])/len(sets[x]|sets[t])<.7]
 groups=[(t,desc[t],sets[t]) for t in chosen]
 annotated=set(sub.Gene);rest=(set(genes)&annotated)-covered
 if rest:groups.append(('OTHER','Other annotated BP terms',rest))
 missing=set(genes)-annotated
 if missing:groups.append(('MISSING','No BP annotation in snapshot',missing))
 if not groups:groups=[('MISSING','No BP annotation in snapshot',set(genes))]
 gy=np.linspace(.95,.08,len(genes));ty=np.linspace(.9,.12,len(groups));positions=dict(zip(genes,gy));has_kegg=set(kg[(kg.Panel==panel)&kg.Pathway.notna()].Gene)
 for (term,termname,members),y in zip(groups,ty):
  for gene in sorted(members):ax.plot([.16,.62],[positions[gene],y],color='#B7D0CC',alpha=.65,lw=.8,zorder=1)
  ax.scatter([.62],[y],s=55,c='#0F6B78' if term not in ['OTHER','MISSING'] else '#9b9b9b',marker='D',zorder=3)
  desc_label=textwrap.fill(str(termname),29)
  if term not in ['OTHER','MISSING']:desc_label+='\n'+term
  ax.text(.66,y,desc_label,va='center',fontsize=7.1,color='#233543')
  displays.append({'Panel':panel,'Display_node':term,'Description':termname,'Genes':';'.join(sorted(members)),'Background_annotation_size':term_size.get(term,np.nan)})
 for r,y in zip(rows.itertuples(),gy):
  ax.scatter([.16],[y],s=35,c=[fcolor(r.Expression_log2FC)],edgecolor='#333333',linewidth=.45,marker='o' if r.Gene in has_kegg else 's',zorder=4)
  ax.text(.125,y,r.Gene,ha='right',va='center',fontsize=7.4,fontstyle='italic')
 ax.set(xlim=(-.1,1.5),ylim=(0,1.03));ax.axis('off');ax.set_title((letter+'  ' if letter else '')+(title or 'Gene-to-function context'),loc='left',fontweight='bold',pad=14)
 ax.text(-.1,-.035,'BP = Biological Process. Circle: KEGG assigned; square: no KEGG assignment.\nAll final-panel genes retained; links indicate annotation, not activation.',fontsize=6.8,transform=ax.transAxes,va='top')

def model_plot(ax,panels,mode,genes=None,show_gene_labels=True,title=None):
 rows=d[d.Panel.isin(panels)];genes=genes or sorted(set(rows.Gene));yy=np.arange(len(genes))
 for i,panel in enumerate(panels):
  sub=rows[rows.Panel==panel].set_index('Gene');cfg=d[d.Panel==panel].Configuration.iloc[0];off=(i-(len(panels)-1)/2)*.22
  vals=[sub.loc[g,'Coefficient' if mode=='coefficient' else 'Selection_frequency'] if g in sub.index else np.nan for g in genes]
  ax.scatter(vals,yy+off,s=20,c=cols[cfg],label=cfg,zorder=3)
 ax.set_yticks(yy);ax.set_yticklabels(genes if show_gene_labels else [],fontstyle='italic',fontsize=7);ax.invert_yaxis();ax.grid(axis='x',color='#e9e9e9',lw=.7);ax.set_axisbelow(True)
 if mode=='coefficient':ax.axvline(0,color='#888888',lw=.8);ax.set_xlabel('Conditional coefficient for P(Male)\n(log odds per training-standardized SD)')
 else:ax.set_xlim(-.04,1.04);ax.set_xticks([0,.25,.5,.75,1]);ax.set_xticklabels(['0','25','50','75','100']);ax.set_xlabel('Outer-fit selection frequency (%)')
 if title:ax.set_title(title,loc='left',fontweight='bold')

# Collapse display-only KEGG rows having identical gene membership patterns across both primary panels.
primary=['final48_v2_T2','final48_v2_T3'];pp=paths[paths.Panel.isin(primary)];patterns={}
for pathway,z in pp.groupby('Pathway'):
 pattern=tuple(';'.join(sorted(str(z[z.Panel==p].Genes.iloc[0]).split(';'))) if len(z[z.Panel==p]) else '' for p in primary)
 patterns.setdefault(pattern,[]).append((pathway,z.Description.iloc[0]))
pattern_rows=[]
for pat,items in sorted(patterns.items(),key=lambda v:(next((s for s in v[0] if s),''),v[1][0][0])):
 items=sorted(items);genes=sorted(set(';'.join(pat).split(';'))-{''});name=items[0][1].replace(' - Homo sapiens (human)','')
 pattern_rows.append({'Representative_pathway':items[0][0],'Description':name,'Equivalent_display_pathways':len(items),'All_pathways':';'.join(x[0] for x in items),'All_genes_members':pat[0],'ZP1_excluded_members':pat[1],'Display_gene':';'.join(genes)})
pattern=pd.DataFrame(pattern_rows);pattern.to_csv(tab/'primary_panel_by_pathway_membership_patterns.csv',index=False)
fig=plt.figure(figsize=(17,13));gs=fig.add_gridspec(2,3,width_ratios=[1.5,.75,.75],height_ratios=[1,1.05],wspace=.35,hspace=.5)
network(fig.add_subplot(gs[0,0]),primary[0],'A','All-age final panel: functional annotation')
for j,panel in enumerate(primary):
 ax=fig.add_subplot(gs[0,j+1]);cfg=d[d.Panel==panel].Configuration.iloc[0];column='All_genes_members' if j==0 else 'ZP1_excluded_members'
 for i,r in pattern.iterrows():
  members=str(r[column]).split(';') if r[column] else [];members=[g for g in members if g]
  effect=d[(d.Panel==panel)&d.Gene.isin(members)].Expression_log2FC.mean()
  ax.add_patch(Rectangle((0,i-.35),1,.7,facecolor=fcolor(effect) if members else '#f2f2f2',edgecolor='#cccccc',lw=.5))
  ax.text(.5,i,'; '.join(members) if members else '-',ha='center',va='center',fontsize=8,fontstyle='italic')
  if j==0:
   desc=textwrap.fill(r.Description,27)
   if r.Equivalent_display_pathways>1:desc+=f"\n+ {r.Equivalent_display_pathways-1} identical membership patterns"
   ax.text(-.08,i,desc,ha='right',va='center',fontsize=7.2)
 ax.set(xlim=(0,1),ylim=(len(pattern)-.5,-.7));ax.axis('off');ax.set_title(('B  ' if j==0 else 'C  ')+cfg,loc='left',fontweight='bold',pad=14)
 cc=cov[(cov.Panel==panel)&(cov.Database=='KEGG')].iloc[0]
 ax.text(.5,-.11,f"KEGG assigned: {cc.With_annotation}/{cc.Panel_genes}\nNo KEGG assignment: {cc.Mapped_without_annotation}/{cc.Panel_genes}\nNo pathway contains >1 panel gene",ha='center',va='top',transform=ax.transAxes,fontsize=7.5)
sub=gs[1,:].subgridspec(1,2,wspace=.23);genes=sorted(set(d[d.Panel.isin(primary)].Gene));ax=fig.add_subplot(sub[0,0]);model_plot(ax,primary,'coefficient',genes,title='D  Conditional coefficients and selection recurrence');ax.legend(frameon=False,loc='lower right',fontsize=8)
model_plot(fig.add_subplot(sub[0,1]),primary,'frequency',genes,show_gene_labels=True,title='Selection across 48 outer training fits')
cax=fig.add_axes([.30,.505,.30,.011]);cb=fig.colorbar(cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal');cb.set_label('Site-adjusted expression log2 fold change: Male versus Female',fontsize=8);cb.ax.tick_params(labelsize=7)
fig.suptitle('Functions represented by final predictive panels',fontsize=17,fontweight='bold',y=.99);fig.text(.5,.012,'All-age models | functional memberships are descriptive; coefficients and recurrence are distinct from expression effects.',ha='center',fontsize=9)
save(fig,'Figure_main_final_panel_functional_context',dpi=600)
# Supplementary profiles for all ten panels.
with PdfPages(figdir/'Supplementary_final_panel_profiles.pdf') as pdf:
 for panel in order:
  fig=plt.figure(figsize=(15,8));gs=fig.add_gridspec(1,3,width_ratios=[1.8,1,1],wspace=.5)
  network(fig.add_subplot(gs[0,0]),panel,title='Functional annotation')
  model_plot(fig.add_subplot(gs[0,1]),[panel],'coefficient',title='Conditional coefficients')
  model_plot(fig.add_subplot(gs[0,2]),[panel],'frequency',title='Selection recurrence')
  group=d[d.Panel==panel].Group.iloc[0];fig.suptitle(group+' | '+label(panel),fontsize=14,fontweight='bold');fig.subplots_adjust(top=.86,bottom=.15)
  cbax=fig.add_axes([.30,.05,.30,.012]);fig.colorbar(cm.ScalarMappable(norm=norm,cmap=cmap),cax=cbax,orientation='horizontal',label='Site-adjusted log2FC: Male versus Female')
  pdf.savefig(fig,bbox_inches='tight');fig.savefig(figdir/('Profile_'+panel+'.svg'),bbox_inches='tight');fig.savefig(figdir/('Profile_'+panel+'.png'),dpi=300,bbox_inches='tight');plt.close(fig)
# Coverage: annotation absent versus mapping failure are separate.
fig,axes=plt.subplots(1,4,figsize=(16,7),sharey=True)
for ax,db in zip(axes,['GO_BP','GO_MF','GO_CC','KEGG']):
 c=cov.set_index(['Panel','Database']);arr=np.array([[c.loc[(p,db),k] for k in ['With_annotation','Mapped_without_annotation','Unmapped_or_ambiguous']] for p in order],float);tot=arr.sum(1);left=np.zeros(len(order))
 for j,(name,color) in enumerate([('Annotated','#0F6B78'),('Mapped; no annotation','#c9d6d4'),('Unmapped / ambiguous','#bdbdbd')]):
  width=100*arr[:,j]/tot;ax.barh(np.arange(len(order)),width,left=left,color=color,label=name);left+=width
 for i in range(len(order)):ax.text(1,i,f'{int(arr[i,0])}/{int(tot[i])}',va='center',fontsize=7,color='white' if arr[i,0]/tot[i]>.3 else '#222')
 ax.set_title(db.replace('GO_','GO '));ax.set_xlim(0,100);ax.set_xlabel('Panel genes (%)');ax.set_ylim(len(order)-.5,-.5);ax.set_yticks(np.arange(len(order)));ax.set_yticklabels([label(p) for p in order],fontsize=8)
axes[-1].legend(loc='upper left',bbox_to_anchor=(1.02,1),frameon=False,fontsize=8);fig.suptitle('Mapping and annotation coverage of final panels',fontsize=15);fig.tight_layout();save(fig,'Supplementary_annotation_coverage')
# Enrichment summary uses -log10 minimum FDR, with a visible threshold marker.
mat=en.pivot(index='Panel',columns='Database',values='Min_FDR').reindex(order)[['GO_BP','GO_MF','GO_CC','KEGG']];fig,ax=plt.subplots(figsize=(9,7));im=ax.imshow(-np.log10(np.maximum(mat.to_numpy(),1e-8)),cmap='YlGnBu',vmin=0,vmax=max(2,float(-np.log10(mat.min().min()))));ax.set_xticks(range(4));ax.set_xticklabels(['GO Biological Process','GO Molecular Function','GO Cellular Component','KEGG'],rotation=25,ha='right');ax.set_yticks(range(10));ax.set_yticklabels([label(p) for p in order],fontsize=8)
for i in range(10):
 for j in range(4):
  q=mat.iloc[i,j];ax.text(j,i,f'{q:.3f}'+(' *' if q<.05 else ''),ha='center',va='center',fontsize=8,color='white' if -np.log10(q)>1.4 else '#222')
fig.colorbar(im,ax=ax,label='-log10(minimum BH FDR)');ax.set_title('Final-panel enrichment: complete correction families\n* FDR < 0.05 within panel and ontology/database',fontweight='bold');fig.tight_layout();save(fig,'Supplementary_enrichment_summary')
# Coefficients and recurrence over all 56 distinct genes; missing means not in that final panel.
allgenes=sorted(set(d.Gene));fig,axes=plt.subplots(1,2,figsize=(15,16),sharey=True)
for ax,col,title,cmapname in zip(axes,['Coefficient','Selection_frequency'],['Conditional coefficients','Outer-fit selection recurrence'],['RdBu_r','YlGnBu']):
 m=d.pivot(index='Gene',columns='Panel',values=col).reindex(index=allgenes,columns=order);ar=m.to_numpy();mask=np.ma.masked_invalid(ar);cc=plt.get_cmap(cmapname).copy();cc.set_bad('#eeeeee');mx=np.nanmax(np.abs(ar));im=ax.imshow(mask,aspect='auto',cmap=cc,vmin=-mx if col=='Coefficient' else 0,vmax=mx if col=='Coefficient' else 1)
 ax.set_xticks(range(10));ax.set_xticklabels([label(p) for p in order],rotation=65,ha='right',fontsize=7);ax.set_yticks(range(len(allgenes)));ax.set_yticklabels(allgenes,fontstyle='italic',fontsize=7);ax.set_title(title);fig.colorbar(im,ax=ax,shrink=.55)
fig.suptitle('Final panel membership and fitted model behavior\nGrey: gene absent from that final panel; coefficient units depend on each training cohort SD.',fontsize=13);fig.tight_layout();save(fig,'Supplementary_gene_model_alignment')
# Native KEGG maps: original image and relationships retained, selected boxes overlaid as editable vectors.
selection=pd.read_csv(tab/'selected_supplementary_maps.csv');boxrows=[]
for sel in selection.itertuples():
 panel=sel.Panel;pathway=sel.Pathway;sub=d[d.Panel==panel].copy();entrez={str(int(r.Human_Entrez)):r for r in sub.itertuples() if pd.notna(r.Human_Entrez) and ';' not in str(r.Human_Entrez)}
 xml=ET.parse(out/'maps'/f'{pathway}.xml').getroot();img=Image.open(out/'maps'/f'{pathway}.png').convert('L');fig=plt.figure(figsize=(16,10));ax=fig.add_axes([.02,.12,.74,.78]);ax.imshow(img,cmap='gray',vmin=0,vmax=255);ax.axis('off');shown=set()
 for entry in xml.findall('entry'):
  ids=[v.replace('hsa:','') for v in entry.get('name','').split() if v.startswith('hsa:')];hits=[entrez[v] for v in ids if v in entrez];g=entry.find('graphics')
  if not hits or g is None or 'x' not in g.attrib:continue
  x,y,w,h=[float(g.get(k,0)) for k in ['x','y','width','height']];effect=float(np.mean([r.Expression_log2FC for r in hits]));genes=sorted({r.Gene for r in hits});shown.update(genes)
  ax.add_patch(Rectangle((x-w/2,y-h/2),w,h,facecolor=fcolor(effect),edgecolor='#111111',lw=1.3,zorder=4,hatch='///' if not np.isfinite(effect) else None));ax.text(x,y,' / '.join(genes),ha='center',va='center',fontsize=4.7,color='#111',zorder=5)
  boxrows.append({'Panel':panel,'Pathway':pathway,'Entry_ID':entry.get('id'),'All_human_Entrez_in_box':';'.join(ids),'Matched_panel_genes':';'.join(genes),'Expression_mean_log2FC':effect,'Total_human_gene_IDs_in_box':len(ids),'Selected_gene_IDs_in_box':len(hits)})
 expected=set(str(sel.Genes).split(';'));missing=expected-shown
 if missing:print('Current KEGG diagram lacks expected frozen-snapshot genes:',panel,pathway,missing,flush=True)
 genes=sorted(shown);a=fig.add_axes([.80,.57,.18,.26]);model_plot(a,[panel],'coefficient',genes,title='Conditional contribution');b=fig.add_axes([.80,.22,.18,.25]);model_plot(b,[panel],'frequency',genes,title='Outer-fit recurrence')
 fig.suptitle('Exploratory maturity-stratified analyses | '+label(panel)+'\n'+str(sel.Description).replace(' - Homo sapiens (human)','')+' | '+pathway,fontsize=14,fontweight='bold')
 cax=fig.add_axes([.12,.10,.50,.015]);fig.colorbar(cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal',label='Site-adjusted expression log2 fold change: Male versus Female')
 fig.text(.02,.018,'Human-symbol proxies; no validated crocodilian orthology. Native KEGG relationships retained. Coloured boxes highlight selected genes only.\nFor multi-gene boxes, colour is the mean effect of selected matched genes; other genes in the box are not measured by this overlay. Grey hatch = unavailable estimate.\nKEGG map copyright Kanehisa Laboratories; retrieved 10 December 2026. Original image is raster; highlights and companion plots are editable vectors.',fontsize=7.5)
 save(fig,'Supplementary_KEGG_'+panel+'_'+pathway,dpi=300)
pd.DataFrame(boxrows).to_csv(tab/'KEGG_display_box_audit.csv',index=False)
pd.DataFrame(displays).drop_duplicates(['Panel','Display_node']).to_csv(tab/'display_GO_terms.csv',index=False)
(out/'captions/display_rules.json').write_text(json.dumps({'GO_display':'GO BP terms covering >=2 final genes and 10-500 global eligible-background genes; greedy uncovered-gene coverage, then selected coverage, smaller background size, GO ID; remove term pairs with selected-gene Jaccard >=0.7; at most 6 terms. Remaining annotated genes connect to a labelled summary bucket; genes without BP annotation remain visible. No P-value used for display choice.','KEGG_primary_display':'Identical membership patterns across primary panels are collapsed for display only; representative lowest pathway ID, all pathway IDs retained in plotting table. All individual pathways remain in complete membership tables.','Expression_common_scale':[-float(limit),float(limit)],'Expression_near_zero_definition':'|log2FC|<0.1 is labelled near zero in integrated table; numerical colour scale remains continuous. Missing estimates use grey hatch and are never replaced by zero.','Colours':cols,'Font':'Arial; SVG text editable; PDF embedded TrueType; primary PNG 600 dpi; supplementary PNG 300 dpi.'},indent=2))
print('FIGURES COMPLETE',flush=True)
