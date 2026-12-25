from pathlib import Path
import sys,json,math,itertools,shutil,os
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/croc_development_mpl')
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
out=Path(sys.argv[1]).resolve();src=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else None;figdir=out/'02_Figures';tables=out/'03_Tables'
p=pd.read_csv(tables/'ORDINATION_COORDINATES.tsv',sep='\t');prov=pd.read_csv(tables/'ORDINATION_MODEL_PROVENANCE.tsv',sep='\t')
stages=['Juvenile','Sub-adult','Adult'];blocks=['RNA','MET','POP'];markers={'RNA':'o','MET':'s','POP':'^'}
pal={'Juvenile':{'RNA':'#904712','MET':'#DC9B5F','POP':'#B96A27'},'Sub-adult':{'RNA':'#005282','MET':'#64AAD8','POP':'#0072B2'},'Adult':{'RNA':'#624277','MET':'#B199C7','POP':'#835B9C'}}
plt.rcParams.update({'font.family':'Arial','font.size':10,'axes.titlesize':11,'axes.labelsize':10,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
ellipses=[];centroids=[];limits=[];artifact_limits=[]
def ellipse(z,level=.68):
 xy=z[['X','Y']].to_numpy();n=len(xy)
 if n<2:return None,0
 C=np.cov(xy.T,ddof=1);e,v=np.linalg.eigh(C);rank=int((e>max(0,e[-1])*1e-10).sum())
 if n<4 or rank!=2:return None,rank
 t=np.linspace(0,2*np.pi,181);unit=np.column_stack([np.cos(t),np.sin(t)]);curve=unit @ (v @ np.diag(np.sqrt(e))).T*math.sqrt(-2*math.log(1-level))+xy.mean(0)
 return curve,rank

def window(model,combined=None):
 if model=='MCIA_global_35':
  old=pd.read_csv(tables/'FROZEN_GLOBAL_DISPLAY_LIMITS.tsv',sep='\t');z=old[old.Panel=='Full space'].iloc[0];return (z.X_min,z.X_max),(z.Y_min,z.Y_max)
 if model in ['MCIA_global_34','MCIA_withinSite_34']:
  z=pd.read_csv(tables/'ORIGINAL_APPROVED_SHARED_AXES_LIMITS.tsv',sep='\t').iloc[0];return (z.X_min,z.X_max),(z.Y_min,z.Y_max)
 z=p[p.Model.isin(combined or [model])];xy=[z[['X','Y']].to_numpy()]
 for _,a in z.groupby(['Model','Stage','Block']):
  e,_=ellipse(a)
  if e is not None:xy.append(e)
 a=np.vstack(xy);lo=a.min(0);hi=a.max(0);middle=(lo+hi)/2;radius=max(hi-lo)*.55
 return (middle[0]-radius,middle[0]+radius),(middle[1]-radius,middle[1]+radius)

def draw(ax,model,stage=None,lim=None,record=True):
 z=p[p.Model==model];z=z[z.Stage==stage] if stage else z
 ax._ordination_model=model;ax._stage_facet=stage or 'All recorded stages'
 ax.axhline(0,lw=.7,color='#555555');ax.axvline(0,lw=.7,color='#555555');cs=[]
 for (sg,block),a in z.groupby(['Stage','Block'],sort=False):
  color=pal[sg][block];cx,cy=a[['X','Y']].mean();cs.append((sg,block,cx,cy));curve,rank=ellipse(a)
  if record:
   centroids.append({'Model':model,'Stage':sg,'Block':block,'N':len(a),'X':cx,'Y':cy})
   ellipses.append({'Model':model,'Stage':sg,'Block':block,'N':len(a),'Covariance_rank':rank,'Eligible':curve is not None,'Level':.68,'Convention':'Descriptive covariance/data ellipse; not centroid confidence region','Style':'dashed' if len(a)<=6 else 'solid'})
  for row in a.itertuples():ax.plot([row.X,cx],[row.Y,cy],color=color,lw=.45,alpha=.45,zorder=1)
  if curve is not None:ax.plot(curve[:,0],curve[:,1],c=color,lw=.9,ls='--' if len(a)<=6 else '-',alpha=.8,zorder=2)
  ax.scatter(a.X,a.Y,s=15,c=color,marker=markers[block],alpha=.75,linewidth=.4,edgecolor=color,zorder=3)
  ax.scatter([cx],[cy],s=95,c=color,marker=markers[block],edgecolor='#222222',lw=.8,zorder=5)
 for sg in stages:
  cc=[v for v in cs if v[0]==sg]
  for a,b in itertools.combinations(cc,2):ax.plot([a[2],b[2]],[a[3],b[3]],color='#222222',lw=.9,zorder=4)
 xlim,ylim=lim or window(model);ax.set_xlim(xlim);ax.set_ylim(ylim);ax.set_aspect('equal',adjustable='box');ax.grid(color='#e2e2e2',lw=.5);ax.set_axisbelow(True)
 if record:limits.append({'Model':model,'Facet':stage or 'All recorded stages','X_min':xlim[0],'X_max':xlim[1],'Y_min':ylim[0],'Y_max':ylim[1]})
 typ='PC' if model.startswith('RNA_PCA') else 'CIA axis ' if model.startswith('CIA') else 'MCIA axis '
 ax.set_xlabel(typ+'1'+(' (frozen units)' if not model.startswith('RNA_PCA_rlog') else ' (new descriptive fit)'));ax.set_ylabel(typ+'2')

def legend(fig,note,blocks_present,counts=None):
 handles=[Line2D([],[],color=pal[s]['RNA'],marker='o',ls='',label=(s+f' (n={counts[s]})' if counts else s)) for s in stages]+[Line2D([],[],color='#444444',marker=markers[b],ls='',label=b) for b in blocks_present]
 fig.legend(handles=handles,ncol=len(handles),loc='lower center',bbox_to_anchor=(.5,.07),frameon=False,fontsize=9)
 fig.text(.5,.018,note,ha='center',va='bottom',fontsize=8)

def save(fig,name):
 for i,ax in enumerate(fig.axes):
  if hasattr(ax,'_ordination_model'):
   xl=ax.get_xlim();yl=ax.get_ylim();artifact_limits.append({'Figure':name,'Model':ax._ordination_model,'Facet':ax._stage_facet,'Axis_index':i,'X_min':xl[0],'X_max':xl[1],'Y_min':yl[0],'Y_max':yl[1]})
 for ext in ['pdf','svg','png']:fig.savefig(figdir/(name+'.'+ext),dpi=600,bbox_inches='tight',pad_inches=.15)
 plt.close(fig)

def facets(model,name,title,subtitle):
 fig,ax=plt.subplots(1,3,figsize=(15,6.3));lim=window(model);z=p[p.Model==model]
 for i,(a,stage) in enumerate(zip(ax,stages)):
  draw(a,model,stage,lim);n=z[z.Stage==stage].Sample.nunique();a.set_title(f'{chr(65+i)}  {stage} (n = {n})',fontweight='bold')
 fig.suptitle(title,fontsize=15,fontweight='bold',y=.98);fig.text(.5,.91,subtitle,ha='center',fontsize=10);fig.subplots_adjust(top=.82,bottom=.23,wspace=.25)
 legend(fig,'Same frozen axes and limits across stage facets; no jitter. Small symbols: individual block projections; large symbols: group-block centroids.\n68% descriptive data ellipses; black lines link block centroids. Stage is a length-based class, not confirmed reproductive maturity.',[b for b in blocks if b in set(z.Block)])
 save(fig,name)
# Original Sx copied byte-for-byte, not silently replaced by a 35-animal plot.
for ext in ['pdf','svg','png']:shutil.copy2(figdir/('Recovered_Approved_MCIA_Stage_Sex_Ellipses68.'+ext),figdir/('Figure_Sx_Approved_WithinSite_MCIA34.'+ext))
facets('MCIA_global_35','Figure_Sx35_Global_MCIA_Developmental_Context','Integrated developmental context: global RNA-MET-POP MCIA','35 matched wild animals, including ANIMAL_031_TOKEN; Method A draw 1, lambda1; native saved coordinates')
facets('CIA_Global_35','Figure_Sy_Molecular_CIA_Developmental_Context','Molecular developmental context: frozen RNA-MET CIA','The axes were constructed without POPs; 35 matched animals; all stages share one frozen fit')
# Equivalent within-Site molecular view, same 35 animals, common display limits across both models.
fig,axes=plt.subplots(2,3,figsize=(15,11));lim=window('CIA_Global_35',['CIA_Global_35','CIA_Within_Site_35'])
for i,model in enumerate(['CIA_Global_35','CIA_Within_Site_35']):
 for j,sg in enumerate(stages):
  draw(axes[i,j],model,sg,lim);n=p[(p.Model==model)&(p.Stage==sg)].Sample.nunique();axes[i,j].set_title(f'{"Global" if i==0 else "Within Site"} | {sg}, n={n}')
fig.suptitle('RNA-MET CIA: global and Site-adjusted developmental context',fontsize=15,fontweight='bold');fig.subplots_adjust(top=.91,bottom=.15,wspace=.25,hspace=.35);legend(fig,'Identical 35 sample IDs. Both are frozen molecular-only fits; no POPs. Axes from separate fits are not numerically interchangeable.\nSame window across facets; no Procrustes alignment, jitter, stage-specific fitting or panel-specific rescaling.', ['RNA','MET']);save(fig,'Sensitivity_CIA_Global_vs_WithinSite35')
# RNA-only requested views: source-frozen 35 and independent new 48 fit; axes explicitly distinguished.
fig,axes=plt.subplots(1,2,figsize=(13,7.4))
for a,model,title in zip(axes,['RNA_PCA_frozen_35','RNA_PCA_rlog_48'],['A  Matched subset (n = 35): frozen blind-VST PCA','B  ZP1 wild known-sex cohort (n = 48): new QC-rlog PCA']):
 draw(a,model);a.set_title(title,fontweight='bold',fontsize=10)
 axesinfo=prov[prov.Model==model].Axes.iloc[0];a.text(.5,-.19,axesinfo+'\n'+('Recorded stages: J=11, S=7, A=17' if model.endswith('_35') else 'Recorded stages: J=11, S=13, A=24'),transform=a.transAxes,ha='center',fontsize=8)
fig.suptitle('Transcriptomic developmental context',fontsize=15,fontweight='bold');fig.subplots_adjust(top=.86,bottom=.25,wspace=.32);legend(fig,'RNA only; unsupervised genome-wide QC features, no sex-predictive gene panel. Separate fits/transformations: numerical axes cannot be compared.\nEllipses are descriptive data ellipses; recorded developmental classes are body-length proxies.', ['RNA']);save(fig,'Figure_Sz_RNA_Developmental_Context')
# Harmonized frozen ZP1 transformation sensitivity, while still fitting separate PCA cohort axes.
fig,axes=plt.subplots(1,2,figsize=(13,7.2))
for a,model,title in zip(axes,['RNA_PCA_rlog_35','RNA_PCA_rlog_48'],['A  Matched 35 animals','B  Wild known-sex 48 animals']):draw(a,model);a.set_title(title,fontweight='bold')
fig.suptitle('RNA PCA sensitivity using the same frozen ZP1 QC-rlog transformation',fontsize=14,fontweight='bold');fig.subplots_adjust(top=.86,bottom=.22,wspace=.3);legend(fig,'Same established gene universe and transformation; separate PCA membership/axes. No sex-selected genes or supervised stage labels.\nNB32 is present in the matched 35 and excluded from the 48 known-sex cohort.', ['RNA']);save(fig,'Sensitivity_RNA_QC_Rlog35_vs48')
# Combined alternative: each level of integration shown regardless of apparent separation.
fig,axes=plt.subplots(1,3,figsize=(17,7))
for a,model,title in zip(axes,['RNA_PCA_frozen_35','CIA_Global_35','MCIA_global_35'],['A  RNA only: frozen PCA','B  RNA-MET: frozen CIA','C  RNA-MET-POP: frozen MCIA']):draw(a,model);a.set_title(title,fontweight='bold',fontsize=11)
fig.suptitle('Complementary developmental views of the same 35 matched animals',fontsize=15,fontweight='bold');fig.subplots_adjust(top=.85,bottom=.24,wspace=.28);legend(fig,'Each panel has its own fitted coordinate system and native units. Shared stage colours do not imply interchangeable numerical axes.\nAll views retained without choosing the strongest-looking separation; 68% ellipses describe data dispersion, not confidence in group centroids.', ['RNA','MET','POP'],counts={'Juvenile':11,'Sub-adult':7,'Adult':17});save(fig,'Figure_Combined_RNA_CIA_MCIA_Developmental_Context')
# Recreate matched 34-animal global/adjusted MCIA comparison from native fit coordinates.
fig,axes=plt.subplots(2,3,figsize=(15,11));lim=window('MCIA_global_34')
for i,model in enumerate(['MCIA_global_34','MCIA_withinSite_34']):
 for j,sg in enumerate(stages):draw(axes[i,j],model,sg,lim);axes[i,j].set_title(f'{"Global" if i==0 else "Within Site"} | {sg}')
fig.suptitle('MCIA Site-adjustment sensitivity: the same 34 recorded-sex animals',fontsize=15,fontweight='bold');fig.subplots_adjust(top=.91,bottom=.16,wspace=.25,hspace=.35);legend(fig,'Both archived fits exclude ANIMAL_031_TOKEN. Native model axes preserved; identical display limits, no jitter or stage-specific refitting.\nThis new stage-coloured comparison is distinct from the byte-identical recovered approved sex-coloured figure.', ['RNA','MET','POP']);save(fig,'Sensitivity_MCIA_Global_vs_WithinSite34')
pd.DataFrame(ellipses).drop_duplicates(['Model','Stage','Block']).to_csv(tables/'NEW_DESCRIPTIVE_ELLIPSE_AUDIT.tsv',sep='\t',index=False);pd.DataFrame(centroids).drop_duplicates(['Model','Stage','Block']).to_csv(tables/'GROUP_BLOCK_CENTROIDS.tsv',sep='\t',index=False);pd.DataFrame(artifact_limits).to_csv(tables/'FIGURE_AXIS_LIMITS.tsv',sep='\t',index=False)
comparison=[]
for model,z in p.groupby('Model',sort=False):
 counts=z.drop_duplicates('Sample').Stage.value_counts();comparison.append({'Model':model,'N':z.Sample.nunique(),'Juveniles':counts.get('Juvenile',0),'Subadults':counts.get('Sub-adult',0),'Adults':counts.get('Adult',0),'Blocks':';'.join(b for b in blocks if b in set(z.Block)),'Original_coordinates':not model.startswith('RNA_PCA_rlog'),'New_fit':model.startswith('RNA_PCA_rlog'),'POPs_in_axes':model.startswith('MCIA'),'Axis_comparability':'Only within the same fitted ordination; stages never fitted separately'})
pd.DataFrame(comparison).to_csv(tables/'FIGURE_COMPARISON.tsv',sep='\t',index=False)
print('DEVELOPMENTAL FIGURES COMPLETE: recovered original plus three candidate layouts, combined alternative and prespecified sensitivities')
