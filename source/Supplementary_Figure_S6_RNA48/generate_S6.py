from pathlib import Path
import os,re,math
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/s6_mpl')
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parents[1]; out=Path(__file__).resolve().parent
src=root/'Supplementary_Developmental_Context/03_Tables'
p=pd.read_csv(src/'ORDINATION_COORDINATES.tsv',sep='\t'); z=p[p.Model=='RNA_PCA_rlog_48'].copy()
assert z.Sample.nunique()==48 and len(z)==48
colors={'Juvenile':'#904712','Sub-adult':'#005282','Adult':'#624277'}
assert z.Stage.value_counts().to_dict()=={'Adult':24,'Sub-adult':13,'Juvenile':11}
prov=pd.read_csv(src/'ORDINATION_MODEL_PROVENANCE.tsv',sep='\t'); axes=prov.loc[prov.Model=='RNA_PCA_rlog_48','Axes'].iloc[0]; pct=re.findall(r'PC[12]\s+([\d.]+)%',axes); assert len(pct)==2,axes
plt.rcParams.update({'font.family':'Arial','font.size':11,'pdf.fonttype':42,'svg.fonttype':'none'})
fig,ax=plt.subplots(figsize=(7.2,7.5)); fig.subplots_adjust(left=.17,right=.95,bottom=.19,top=.89)
ax.axhline(0,color='#555555',lw=.7);ax.axvline(0,color='#555555',lw=.7);allxy=[z[['X','Y']].to_numpy()]
for sg,c in colors.items():
 a=z[z.Stage==sg];xy=a[['X','Y']].to_numpy();mean=xy.mean(0);e,v=np.linalg.eigh(np.cov(xy.T,ddof=1));t=np.linspace(0,2*np.pi,181);curve=np.column_stack([np.cos(t),np.sin(t)])@(v@np.diag(np.sqrt(e))).T*math.sqrt(-2*math.log(.32))+mean;allxy.append(curve)
 for x,y in xy:ax.plot([x,mean[0]],[y,mean[1]],color=c,lw=.45,alpha=.45,zorder=1)
 ax.plot(curve[:,0],curve[:,1],color=c,lw=.9,alpha=.8)
 ax.scatter(xy[:,0],xy[:,1],s=22,c=c,alpha=.75,edgecolor=c,lw=.4,zorder=3)
 ax.scatter(*mean,s=95,c=c,edgecolor='#222222',lw=.8,zorder=5)
arr=np.vstack(allxy);mid=(arr.min(0)+arr.max(0))/2;r=max(arr.max(0)-arr.min(0))*.55
ax.set_xlim(mid[0]-r,mid[0]+r);ax.set_ylim(mid[1]-r,mid[1]+r);ax.set_aspect('equal');ax.grid(color='#e2e2e2',lw=.5);ax.set_axisbelow(True)
ax.set_xlabel(f'PC1 ({pct[0]}%)');ax.set_ylabel(f'PC2 ({pct[1]}%)');ax.set_title('RNA-only developmental context\n48 wild individuals of known sex',fontweight='bold',pad=14)
handles=[Line2D([],[],color=c,marker='o',ls='',label=f'{s.replace("Sub-adult","Subadult")} (n = {sum(z.Stage==s)})') for s,c in colors.items()]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.08),ncol=3,frameon=False,fontsize=10)
fig.text(.5,.035,'Small circles: individuals; large circles: class centroids\n68% descriptive data ellipses; classes defined by body length',ha='center',fontsize=9)
for ext in ['pdf','svg','png']:fig.savefig(out/f'Supplementary_Figure_S6_RNA48.{ext}',dpi=600,bbox_inches='tight',pad_inches=.15)
fig.savefig(out/'S6_preview.png',dpi=130,bbox_inches='tight');plt.close(fig)
z.to_csv(out/'S6_PCA_coordinates.tsv',sep='\t',index=False)
res=pd.read_csv(src/'DEVELOPMENTAL_CONTEXT_RESULTS.tsv',sep='\t');res[res.Response=='RNA_rlog_48'].to_csv(out/'S6_full_expression_tests.tsv',sep='\t',index=False)
(out/'Supplementary_Figure_S6_caption.txt').write_text('Supplementary Figure S6. RNA-only developmental context in the wild known-sex cohort.\n\nPrincipal component analysis of the established quality-control rlog expression matrix for 48 wild Crocodylus moreletii individuals of known sex, comprising 11 juveniles, 13 subadults and 24 adults. Nonconstant genes were retained and expression was centered without gene-wise variance scaling. Colors indicate length-defined developmental classes, which were not used to construct the PCA. Small circles represent individuals, large circles indicate class centroids, and connecting lines join individuals to their class centroid. Ellipses represent 68% descriptive data-dispersion contours rather than confidence regions for group centroids. Axis labels indicate the percentage of variance explained. The displayed PCA was not residualized for Site or Sex. Separate PERMANOVA tests used the full expression response, yielding partial R² = 0.071 and P = 0.040 before adjustment and partial R² = 0.046 and P = 0.550 after adjustment for Site and Sex. Tests used 4,999 permutations, unrestricted before adjustment and restricted within Site after adjustment. The unadjusted result had BH-adjusted P = 0.161 across the original 16-test exploratory association family; complete results and the original correction-family scope are retained in the accompanying source table and provenance note. The developmental classes are morphometric proxies rather than direct measurements of reproductive maturity. This descriptive analysis does not establish a cause of cohort-dependent predictive performance.\n')
(out/'PROVENANCE.txt').write_text('Standalone export of saved RNA_PCA_rlog_48 coordinates (panel B of Figure_Sz_RNA_Developmental_Context). No PCA or predictive model refitted. Original source package unchanged. Original stage colors, centroid links and 68% covariance ellipses retained. Axis percentages taken from model provenance. Source table retains all four RNA48 full-response tests and BH values from the original 16-test family, which also included matched-subset and RNA–metabolite analyses; no multiplicity correction was recalculated for this export.\n')
print(axes)
