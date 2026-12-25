from pathlib import Path
import os,shutil,json
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/s6_mpl')
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
r=Path(__file__).resolve().parents[1];o=Path(__file__).resolve().parent;s=r/'final_panel_functional_analysis_2026-12-10'
d=pd.read_csv(s/'tables/final_panels_expression_coefficients.csv');d=d[d.Run.str.contains('mature37')].copy();assert len(d)==33 and d.Gene.nunique()==28
# Conservative evidence extraction: short original paraphrases; no quotations.
E={
'IRF5':('S','Human pDCs; female-higher IRF5; estrogen-linked regulation','https://pmc.ncbi.nlm.nih.gov/articles/PMC4654231/','Immune cells, not scute; female-higher in our cohort as well.'),
'IL13RA1':('S','Human B-cell models; sex-biased transcription depends on ancestry/disease','https://pmc.ncbi.nlm.nih.gov/articles/PMC7617988/','Primate-specific isoform mechanism; cannot transfer to crocodiles. Direction varies; no universal concordance claim.'),
'RNF208':('S','Rock bream gonads; ovary-higher expression','https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2021.791179/full','Fish gonadal expression, not peripheral-tissue validation.'),
'ATP6V0C':('S','Mouse osteoclast precursors; knockdown removes sex difference in osteoclast formation','https://doi.org/10.1002/jbmr.4270','Sex-dependent phenotype; do not equate with a universal female/male expression direction.'),
'ZP1':('R','Egg-coat assembly and female infertility; chicken/mouse/human structural context','https://doi.org/10.1038/s41467-019-10931-5','Reproductive function, not evidence of a scute mechanism.'),
'CFAP44':('R','Human sperm defects; male mouse infertility, female knockout fertility retained','https://pubmed.ncbi.nlm.nih.gov/28552195/','Sex-specific reproductive phenotype, not evidence of scute spermatogenesis.'),
'BBS7':('R','Mouse knockout; male infertility and abnormal sperm flagellar axonemes','https://pubmed.ncbi.nlm.nih.gov/23572516/','Ciliary/reproductive phenotype, not male-biased scute expression evidence.'),
'ESCO2':('R','Mouse oocyte spindle/checkpoint functions and male meiotic cohesion','https://pubmed.ncbi.nlm.nih.gov/28934466/ ; https://pubmed.ncbi.nlm.nih.gov/32051254/','Functions in both sexes; not a female-specific gene. Male-higher point estimate here.'),
'INSR':('R','Combined Insr/Igf1r loss disrupts XX/XY gonadal differentiation in mice','https://pmc.ncbi.nlm.nih.gov/articles/PMC3536656/','Combined-receptor perturbation; not INSR-only necessity or posthatching scute mechanism.'),
'ST8SIA5':('C','TLR2-deficient mouse brain; genotype-dependent sex-associated transcript differences','https://www.nature.com/articles/s42004-025-01766-x','Perturbation-specific; no universal baseline direction or scute extrapolation.'),
'DENND3':('C','Human sex-stratified methylation associations with recurrent venous thrombosis','https://www.jthjournal.org/article/S1538-7836(25)00010-8/fulltext','Epigenetic disease-risk association, not sex-biased transcript expression.'),
'EPAS1':('C','Human renal-cancer variants with sex-specific risk associations','https://pmc.ncbi.nlm.nih.gov/articles/PMC6777615/','Genetic disease-risk association; not a general dimorphic expression claim.'),
'WRN':('C','Sex differences in clinical presentation of Werner syndrome','https://pmc.ncbi.nlm.nih.gov/articles/PMC11503585/','Disease phenotype, not direct sex-biased expression evidence.'),
'EFNA4':('C','Sex-factor-related adipose expression context in mouse tissue-regulation study','https://genome.cshlp.org/content/early/2022/04/08/gr.275965.121.full.pdf','Tissue/hormone/chromosome context; not a conserved scute mechanism.'),
'LAMTOR3':('S','Human hippocampus; reported sex-associated expression in factorial microarray analysis','https://www.frontiersin.org/journals/aging-neuroscience/articles/10.3389/fnagi.2016.00229/full','Do not assert direction concordance; brain and age context differ.'),
'UBA5':('A','Human spermatid expression-cluster annotation','https://v21.proteinatlas.org/ENSG00000081307-UBA5/single+cell+type','Atlas resource only; clustering is not an experimental reproductive function or sex comparison.'),
'TBCC':('P','Painted turtle blood; female-biased gene highlighted in preprint','https://pmc.ncbi.nlm.nih.gov/articles/PMC12687789/','Preprint; not independently verified orthology. Keep separate from peer-reviewed evidence.'),
}
codes=['S','R','C','A','P','U']; labels=['Sex comparison / sex-dependent phenotype','Experimental reproductive function','Other sex-associated context','Atlas annotation only','Preprint evidence','No specific evidence established in this review']
rows=[]
for g in sorted(d.Gene.unique()):
 z=d[d.Gene==g];x=z.iloc[0];code,claim,url,limit=E.get(g,('U','No gene-specific dimorphism/reproductive claim established by this targeted review.','','Search coverage is finite; this is not evidence of absence. General GO/KEGG annotation retained.'))
 rows.append(dict(Gene=g,All_genes=any(z.Configuration=='All genes'),ZP1_excluded=any(z.Configuration=='ZP1 excluded'),Expression_log2FC=x.Expression_log2FC,Expression_FDR=x.Expression_FDR,Evidence_code=code,Claim=claim,Source=url,Limit=limit))
t=pd.DataFrame(rows)
ref_urls=[]
for urls in t.Source:
 for url in urls.split(' ; '):
  if url and url not in ref_urls:ref_urls.append(url)
t['Reference_numbers']=[', '.join(str(ref_urls.index(u)+1) for u in urls.split(' ; ') if u) for urls in t.Source]
(o/'S7_reference_urls.json').write_text(json.dumps(ref_urls,indent=2))
t.to_csv(o/'S7_gene_evidence_review.csv',index=False);d.to_csv(o/'S7_33_gene_model_entries.csv',index=False)
# Keep complete approved annotation rows for this exact gene union and cohort.
for name in ['final_panel_gene_GO_memberships_complete.csv','final_panel_gene_KEGG_memberships_complete.csv']:
 a=pd.read_csv(s/'tables'/name);a.to_csv(o/name,index=False)
plt.rcParams.update({'font.family':'Arial','font.size':9,'pdf.fonttype':42,'svg.fonttype':'none'})
fig=plt.figure(figsize=(15,12));gs=fig.add_gridspec(1,4,width_ratios=[1,1.3,2.6,6.5],left=.08,right=.99,top=.89,bottom=.18,wspace=.14);axes=[fig.add_subplot(gs[0,i]) for i in range(4)]
N=len(t); yy=np.arange(N)
axes[0].imshow(t[['All_genes','ZP1_excluded']].values.astype(int),aspect='auto',cmap=ListedColormap(['#eeeeee','#167b86']),vmin=0,vmax=1);axes[0].set_yticks(yy,t.Gene,fontstyle='italic');axes[0].set_xticks([0,1],['All genes','ZP1 excluded'],rotation=65,ha='right');axes[0].set_title('A  Final panels\n17 / 16 genes',fontweight='bold')
axes[1].barh(yy,t.Expression_log2FC,color=['#2166ac' if v<0 else '#b2182b' for v in t.Expression_log2FC]);axes[1].axvline(0,c='#555',lw=.7)
for i,x in t.iterrows():
 if x.Expression_FDR<.05:axes[1].text(x.Expression_log2FC+(.08 if x.Expression_log2FC>0 else -.08),i,'*',ha='left' if x.Expression_log2FC>0 else 'right',va='center')
axes[1].set_xlim(-3.6,2.7);axes[1].set_xlabel('log2 fold change\nMale versus Female');axes[1].set_title('B  Scute expression\nSite-adjusted; n = 37',fontweight='bold')
mat=np.zeros((N,6));
for i,c in enumerate(t.Evidence_code):mat[i,codes.index(c)]=1
axes[2].imshow(mat,aspect='auto',cmap=ListedColormap(['#f2f2f2','#69518c']),vmin=0,vmax=1);axes[2].set_xticks(range(6),codes);axes[2].set_title('C  External evidence\nCategories are not confidence scores',fontweight='bold')
for i,c in enumerate(t.Evidence_code):axes[2].text(codes.index(c),i,c,color='white',ha='center',va='center',fontsize=8)
axes[3].set_title('D  Species, tissue and evidence scope [references]',fontweight='bold',loc='left');axes[3].set_xlim(0,1)
import textwrap
for i,row in t.iterrows():axes[3].text(0,i,textwrap.fill(row.Claim + (' ['+row.Reference_numbers+']' if row.Reference_numbers else ''),92),va='center',fontsize=8)
for ax in axes[1:]:ax.set_ylim(N-.5,-.5);ax.set_yticks([])
axes[3].axis('off')
fig.suptitle('Reported sex-associated and reproductive context of the final subadult–adult panels',fontsize=15,fontweight='bold',y=.97)
fig.text(.08,.035,'S: sex comparison/phenotype; R: reproductive function; C: other sex-associated context; A: atlas; P: preprint; U: not established in targeted review.\n* Expression FDR < 0.05 in the existing cohort-wide gene-testing family; post-selection interpretation is exploratory.\nExternal findings are species- and tissue-specific; reproductive function does not establish dimorphism in crocodile scutes.\nBracketed numbers identify sources listed on the reference sheet and in the caption TXT.',fontsize=10)
for ext in ['pdf','svg','png']:fig.savefig(o/f'Supplementary_Figure_S7_Mature_Panel_Evidence.{ext}',dpi=600,bbox_inches='tight',pad_inches=.15)
fig.savefig(o/'S7_preview.png',dpi=120,bbox_inches='tight');plt.close(fig)
(o/'Supplementary_Figure_S7_caption.txt').write_text('Supplementary Figure S7. Reported sex-associated and reproductive context of the final subadult–adult panels.\n\n(A) Membership of the 28 distinct genes in the final All genes (17 genes) and ZP1-excluded (16 genes) panels fitted in 37 known-sex wild subadults and adults (17 females, 20 males). Filled cells indicate membership. (B) Existing cohort-matched, Site-adjusted Male-versus-Female DESeq2 expression estimates; blue denotes female-higher and red male-higher expression. Asterisks denote BH-adjusted P < 0.05 in the original cohort-wide gene-testing family; these are exploratory post-selection summaries. (C–D) Targeted literature assessment distinguishes a reported sex comparison or sex-dependent phenotype (S), experimental reproductive function (R), other sex-associated contexts such as disease-risk or perturbation studies (C), atlas-only annotation (A), preprint evidence (P), and no specific claim established in this review (U). Categories describe the evidence used for each row, not a quantitative confidence hierarchy or exhaustive absence of other evidence. Both male and female reproductive functions can occur within R. The accompanying table provides source links, species/tissue scope and interpretation limits. Human-symbol annotation proxies do not validate crocodilian orthology. External evidence does not establish a mechanism in caudal scutes, and selection does not imply significant differential expression. No predictive models were refitted.\n')
# S8 native maps retained exactly, with corrected scope in accompanying caption.
for trial,pathway in [('T2','hsa04110'),('T3','hsa04010')]:
 for ext in ['pdf','svg','png']:
  a=s/'figures'/f'Supplementary_KEGG_mature37_v1_{trial}_{pathway}.{ext}';shutil.copy2(a,o/f'S8_{"A_Cell_cycle" if trial=="T2" else "B_MAPK"}.{ext}')
(o/'Supplementary_Figure_S8_caption.txt').write_text('Supplementary Figure S8. KEGG context of selected genes in the final subadult–adult panels (two sheets).\n\n(A) Human cell-cycle map hsa04110 showing ANAPC1 and ESCO2 from the final All genes panel. (B) Human MAPK signaling map hsa04010 showing EFNA4, INSR and LAMTOR3 from the final ZP1-excluded panel. Native map relationships and previously generated cohort-matched expression overlays are retained. Colors show Site-adjusted Male-versus-Female expression log2 fold changes, rather than pathway activation; companion plots show conditional coefficients and outer-fit selection frequencies. No mapped selected gene in these two maps passes expression FDR < 0.05 in the cohort-wide contrast. ESCO2 has experimentally demonstrated meiotic roles in mouse oocytes and spermatocytes (PMIDs 28934466 and 32051254). INSR/IGF1R perturbation studies link insulin-family signaling to mouse gonadal differentiation (PMC3536656), while LAMTOR3 has reported sex-associated expression in human hippocampus (doi:10.3389/fnagi.2016.00229). General MAPK sex-determination evidence concerns the MAP3K4/p38 branch (doi:10.1371/journal.pbio.1000196), not direct evidence that the selected EFNA4/INSR/LAMTOR3 nodes drive that branch or sex determination in crocodiles. ANAPC1 is not assigned a dimorphic function from its cell-cycle membership alone. Neither pathway is significantly enriched in these panels. The maps are exploratory functional context; they do not demonstrate pathway-wide dimorphism in scutes. Human-proxy mappings do not validate orthology. Original KEGG PNG/KGML retrieved 10 December 2026; native raster background copyright Kanehisa Laboratories. Existing publication-permission requirements remain applicable.\n')
print(t.Evidence_code.value_counts().to_dict());print(o)
