from pathlib import Path
import sys,json
from pypdf import PdfWriter,PdfReader
out=Path(sys.argv[1]).resolve();f=out/'figures'
parts=[('Ten final-panel profiles',f/'Supplementary_final_panel_profiles.pdf'),('Mapping and annotation coverage',f/'Supplementary_annotation_coverage.pdf'),('Enrichment summary',f/'Supplementary_enrichment_summary.pdf'),('Gene-model alignment',f/'Supplementary_gene_model_alignment.pdf')]
parts += [('KEGG '+p.stem.replace('Supplementary_KEGG_',''),p) for p in sorted(f.glob('Supplementary_KEGG_*.pdf'))]
w=PdfWriter();pages=0
for title,p in parts:w.append(str(p),outline_item=title);pages+=len(PdfReader(p).pages)
w.add_metadata({'/Title':'Functional characterization of final predictive panels: supplementary figures','/Subject':'Crocodylus moreletii final-panel exploratory biological characterization','/Creator':'Reproducible final-panel analysis scripts'})
target=f/'Supplementary_all_figures.pdf'
with target.open('wb') as g:w.write(g)
assert len(PdfReader(target).pages)==pages
for p in [f/'Figure_main_final_panel_functional_context.pdf',target]:
 for page in PdfReader(p).pages:
  text=page.extract_text() or '';assert 'repaired' not in text.lower()
(out/'logs/pdf_bundle_validation.json').write_text(json.dumps({'files':[str(p.relative_to(out)) for _,p in parts],'supplementary_pages':pages,'article_label_check':'No repaired label in main or supplementary pages'},indent=2))
print('Merged supplementary figures:',pages,'pages')
