# EDITABLE EXPORT SETTINGS — data identities remain T2/T3 internally.
source_project <- Sys.getenv("SEXBASELINE_PROJECT",unset=normalizePath(file.path(final_root,"..")))
all_genes_colour <- "#0072B2"
zp1_excluded_colour <- "#D55E00"
export_png_dpi <- 300L
options(stringsAsFactors=FALSE,scipen=999,device=function(...) grDevices::pdf(file=NULL))
set.seed(260724)
revision_root <- final_root
read_final <- function(name) utils::read.csv(file.path(final_root,"data",name),stringsAsFactors=FALSE,check.names=FALSE)
