# Run from this directory with: Rscript --vanilla run_all_figures.R
args <- grep("^--file=",commandArgs(FALSE),value=TRUE)
root <- if(length(args)) dirname(normalizePath(sub("^--file=","",args[1]))) else normalizePath(getwd())
for(i in 1:7) {
  message("Rendering Figure ",i," of 7")
  script <- file.path(root,"code",paste0("Figure",i,"_final.R"))
  log <- file.path(root,"logs",paste0("Figure",i,".log"))
  result <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(script)),stdout=log,stderr=log)
  if(result!=0) stop("Figure ",i," failed; inspect ",log)
}
message("All seven figure scripts completed. Outputs are in ",file.path(root,"figures"))

message("Rendering companion results figures")
result <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(file.path(root,"code","Supplementary_results.R"))),stdout=file.path(root,"logs","Supplementary.log"),stderr=file.path(root,"logs","Supplementary.log"))
if(result!=0) stop("Companion figures failed; inspect Supplementary.log")
