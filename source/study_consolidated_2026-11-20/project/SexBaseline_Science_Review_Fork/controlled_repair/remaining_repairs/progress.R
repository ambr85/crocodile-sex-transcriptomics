#!/usr/bin/env Rscript
# Read-only progress viewer; scientific jobs are never started by this command.
args<-commandArgs(trailingOnly=TRUE)
if(!length(args))stop('Usage: Rscript progress.R STATUS_DIRECTORY [--follow]')
root<-args[1];follow<-'--follow' %in% args
repeat{
 files<-if(file.exists(root)&&!dir.exists(root))root else if(dir.exists(root))list.files(root,pattern='^status[.]json$',recursive=TRUE,full.names=TRUE)else character()
 if(!length(files))cat('No status file yet. No run is reported by this directory.\n')
 for(f in files){
  s<-tryCatch(jsonlite::read_json(f,simplifyVector=FALSE),error=function(e)NULL)
  if(is.null(s)){cat('Status temporarily unreadable:',f,'\n');next}
  cat('\n',f,'\n',s$updated,' JST | ',toupper(s$phase),' | ',s$completed,'/',s$total,
   ' complete | cached=',s$cached,' | running=',s$running,' | failed=',s$failed,
   ' | elapsed=',sprintf('%.1f',s$elapsed_seconds/60),' min | ETA=',
   if(is.null(s$eta_seconds))'warming up'else paste0('~',round(s$eta_seconds/60,1),' min'),'\n',sep='')
  if(length(s$active))for(a in s$active)cat('  ',a$id,': ',a$stage,
   if(is.null(a$current))''else paste0(' (',a$current,'/',a$total,')'),'\n',sep='')
 }
 if(!follow)break
 Sys.sleep(5)
}
