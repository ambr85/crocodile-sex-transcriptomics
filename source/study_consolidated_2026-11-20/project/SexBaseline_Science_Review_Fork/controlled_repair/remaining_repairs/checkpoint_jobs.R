# Restartable, bounded execution for future pathway and strict tuning repairs.
# Does not choose a statistical method or create CV splits.
repair_hash <- function(x) {
 f<-tempfile('repair_hash_');on.exit(unlink(f));saveRDS(x,f,compress=FALSE,version=3)
 unname(tools::md5sum(f))
}
repair_atomic <- function(value,path,json=FALSE) {
 dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
 tmp<-tempfile('.pending_',tmpdir=dirname(path));on.exit(unlink(tmp))
 if(json)jsonlite::write_json(value,tmp,auto_unbox=TRUE,pretty=TRUE,null='null')else saveRDS(value,tmp,version=3)
 if(!file.rename(tmp,path))stop('Atomic checkpoint commit failed: ',path)
 invisible(path)
}
repair_clock <- function()format(Sys.time(),'%Y-%m-%d %H:%M:%S',tz='Asia/Tokyo')
repair_read_checkpoint <- function(path,signature=NULL) {
 z<-tryCatch(readRDS(path),error=function(e)stop('Unreadable checkpoint: ',path))
 if(!identical(z$schema,1L)||!identical(z$status,'complete')||
    (!is.null(signature)&&!identical(z$signature,signature))||
    !identical(z$value_hash,repair_hash(z$value)))stop('Checkpoint integrity/signature mismatch: ',path)
 z
}
repair_job <- function(job,signature,handler,cache_dir,event_dir,log_dir) {
 cache<-file.path(cache_dir,paste0(signature,'.rds'))
 start<-proc.time()[['elapsed']]
 tryCatch({
  event<-function(stage,current=NULL,total=NULL){
   repair_atomic(list(id=job$id,stage=stage,current=current,total=total,
    updated=repair_clock(),pid=Sys.getpid()),file.path(event_dir,paste0(job$id,'.rds')))
  }
  event('waiting for checkpoint lock')
  lock<-filelock::lock(paste0(cache,'.lock'),timeout=Inf)
  on.exit(filelock::unlock(lock),add=TRUE)
  if(file.exists(cache)){
   z<-repair_read_checkpoint(cache,signature)
   event('reused verified checkpoint')
   return(list(id=job$id,status='cached',path=cache,seconds=0,worker_pid=Sys.getpid()))
  }
  log<-file(file.path(log_dir,paste0(job$id,'.log')),open='at')
  sink(log);sink(log,type='message')
  on.exit({sink(type='message');sink();close(log)},add=TRUE)
  cat('\n',repair_clock(),' START ',job$id,'\n',sep='');flush(log)
  set.seed(job$seed);event('computing')
  warnings<-character()
  value<-withCallingHandlers(handler(job,event),warning=function(w){
   warnings<<-c(warnings,conditionMessage(w));message('WARNING: ',conditionMessage(w));invokeRestart('muffleWarning')})
  elapsed<-proc.time()[['elapsed']]-start
  z<-list(schema=1L,status='complete',signature=signature,value=value,
   value_hash=repair_hash(value),seed=job$seed,warnings=unique(warnings),seconds=elapsed,
   worker_pid=Sys.getpid(),completed=repair_clock())
  repair_atomic(z,cache);event('checkpoint saved')
  cat(repair_clock(),' COMPLETE ',job$id,'\n',sep='');flush(log)
  list(id=job$id,status='computed',path=cache,seconds=elapsed,worker_pid=Sys.getpid())
 },error=function(e){
  list(id=job$id,status='failed',path=cache,seconds=proc.time()[['elapsed']]-start,
   error=conditionMessage(e),worker_pid=Sys.getpid())
 })
}
repair_run_jobs <- function(jobs,handler,cache_dir,status_dir,context,
                            workers=2L,kind=c('preprocessing','light'),heartbeat=5) {
 kind<-match.arg(kind)
 stopifnot(requireNamespace('filelock',quietly=TRUE),requireNamespace('jsonlite',quietly=TRUE))
 # COLAB PORT: original caps (2 preprocessing / 4 light) suited a 16-GB Mac.
 # SB_MAX_WORKERS raises the cap on larger runtimes. Worker count is NOT part of
 # any job signature; per-job seeds keep results identical across worker counts.
 limit<-if(kind=='preprocessing')2L else 4L
 cap<-suppressWarnings(as.integer(Sys.getenv('SB_MAX_WORKERS','')))
 if(length(cap)==1&&!is.na(cap)&&cap>=1)limit<-cap
 if(length(workers)!=1||is.na(workers)||workers<1||workers!=as.integer(workers)||workers>limit)
  stop('Use 1..',limit,' workers for ',kind,' (set SB_MAX_WORKERS to raise the cap)')
 if(.Platform$OS.type=='windows'&&workers>1)stop('Parallel backend here requires macOS/Linux; use workers=1')
 if(!is.function(handler)||!length(jobs)||!is.list(context)||!is.finite(heartbeat)||heartbeat<.1)stop('Invalid execution plan')
 ids<-vapply(jobs,function(j)j$id,character(1))
 if(anyDuplicated(ids)||any(!grepl('^[A-Za-z0-9_-]+$',ids)))stop('Unique simple job IDs required')
 for(j in jobs)if(is.null(j$payload)||length(j$seed)!=1||!is.finite(j$seed)||j$seed!=as.integer(j$seed))stop('Each job needs payload and explicit integer seed')
 for(d in c(cache_dir,status_dir,file.path(status_dir,'logs'),file.path(status_dir,'events')))dir.create(d,recursive=TRUE,showWarnings=FALSE)
 coordinator<-filelock::lock(file.path(status_dir,'coordinator.lock'),timeout=0)
 if(is.null(coordinator))stop('Another coordinator owns this status directory')
 on.exit(filelock::unlock(coordinator),add=TRUE)
 # OS locks are released even on process death; their files may remain harmlessly.
 context<-c(context,list(executor_schema=1L,handler_body=deparse(body(handler)),R=R.version.string,
  executor_code=lapply(list(repair_run_jobs,repair_job,repair_atomic,repair_read_checkpoint,repair_hash),function(f)deparse(body(f)))))
 signatures<-vapply(jobs,function(j)repair_hash(list(id=j$id,payload=j$payload,seed=j$seed,context=context)),character(1))
 plan<-list(ids=ids,signatures=signatures,context=context)
 plan_hash<-repair_hash(plan)
 manifest<-file.path(status_dir,'plan.rds')
 if(file.exists(manifest)&&!identical(readRDS(manifest),plan))stop('Plan/code/data changed: use a new status directory; old results preserved')
 if(!file.exists(manifest))repair_atomic(plan,manifest)
 # One parallel layer only. Handlers must keep native package worker counts at 1.
 previous<-Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'),unset=NA_character_)
 Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
 on.exit({for(n in names(previous))if(is.na(previous[[n]]))Sys.unsetenv(n)else do.call(Sys.setenv,setNames(list(previous[[n]]),n))},add=TRUE)
 started<-proc.time()[['elapsed']];results<-vector('list',length(jobs));running<-list();next_job<-1L;last_emit<- -Inf;finished<-FALSE
 status_path<-file.path(status_dir,'status.json');events_path<-file.path(status_dir,'events.csv')
 if(!file.exists(events_path))writeLines('time,id,status,seconds,worker_pid,error',events_path)
 state<-function(force=FALSE,final=FALSE){
  now<-proc.time()[['elapsed']];if(!force&&now-last_emit<heartbeat)return(invisible(NULL))
  completed<-Filter(Negate(is.null),results)
  statuses<-vapply(completed,`[[`,character(1),'status')
  computed<-sum(statuses=='computed');cached<-sum(statuses=='cached');failed<-sum(statuses=='failed')
  durations<-vapply(completed[statuses=='computed'],`[[`,numeric(1),'seconds')
  remaining<-length(jobs)-length(completed)
  eta<-if(!remaining)0 else if(length(durations)>=3)median(durations)*remaining/min(workers,length(jobs))else NULL
  active<-lapply(running,function(p){
   path<-file.path(status_dir,'events',paste0(ids[p$index],'.rds'))
   if(file.exists(path))readRDS(path)else list(id=ids[p$index],stage='starting')
  })
  z<-list(phase=if(final)if(failed)'failed'else'complete'else'running',kind=kind,
   updated=repair_clock(),timezone='Asia/Tokyo',plan_hash=plan_hash,coordinator_pid=Sys.getpid(),total=length(jobs),
   completed=computed+cached,computed=computed,cached=cached,failed=failed,running=length(running),
   pending=remaining-length(running),percent=100*(computed+cached)/length(jobs),
   elapsed_seconds=now-started,eta_seconds=eta,eta_basis='rough; median newly computed job time',active=active)
  repair_atomic(z,status_path,json=TRUE)
  line<-sprintf('%s JST [%s] %d/%d (%.1f%%) | new=%d cached=%d running=%d failed=%d | elapsed %.1f min | ETA %s',
   z$updated,if(is.null(context$phase_label))kind else context$phase_label,z$completed,z$total,z$percent,computed,cached,z$running,failed,z$elapsed_seconds/60,
   if(is.null(eta))'warming up'else sprintf('~%.1f min',eta/60))
  message(line);writeLines(line,file.path(status_dir,'progress.txt'));last_emit<<-now
 }
 record<-function(i,z){
  if(!is.list(z)||is.null(z$status))z<-list(id=ids[i],status='failed',error='Worker terminated without a valid result',seconds=0,worker_pid=NA_integer_)
  results[[i]]<<-z
  row<-data.frame(time=repair_clock(),id=z$id,status=z$status,seconds=z$seconds,worker_pid=z$worker_pid,
   error=if(is.null(z$error))''else z$error)
  write.table(row,events_path,sep=',',row.names=FALSE,col.names=FALSE,append=TRUE,qmethod='double')
  message(sprintf('%s [%s] %s',repair_clock(),toupper(z$status),z$id))
 }
 state(TRUE)
 on.exit({
  if(length(running)){
   for(p in running)try(getFromNamespace('mckill','parallel')(p$process),silent=TRUE)
   try(parallel::mccollect(lapply(running,`[[`,'process'),wait=TRUE),silent=TRUE)
  }
  if(!finished&&file.exists(status_path)){
   z<-jsonlite::read_json(status_path,simplifyVector=TRUE);z$phase<-'interrupted';z$updated<-repair_clock()
   z$running<-0L;z$pending<-z$total-z$completed-z$failed;z$active<-list()
   try(repair_atomic(z,status_path,json=TRUE),silent=TRUE)
  }
 },add=TRUE,after=FALSE)
 if(workers==1L){
  for(i in seq_along(jobs)){
   # Async child allows visible parent heartbeats even with one active worker.
   if(.Platform$OS.type=='windows'){
    record(i,repair_job(jobs[[i]],signatures[i],handler,cache_dir,file.path(status_dir,'events'),file.path(status_dir,'logs')));state(TRUE)
   }
  }
 }
 if(.Platform$OS.type!='windows')while(next_job<=length(jobs)||length(running)){
  while(next_job<=length(jobs)&&length(running)<workers){
   i<-next_job;next_job<-next_job+1L
   proc<-parallel::mcparallel(repair_job(jobs[[i]],signatures[i],handler,cache_dir,
    file.path(status_dir,'events'),file.path(status_dir,'logs')),mc.set.seed=FALSE,silent=TRUE)
   running[[as.character(proc$pid)]]<-list(index=i,process=proc)
  }
  collected<-parallel::mccollect(lapply(running,`[[`,'process'),wait=FALSE)
  if(length(collected))for(pid in names(collected)){
   i<-running[[pid]]$index;record(i,collected[[pid]]);running[[pid]]<-NULL
  }
  state();if(length(running))Sys.sleep(min(.2,heartbeat))
 }
 state(TRUE,final=TRUE)
 repair_atomic(results,file.path(status_dir,'results.rds'))
 finished<-TRUE
 if(any(vapply(results,function(z)z$status=='failed',logical(1))))stop('Some jobs failed. Successful checkpoints retained; see status.json, events.csv and logs/')
 invisible(results)
}
