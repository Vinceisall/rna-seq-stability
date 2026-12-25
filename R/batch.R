# Run from the project root. Checkpoints contain no scenario-specific labels.
fingerprint <- function(x) unname(tools::sha256sum(bytes=serialize(x,NULL,version=3)))

build_batch <- function(counts,samples) {
  paths <- c(counts,samples,"R/stability.R","R/batch.R","scripts/batch.R")
  hashes <- unname(tools::sha256sum(paths))
  study <- read_study(counts,samples)
  plan <- make_plan(study,shared_filter=TRUE)
  stopifnot(identical(hashes,unname(tools::sha256sum(paths))))
  installed <- installed.packages(noCache=TRUE)
  # Follow library search order when a local build shadows a system package.
  installed <- installed[!duplicated(rownames(installed)),,drop=FALSE]
  if (!"DESeq2" %in% rownames(installed)) {
    stop("DESeq2 is missing from the active R libraries. ",
         "Install it with BiocManager::install(\"DESeq2\") or check .libPaths(). ",
         "See README.md for setup.", call.=FALSE)
  }
  deps <- tools::package_dependencies("DESeq2",db=installed,recursive=TRUE)[[1]]
  packages <- sort(unique(c("DESeq2",intersect(deps,rownames(installed)))))
  # Re-exported functions can change after rebuilding the same package version.
  arrays <- intersect(c("S4Arrays","DelayedArray","SummarizedExperiment"),packages)
  builds <- vapply(arrays,function(p) {
    db <- file.path(installed[p,"LibPath"],p,"R",paste0(p,".rdb"))
    unname(tools::sha256sum(db))
  },character(1))
  provenance <- list(hashes=hashes,R=R.version.string,platform=R.version$platform,array_builds=builds,
                     packages=installed[packages,"Version"],design="shared_filter=TRUE")
  version <- fingerprint(provenance)
  rows <- plan$tasks
  masks <- vapply(plan$blocks,function(b) fingerprint(b$retained),character(1))
  rows$key <- vapply(seq_len(nrow(rows)),function(i)
    fingerprint(list(version,rows$included[i],unname(masks[rows$block[i]]))),character(1))
  rows$source_task <- rows$task[match(rows$key,rows$key)]
  list(study=study,plan=plan,rows=rows,version=version,provenance=provenance)
}

check_result <- function(x,genes) {
  fields <- c("gene_id","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")
  stopifnot(is.data.frame(x),identical(names(x),fields),identical(x$gene_id,genes),
            all(vapply(x[-1],is.numeric,logical(1))),all(is.finite(x$baseMean)),
            all(x$baseMean>=0),!any(is.infinite(as.matrix(x[-1]))))
  for (v in list(x$pvalue,x$padj)) stopifnot(all(is.na(v) | (v>=0 & v<=1)))
}

load_fit <- function(file,key,genes) {
  record <- readRDS(file)
  stopifnot(identical(record$key,key),identical(record$checksum,fingerprint(list(key,record$data))))
  check_result(record$data,genes)
  record$data
}

# A failed or interrupted write never becomes a completed checkpoint.
save_fit <- function(x,file,key,genes) {
  check_result(x,genes)
  tmp <- tempfile("pending-",dirname(file))
  on.exit(unlink(tmp))
  saveRDS(list(key=key,data=x,checksum=fingerprint(list(key,x))),tmp,compress=FALSE)
  load_fit(tmp,key,genes)
  if (file.exists(file)) stop("Checkpoint already exists")
  if (!file.rename(tmp,file)) stop("Cannot publish checkpoint")
}

run_one <- function(i,ctx) {
  started <- proc.time()[3]
  row <- ctx$rows[i,]
  file <- file.path(ctx$out,paste0(row$source_task,".rds"))
  genes <- rownames(ctx$study$counts)[ctx$plan$blocks[[row$block]]$retained]
  notes <- character()
  compute <- function() {
    if (file.exists(file)) {
      ok <- tryCatch({load_fit(file,row$key,genes); TRUE},error=function(e) FALSE)
      if (ok) return("cached")
      if (!file.rename(file,tempfile("invalid-",ctx$out))) stop("Cannot isolate invalid checkpoint")
      notes <<- c(notes,"Invalid checkpoint isolated")
    }
    result <- fit_task(ctx$study,ctx$plan,row$source_task)
    result$task <- NULL
    save_fit(result,file,row$key,genes)
    "fitted"
  }
  state <- tryCatch(withCallingHandlers(compute(),warning=function(w) {
    notes <<- c(notes,conditionMessage(w))
    invokeRestart("muffleWarning")
  }),error=function(e) {notes <<- c(notes,conditionMessage(e)); "failed"})
  data.frame(source_task=row$source_task,state=state,seconds=unname(proc.time()[3]-started),
    pid=Sys.getpid(),note=gsub("[\r\n\t]"," ",paste(notes,collapse=" | ")))
}

run_batch <- function(ctx,out,workers=1L,ids=ctx$rows$task) {
  if (length(workers)!=1 || !is.finite(workers) || workers<1 || workers!=floor(workers) ||
      !length(ids) || anyDuplicated(ids) || !all(ids %in% ctx$rows$task)) stop("Invalid workers or tasks")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  ctx$out <- file.path(normalizePath(out),ctx$version)
  dir.create(ctx$out,showWarnings=FALSE)
  write <- function(x,path) write.table(x,path,sep="\t",quote=FALSE,row.names=FALSE)
  write(ctx$rows,file.path(ctx$out,"manifest.tsv"))
  dput(ctx$provenance,file.path(ctx$out,"environment.txt"))
  job <- tempfile("run-",ctx$out)
  stopifnot(dir.create(job))
  selected <- ctx$rows[match(ids,ctx$rows$task),]
  write(selected,file.path(job,"requested.tsv"))
  todo <- match(unique(selected$source_task),ctx$rows$task)
  workers <- min(workers,length(todo))
  message("Run folder: ",job)
  start <- proc.time()[3]
  if (workers>1) {
    cl <- parallel::makePSOCKcluster(workers,outfile=file.path(job,"workers.log"))
    on.exit(parallel::stopCluster(cl))
    parallel::clusterExport(cl,c("ctx","run_one","fit_task","load_fit","check_result",
                                "save_fit","fingerprint"),envir=environment())
    # Use a top-level worker function to avoid resending the controller environment.
    parallel::clusterExport(cl,"worker_task")
  }
  history <- list()
  log <- file.path(job,"events.tsv")
  for (first in seq(1,length(todo),by=workers)) {
    wave <- todo[first:min(first+workers-1,length(todo))]
    result <- if (workers>1) parallel::parLapply(cl,wave,worker_task) else list(run_one(wave,ctx))
    event <- do.call(rbind,result)
    event$completed <- format(Sys.time(),"%Y-%m-%d %H:%M:%S")
    write.table(event,log,sep="\t",quote=FALSE,row.names=FALSE,append=first>1,col.names=first==1)
    history[[length(history)+1L]] <- event
    n <- first+length(wave)-1L
    elapsed <- proc.time()[3]-start
    message(sprintf("%d/%d (%.1f%%) elapsed %.1fs ETA %.1fs | %s",n,length(todo),
      100*n/length(todo),elapsed,elapsed*(length(todo)-n)/n,paste(event$state,collapse=", ")))
  }
  events <- do.call(rbind,history)
  selected$state <- events$state[match(selected$source_task,events$source_task)]
  write(selected,file.path(job,"status.tsv"))
  if (any(selected$state=="failed")) stop("Some tasks failed. See ",log)
  invisible(selected)
}

worker_task <- function(i) run_one(i,ctx)
