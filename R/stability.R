# Inputs are gene-by-sample counts and an unordered sample sheet.
read_study <- function(count_file, sample_file, reference="reference", treatment="low_nitrate") {
  read <- function(path) read.delim(path, check.names=FALSE, colClasses="character",
                                    quote="", comment.char="", fill=FALSE, row.names=NULL)
  x <- read(count_file)
  s <- read(sample_file)
  valid <- function(v) length(v)>0 && !anyNA(v) && all(nzchar(trimws(v))) && !anyDuplicated(v)
  if (!valid(names(s)) || !all(c("sample_id","condition") %in% names(s)) ||
      !valid(s$sample_id) || any(grepl(",",s$sample_id)) ||
      names(x)[1]!="gene_id" || !valid(names(x)) || !valid(x[[1]]) ||
      !setequal(names(x)[-1],s$sample_id)) stop("Invalid identifiers or mismatched samples")
  s <- s[match(names(x)[-1],s$sample_id),,drop=FALSE]
  if (!valid(c(reference,treatment)) || !setequal(s$condition,c(reference,treatment)))
    stop("Expected two named conditions")
  if (!"line" %in% names(s)) s$line <- "study"
  if (!"file_line" %in% names(s)) s$file_line <- s$line
  lines <- c(s$line,s$file_line)
  if (anyNA(lines) || any(!nzchar(trimws(lines)))) stop("Missing line")
  conflict <- s$line != s$file_line
  if ("status" %in% names(s) && !identical(s$status,ifelse(conflict,"CONFLICT","OK")))
    stop("Inconsistent conflict annotations")
  counts <- as.matrix(x[-1])
  if (anyNA(counts) || !all(grepl("^[0-9]+$",counts))) stop("Expected unsigned integers")
  storage.mode(counts) <- "integer"
  if (anyNA(counts) || any(colSums(counts)==0)) stop("Overflow or empty sample")
  rownames(counts) <- x[[1]]
  rownames(s) <- s$sample_id
  s$condition <- factor(s$condition,levels=c(reference,treatment))
  list(counts=counts,samples=s)
}

# Never change the source sample ID, even when assigning a different line.
make_plan <- function(study, sizes=c(3L,2L), min_count=10L, min_samples=4L, shared_filter=FALSE) {
  s <- study$samples
  params <- c(min_count,min_samples,sizes)
  if (!is.numeric(params) || any(!is.finite(params)) || any(params!=floor(params)) ||
      min_count<1 || min_samples<1 || any(sizes<2) || anyDuplicated(sizes))
    stop("Invalid filter or subset sizes")
  disputed <- s$line!=s$file_line
  affected <- unique(c(s$line[disputed],s$file_line[disputed]))
  if (!setequal(s$line,s$file_line)) stop("Unpaired lines")
  blocks <- list()
  for (line in unique(s$line)) {
    scenarios <- if (line %in% affected) c("geo","file") else "primary"
    for (scenario in scenarios) {
      assignment <- if (scenario=="file") s$file_line else s$line
      ids <- s$sample_id[assignment==line]
      by_group <- split(ids,s[ids,"condition"])
      n <- lengths(by_group)
      original_n <- as.integer(table(s$condition[s$line==line]))
      if (any(n<3) || min_samples>length(ids) || any(sizes>=min(n)) ||
          any(n!=original_n))
        stop("Insufficient samples or changed group sizes for ",line)
      retained <- rowSums(study$counts[,ids,drop=FALSE]>=min_count)>=min_samples
      if (shared_filter && line %in% affected) {
        other <- if (scenario=="file") s$line else s$file_line
        retained <- retained & (rowSums(study$counts[,other==line,drop=FALSE]>=min_count)>=min_samples)
      }
      if (!any(retained)) stop("No genes retained for ",line)
      sets <- list(ids)
      modes <- "full"
      for (id in ids) {
        sets <- c(sets,list(setdiff(ids,id)))
        modes <- c(modes,"loo")
      }
      for (k in sizes) {
        pairs <- lapply(by_group,combn,m=k,simplify=FALSE)
        for (a in pairs[[1]]) for (b in pairs[[2]]) {
          sets <- c(sets,list(ids[ids %in% c(a,b)]))
          modes <- c(modes,paste0(k,"v",k))
        }
      }
      key <- sprintf("B%03d",length(blocks)+1L)
      rows <- data.frame(task=sprintf("%s_%04d",key,seq_along(sets)),block=key,
        scenario=scenario,line=line,mode=modes,n_genes=sum(retained),
        filter=if (shared_filter && line %in% affected) "intersection" else "per_group",
        included=vapply(sets,paste,character(1),collapse=","),
        omitted=vapply(sets,function(x) paste(setdiff(ids,x),collapse=","),character(1)))
      stopifnot(!anyDuplicated(rows$included))
      blocks[[key]] <- list(rows=rows,sets=sets,retained=retained)
    }
  }
  list(tasks=do.call(rbind,lapply(blocks,function(b)b$rows)),blocks=blocks)
}

fit_task <- function(study,plan,task) {
  i <- match(task,plan$tasks$task)
  if (length(i)!=1L || is.na(i)) stop("Unknown task")
  if (!isNamespaceLoaded("DESeq2")) {
    tryCatch(loadNamespace("DESeq2"), error=function(e)
      stop("Cannot load DESeq2. Check .libPaths() and the installation instructions in README.md. ",
           conditionMessage(e), call.=FALSE))
  }
  b <- plan$blocks[[plan$tasks$block[i]]]
  ids <- b$sets[[match(task,b$rows$task)]]
  x <- study$counts[b$retained,ids,drop=FALSE]
  design <- study$samples[ids,"condition",drop=FALSE]
  d <- DESeq2::DESeqDataSetFromMatrix(x,design,~condition)
  d <- DESeq2::DESeq(d,test="Wald",quiet=TRUE)
  r <- DESeq2::results(d,contrast=c("condition",rev(levels(design$condition))),
                       alpha=.05,pAdjustMethod="BH",independentFiltering=FALSE)
  stopifnot(identical(rownames(r),rownames(x)))
  data.frame(task=task,gene_id=rownames(r),as.data.frame(r),row.names=NULL)
}

