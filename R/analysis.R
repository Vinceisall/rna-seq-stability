# Post-processing for manifests created by R/batch.R. No model refitting.
analyze_batch <- function(ctx, folder, out, thresholds=c(.001,.01,.05,.10)) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  save_table <- function(x,file) write.table(x,file.path(out,paste0(file,".tsv")),
        sep="\t",quote=FALSE,row.names=FALSE,na="NA")
  bind <- function(x) do.call(rbind,unname(x))
  ratio <- function(n,d) ifelse(d>0,n/d,NA_real_)
  med <- function(x) median(x,na.rm=TRUE)
  rho <- function(x,y) {
    ok <- is.finite(x)&is.finite(y)
    if (sum(ok)<2 || !sd(x[ok]) || !sd(y[ok])) return(NA_real_)
    cor(x[ok],y[ok],method="spearman")
  }
  stopifnot(.05 %in% thresholds,all(thresholds>0 & thresholds<1),!anyDuplicated(thresholds))
  rows <- ctx$rows
  samples <- ctx$study$samples
  blocks <- split(rows,rows$block)
  stats <- summaries <- gene_stats <- bins <- baselines <- list()
  read_block <- function(t) {
    genes <- rownames(ctx$study$counts)[ctx$plan$blocks[[t$block[1]]]$retained]
    xs <- lapply(seq_len(nrow(t)),function(i)
      load_fit(file.path(folder,paste0(t$source_task[i],".rds")),t$key[i],genes))
    stopifnot(t$mode[1]=="full",sum(t$mode=="full")==1)
    list(base=xs[[1]],p=do.call(cbind,lapply(xs,"[[","padj")),
         l=do.call(cbind,lapply(xs,"[[","log2FoldChange")))
  }
  for (b in names(blocks)) {
    t <- blocks[[b]]
    message("Reading ",b," ",t$line[1]," ",t$scenario[1])
    x <- read_block(t)
    baselines[[b]] <- x$base
    p <- x$p
    l <- x$l
    for (a in thresholds) {
      hit <- !is.na(p) & p<a
      sel <- which(hit[,1])
      n <- length(sel)
      effect <- l[sel,,drop=FALSE]
      base <- effect[,1]
      evaluable <- is.finite(effect) & is.finite(base)
      same <- evaluable & (sign(effect)==sign(base)) & base!=0
      reverse <- evaluable & (effect*base<0)
      redetect <- hit[sel,,drop=FALSE] & same
      shared <- colSums(hit[sel,,drop=FALSE])
      union <- n+colSums(hit)-shared
      eligible <- evaluable & !is.na(p[sel,,drop=FALSE])
      z <- data.frame(t[,c("task","source_task","block","line","scenario","mode","omitted")],
        alpha=a,n_base=n,n_sig=colSums(hit),missing=colSums(is.na(p)),shared=shared,
        jaccard=ratio(shared,union),same_sig=colSums(redetect),base_evaluable=colSums(eligible),
        retention=ratio(colSums(redetect),rep(n,ncol(p))),
        retention_evaluable=ratio(colSums(redetect),colSums(eligible)),
        effect_pairs=colSums(evaluable),reversals=colSums(reverse),
        significant_reversals=colSums(reverse & hit[sel,,drop=FALSE]),
        spearman=apply(effect,2,function(y) rho(base,y)),
        median_abs_shift=apply(abs(effect-base),2,med))
      stats[[length(stats)+1]] <- z
      for (mode in setdiff(unique(t$mode),"full")) {
        j <- which(t$mode==mode)
        v <- z[j,]
        success <- rowSums(redetect[,j,drop=FALSE])
        valid <- rowSums(eligible[,j,drop=FALSE])
        strict <- sum(success==length(j))
        summaries[[length(summaries)+1]] <- data.frame(block=b,line=t$line[1],scenario=t$scenario[1],
          alpha=a,mode=mode,runs=length(j),n_base=n,strict=strict,strict_rate=ratio(strict,n),
          median_sig=med(v$n_sig),median_retention=med(v$retention),
          median_jaccard=med(v$jaccard),median_spearman=med(v$spearman),
          median_abs_shift=med(v$median_abs_shift),reversals=sum(v$reversals),
          significant_reversals=sum(v$significant_reversals),pairs=sum(v$effect_pairs),
          missing_base_pairs=sum(n-v$base_evaluable))
        if (a!=.05) next
        g <- data.frame(block=rep(b,n),line=rep(t$line[1],n),scenario=rep(t$scenario[1],n),mode=rep(mode,n),
          gene_id=x$base$gene_id[sel],baseMean=x$base$baseMean[sel],lfc=base,padj=p[sel,1],
          runs=rep(length(j),n),evaluable=valid,same_sig=success,rate=success/length(j),
          rate_evaluable=ratio(success,valid),reversals=rowSums(reverse[,j,drop=FALSE]))
        gene_stats[[length(gene_stats)+1]] <- g
        # Within-line quartiles, preserving ties. Also report actual value ranges.
        for (feature in c("expression","abs_lfc")) {
          val <- if (feature=="expression") g$baseMean else abs(g$lfc)
          quartile <- ceiling(4*rank(val,ties.method="average")/length(val))
          for (q in sort(unique(quartile))) {
            k <- which(quartile==q)
            bins[[length(bins)+1]] <- data.frame(block=b,line=t$line[1],scenario=t$scenario[1],
              mode=mode,feature=feature,quartile=q,genes=length(k),low=min(val[k]),high=max(val[k]),
              mean_rate=mean(g$rate[k]),strict_rate=mean(g$rate[k]==1),
              overall_rho=rho(val,g$rate))
          }
        }
      }
    }
  }
  runs <- bind(stats)
  groups <- bind(summaries)
  genes <- bind(gene_stats)
  quartiles <- if(length(bins)) bind(bins) else data.frame(block=character(),line=character(),scenario=character(),mode=character(),feature=character(),quartile=integer(),genes=integer(),low=numeric(),high=numeric(),mean_rate=numeric(),strict_rate=numeric(),overall_rho=numeric())
  save_table(runs,"run_metrics")
  save_table(groups,"stability")
  save_table(genes,"gene_rates")
  save_table(quartiles,"quartiles")
  # Rank each omitted sample within its own block; retain tied minima.
  loo <- subset(runs,alpha==.05 & mode=="loo")
  loo$rank <- ave(loo$jaccard,loo$block,FUN=function(x) rank(x,ties.method="min",na.last="keep"))
  loo$lost <- loo$n_base-loo$shared
  loo$gained <- loo$n_sig-loo$shared
  loo$condition <- samples[loo$omitted,"condition"]
  save_table(loo[order(loo$block,loo$rank),],"influence")
  primary <- subset(runs,scenario=="primary" & mode!="full")
  by_mode <- bind(lapply(split(primary,list(primary$alpha,primary$mode)),function(z)
    data.frame(alpha=z$alpha[1],mode=z$mode[1],tasks=nrow(z),median_sig=med(z$n_sig),
      median_retention=med(z$retention),median_evaluable=med(z$retention_evaluable),
      median_jaccard=med(z$jaccard),median_spearman=med(z$spearman),
      median_abs_shift=med(z$median_abs_shift),reversals=sum(z$reversals),
      significant_reversals=sum(z$significant_reversals),pairs=sum(z$effect_pairs))))
  save_table(by_mode,"primary_summary")
  # Common test universe: retained in every primary line, padj available in every full fit.
  main <- names(blocks)[vapply(blocks,function(t)t$scenario[1]=="primary",logical(1))]
  if (length(main)) {
    common <- Reduce(intersect,lapply(baselines[main],function(x)x$gene_id))
    stopifnot(length(common)>0)
    extract <- function(field) do.call(cbind,lapply(baselines[main],function(x)
      x[[field]][match(common,x$gene_id)]))
    p <- extract("padj")
    l <- extract("log2FoldChange")
    hit <- !is.na(p) & p<.05
    cross <- data.frame(gene_id=common,valid=rowSums(!is.na(p)),significant=rowSums(hit),
      positive=rowSums(hit & l>0),negative=rowSums(hit & l<0))
    cross$complete <- cross$valid==length(main)
    cross$same_direction_all <- cross$complete & pmax(cross$positive,cross$negative)==length(main)
    for (b in main) {
      for (mode in unique(groups$mode)) {
        g <- genes[genes$block==b & genes$mode==mode,]
        col <- paste0("strict_",mode)
        if (!col %in% names(cross)) cross[[col]] <- 0L
        cross[[col]] <- cross[[col]] + (common %in% g$gene_id[g$rate==1])
      }
    }
    save_table(cross,"cross_line")
    save_table(cross[cross$same_direction_all,],"shared_candidates")
    info <- bind(lapply(main,function(b){
      x <- baselines[[b]]
      data.frame(line=blocks[[b]]$line[1],x[match(common,x$gene_id),c("gene_id","log2FoldChange","padj")])
    }))
    save_table(info,"cross_effects")
  }
  # Pair by condition and replicate slot, not by task number or sample name.
  paired <- changed <- list()
  for (line in unique(rows$line[rows$scenario=="geo"])) {
    stopifnot("biological_replicate" %in% names(samples))
    geo <- rows[rows$scenario=="geo" & rows$line==line,]
    file <- rows[rows$scenario=="file" & rows$line==line,]
    slots <- function(t) vapply(strsplit(t$included,",",fixed=TRUE),function(ids) {
      s <- samples[ids,]
      paste(sort(paste(s$condition,s$biological_replicate,sep=":")),collapse=",")
    },character(1))
    stopifnot(!anyDuplicated(slots(geo)),!anyDuplicated(slots(file)),setequal(slots(geo),slots(file)))
    file <- file[match(slots(geo),slots(file)),]
    stopifnot(all(geo$mode==file$mode))
    g <- read_block(geo)
    f <- read_block(file)
    stopifnot(identical(g$base$gene_id,f$base$gene_id))
    a <- !is.na(g$p)&g$p<.05
    b <- !is.na(f$p)&f$p<.05
    diff <- a!=b
    flip <- g$l*f$l<0
    paired[[line]] <- data.frame(line=line,mode=geo$mode,geo=geo$task,file=file$task,
      same_inputs=geo$key==file$key,geo_sig=colSums(a),file_sig=colSums(b),
      both=colSums(a&b),geo_only=colSums(a&!b),file_only=colSums(b&!a),
      symmetric_diff=colSums(diff),missing_either=colSums(is.na(g$p)|is.na(f$p)),
      diff_missing=colSums(diff & (is.na(g$p)|is.na(f$p))),
      jaccard=ratio(colSums(a&b),colSums(a|b)),both_sig_reversed=colSums(a&b&flip,na.rm=TRUE),
      median_abs_shift=apply(abs(g$l-f$l),2,med))
    k <- which(diff[,1] | (a[,1]&b[,1]&flip[,1]))
    if (length(k)) changed[[line]] <- data.frame(line=line,gene_id=g$base$gene_id[k],
      geo_padj=g$p[k,1],file_padj=f$p[k,1],geo_lfc=g$l[k,1],file_lfc=f$l[k,1])
  }
  if (length(paired)) save_table(bind(paired),"label_pairs")
  if (length(changed)) save_table(bind(changed),"label_changes")
  invisible(by_mode)
}

