args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 4L ||
    (length(args) == 4L && args[4] != "balanced")) {
  stop("Usage: Rscript run_stability.R counts.tsv samples.tsv output_directory [balanced]")
}
balanced <- length(args) == 4L

suppressPackageStartupMessages(library(DESeq2))

counts_input <- read.delim(args[1], check.names = FALSE, colClasses = "character")
samples <- read.delim(args[2], check.names = FALSE, colClasses = "character")
if (!identical(names(counts_input)[1], "gene_id") ||
    !all(c("sample_id", "condition") %in% names(samples))) {
  stop("Expected gene_id in counts and sample_id and condition in metadata.")
}

gene_ids <- counts_input$gene_id
sample_ids <- samples$sample_id
if (anyNA(gene_ids) || any(!nzchar(gene_ids)) || anyDuplicated(gene_ids) ||
    anyNA(sample_ids) || any(!nzchar(sample_ids)) || anyDuplicated(sample_ids) ||
    !identical(names(counts_input)[-1], sample_ids)) {
  stop("Check gene identifiers and matching sample identifiers in both inputs.")
}
counts <- as.matrix(counts_input[-1])
if (anyNA(counts) || any(!grepl("^[0-9]+$", counts))) {
  stop("Counts must be non-negative whole numbers.")
}
storage.mode(counts) <- "integer"
if (anyNA(counts)) stop("Counts exceed the supported integer range.")
rownames(counts) <- gene_ids
conditions <- factor(samples$condition, levels = c("reference", "low_nitrate"))
if (anyNA(conditions) || any(table(conditions) < 4L)) {
  stop("Expected reference and low_nitrate groups with at least four samples each.")
}
design_data <- data.frame(condition = conditions, row.names = sample_ids)

minimum_samples <- min(table(conditions))
retained <- rowSums(counts >= 10L) >= minimum_samples
counts <- counts[retained, , drop = FALSE]
if (nrow(counts) == 0L) stop("No genes pass the count filter.")

out_dir <- args[3]
if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) {
  stop("Could not create the output directory.")
}
write_tsv <- function(data, file) {
  write.table(data, file.path(out_dir, file), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
}

alpha <- 0.05
if (balanced) {
  if (length(unique(as.integer(table(conditions)))) != 1L) {
    stop("Balanced omission requires equal group sizes.")
  }
  low_samples <- sample_ids[conditions == "low_nitrate"]
  reference_samples <- sample_ids[conditions == "reference"]
  pairs <- expand.grid(omitted_low_nitrate = low_samples,
                       omitted_reference = reference_samples, stringsAsFactors = FALSE)
  omissions <- Map(c, pairs$omitted_low_nitrate, pairs$omitted_reference)
} else {
  omissions <- as.list(sample_ids)
}
omissions <- c(list(character(0)), omissions)
fit_results <- vector("list", length(omissions))
run_info <- vector("list", length(omissions))
for (index in seq_along(omissions)) {
  omitted <- omissions[[index]]
  included <- setdiff(sample_ids, omitted)
  run_id <- if (index == 1L) "full" else paste0("omit_", paste(omitted, collapse = "+"))
  run_design <- design_data[included, , drop = FALSE]
  message("Fitting ", run_id, " with ", nrow(run_design), " samples")

  dataset <- DESeqDataSetFromMatrix(counts[, included, drop = FALSE],
                                    run_design, ~ condition)
  dataset <- DESeq(dataset, test = "Wald")
  result <- results(dataset, contrast = c("condition", "low_nitrate", "reference"),
                    alpha = alpha, pAdjustMethod = "BH", independentFiltering = FALSE)
  stopifnot(identical(rownames(result), rownames(counts)))
  fit_results[[index]] <- data.frame(run_id = run_id, gene_id = rownames(result),
                                     as.data.frame(result), row.names = NULL)
  run_info[[index]] <- data.frame(
    run_id = run_id, omitted_sample = if (length(omitted)) paste(omitted, collapse = ",") else NA_character_,
    n_reference = sum(run_design$condition == "reference"),
    n_low_nitrate = sum(run_design$condition == "low_nitrate"),
    included_samples = paste(included, collapse = ",")
  )
  if (balanced) {
    run_info[[index]]$omitted_low_nitrate <- omitted[1]
    run_info[[index]]$omitted_reference <- omitted[2]
  }
}

full <- fit_results[[1]]
full_significant <- !is.na(full$padj) & full$padj < alpha
selected <- which(full_significant)
matched_significance <- integer(length(selected))
missing_padj <- integer(length(selected))
absolute_lfc_change <- matrix(NA_real_, nrow = length(selected),
                              ncol = length(omissions) - 1L)

for (index in seq_along(fit_results)) {
  result <- fit_results[[index]]
  significant <- !is.na(result$padj) & result$padj < alpha
  intersection <- sum(full_significant & significant)
  union_size <- sum(full_significant | significant)
  run_info[[index]]$n_genes <- nrow(result)
  run_info[[index]]$n_significant <- sum(significant)
  run_info[[index]]$n_missing_padj <- sum(is.na(result$padj))
  run_info[[index]]$n_shared_significant <- intersection
  run_info[[index]]$jaccard <- if (union_size > 0L) intersection / union_size else NA_real_
  if (index > 1L) {
    same_direction <- sign(result$log2FoldChange[selected]) ==
      sign(full$log2FoldChange[selected])
    matched_significance <- matched_significance +
      (significant[selected] & !is.na(same_direction) & same_direction)
    missing_padj <- missing_padj + is.na(result$padj[selected])
    absolute_lfc_change[, index - 1L] <-
      abs(result$log2FoldChange[selected] - full$log2FoldChange[selected])
  }
  if (balanced) {
    run_info[[index]]$median_absolute_lfc_shift <-
      median(abs(result$log2FoldChange[selected] - full$log2FoldChange[selected]), na.rm = TRUE)
  }
}

stability <- data.frame(
  gene_id = full$gene_id[selected],
  full_log2_fold_change = full$log2FoldChange[selected],
  full_padj = full$padj[selected],
  n_significant_same_direction = matched_significance,
  n_missing_padj = missing_padj,
  median_absolute_log2_fold_change_shift = apply(absolute_lfc_change, 1L, median,
                                                 na.rm = TRUE)
)
runs <- do.call(rbind, run_info)
write_tsv(runs, "run_summary.tsv")
write_tsv(stability, "gene_stability.tsv")
write_tsv(do.call(rbind, fit_results), "all_run_results.tsv")
writeLines(c(sprintf("Input genes: %d", length(gene_ids)),
             sprintf("Retained genes: %d", nrow(counts)),
             sprintf("Count filter: >=10 in at least %d samples", minimum_samples),
             "Contrast: low_nitrate vs reference",
             sprintf("Detection: BH-adjusted p < %.2f", alpha),
             "Independent filtering: disabled",
             "Cook's distance cutoff: DESeq2 default",
             if (balanced) "Resampling mode: one omitted sample per group",
             "", capture.output(sessionInfo())),
           file.path(out_dir, "analysis_info.txt"))

if (balanced) {
  scores <- matrix(runs$jaccard[-1], nrow = length(low_samples),
                   dimnames = list(low_samples, reference_samples))
  write_tsv(data.frame(omitted_low_nitrate = rownames(scores), scores, check.names = FALSE),
            "balanced_jaccard_matrix.tsv")
  palette <- colorRampPalette(c("#F1F6F5", "#0C565E"))(100)
  plot_scores <- t(scores[rev(seq_len(nrow(scores))), , drop = FALSE])
  x <- seq_along(reference_samples)
  y <- seq_along(low_samples)
  png(file.path(out_dir, "balanced_jaccard_heatmap.png"), width = 1400, height = 1000, res = 150)
  layout(matrix(1:2, nrow = 1), widths = c(7.5, 1.5))
  par(mar = c(5, 7, 4, 1))
  image(x, y, plot_scores, zlim = c(0, 1), col = palette, axes = FALSE,
        xlab = "Omitted 10 mM sample", ylab = "",
        main = "Significant gene overlap with full analysis")
  axis(1, at = x, labels = sub("^Col0_", "", reference_samples), tick = FALSE, line = -0.4)
  axis(2, at = y, labels = sub("^Col0_", "", rev(low_samples)), tick = FALSE,
       las = 1, line = -0.4)
  mtext("Omitted 1 mM sample", side = 2, line = 5.2)
  abline(v = seq(0.5, length(x) + 0.5), h = seq(0.5, length(y) + 0.5), col = "white")
  grid <- expand.grid(x = x, y = y)
  values <- as.vector(plot_scores)
  text(grid$x, grid$y, labels = ifelse(is.na(values), "NA", sprintf("%.3f", values)),
       col = ifelse(!is.na(values) & values > 0.7, "white", "#112D31"))
  par(mar = c(5, 1, 4, 4))
  image(c(0, 1), seq(0, 1, length.out = 100),
        matrix(rep(seq(0, 1, length.out = 100), each = 2L), nrow = 2L),
        col = palette, axes = FALSE, xlab = "", ylab = "")
  axis(4, at = seq(0, 1, by = 0.25), las = 1)
  mtext("Jaccard", side = 4, line = 2.4)
  invisible(dev.off())
} else {
  png(file.path(out_dir, "jaccard_by_omitted_sample.png"), width = 1200, height = 720,
      res = 120)
  par(mar = c(8, 4.5, 3, 1))
  barplot(runs$jaccard[-1], names.arg = sub("^Col0_", "", sample_ids),
          las = 2, ylim = c(0, 1), col = "#347985", border = NA,
          ylab = "Jaccard similarity", main = "Significant gene overlap with full analysis")
  mtext("Omitted biological sample", side = 1, line = 6.4)
  invisible(dev.off())
}
