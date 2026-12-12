args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript check_sample_stability.R counts.tsv samples.tsv analysis_dir qc_dir")
}

suppressPackageStartupMessages(library(DESeq2))
count_table <- read.delim(args[1], check.names = FALSE)
samples <- read.delim(args[2], stringsAsFactors = FALSE)
all_results <- read.delim(file.path(args[3], "all_run_results.tsv"))
run_summary <- read.delim(file.path(args[3], "run_summary.tsv"))
out_dir <- args[4]

counts <- as.matrix(count_table[-1])
rownames(counts) <- count_table$gene_id
stopifnot(identical(colnames(counts), samples$sample_id),
          !anyDuplicated(rownames(counts)), !anyDuplicated(samples$sample_id),
          all(is.finite(counts) & counts >= 0 & counts == trunc(counts)),
          all(samples$condition %in% c("reference", "low_nitrate")))
full <- all_results[all_results$run_id == "full", ]
stopifnot(nrow(full) > 0L, !anyDuplicated(full$gene_id),
          all(full$gene_id %in% rownames(counts)),
          identical(run_summary$omitted_sample[-1], samples$sample_id))

# Use the same genes as the differential expression analysis for sample QC.
metadata <- data.frame(condition = factor(samples$condition), row.names = samples$sample_id)
dataset <- DESeqDataSetFromMatrix(counts[full$gene_id, , drop = FALSE],
                                  metadata, ~ condition)
transformed <- assay(varianceStabilizingTransformation(dataset, blind = TRUE))
pca <- prcomp(t(transformed), center = TRUE, scale. = FALSE)
pct_variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
distance <- as.matrix(dist(t(transformed)))
within_group_mean <- vapply(seq_len(nrow(samples)), function(i) {
  peers <- samples$condition == samples$condition[i] & seq_len(nrow(samples)) != i
  mean(distance[i, peers])
}, numeric(1))
sample_qc <- data.frame(sample_id = samples$sample_id,
                        condition = samples$condition, kno3_mM = samples$kno3_mM,
                        total_count = colSums(counts),
                        pc1 = pca$x[, 1], pc2 = pca$x[, 2],
                        mean_distance_to_same_group = within_group_mean)

baseline <- full[which(full$padj < 0.05), ]
stopifnot(nrow(baseline) > 0L, all(is.finite(baseline$log2FoldChange)))
effects <- lapply(seq_len(nrow(run_summary))[-1], function(i) {
  info <- run_summary[i, ]
  result <- all_results[all_results$run_id == info$run_id, ]
  stopifnot(identical(result$gene_id, full$gene_id))
  match_rows <- match(baseline$gene_id, result$gene_id)
  lfc <- result$log2FoldChange[match_rows]
  padj <- result$padj[match_rows]
  paired <- is.finite(lfc)
  signed_same <- paired & sign(lfc) == sign(baseline$log2FoldChange)
  shift <- abs(lfc[paired] - baseline$log2FoldChange[paired])
  stopifnot(length(shift) > 0L)
  data.frame(
    omitted_sample = info$omitted_sample,
    jaccard = info$jaccard,
    n_baseline_significant = nrow(baseline),
    n_finite_lfc_pairs = sum(paired),
    spearman_lfc = cor(lfc[paired], baseline$log2FoldChange[paired], method = "spearman"),
    median_absolute_lfc_shift = median(shift),
    p90_absolute_lfc_shift = unname(quantile(shift, 0.9)),
    n_sign_flips = sum(sign(lfc[paired]) * sign(baseline$log2FoldChange[paired]) < 0),
    n_still_significant_same_direction = sum(signed_same & !is.na(padj) & padj < 0.05),
    n_no_longer_significant_same_direction = sum(signed_same & !is.na(padj) & padj >= 0.05),
    n_no_longer_significant = sum(!is.na(padj) & padj >= 0.05),
    n_missing_padj = sum(is.na(padj))
  )
})
effects <- do.call(rbind, effects)

if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) {
  stop("Could not create the QC output directory.")
}
write_tsv <- function(data, file) {
  write.table(data, file.path(out_dir, file), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
}
write_tsv(sample_qc, "sample_qc.tsv")
write_tsv(data.frame(sample_id = rownames(distance), distance, check.names = FALSE),
          "sample_distances.tsv")
write_tsv(data.frame(component = colnames(pca$x), percent_variance = pct_variance),
          "pca_variance.tsv")
write_tsv(effects, "effect_shift_by_omitted_sample.tsv")

short_labels <- sub("^Col0_", "", sample_qc$sample_id)
colors <- ifelse(sample_qc$condition == "reference", "#315A8A", "#A54C2B")
png(file.path(out_dir, "sample_pca.png"), width = 1200, height = 840, res = 135)
par(mar = c(4.5, 4.5, 3.5, 2))
plot(sample_qc$pc1, sample_qc$pc2, pch = 19, col = colors,
     xlim = extendrange(sample_qc$pc1, f = 0.18),
     ylim = extendrange(sample_qc$pc2, f = 0.18),
     xlab = sprintf("PC1 (%.1f%%)", pct_variance[1]),
     ylab = sprintf("PC2 (%.1f%%)", pct_variance[2]),
     main = "PCA of variance-stabilized counts")
text(sample_qc$pc1, sample_qc$pc2, labels = short_labels, pos = 3, cex = 0.82)
invisible(dev.off())

png(file.path(out_dir, "effect_shift.png"), width = 1300, height = 850, res = 135)
par(mar = c(8, 5, 3.5, 1))
locations <- seq_len(nrow(effects))
plot(locations, effects$median_absolute_lfc_shift, pch = 19, col = "#315A8A",
     ylim = c(0, max(effects$p90_absolute_lfc_shift) * 1.15), xaxt = "n", xlab = "",
     ylab = "Absolute log2 fold-change shift",
     main = "Effect-size changes in full-analysis significant genes")
points(locations, effects$p90_absolute_lfc_shift, pch = 17, col = "#A54C2B")
axis(1, at = locations, labels = short_labels, las = 2, cex.axis = 0.84)
mtext("Omitted biological sample", side = 1, line = 6.5)
legend("topright", legend = c("Median", "90th percentile"), pch = c(19, 17),
       col = c("#315A8A", "#A54C2B"), bty = "n")
invisible(dev.off())
