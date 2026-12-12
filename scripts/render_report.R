args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript render_report.R single_results balanced_results report.html")
}

single_dir <- args[1]
balanced_dir <- args[2]
output_dir <- dirname(args[3])
if (!all(dir.exists(c(single_dir, balanced_dir, output_dir)))) {
  stop("Input result directories and the output parent directory must exist.")
}
if (!grepl("\\.html$", args[3], ignore.case = TRUE)) stop("Expected an .html output path.")
qc_dir <- file.path(single_dir, "qc")
template_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))

read_result <- function(directory, name) {
  read.delim(file.path(directory, name), check.names = FALSE)
}
single_runs <- read_result(single_dir, "run_summary.tsv")
balanced_runs <- read_result(balanced_dir, "run_summary.tsv")
single_genes <- read_result(single_dir, "gene_stability.tsv")
balanced_genes <- read_result(balanced_dir, "gene_stability.tsv")
info <- readLines(file.path(single_dir, "analysis_info.txt"))
balanced_info <- readLines(file.path(balanced_dir, "analysis_info.txt"))

single_full <- single_runs[single_runs$run_id == "full", ]
balanced_full <- balanced_runs[balanced_runs$run_id == "full", ]
single_n <- nrow(single_runs) - 1L
balanced_n <- nrow(balanced_runs) - 1L
idx <- match(single_genes$gene_id, balanced_genes$gene_id)
shared_columns <- c("gene_id", "full_log2_fold_change", "full_padj")
if (nrow(single_full) != 1L || nrow(balanced_full) != 1L ||
    single_n < 1L || balanced_n < 1L ||
    !all(c("omitted_low_nitrate", "omitted_reference") %in% names(balanced_runs)) ||
    !identical(single_full$included_samples, balanced_full$included_samples) ||
    !identical(single_full$n_genes, balanced_full$n_genes) ||
    !identical(single_full$n_significant, balanced_full$n_significant) ||
    nrow(single_genes) != single_full$n_significant ||
    nrow(single_genes) != nrow(balanced_genes) || anyNA(idx) || anyDuplicated(idx) ||
    !identical(as.list(single_genes[shared_columns]), as.list(balanced_genes[idx, shared_columns]))) {
  stop("The result directories must contain matching full-analysis baselines.")
}

escape <- function(text) {
  text <- gsub("&", "&amp;", text, fixed = TRUE)
  text <- gsub("<", "&lt;", text, fixed = TRUE)
  text <- gsub(">", "&gt;", text, fixed = TRUE)
  gsub('"', "&quot;", text, fixed = TRUE)
}
relative_url <- function(path) {
  target <- strsplit(normalizePath(path, winslash = "/", mustWork = TRUE), "/", fixed = TRUE)[[1]]
  origin <- strsplit(normalizePath(output_dir, winslash = "/", mustWork = TRUE),
                     "/", fixed = TRUE)[[1]]
  limit <- min(length(origin), length(target))
  matches <- origin[seq_len(limit)] == target[seq_len(limit)]
  if (!matches[1]) stop("Report and linked results must be on the same volume.")
  shared <- if (all(matches)) limit else which(!matches)[1] - 1L
  parts <- c(rep("..", length(origin) - shared), target[seq.int(shared + 1L, length(target))])
  paste(vapply(parts, URLencode, character(1), reserved = TRUE), collapse = "/")
}
embedded_png <- function(path) {
  if (!file.exists(path)) stop("Missing PNG file: ", path)
  bytes <- as.integer(readBin(path, "raw", n = file.size(path)))
  if (!identical(bytes[1:8], c(137L, 80L, 78L, 71L, 13L, 10L, 26L, 10L))) {
    stop("Expected a PNG file: ", path)
  }
  padding <- (3L - length(bytes) %% 3L) %% 3L
  triples <- matrix(c(bytes, rep(0L, padding)), nrow = 3L)
  a <- triples[1, ]
  b <- triples[2, ]
  c_byte <- triples[3, ]
  symbols <- c(LETTERS, letters, 0:9, "+", "/")
  digits <- rbind(a %/% 4L, a %% 4L * 16L + b %/% 16L,
                  b %% 16L * 4L + c_byte %/% 64L, c_byte %% 64L)
  encoded <- symbols[as.vector(digits) + 1L]
  if (padding) encoded[seq.int(length(encoded) - padding + 1L, length(encoded))] <- "="
  paste0("data:image/png;base64,", paste(encoded, collapse = ""))
}
image_element <- function(dir, name, alt) {
  sprintf('<img src="%s" alt="%s">', embedded_png(file.path(dir, name)), alt)
}
link <- function(dir, name, label) {
  sprintf('<li><a href="%s">%s</a></li>',
          escape(relative_url(file.path(dir, name))), escape(label))
}
parameter <- function(key) {
  prefix <- paste0(key, ": ")
  single <- substring(info[startsWith(info, prefix)], nchar(prefix) + 1L)
  balanced <- substring(balanced_info[startsWith(balanced_info, prefix)], nchar(prefix) + 1L)
  if (length(single) != 1L || !identical(single, balanced)) stop("Parameters differ for ", key)
  escape(single)
}
version_line <- grep("^R version ", info, value = TRUE)[1]
deseq_line <- grep("DESeq2_[0-9.]+", info, value = TRUE)[1]
version <- paste(sub("^R version ([0-9.]+).*$", "R \\1", version_line),
                 sub("^.*DESeq2_([0-9.]+).*$", "DESeq2 \\1", deseq_line), sep = " / ")
if (anyNA(c(version_line, deseq_line))) stop("Software versions are missing.")

count_format <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
frequency <- function(x, denominator) paste(x, "/", denominator)
rows <- sprintf(
  paste0('<tr data-gene="%s"%s><th scope="row">%s</th><td>%.4f</td>',
         '<td>%.4g</td><td>%s</td><td>%s</td></tr>'),
  escape(toupper(single_genes$gene_id)),
  ifelse(seq_len(nrow(single_genes)) > 25L, " hidden", ""),
  escape(single_genes$gene_id), single_genes$full_log2_fold_change, single_genes$full_padj,
  frequency(single_genes$n_significant_same_direction, single_n),
  frequency(balanced_genes$n_significant_same_direction[idx], balanced_n)
)
score_range <- function(runs) {
  scores <- runs$jaccard[runs$run_id != "full"]
  if (!any(is.finite(scores))) return("NA")
  paste(sprintf("%.3f", range(scores, na.rm = TRUE)), collapse = intToUtf8(8211L))
}
parts <- list(
  GENE_N = count_format(single_full$n_genes),
  SIG_N = count_format(single_full$n_significant),
  CONTRAST = parameter("Contrast"),
  FILTER = parameter("Count filter"),
  DETECTION = parameter("Detection"),
  VERSIONS = escape(version),
  GROUPS = paste(single_full$n_low_nitrate, "/", single_full$n_reference),
  SINGLE_N = single_n, BALANCED_N = balanced_n,
  SINGLE_RANGE = score_range(single_runs), BALANCED_RANGE = score_range(balanced_runs),
  SINGLE_STABLE = count_format(sum(single_genes$n_significant_same_direction == single_n)),
  BALANCED_STABLE = count_format(sum(balanced_genes$n_significant_same_direction == balanced_n)),
  BAR = image_element(single_dir, "jaccard_by_omitted_sample.png", "Leave-one-out Jaccard similarity"),
  HEATMAP = image_element(balanced_dir, "balanced_jaccard_heatmap.png", "Balanced omission Jaccard heatmap"),
  PCA = image_element(qc_dir, "sample_pca.png", "PCA of the eight samples"),
  EFFECT = image_element(qc_dir, "effect_shift.png", "Absolute log2 fold-change shifts"),
  ROWS = rows,
  LINKS = c(
    link(single_dir, "run_summary.tsv", "\u9010\u4e00\u7559\u51fa\u8fd0\u884c\u6c47\u603b (TSV)"),
    link(single_dir, "gene_stability.tsv", "\u9010\u4e00\u7559\u51fa\u57fa\u56e0\u7a33\u5b9a\u6027 (TSV)"),
    link(single_dir, "all_run_results.tsv", "\u9010\u4e00\u7559\u51fa\u5b8c\u6574\u7ed3\u679c (TSV)"),
    link(balanced_dir, "run_summary.tsv", "\u7b49\u6837\u672c\u91cf\u8fd0\u884c\u6c47\u603b (TSV)"),
    link(balanced_dir, "gene_stability.tsv", "\u7b49\u6837\u672c\u91cf\u57fa\u56e0\u7a33\u5b9a\u6027 (TSV)"),
    link(balanced_dir, "all_run_results.tsv", "\u7b49\u6837\u672c\u91cf\u5b8c\u6574\u7ed3\u679c (TSV)"),
    link(balanced_dir, "balanced_jaccard_matrix.tsv", "Jaccard \u76f8\u4f3c\u5ea6\u77e9\u9635 (TSV)"),
    link(qc_dir, "sample_qc.tsv", "\u6837\u672c\u8d28\u63a7 (TSV)"),
    link(qc_dir, "effect_shift_by_omitted_sample.tsv", "\u6548\u5e94\u91cf\u504f\u79fb (TSV)")
  )
)
template <- readLines(file.path(template_dir, "report_template.html"), encoding = "UTF-8")
render_line <- function(line) {
  for (key in names(parts)) {
    token <- paste0("{{", key, "}}")
    if (identical(line, token)) return(as.character(parts[[key]]))
    if (length(parts[[key]]) == 1L) {
      line <- sub(token, as.character(parts[[key]]), line, fixed = TRUE)
    }
  }
  line
}
report <- unlist(lapply(template, render_line), use.names = FALSE)
writeLines(enc2utf8(report), file.path(output_dir, basename(args[3])), useBytes = TRUE)
