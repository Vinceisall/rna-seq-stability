args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript prepare_gse107988.R series_matrix.txt.gz counts.tar output_directory")
}

series <- readLines(gzfile(args[1]))
fields <- strsplit(grep("^!Sample_(title|geo_accession|characteristics_ch1|supplementary_file_1)\t",
                        series, value = TRUE), "\t", fixed = TRUE)
if (length(fields) == 0L || length(unique(lengths(fields))) != 1L) {
  stop("GEO sample metadata are missing or do not align.")
}
annotation <- do.call(rbind, fields)
key <- annotation[, 1]
annotation <- gsub('^"|"$', "", annotation[, -1, drop = FALSE])
col0 <- which(colSums(annotation[key == "!Sample_characteristics_ch1", , drop = FALSE] ==
                        "line: Col") != 0L)
if (length(col0) != 16L) stop("Expected 16 Col-0 technical runs in GSE107988.")

records <- lapply(col0, function(i) {
  sample_title <- annotation[key == "!Sample_title", i]
  gsm <- annotation[key == "!Sample_geo_accession", i]
  count_file <- basename(annotation[key == "!Sample_supplementary_file_1", i])
  details <- regmatches(sample_title, regexec(
    "^Col0_(1|10)mM_rep([1-4])_str[0-9]+ \\(run([12])\\)$", sample_title
  ))[[1]]
  if (length(details) != 4L) stop("Unexpected sample title: ", sample_title)
  dose <- as.integer(details[2])
  replicate <- as.integer(details[3])
  run <- as.integer(details[4])
  expected <- c("tissue: roots", paste0("kno3: ", dose, "mM"),
                paste0("replicate: rep", replicate), paste0("run: ", run))
  expected_file <- sprintf("^%s_Col_%d_[0-9]+_seqrun%d\\.txt\\.gz$", gsm, dose, run)
  if (!all(expected %in% annotation[key == "!Sample_characteristics_ch1", i]) ||
      !grepl("^GSM[0-9]+$", gsm) || !grepl(expected_file, count_file)) {
    stop("Unexpected source metadata for ", gsm)
  }
  data.frame(dose, replicate, run, gsm, count_file)
})
records <- do.call(rbind, records)
records <- records[order(records$dose, records$replicate, records$run), ]
if (anyDuplicated(records$gsm) || anyDuplicated(records$count_file) ||
    !all(table(records$dose, records$replicate, records$run) == 1L)) {
  stop("Expected exactly one file for each dose, replicate, and run.")
}

members <- untar(args[2], list = TRUE, tar = "internal")
if (!all(records$count_file %in% members) ||
    anyDuplicated(members[members %in% records$count_file])) {
  stop("The archive does not contain one copy of each selected count file.")
}
scratch <- tempfile("gse107988-")
dir.create(scratch)
if (untar(args[2], files = records$count_file, exdir = scratch, tar = "internal") != 0L) {
  stop("Could not extract all selected count files.")
}

read_run <- function(file) {
  path <- file.path(scratch, file)
  expected_header <- sub("^GSM[0-9]+_Col_([0-9]+)_([0-9]+)_", "Col.\\1.\\2_", file)
  expected_header <- sub("\\.txt\\.gz$", "", expected_header)
  x <- read.delim(path, check.names = FALSE, colClasses = "character", row.names = NULL)
  if (ncol(x) != 2L || names(x)[2] != expected_header || nrow(x) != 33602L ||
      anyNA(x[[1]]) || any(!nzchar(x[[1]])) || anyDuplicated(x[[1]]) ||
      anyNA(x[[2]]) || any(!grepl("^[0-9]+$", x[[2]]))) {
    stop("Unexpected count data in ", file)
  }
  setNames(as.numeric(x[[2]]), x[[1]])
}
run1 <- records[records$run == 1L, ]
run2 <- records[records$run == 2L, ]
sample_ids <- sprintf("Col0_%dmM_rep%d", run1$dose, run1$replicate)
genes <- sort(names(read_run(run1$count_file[1])), method = "radix")
merged <- lapply(seq_along(sample_ids), function(i) {
  first <- read_run(run1$count_file[i])
  second <- read_run(run2$count_file[i])
  if (!setequal(genes, names(first)) || !setequal(genes, names(second))) {
    stop("Count files have different gene identifiers for ", sample_ids[i])
  }
  total <- unname(first[genes] + second[genes])
  stopifnot(sum(total) == sum(first) + sum(second))
  total
})

counts <- data.frame(gene_id = genes, setNames(merged, sample_ids), check.names = FALSE)
samples <- data.frame(sample_id = sample_ids,
                      condition = ifelse(run1$dose == 10L, "reference", "low_nitrate"),
                      kno3_mM = run1$dose, biological_replicate = run1$replicate,
                      run1_gsm = run1$gsm, run2_gsm = run2$gsm,
                      run1_file = run1$count_file, run2_file = run2$count_file)
out_dir <- args[3]
if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) {
  stop("Could not create the output directory.")
}
write.table(counts, file.path(out_dir, "GSE107988_Col0_counts.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(samples, file.path(out_dir, "GSE107988_Col0_samples.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
unlink(file.path(scratch, records$count_file))
unlink(scratch, recursive = FALSE)
message("Prepared ", nrow(counts), " genes in ", nrow(samples), " biological samples.")
