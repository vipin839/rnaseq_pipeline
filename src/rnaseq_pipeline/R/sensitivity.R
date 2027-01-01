#!/usr/bin/env Rscript
# Repeats the DESeq2 test of deseq2_pipeline.R without some of the samples (called by sensitivity.py).
#   Rscript sensitivity.R <params.json>
# The refit "all" leaves nothing out and must give the primary results again; Python compares them.
suppressPackageStartupMessages({ library(jsonlite); library(DESeq2) })

msg <- function(tag, ...) cat(sprintf("[%s] %s\n", tag, paste0(...)))
write_tsv_df <- function(df, path) write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

main <- function() {
  p <- fromJSON(commandArgs(trailingOnly = TRUE)[1], simplifyVector = TRUE, simplifyDataFrame = FALSE)
  m <- as.matrix(read.delim(p$counts, check.names = FALSE, row.names = 1))
  storage.mode(m) <- "integer"
  meta <- read.delim(p$metadata, check.names = FALSE, colClasses = "character")
  rownames(meta) <- meta$sample
  stopifnot(identical(colnames(m), meta$sample))
  voi <- p$variable_of_interest
  for (r in p$refits) {
    x <- meta[r$samples, , drop = FALSE]
    for (v in p$variables) x[[v]] <- factor(x[[v]])
    x[[voi]] <- relevel(x[[voi]], ref = p$reference_level)
    dds <- DESeqDataSetFromMatrix(countData = m[, r$samples, drop = FALSE], colData = x, design = as.formula(p$formula))
    keep <- rowSums(counts(dds) >= p$min_count_filter$min_count) >= r$min_samples
    dds <- DESeq(dds[keep, ], quiet = TRUE)
    for (i in seq_len(nrow(p$contrasts))) {
      num <- p$contrasts[i, 1]; den <- p$contrasts[i, 2]
      res <- results(dds, contrast = c(voi, num, den), alpha = p$alpha, lfcThreshold = p$lfc_test_threshold,
                     independentFiltering = isTRUE(p$independent_filtering), cooksCutoff = isTRUE(p$cooks_cutoff))
      df <- data.frame(gene_id = rownames(res), baseMean = res$baseMean, log2FoldChange = res$log2FoldChange,
                       lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj)
      write_tsv_df(df, file.path(p$out_dir, paste0(r$id, ".", voi, "_", num, "_vs_", den, ".tsv")))
    }
    msg("OK", sprintf("%s: %d samples, %d genes tested", r$id, ncol(dds), nrow(dds)))
  }
}
tryCatch(main(), error = function(e) { msg("ERROR", conditionMessage(e)); quit(status = 1) })
