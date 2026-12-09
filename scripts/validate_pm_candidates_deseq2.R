#!/usr/bin/env Rscript
# Independent R DESeq2 cross-check of the PyDESeq2 fits in analyze_pm_candidates.py.
# Same samples, design and prefilter; compares FDR<0.05 calls and log2FC agreement.
Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~", " ", script_arg, fixed=TRUE))))
.libPaths(c(file.path(root, ".r-library"), .libPaths()))
suppressPackageStartupMessages({library(DESeq2); library(jsonlite)})
fits <- list(
  list(dir="results/olfactory_bulb/PM3_vs_Ctrl_batch1", design=~condition),
  list(dir="results/olfactory_bulb/PM10_vs_Ctrl_batch2", design=~condition),
  list(dir="results/hippocampus_prenatal_pm/PM_vs_Vehicle", design=~batch + condition))
for (fit in fits) {
  d <- file.path(root, fit$dir)
  counts <- as.matrix(read.table(gzfile(file.path(d, "counts.tsv.gz")), header=TRUE, row.names=1, sep="\t",
                                 check.names=FALSE, quote="", comment.char=""))
  meta <- read.table(file.path(d, "sample_metadata.tsv"), header=TRUE, row.names=1, sep="\t",
                     check.names=FALSE, quote="", comment.char="")
  stopifnot(identical(colnames(counts), rownames(meta)))
  meta$condition <- factor(meta$condition, levels=c("Control", "PM"))
  meta$batch <- factor(meta$batch)
  n_min <- min(table(meta$condition))
  counts <- counts[rowSums(counts >= 10) >= n_min, , drop=FALSE]
  storage.mode(counts) <- "integer"
  dds <- DESeqDataSetFromMatrix(counts, meta, design=fit$design)
  dds <- DESeq(dds, quiet=TRUE)
  res <- results(dds, contrast=c("condition", "PM", "Control"), alpha=.05)
  frame <- data.frame(gene_id=rownames(res), as.data.frame(res), row.names=NULL, check.names=FALSE)
  write.table(frame, gzfile(file.path(d, "R_DESeq2_check.tsv.gz")), sep="\t", quote=FALSE, row.names=FALSE, na="NA")
  py <- read.table(file.path(d, "DE.tsv"), header=TRUE, sep="\t", quote="", comment.char="", check.names=FALSE)
  m <- merge(py[, c("gene_id", "log2FoldChange", "padj")], frame[, c("gene_id", "log2FoldChange", "padj")],
             by="gene_id", suffixes=c("_py", "_R"))
  sig_py <- !is.na(m$padj_py) & m$padj_py < .05
  sig_R <- !is.na(m$padj_R) & m$padj_R < .05
  ok <- is.finite(m$log2FoldChange_py) & is.finite(m$log2FoldChange_R)
  out <- list(contrast=basename(d), genes_compared=nrow(m), FDR05_pydeseq2=sum(sig_py), FDR05_R=sum(sig_R),
              FDR05_both=sum(sig_py & sig_R), pearson_log2FC=cor(m$log2FoldChange_py[ok], m$log2FoldChange_R[ok]),
              R_version=R.version.string, DESeq2_version=as.character(packageVersion("DESeq2")))
  write_json(out, file.path(d, "R_DESeq2_check.json"), auto_unbox=TRUE, digits=NA, pretty=TRUE)
  message(toJSON(out, auto_unbox=TRUE))
}
