# Two-group moderated t-test with Bioconductor limma (Smyth 2004), called by
# cmm.omics.differential.gene_directions_limma. CMM does not reimplement limma; this script
# only fits the published model and writes limma's own statistics back.
#
# Usage: Rscript --vanilla limma_moderated_t.R <input.csv> <n_source> <output.csv> <versions.txt> [paired]
#   input.csv : first column gene id, then n_source source columns, then the target columns,
#               values already on the log2 scale
#   paired    : optional literal "paired". Source column k and target column k come from the
#               same subject (donor, patient, batch); the design gains a pair factor
#               (~pair + group) and the group coefficient is tested within pairs.
#   output.csv: gene_id, log2_fold_change, t_statistic, p_value, p_adjusted_bh, B,
#               df_total, df_prior, s2_prior  (one row per input gene, input order)

args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(4L, 5L)) || (length(args) == 5L && args[[5]] != "paired")) {
  stop("usage: limma_moderated_t.R <input.csv> <n_source> <output.csv> <versions.txt> [paired]")
}
paired <- length(args) == 5L
suppressPackageStartupMessages(library(limma))

table <- read.csv(args[[1]], check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character")
ids <- table[[1]]
values <- as.matrix(table[, -1, drop = FALSE])
storage.mode(values) <- "double"
rownames(values) <- ids
n_source <- as.integer(args[[2]])
n_target <- ncol(values) - n_source
if (n_source < 2L || n_target < 2L) {
  stop("limma needs at least two replicates per state")
}
if (paired && n_source != n_target) {
  stop("a paired design needs the same number of source and target columns")
}

# Source is the reference level, so the "grouptarget" coefficient is target - source (log2
# fold change); with a pair factor it is the within-pair difference.
group <- factor(c(rep("source", n_source), rep("target", n_target)),
                levels = c("source", "target"))
if (paired) {
  pair <- factor(c(seq_len(n_source), seq_len(n_target)))
  design <- model.matrix(~pair + group)
} else {
  design <- model.matrix(~group)
}
fit <- eBayes(lmFit(values, design))
top <- topTable(fit, coef = "grouptarget", number = Inf, sort.by = "none",
                adjust.method = "BH")
top <- top[ids, , drop = FALSE]

out <- data.frame(
  gene_id = ids,
  log2_fold_change = top$logFC,
  t_statistic = top$t,
  p_value = top$P.Value,
  p_adjusted_bh = top$adj.P.Val,
  B = top$B,
  df_total = fit$df.total,
  df_prior = rep(fit$df.prior, length(ids)),
  s2_prior = rep(fit$s2.prior, length(ids)),
  check.names = FALSE
)
write.csv(out, args[[3]], row.names = FALSE)
writeLines(c(paste0("limma=", as.character(packageVersion("limma"))),
             paste0("R=", R.version$major, ".", R.version$minor)),
           args[[4]])
