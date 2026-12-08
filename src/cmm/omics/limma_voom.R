# limma-voom on RNA-seq counts (Law et al. 2014), called by
# cmm.omics.differential.gene_directions_limma_voom. CMM does not reimplement edgeR or limma;
# this script runs the standard pipeline and writes limma's own statistics back.
#
#   DGEList -> filterByExpr (edgeR) -> calcNormFactors (TMM) -> voom -> lmFit -> eBayes
#
# Usage: Rscript --vanilla limma_voom.R <counts.csv> <n_source> <output.csv> <versions.txt> [paired]
#   counts.csv : first column gene id, then n_source source columns, then the target columns,
#                raw (non-negative integer) read counts for every measured gene
#   paired     : optional literal "paired"; the design becomes ~pair + group, as in
#                limma_moderated_t.R
#   output.csv : gene_id, tested, log2_fold_change, t_statistic, p_value, p_adjusted_bh, B,
#                df_total, df_prior, s2_prior, norm_factor_min, norm_factor_max
#                (one row per input gene, input order; genes removed by filterByExpr have
#                tested = FALSE and missing statistics)

args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(4L, 5L)) || (length(args) == 5L && args[[5]] != "paired")) {
  stop("usage: limma_voom.R <counts.csv> <n_source> <output.csv> <versions.txt> [paired]")
}
paired <- length(args) == 5L
suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
})

table <- read.csv(args[[1]], check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character")
ids <- table[[1]]
counts <- as.matrix(table[, -1, drop = FALSE])
storage.mode(counts) <- "double"
rownames(counts) <- ids
if (any(!is.finite(counts)) || any(counts < 0) || any(counts != round(counts))) {
  stop("voom needs raw read counts: non-negative whole numbers")
}
n_source <- as.integer(args[[2]])
n_target <- ncol(counts) - n_source
if (n_source < 2L || n_target < 2L) {
  stop("limma-voom needs at least two replicates per state")
}
if (paired && n_source != n_target) {
  stop("a paired design needs the same number of source and target columns")
}

group <- factor(c(rep("source", n_source), rep("target", n_target)),
                levels = c("source", "target"))
if (paired) {
  pair <- factor(c(seq_len(n_source), seq_len(n_target)))
  design <- model.matrix(~pair + group)
} else {
  design <- model.matrix(~group)
}

dge <- DGEList(counts = counts, group = group)
keep <- filterByExpr(dge, design = design)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
v <- voom(dge, design)
fit <- eBayes(lmFit(v, design))
top <- topTable(fit, coef = "grouptarget", number = Inf, sort.by = "none",
                adjust.method = "BH")
kept <- rownames(dge)
top <- top[kept, , drop = FALSE]

na <- rep(NA_real_, length(ids))
names(na) <- ids
fill <- function(values) {
  out <- na
  out[kept] <- values
  unname(out)
}
df_total <- na
df_total[kept] <- fit$df.total
out <- data.frame(
  gene_id = ids,
  tested = ids %in% kept,
  log2_fold_change = fill(top$logFC),
  t_statistic = fill(top$t),
  p_value = fill(top$P.Value),
  p_adjusted_bh = fill(top$adj.P.Val),
  B = fill(top$B),
  df_total = unname(df_total),
  df_prior = rep(fit$df.prior, length(ids)),
  s2_prior = rep(fit$s2.prior, length(ids)),
  norm_factor_min = rep(min(dge$samples$norm.factors), length(ids)),
  norm_factor_max = rep(max(dge$samples$norm.factors), length(ids)),
  check.names = FALSE
)
write.csv(out, args[[3]], row.names = FALSE)
writeLines(c(paste0("limma=", as.character(packageVersion("limma"))),
             paste0("edgeR=", as.character(packageVersion("edgeR"))),
             paste0("R=", R.version$major, ".", R.version$minor)),
           args[[4]])
