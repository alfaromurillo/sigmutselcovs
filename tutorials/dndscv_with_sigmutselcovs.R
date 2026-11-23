#!/usr/bin/env Rscript
# dNdScv with a sigmutselcovs record's principal components as
# covariates, against dNdScv's own default covariates.
#
# Usage: Rscript dndscv_with_sigmutselcovs.R <work_dir> <PROJECT>
#
# <work_dir> holds what covariates_tutorial.py wrote:
#   dndscv_mutations.tsv          sampleID, chr, pos, ref, mut (GRCh38, no "chr")
#   dndscv_cv_<PROJECT>_<k>.csv   genes (Ensembl id) x first k components
#
# Needs: dndscv (remotes::install_github("im3sanger/dndscv")).

suppressMessages(library(dndscv))

args <- commandArgs(trailingOnly = TRUE)
work_dir <- if (length(args) >= 1) args[1] else "hnsc"
project <- if (length(args) >= 2) args[2] else "HNSC"

mutations <- read.delim(file.path(work_dir, "dndscv_mutations.tsv"),
                        colClasses = "character")
mutations$pos <- as.numeric(mutations$pos)
message(sprintf("%d calls in %d tumors", nrow(mutations),
                length(unique(mutations$sampleID))))

# RefCDS, the gene models dNdScv computes its opportunities on. Its
# genes are named by symbol, and each entry carries its Ensembl id:
# the bridge to our matrix, whose rows are Ensembl ids.
data("refcds_GRCh38_hg38", package = "dndscv")
refcds_genes <- data.frame(
  gene_name = sapply(RefCDS, function(x) x$gene_name),
  gene_id = sapply(RefCDS, function(x) x$gene_id)
)

read_components <- function(k) {
  cv <- read.csv(file.path(work_dir, sprintf("dndscv_cv_%s_%d.csv", project, k)),
                 row.names = 1, check.names = FALSE)
  # Pitfall 1: rows must be named by RefCDS gene symbol. Map through
  # RefCDS's own gene_id, so a gene with two RefCDS entries (CDKN2A's
  # p14arf and p16INK4a) gets its row twice, under each name.
  keep <- refcds_genes$gene_id %in% rownames(cv)
  m <- as.matrix(cv[refcds_genes$gene_id[keep], , drop = FALSE])
  rownames(m) <- refcds_genes$gene_name[keep]
  stopifnot(!anyNA(m))  # glm.nb cannot use NaN: dNdScv would fail
  m
}

run <- function(label, cv, gene_list = NULL) {
  t0 <- Sys.time()
  # Pitfall 2: only the first maxcovs columns are used (default 20),
  # with a warning nobody reads; pass the number you mean.
  maxcovs <- if (is.matrix(cv)) ncol(cv) else 20
  out <- dndscv(mutations, refdb = "hg38", cv = cv,
                gene_list = gene_list, maxcovs = maxcovs)
  # Pitfall 3: on ANY glm.nb warning dNdScv silently refits without
  # covariates (formula n_syn ~ offset(log(exp_syn)) - 1): the
  # regression then has no coefficients at all. With them it has
  # maxcovs + 2: the intercept, exp_syn (the "." of dNdScv's formula
  # takes it as a regressor too) and one per covariate.
  n_coef <- length(coef(out$nbreg))
  expected <- min(maxcovs, if (is.matrix(cv)) ncol(cv) else 20) + 2
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("%-32s genes %5d  coefficients %3d of %3d  theta %6.3f  %4.0f s\n",
              label, nrow(out$genemuts), n_coef, expected,
              out$nbreg$theta, secs))
  if (n_coef == 0) {
    warning(sprintf("%s: dNdScv dropped the covariates", label))
  } else if (n_coef != expected) {
    warning(sprintf("%s: %d coefficients, expected %d", label, n_coef,
                    expected))
  }
  out
}

components <- lapply(c(k20 = 20, k100 = 100), read_components)
# Pitfall 1, continued: restrict every run to the genes that have a
# row in both (the same genes for all three, so their thetas compare).
genes <- intersect(rownames(components$k20), refcds_genes$gene_name)
message(sprintf("%d RefCDS genes, %d with our covariates",
                nrow(refcds_genes), length(genes)))

cat("\n")
results <- list(
  default = run("default (epigenome PCs, 20)", "hg19_hg38_epigenome_pcawg",
                gene_list = genes)
)
for (name in names(components)) {
  results[[name]] <- run(
    sprintf("%s components, k = %d", project, ncol(components[[name]])),
    components[[name]], gene_list = genes)
}

# The genes each run calls at q < 0.1 (qglobal_cv: dNdScv's global
# test of each gene, substitutions and indels, with covariates).
cat("\nGenes with qglobal_cv < 0.1:\n")
for (name in names(results)) {
  sel <- results[[name]]$sel_cv
  hits <- sel$gene_name[sel$qglobal_cv < 0.1]
  cat(sprintf("  %-8s %3d: %s\n", name, length(hits),
              paste(head(hits, 25), collapse = " ")))
}
