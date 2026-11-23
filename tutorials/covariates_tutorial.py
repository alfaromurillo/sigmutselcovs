# ---
# jupyter:
#   jupytext:
#     formats: py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Gene covariates for mutation-rate models: a first-week tutorial
#
# Somatic mutations are not spread evenly over the genome. Genes that
# replicate late, sit in closed chromatin or are not transcribed
# collect more passenger mutations than early-replicating, open,
# expressed ones. A model that estimates a gene's neutral mutation rate
# (to then ask whether the gene is under selection) has to account for
# that, and it does so with **gene covariates**: numbers per gene,
# such as replication timing, histone marks, chromatin accessibility
# and expression, measured in the tissue the tumors came from.
#
# `sigmutselcovs` builds those covariate matrices for every TCGA cohort
# and publishes them on Zenodo, so you do not have to download the
# tens of gigabytes of raw tracks behind them. This tutorial shows how
# to:
#
# 1. fetch a cohort's matrix and its principal components (one call,
#    a few hundred MB, no account needed);
# 2. read what the columns are;
# 3. place a gene the record does not have into the published
#    components (`project_genes`);
# 4. use the components as covariates in **sigmutsel**, and
# 5. use them as covariates in **dNdScv** (R), with the three ways that
#    can go silently wrong.
#
# **Prerequisites.** Python 3.12 with `pip install sigmutselcovs`
# (or `pip install git+https://github.com/alfaromurillo/sigmutselcovs`),
# about 1 GB of disk, an internet connection. Part 5 also needs R
# (4.3 or later) with `dndscv` installed
# (`remotes::install_github("im3sanger/dndscv")`). No prior
# genomics software is assumed.
#
# **Runtime** (measured on a desktop with a 100 Mb/s connection; the
# numbers in this page's outputs come from that run):
#
# | step | time | download |
# |---|---|---|
# | 1. fetch components and dictionary | ~1 min | ~230 MB, cached |
# | 2-3. explore, project a gene | seconds | a few MB |
# | 5. export for dNdScv (Python) | 30 s | none |
# | 5. three dNdScv runs (R), 7.3 GB of memory | 5 min | none |
#
# The cohort is **HNSC** (TCGA head and neck squamous cell carcinoma),
# the same one the sigmutsel tutorial uses; change `PROJECT` to any of
# the 33 published cohorts.

# %%
from pathlib import Path

import pandas as pd

import sigmutselcovs

PROJECT = "HNSC"
WORK = Path("hnsc")  # everything this tutorial writes goes here
WORK.mkdir(exist_ok=True)
print(sigmutselcovs.__version__)

# %% [markdown]
# ## 1. Fetch the components
#
# A cohort's Zenodo record holds two kinds of matrix, both indexed by
# Ensembl gene id (`ENSG...`, version stripped):
#
# - `cov_matrix_full.parquet`: every raw covariate column of the
#   cohort's own matrix (0.5-1 GB, mostly per-sample expression);
# - `cov_matrix_pca.parquet`: the **principal components** of the
#   cohort's matrix joined with a tissue-agnostic pool (`GENERIC`,
#   published as its own record), a few hundred MB. These components
#   are what sigmutsel's covariate model is fitted on.
#
# `fetch_covariate_matrix` downloads a file once and caches it (under
# `~/.cache/sigmutselcovs/`, or `$XDG_CACHE_HOME`).

# %%
pcs = sigmutselcovs.fetch_covariate_matrix(
    PROJECT
)  # "pca" is the default
print(pcs.shape)
pcs.iloc[:3, :5]

# %% [markdown]
# One row per gene, one column per component, `PC1` explaining the
# most variance. **What to check:** the index is Ensembl gene ids and
# there are no missing values (every gene has scores, including genes
# missing some raw covariates, see below).

# %%
assert pcs.index.str.startswith("ENSG").all()
assert not pcs.isna().any().any()

# %% [markdown]
# The record's manifest says how the components were made. Three
# fields matter in practice:
#
# - `fitted_n_components`: how many components the production model
#   for this cohort uses, chosen by held-out cross-validation. More
#   components are published (up to 99% of the variance) so you can
#   choose your own number, but the first `k` are always the same.
# - `indicator_columns`: genes missing part of a covariate block (no
#   replication timing, say) get their missing values set to the
#   column mean; a 0/1 indicator per block lets a model learn how
#   such genes differ. They are in `pca_indicators.parquet`.
# - `n_genes_incomplete`: how many genes that applies to.

# %%
import json

paths = sigmutselcovs.fetch_covariate_artifacts(
    PROJECT,
    artifacts=(
        "pca_manifest",
        "pca_indicators",
        "pca_genes",
        "cov_matrix_columns",
    ),
)
manifest = json.loads(Path(paths["pca_manifest"]).read_text())
for key in (
    "release",
    "matrix",
    "raw_columns",
    "n_genes",
    "n_genes_incomplete",
    "fitted_n_components",
    "indicator_columns",
):
    print(f"{key:>22}: {manifest[key]}")

indicators = pd.read_parquet(paths["pca_indicators"])
indicators.sum()

# %% [markdown]
# Here 85% of the genes have every covariate; the rest miss mostly
# chromatin marks (genes outside the older hg19 annotation the
# Roadmap tracks were mapped with). How much variance the leading
# components carry:

# %%
import numpy as np

ratio = np.asarray(manifest["explained_variance_ratio"])
for k in (1, 5, 20, 100, manifest["fitted_n_components"]):
    print(
        f"first {k:>3} components: {ratio[:k].sum():.1%} of the variance"
    )

# %% [markdown]
# **Reading this.** `PC1` alone carries most of the variance: the
# columns are dominated by thousands of per-tumor expression columns,
# which move together. Explained variance is *not* how you choose the
# number of components for a rate model; what matters is how well the
# model predicts mutation counts of held-out genes (the production
# number was chosen that way), so do not pick `k` from this table.

# %% [markdown]
# ## 2. What the columns are
#
# The column dictionary has one row per raw column of the cohort's own
# matrix: where it came from (`source`), what it measures, the cell
# line or epigenome, the genome assembly it was mapped on, its units
# and the transform applied before the PCA.

# %%
dictionary = pd.read_csv(paths["cov_matrix_columns"])
dictionary.groupby("source").agg(
    columns=("column", "size"),
    example=("column", "first"),
    units=("units", "first"),
)

# %% [markdown]
# The sources, in plain words:
#
# | source | what it is |
# |---|---|
# | `gexp_per_sample` | expression of each gene in each TCGA tumor of the cohort (RNA-seq, several STAR metrics) |
# | `gexp_mean` | the same, averaged over tumors |
# | `gtex` | median expression in the matching normal tissue (GTEx) |
# | `roadmap` | histone marks (H3K4me1/3, H3K27ac, H3K36me3, H3K27me3, H3K9me3) in matching Roadmap epigenomes |
# | `encode_chromatin` | ENCODE chromatin tracks of matching cell lines |
# | `atac` | chromatin accessibility in the cohort's own tumors (TCGA ATAC-seq) |
# | `mrt`, `clr` | replication timing (Repli-seq): mean replication time, and the per-fraction log-ratios |
#
# Every column is a gene-level summary (for chromatin, the mean signal
# over the gene's coding span, log-transformed). The `GENERIC` record
# adds the same kinds of tracks from other tissues, so a cohort whose
# tissue lacks, say, replication timing still gets some. To read a few
# raw columns without downloading the whole full matrix, ask for them
# by name or block; only those bytes are transferred:

# %%
rt = sigmutselcovs.fetch_covariate_matrix(
    PROJECT, "full", blocks=["replication_timing"]
)
rt.describe().T[["count", "mean", "min", "max"]]

# %% [markdown]
# `mrt` is the mean replication time of the gene, scaled to [0, 1]
# (0 early, 1 late); the `clr_rt_*` columns are the share of the
# gene's signal in each of six S-phase fractions, as centred
# log-ratios. The raw matrix covers every GENCODE gene (about 57,000,
# non-coding ones included), more than the 19,155 genes of the
# components (the genes of the exome target that the mutation model
# covers), and `count` is how many have a value: genes without one are
# missing (in the components, `miss_replication_timing` flags them).

# %% [markdown]
# ## 3. A gene the record does not have
#
# If your mutation data include a gene that is not in the record (a
# newer annotation, a custom locus), `project_genes` places it in the
# published components from whatever raw covariates you have for it;
# missing columns are allowed and are treated exactly as the record
# treated missing values. It downloads the basis once (the loadings,
# ~150 MB), so keep the `basis` to project many batches.
#
# As an illustration we take a gene that *is* in the record, KRAS, and
# project it from its replication-timing columns alone, pretending
# everything else is unknown.

# %%
basis = sigmutselcovs.fetch_component_basis(PROJECT)
kras = "ENSG00000133703"
partial = rt.loc[[kras]]
projected = sigmutselcovs.project_genes(
    PROJECT, partial, n_components=5, basis=basis
)
comparison = pd.DataFrame(
    {
        "published (all covariates)": pcs.loc[kras].iloc[:5],
        "projected (replication timing only)": projected.iloc[0, :5],
    }
)
print(projected.filter(like="miss_"))
comparison

# %% [markdown]
# **Reading this.** The projection from replication timing alone puts
# KRAS near the centre (scores near 0) on the leading components,
# which are dominated by expression and chromatin, and all four
# indicators are 1: the gene misses (part of) every block. Even
# replication timing counts as incomplete, because the components also
# use the GENERIC pool's pooled replication timing (`rt_pool_z`, in the
# GENERIC record), which we did not pass. That is the honest answer
# when only some covariates are known. With the gene's full row of raw
# covariates, from both records (or your own build, `sigmutselcovs
# build`), `project_genes` gives the published scores, up to the
# rounding of the loadings, which are stored in single precision.

# %% [markdown]
# ## 4. In sigmutsel
#
# The sigmutsel tutorial fits its model on these components. The
# design is the first `k` components plus the missing-block
# indicators, handed to the model as they are:
#
# ```python
# design = pd.concat([pcs.iloc[:, :k], indicators], axis=1)
# model.assign_cov_matrix(design)       # used as given: no second PCA
# model.compute_channel_base_mus()
# model.estimate_channel_rg_cov_effects(excluded_samples=..., sample="full")
# ```
#
# Production uses `k = fitted_n_components` (300 for HNSC). A smaller
# `k` fits faster and, for the strongest selected genes and variants,
# changes little; compare two values of `k` on held-out genes before
# you rely on one (sigmutsel's `cross_validation` module).
#
# **Common mistakes.**
#
# - Running a second PCA on the components (`run_pca=True`): they are
#   already the decomposition, and a second PCA reorders them.
# - Leaving the indicators out: genes with incomplete covariates then
#   share the complete genes' covariate effect, which overstates or
#   understates their rate.
# - Mixing records of different releases (`manifest["release"]`): the
#   components of two releases are different decompositions.

# %% [markdown]
# ## 5. In dNdScv (R)
#
# dNdScv (Martincorena et al. 2017) fits a negative binomial
# regression of each gene's synonymous count on covariates, by default
# a set of 20 principal components of epigenomic tracks
# (`covariates_hg19_hg38_epigenome_pcawg`). You can give it a cohort's
# own components instead. Two inputs are needed: the mutations and the
# covariate matrix. We write both from Python, as plain text (dNdScv
# reads data frames and matrices; no Python is needed on the R side).
#
# **The mutations.** dNdScv wants one row per mutation with
# `sampleID, chr, pos, ref, mut`, on the same assembly as its RefCDS
# (GRCh38 for `refdb = "hg38"`), with chromosome names **without the
# `chr` prefix**. We read the HNSC MAFs downloaded and selected in the
# sigmutsel tutorial (one primary tumor per patient, treatment-naive);
# point `MAF_DIR` at your own selection otherwise.

# %%
MAF_DIR = WORK / "all_maf_files"  # from the sigmutsel tutorial
columns = [
    "Tumor_Sample_Barcode",
    "Chromosome",
    "Start_Position",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
]
mutations = pd.concat(
    pd.read_csv(f, sep="\t", comment="#", usecols=columns, dtype=str)
    for f in sorted(MAF_DIR.glob("*.maf"))
)[
    columns
]  # usecols keeps the file's column order: reorder
mutations.columns = ["sampleID", "chr", "pos", "ref", "mut"]
mutations["chr"] = mutations["chr"].str.removeprefix("chr")
mutations.to_csv(WORK / "dndscv_mutations.tsv", sep="\t", index=False)
print(
    f"{len(mutations):,} calls in {mutations.sampleID.nunique()} tumors"
)

# %% [markdown]
# **The covariates.** The first `k` components, rows named by Ensembl
# id. dNdScv only reads the first `maxcovs` columns (20 by default),
# so write exactly the number you mean to use and pass the same number
# as `maxcovs`. We write two files, `k = 20` (dNdScv's default size)
# and `k = 100`, to compare.

# %%
for k in (20, 100):
    pcs.iloc[:, :k].to_csv(WORK / f"dndscv_cv_{PROJECT}_{k}.csv")

# %% [markdown]
# Now in R, `dndscv_with_sigmutselcovs.R` (next to this file) runs
# dNdScv three times: with its default covariates, and with our 20 and
# 100 components:
#
# ```sh
# Rscript dndscv_with_sigmutselcovs.R hnsc HNSC
# ```
#
# The three things that go wrong **silently** with custom covariates,
# and what the script does about each:
#
# 1. **Gene names.** dNdScv indexes the covariate matrix by its RefCDS
#    gene *symbol* and stops with an error (or, for genes you did not
#    restrict away, `subscript out of bounds`) when a RefCDS gene has
#    no row. The script maps our Ensembl ids to RefCDS symbols through
#    RefCDS's own `gene_id` (so both CDKN2A isoforms get CDKN2A's row),
#    then passes `gene_list = intersect(...)`, the genes that have both.
# 2. **`maxcovs`.** Columns beyond `maxcovs` (default 20) are dropped
#    with only a warning. The script passes `maxcovs = ncol(cv)`.
# 3. **The covariates can be dropped altogether.** If `glm.nb` raises
#    *any* warning (typically "iteration limit reached" in
#    `theta.ml`), dNdScv catches it and refits **without
#    covariates**, printing nothing about it. Check the fitted
#    regression: `length(coef(out$nbreg))` is `k + 2` when the
#    covariates were used (the intercept, `exp_syn`, which the `.` in
#    dNdScv's formula `n_syn ~ offset(log(exp_syn)) + .` takes as a
#    regressor too, and one per covariate) and 0 when they were
#    dropped. The script warns if they were.
#
# What to compare between the runs: `out$nbreg$theta`, the negative
# binomial's size parameter. Covariates that explain more of the
# gene-to-gene variation in synonymous counts leave less
# overdispersion, i.e. a **larger theta**. That is an in-sample
# measure; a held-out comparison (fit on part of the genes, score the
# rest) is the fair one, and is how the components were chosen for
# sigmutsel.

# %% [markdown]
# The output of that run on this tutorial's data (copied from the
# terminal):
#
# ```text
# 69489 calls in 410 tumors
# 19216 RefCDS genes, 18586 with our covariates
# default (epigenome PCs, 20)      genes 18586  coefficients  22 of  22  theta  6.340    97 s
# HNSC components, k = 20          genes 18586  coefficients  22 of  22  theta  5.180    96 s
# HNSC components, k = 100         genes 18586  coefficients 102 of 102  theta  8.366   103 s
# Genes with qglobal_cv < 0.1:
#   default   31: TP53 CDKN2A.p14arf PIK3CA HRAS NOTCH1 CASP8 CDKN2A.p16INK4a NSD1 FAT1 KMT2D AJUBA HLA-B FBXW7 NFE2L2 HLA-A TGFBR2 EPHA2 ZNF750 KRT5 B2M PTEN CTCF EP300 RB1 KDM6A
#   k20       31: TP53 CDKN2A.p14arf PIK3CA HRAS CDKN2A.p16INK4a NOTCH1 CASP8 NSD1 FAT1 KMT2D HLA-B AJUBA HLA-A NFE2L2 FBXW7 TGFBR2 EPHA2 ZNF750 KRT5 B2M RARG CTCF PTEN KEAP1 ARID2
#   k100      30: TP53 CDKN2A.p14arf PIK3CA HRAS NOTCH1 CASP8 CDKN2A.p16INK4a NSD1 FAT1 KMT2D HLA-B HLA-A AJUBA FBXW7 NFE2L2 TGFBR2 ZNF750 EPHA2 PTEN B2M RARG KDM6A ARID2 RB1 CTCF
# ```

# %% [markdown]
# **Reading this.** The three runs fit on the same 18,586 genes. With
# our first 20 components theta is *lower* than with dNdScv's own 20
# (5.2 against 6.3): for this cohort, the first 20 components of a
# matrix dominated by per-tumor expression explain less of the
# synonymous counts than dNdScv's epigenomic components. With 100
# components theta rises to 8.4, above both; but 100 coefficients fitted
# on the same counts they are scored on always explain more, so this
# comparison cannot say whether the gain is real. Only a held-out
# comparison can (fit on part of the genes, score the others), which is
# why sigmutsel's number of components is chosen that way. The genes
# called hardly move (30 or 31 per run; the script prints the first
# 25): the strongly selected genes of head and neck cancer (TP53,
# CDKN2A, PIK3CA, HRAS, NOTCH1, CASP8, NSD1, FAT1, ...) are called
# whatever the covariates, and the runs differ only in the genes near
# the threshold. In every run the coefficient count is `k + 2`: no
# covariates were dropped.

# %% [markdown]
# ## What next
#
# Project ideas that need nothing beyond this tutorial:
#
# - **Which covariates matter for which cohort?** Fit dNdScv (or
#   sigmutsel) with only one block's raw columns (`blocks=[...]`) and
#   compare theta, or better a held-out score, across blocks and
#   cohorts.
# - **How many components?** Repeat part 5 for `k` = 5, 10, 20, 50,
#   100, 200 and plot theta against `k`; then do it held out (fit on
#   80% of the genes, score the other 20%) and see where the two
#   curves disagree. That disagreement is overfitting.
# - **Do two cohorts share a mutational landscape?** Correlate the
#   loadings of two cohorts' leading components (`fetch_component_basis`)
#   on their shared columns.
# - **A cohort that is not in TCGA.** Build its matrix from public
#   tracks (`sigmutselcovs download`, `build`; see the package
#   `TUTORIAL.md`) or place its genes in a TCGA cohort's components
#   with `project_genes`.
#
# ## Troubleshooting
#
# - `CovariateArtifactsUnavailable`: the cohort has no published
#   record; the message prints the download and build commands.
# - A download stops halfway: rerun; cached files are checked and
#   reused, and `force=True` downloads again.
# - dNdScv says `mutations have a wrong reference base`: the calls are
#   not GRCh38, or the `chr` prefix was not removed.
