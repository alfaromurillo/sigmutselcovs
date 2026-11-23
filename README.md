# sigmutselcovs

**Cohort-specific covariate matrices for mutation rate modeling**

## Overview

`sigmutselcovs` is a companion package to
[sigmutsel](https://github.com/alfaromurillo/sigmutsel) that builds
per-gene covariate matrices — replication timing, gene expression,
and chromatin accessibility — for any registered TCGA cohort,
and downloads the source data needed to build them.

- **Registry-driven**: a per-cohort registry
  (`data/projects.json`) maps a TCGA study code (e.g. `COAD`,
  `BRCA`) to its GTEx tissue, TCGA gene expression, TCGA ATAC-seq,
  Roadmap Epigenomics chromatin tracks, and replication-timing
  sources.
- **Downloads**: idempotent, resumable downloaders for GDC (via its
  files API), ENCODE, Roadmap Epigenomics, and GEO — no more
  manually maintained manifests or wget scripts.
- **Builds**: `build_covariate_matrix` assembles the full, simple,
  and TCGA-only covariate matrices, with a column dictionary
  documenting every column's source, assembly, and units.
- **Validates**: automatic data-sanity and biological-plausibility
  checks on every build.
- **Fetches**: pre-built matrices can be pulled from Zenodo instead
  of rebuilding from ~10s of GB of raw tracks.

## Start here: the tutorial

**[tutorials/covariates_tutorial.md](tutorials/covariates_tutorial.md)**
fetches a cohort's covariate components from Zenodo, explains what the
columns are, places a new gene in the published components, and uses
them as covariates in sigmutsel and in **dNdScv** (R), with the three
ways custom covariates go silently wrong in dNdScv. About 15 minutes;
its source, `tutorials/covariates_tutorial.py`, runs as a script or a
notebook, and `tutorials/dndscv_with_sigmutselcovs.R` is its R part.
[TUTORIAL.md](TUTORIAL.md) covers building a matrix from raw data.

## Installation

```bash
pip install git+https://github.com/alfaromurillo/sigmutselcovs.git
```

or from source, for development:

```bash
git clone https://github.com/alfaromurillo/sigmutselcovs.git
cd sigmutselcovs
pip install -e ".[dev]"
```

Fetching, building and validating matrices need nothing else.
Rebuilding the published components (`sigmutselcovs pca-basis`,
`build_component_basis`; or the older `pca-artifact`) also needs [sigmutsel](https://github.com/alfaromurillo/sigmutsel),
which it imports only then; `gdcfetch` is on PyPI and installs with
the package.

## Quick start: download pre-built matrices

Most users do not need to build anything. Every published cohort's
matrices are on Zenodo, one record per cohort (see `Supported
cohorts` below), and one call downloads them:

```python
from sigmutselcovs import fetch_covariate_matrix

pca = fetch_covariate_matrix("COAD")           # PCA-reduced
full = fetch_covariate_matrix("COAD", "full")  # every column, ~0.5-1 GB
```

**What the PCA artifact reduces.** Since the 2026-10-26 release, a
cohort's `cov_matrix_pca.parquet` is the PCA of its *combined* matrix:
the cohort's own covariates plus the tissue-agnostic `GENERIC` pool,
with the pool's columns for tracks the cohort already has left out
(`build_combined_matrix`). That is the matrix sigmutsel's covariate
model is fitted on, and it predicts held-out mutation counts better
than the cohort's own matrix alone. The components are kept to 99%
cumulative explained variance, so a model using the first *k* of them
uses the leading part of the same reduction. `cov_matrix_full.parquet`
is still the cohort's own matrix; `GENERIC`'s is in its own record.
`pca_manifest.json` says which matrix was reduced (`matrix`:
`combined` or `own`) and records the column counts. Records published
before 2026-10-26 hold the PCA of the own matrix alone.

To rebuild an artifact locally (after `download` and `build` for the
cohort and for `GENERIC`):

```bash
sigmutselcovs pca-artifact COAD --data-dir data/COAD --generic-dir data/GENERIC
sigmutselcovs pca-artifact COAD --data-dir data/COAD --own-only  # the old kind
```

or from Python, `build_combined_pca_artifact("COAD", "data/COAD",
"data/GENERIC")` followed by `save_pca_artifact`. These rebuild the kind
published on 2026-10-26, over the genes with complete covariates; for
the current release use `pca-basis` (below).

**Rebuilding the published components.** `sigmutselcovs pca-basis`
builds the decomposition of the 2026-11-19 release, with its basis,
from the cohort's and `GENERIC`'s data (after `download` and `build`
for both). Pass the record's gene list, since the release decomposes
the genes of the rate model's gene universe, some of which have no
covariate at all, and the number of components the model was fitted
with (`fitted_n_components` in its `pca_manifest.json`), which the
release never goes below:

```python
from sigmutselcovs import fetch_covariate_artifacts

files = fetch_covariate_artifacts(
    "COAD", artifacts=("pca_genes", "pca_manifest"), dest="coad_record")
```

```bash
sigmutselcovs pca-basis COAD --data-dir data/COAD --generic-dir data/GENERIC \
    --genes coad_record/pca_genes.parquet --min-components 150 --out coad_basis
```

It writes the record's files (`cov_matrix_pca.parquet`,
`pca_loadings.parquet`, `pca_columns.parquet`, `pca_genes.parquet`,
`pca_indicators.parquet`, `pca_manifest.json`). Without `--genes` the
gene set is the matrix's own. From Python:
`build_combined_component_basis("COAD", "data/COAD", "data/GENERIC",
genes=..., min_components=150)`, or `build_component_basis(matrix)` on
any matrix, then `save_component_basis`; `load_component_basis(dir)`
reads the files back. The decomposition is sigmutsel's own
(`run_pca_on_covariates`, exact SVD), so it equals the covariate
model's under `incomplete="impute"`.

**The basis, and new genes.** Since the 2026-11-19 release a record's
`cov_matrix_pca.parquet` is the exact decomposition (full SVD) of the
combined matrix over *every* gene, a missing value set to its column's
mean before standardizing, and the record publishes the basis beside
it: `pca_loadings.parquet` (components x columns), `pca_columns.parquet`
(each column's `center`, `scale` and `pca_mean`), `pca_genes.parquet`
(every gene, `complete`), `pca_indicators.parquet` (every gene x block,
1 where it misses part of the block) and `pca_manifest.json`. They are
the components sigmutsel's covariate model is fitted on: its first
`fitted_n_components` equal this file's. To place a gene that is not in
the record, from its raw covariates (missing columns allowed):

```python
from sigmutselcovs import project_genes

scores = project_genes("COAD", rows)                 # every component
scores = project_genes("COAD", rows, n_components=150)
```

`rows` is genes x columns of the combined matrix, named as in the two
records' `cov_matrix_columns.csv` (the cohort's and `GENERIC`'s). A
gene's scores are `((x - center) / scale - pca_mean) @ loadings.T`, its
missing values 0 after standardizing; the result also holds the
record's missing-block indicators (`miss_<block>`), which a covariate
model fits beside the components. A basis you built yourself works the
same way: `project_genes("COAD", rows, basis=build_component_basis(...))`
or `basis=load_component_basis("coad_basis")`. `fetch_covariate_artifacts(project,
artifacts=("pca_loadings", "pca_columns", "pca_genes",
"pca_indicators", "pca_manifest"))` downloads the files themselves.

**Only some columns.** The full matrix holds thousands of columns,
most of them per-sample expression. To read just the ones you need,
name them or name whole blocks; only those columns are transferred,
by HTTP range requests, so a handful costs a few MB instead of the
whole file:

```python
# by block: gtex, expression, replication_timing, atac, chromatin
chrom = fetch_covariate_matrix("COAD", "full", blocks=["chromatin", "atac"])

# by name (names are listed in the record's cov_matrix_columns.csv)
some = fetch_covariate_matrix("COAD", "full", columns=["mrt"])
```

Names and blocks are checked against the record's column dictionary
before anything large is downloaded, and a misspelled column name
reports the closest matches. Partial reads are not cached; keep the
returned DataFrame, or use `--out` from the command line:

```bash
sigmutselcovs fetch COAD                               # PCA matrix
sigmutselcovs fetch COAD --blocks chromatin atac --out coad_chrom.parquet
sigmutselcovs fetch COAD --columns mrt --out coad_mrt.csv
```

## Quick start: build from raw data

To build a matrix yourself (a cohort not yet published, or other
sources), download the raw tracks and build:

```bash
sigmutselcovs projects
sigmutselcovs download BRCA --data-dir brca_data
sigmutselcovs build    BRCA --data-dir brca_data
sigmutselcovs validate BRCA --data-dir brca_data
```

or from Python:

```python
from sigmutselcovs import download_covariates, build_covariate_matrix

download_covariates("BRCA", "brca_data")
full, simple, tcga = build_covariate_matrix(
    "BRCA", "brca_data", cache_matrices=True)
```

See `TUTORIAL.md` for a full walkthrough and `DEVELOPMENT.md` for
the module map and internals.

## Main functions

The five functions below cover the whole obtain-a-covariate-matrix
workflow; each is also available as a `sigmutselcovs <name>`
console command (`download`, `build`, `validate`, `fetch`,
`check-updates`).

| Function | Purpose |
|---|---|
| `download_covariates(project, data_dir, *, which=(...))` | Fetch source data (GDC gene expression, replication timing, Roadmap chromatin, TCGA ATAC-seq) for a registered project into `data_dir`. Idempotent and resumable — safe to rerun after a partial failure. `which` selects a subset of sources. |
| `build_covariate_matrix(project, data_dir, *, cache_matrices=False)` | Assemble the `full`, `simple`, and `tcga` covariate matrices from data already in `data_dir` (returns a `CovariateMatrices` NamedTuple; unpacks as a 3-tuple). Also writes a per-column dictionary (`cov_matrix_columns.csv`) and a build manifest when `cache_matrices=True`. Runs `validate_covariates` automatically at the end. |
| `validate_covariates(project, data_dir)` | Run data-sanity (NaN fractions, value ranges, column counts) and biological-plausibility (expression vs. replication timing, histone-mark direction, a housekeeping-gene panel) checks; returns a DataFrame of pass/warn/fail results. |
| `fetch_covariate_matrix(project, which="pca")` | Download a pre-built matrix from Zenodo instead of running download + build locally. Raises `CovariateArtifactsUnavailable` (a `FileNotFoundError`) with the equivalent download/build commands when nothing is published yet. |
| `fetch_covariate_matrix(project, "full", columns=[...], blocks=[...])` | Read only some columns of the full matrix, by name or by block (`gtex`, `expression`, `replication_timing`, `atac`, `chromatin`), through HTTP range requests: a few MB instead of the whole ~0.5-1 GB file. |
| `build_component_basis(matrix, *, genes=None, min_components=None)` | The published kind of decomposition (releases of 2026-11-19 on): the exact PCA over every gene, missing values mean-imputed, with loadings, centres, scales, genes and missing-block indicators. `build_combined_component_basis` builds it from a cohort's data, `save_component_basis` / `load_component_basis` write and read the record's files; the command is `sigmutselcovs pca-basis`. |
| `project_genes(project, rows, *, n_components=None)` | Place genes in a record's published components (releases of 2026-11-19 on): scores from the published loadings, centres and scales, plus the record's missing-block indicators. `fetch_component_basis` downloads the basis once; `project_onto_components` is the same computation on basis tables already in hand. |
| `check_updates()` | Compare each external source (GTEx, GDC, ENCODE, Roadmap, GEO) against its last-known state; run every few months to catch upstream data releases. |

[docs/api.md](docs/api.md) has every exported name in full, generated
from the code (signatures, defaults, parameters, an example each).

`load_registry()` / `available_projects()` / `get_project(code)`
inspect the per-cohort source registry (`data/projects.json`)
without touching the network.

## Supported cohorts

`sigmutselcovs projects` lists every registered cohort (the ones
that can be built). The ones with pre-built matrices on Zenodo are
listed in `src/sigmutselcovs/data/zenodo.json` (`records`), together
with the tissue-agnostic `GENERIC` matrix; a cohort registered but
not yet published raises `CovariateArtifactsUnavailable` on fetch,
with the download/build commands in the message. Adding a new
cohort is a registry entry — see `DEVELOPMENT.md` § "Adding a new
cohort".

## Data sources and citations

Every covariate comes from a public resource with its own citation
requirements. Short form, with the paper this package's methods
section should cite for each:

| Covariate | Source | Cite |
|---|---|---|
| Gene expression (baseline) | GTEx v10 | The GTEx Consortium (2020), *Science* 369:1318–1330 |
| Gene expression (per-sample) | GDC / TCGA | Grossman et al. (2016), *NEJM* 375:1109–1112 |
| Chromatin accessibility | TCGA ATAC-seq | Corces et al. (2018), *Science* 362:eaav1898 |
| Histone marks | Roadmap Epigenomics | Kundaje et al. (2015), *Nature* 518:317–330 |
| Replication timing | ENCODE Repli-seq | ENCODE Project Consortium (2012), *Nature* 489:57–74; Hansen et al. (2010), *PNAS* 107:139–144 |
| Replication timing (COAD) | GEO GSE137764 | Zhao et al. (2020), *Genome Biology* 21:76 |
| Gene coordinates | GENCODE | Frankish et al. (2019), *NAR* 47:D766–D773 |

**See `SOURCES.md` for the full citations (with DOIs), the exact
dataset/version/accession used per source, license terms, and
ENCODE's stricter three-part citation policy.**

## Related packages

- [sigmutsel](https://github.com/alfaromurillo/sigmutsel): mutation
  rate estimation and selection inference, the consumer of these
  covariate matrices.
- [gdcfetch](https://github.com/alfaromurillo/gdcfetch): the GDC
  search/download client this package's gene-expression and
  update-check code is built on. Useful on its own for downloading
  any GDC data — mutation calls, copy number, structural variants
  — not just what sigmutselcovs happens to need.

## License

MIT License — see LICENSE file for details.

## Support

For questions and issues, please use the [GitHub issue tracker](https://github.com/alfaromurillo/sigmutselcovs/issues).
