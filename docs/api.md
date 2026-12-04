# sigmutselcovs API reference

Generated from the code by `scripts/build_api_reference.py`; do not edit by hand. Every exported name, with its signature (defaults as the code has them) and docstring.

## Fetching published matrices

### `CovariateArtifactsUnavailable` (`sigmutselcovs.fetch`)

```python
CovariateArtifactsUnavailable(*args, **kwargs)
```

```text
Raised when pre-built covariates are not (yet) published.

A subclass of ``FileNotFoundError``; its message names the
``sigmutselcovs download`` and ``build`` commands that make the
matrix locally.

Examples
--------
>>> from sigmutselcovs import CovariateArtifactsUnavailable
>>> from sigmutselcovs import fetch_covariate_matrix
>>> try:
...     pcs = fetch_covariate_matrix("ESCA-ESCC")
... except CovariateArtifactsUnavailable as err:
...     print(err)
```

### `fetch_covariate_artifacts` (`sigmutselcovs.fetch`)

```python
fetch_covariate_artifacts(
    project: str,
    artifacts: tuple[str, ...] = ('cov_matrix_pca',),
    dest: str | pathlib.Path | None = None,
    force: bool = False,
    config: dict | None = None,
    session: requests.sessions.Session | None = None,
)
```

```text
Download published artifacts for a project.

A file already in ``dest`` with the record's size is not
downloaded again; a downloaded file is checked against the
record's MD5.

Parameters
----------
project : str
    Study code of a published record (``"HNSC"``, ``"GENERIC"``,
    ...; any case).
artifacts : tuple[str, ...]
    Any of cov_matrix_pca, cov_matrix_full, cov_matrix_simple,
    cov_matrix_tcga, cov_matrix_columns, build_manifest, and
    (records of 2026-11-19 on) the basis of the components:
    pca_loadings, pca_columns, pca_genes, pca_indicators,
    pca_manifest.
dest : str | Path | None
    Where to put the files; defaults to
    ``$XDG_CACHE_HOME/sigmutselcovs/<PROJECT>/<layout_version>/``.
    Pass a project data dir's ``covariate_matrices/`` to make a
    fetch and a local build interchangeable.
force : bool, default False
    Download again even a file already present.
config : dict, optional
    The record table (:func:`load_zenodo_config`); default the
    packaged ``data/zenodo.json``.
session : requests.Session, optional
    Reused for every request.

Returns
-------
dict[str, Path]
    Artifact name -> local path.

Raises
------
CovariateArtifactsUnavailable
    If the project has no published record, or the record lacks
    an artifact asked for.

Examples
--------
>>> from sigmutselcovs import fetch_covariate_artifacts
>>> paths = fetch_covariate_artifacts(
...     "HNSC", artifacts=("pca_indicators", "pca_manifest"))
>>> sorted(paths)
['pca_indicators', 'pca_manifest']
```

### `fetch_covariate_matrix` (`sigmutselcovs.fetch`)

```python
fetch_covariate_matrix(
    project: str,
    which: str = 'pca',
    columns: collections.abc.Sequence[str] | None = None,
    blocks: collections.abc.Sequence[str] | None = None,
    dest: str | pathlib.Path | None = None,
    force: bool = False,
    **kwargs,
)
```

```text
Fetch one published covariate matrix as a DataFrame.

Parameters
----------
project : str
    Study code of a published record (``"HNSC"``, ``"GENERIC"``,
    ...; any case).
which : str
    'pca' (default: the principal components, a few hundred MB
    for a cohort of the 2026-11-19 release), 'full', 'simple', or
    'tcga'.
columns : sequence of str, optional
    Named columns of the full matrix to read, with ``which='full'``.
    Only those columns' bytes (plus the parquet footer) are
    transferred, by HTTP range requests, instead of the whole
    ~0.5-1 GB file; nothing is cached. Names are checked against
    the record's ``cov_matrix_columns.csv`` before any large
    transfer.
blocks : sequence of str, optional
    Whole covariate blocks of the full matrix, e.g.
    ``["chromatin", "atac"]``, resolved through each column's
    recorded source (`builder.SOURCE_BLOCKS`; ``"other"`` for a
    column with none). Combines with ``columns``.
dest, force
    As in :func:`fetch_covariate_artifacts` (whole files only).
**kwargs
    Passed to :func:`fetch_covariate_artifacts` (``config``,
    ``session``).

Returns
-------
pandas.DataFrame
    Genes (Ensembl id, version stripped) x columns.

Raises
------
CovariateArtifactsUnavailable
    If the project has no published record.
ValueError
    If a name in ``columns`` or ``blocks`` is not in the record
    (the message lists the closest names).

Examples
--------
>>> from sigmutselcovs import fetch_covariate_matrix
>>> pcs = fetch_covariate_matrix("HNSC")
>>> pcs.shape
(19155, 1258)
>>> rt = fetch_covariate_matrix(
...     "HNSC", "full", blocks=["replication_timing"])
>>> list(rt.columns[:2])
['mrt', 'clr_rt_s1']
```

### `fetch_component_basis` (`sigmutselcovs.basis`)

```python
fetch_component_basis(
    project: str,
    generic: str = 'GENERIC',
    dest: str | pathlib.Path | None = None,
    force: bool = False,
    **kwargs,
)
```

```text
A record's published basis, ready for :func:`project_onto_components`.

Downloads (and caches) the record's ``pca_loadings.parquet``,
``pca_columns.parquet`` and ``pca_manifest.json``, and the column
dictionaries of the record and of the GENERIC pool's record, which
give each column of the joined matrix its block.

Parameters
----------
project : str
    The record's study code, e.g. ``"HNSC"``.
generic : str, default "GENERIC"
    The record of the pool joined into the project's matrix.
dest : str or Path, optional
    Where to keep the files (``<dest>/`` for the project's,
    ``<dest>/GENERIC/`` for the pool's dictionary); default the
    cache of :func:`fetch_covariate_artifacts`.
force : bool, default False
    Download again files already present.
**kwargs
    Passed to :func:`fetch_covariate_artifacts` (``config``,
    ``session``).

Returns
-------
dict
    ``loadings``, ``columns`` (DataFrames), ``manifest`` (dict),
    ``column_blocks`` (Series: column -> block).

Raises
------
CovariateArtifactsUnavailable
    If the record predates the release of 2026-11-19 (no basis).

Examples
--------
>>> from sigmutselcovs import fetch_component_basis
>>> basis = fetch_component_basis("HNSC")
>>> basis["loadings"].shape
(1258, 5109)
>>> basis["manifest"]["fitted_n_components"]
300
```

### `project_genes` (`sigmutselcovs.basis`)

```python
project_genes(
    project: str,
    rows: pandas.DataFrame,
    n_components: int | None = None,
    basis: dict | None = None,
    **kwargs,
)
```

```text
Place new genes in a project's published components.

Parameters
----------
project : str
    The record's project code, e.g. ``"COAD"``.
rows : pandas.DataFrame
    Genes x covariate columns of the joined matrix (the project's
    own columns and the GENERIC pool's), raw; missing columns or
    values are allowed.
n_components : int, optional
    Keep the first ``n_components`` (default all published). A
    model fitted on the record keeps its own number
    (``pca_manifest.json``'s ``fitted_n_components``).
basis : dict, optional
    A :func:`fetch_component_basis` result, to project many batches
    without downloading again.
**kwargs
    Passed to :func:`fetch_component_basis` (``dest``, ``force``,
    ``config``, ``session``).

Returns
-------
pandas.DataFrame
    Genes x (components, then the record's missing-block indicators).

Examples
--------
A gene's replication-timing columns only; the other columns are
missing, and so treated as the record treats missing values:

>>> from sigmutselcovs import fetch_covariate_matrix, project_genes
>>> rt = fetch_covariate_matrix(
...     "HNSC", "full", blocks=["replication_timing"])
>>> scores = project_genes("HNSC", rt.loc[["ENSG00000133703"]],
...                        n_components=300)
>>> scores.filter(like="miss_")
```

### `project_onto_components` (`sigmutselcovs.basis`)

```python
project_onto_components(
    rows: pandas.DataFrame,
    loadings: pandas.DataFrame,
    columns: pandas.DataFrame,
    column_blocks: collections.abc.Mapping[str, str] | pandas.Series | None = None,
    indicator_columns: tuple[str, ...] | list[str] = (),
)
```

```text
Scores of ``rows`` in a published basis, plus block indicators.

Parameters
----------
rows : pandas.DataFrame
    Genes x covariate columns, raw (as in the record's full
    matrices). Columns of the basis that ``rows`` lacks, and NaN
    values, are missing; columns not in the basis are ignored.
loadings : pandas.DataFrame
    ``pca_loadings.parquet``: components x columns.
columns : pandas.DataFrame
    ``pca_columns.parquet``: ``center``, ``scale`` and ``pca_mean``
    per column.
column_blocks : mapping or pandas.Series, optional
    Column -> covariate block (``gtex``, ``expression``,
    ``replication_timing``, ``atac``, ``chromatin``), for the
    indicators. Columns it does not name are block ``"other"``.
indicator_columns : sequence of str
    The indicators to compute, named ``miss_<block>``
    (``pca_manifest.json``'s ``indicator_columns``). Each is 1 where
    the gene misses at least one basis column of that block.

Returns
-------
pandas.DataFrame
    ``rows``' index x (the components, then the indicators).

Examples
--------
>>> from sigmutselcovs import fetch_component_basis
>>> from sigmutselcovs import project_onto_components
>>> basis = fetch_component_basis("HNSC")
>>> scores = project_onto_components(
...     rows, basis["loadings"].iloc[:300], basis["columns"],
...     column_blocks=basis["column_blocks"],
...     indicator_columns=basis["manifest"]["indicator_columns"])
```

## Building from raw data

### `ProjectSpec` (`sigmutselcovs.registry`)

```python
ProjectSpec(
    code: str,
    description: str,
    gtex: sigmutselcovs.registry.GtexSpec,
    simple_matrix: sigmutselcovs.registry.SimpleMatrixSpec,
    gexp: sigmutselcovs.registry.GexpSpec | None = None,
    atac: sigmutselcovs.registry.AtacSpec | None = None,
    roadmap: sigmutselcovs.registry.RoadmapSpec | None = None,
    repliseq: sigmutselcovs.registry.RepliseqSpec | None = None,
    encode_chromatin: sigmutselcovs.registry.EncodeChromatinSpec | None = None,
    average_by_assay: bool = False,
)
```

```text
All covariate sources for one TCGA study code.

``average_by_assay``: when True, the raw per-track columns from
``roadmap``, ``atac``, and ``encode_chromatin`` are pooled
together and collapsed to one averaged column per mark (e.g.
``h3k27ac_body``, ``dnase_body``) *before* assembly into
``cov_matrix_full``, instead of each source contributing its own
per-track columns. Built for tissue-agnostic pools like
``GENERIC``, where many different tissues/tracks measuring the
same mark carry mostly cross-tissue noise for the purpose of
estimating one generic reference level -- averaging keeps the
per-mark signal and discards that noise, cheaply outperforming
PCA over the full raw pool at the small nc a per-cohort model can
support. Do not set this for a normal per-cohort project: a
per-*sample* axis (per-patient expression/ATAC tracks) carries
real signal, not nuisance variation, and collapsing it costs
accuracy instead of buying it -- this only helps when the pooled
axis is itself mostly noise for the quantity being estimated.
Requires at least one
of roadmap/atac/encode_chromatin to be set; combining sources
this way is why it lives on the project row, not on each source's
own spec -- e.g. GENERIC's native-Roadmap DNase and ENCODE's
83 DNase tracks must collapse into *one* shared ``dnase_body``
column, not two separately-collapsed ones that would collide.

Examples
--------
>>> from sigmutselcovs import get_project
>>> spec = get_project("HNSC")
>>> spec.code, spec.gtex.representative_column
('HNSC', 'gtex_esophagus_mucosa')
>>> print(spec.description)  # which tissues and why, per source
```

### `available_projects` (`sigmutselcovs.registry`)

```python
available_projects(path: str | pathlib.Path | None = None)
```

```text
Return the study codes available in the registry, sorted.

Parameters
----------
path : str or Path, optional
    A registry file; default the packaged ``data/projects.json``.

Returns
-------
list of str
    The registered study codes (TCGA codes and ``GENERIC``).

Examples
--------
>>> from sigmutselcovs import available_projects
>>> "HNSC" in available_projects()
True
```

### `get_project` (`sigmutselcovs.registry`)

```python
get_project(code: str, path: str | pathlib.Path | None = None)
```

```text
Return the spec for one study code.

Parameters
----------
code : str
    Study code, any case (``"hnsc"`` is ``"HNSC"``).
path : str or Path, optional
    A registry file; default the packaged ``data/projects.json``.

Returns
-------
ProjectSpec
    The project's sources: GTEx tissue, TCGA expression and
    ATAC-seq, Roadmap epigenomes, replication timing, ENCODE
    chromatin.

Raises
------
ValueError
    For an unknown code (not KeyError), listing the available
    ones.

Examples
--------
>>> from sigmutselcovs import get_project
>>> spec = get_project("HNSC")
>>> spec.gtex.representative_column
'gtex_esophagus_mucosa'
```

### `load_registry` (`sigmutselcovs.registry`)

```python
load_registry(path: str | pathlib.Path | None = None)
```

```text
Load and validate the project registry.

Parameters
----------
path : str | Path | None
    Registry JSON to load; defaults to the packaged
    ``data/projects.json``.

Returns
-------
dict[str, ProjectSpec]
    Study code -> project specification.

Examples
--------
>>> from sigmutselcovs import load_registry
>>> registry = load_registry()
>>> registry["HNSC"].repliseq is not None
True
```

### `DownloadReport` (`sigmutselcovs.download`)

```python
DownloadReport(project: str, sources: dict[str, dict] = <factory>)
```

```text
Per-source outcome of a download_covariates run.

Attributes
----------
project : str
    The study code.
sources : dict
    Source name -> ``{"status": ..., **details}``.

Examples
--------
>>> from sigmutselcovs import download_covariates
>>> report = download_covariates("HNSC", "hnsc_data", dry_run=True)
>>> print(report.summary())
```

### `download_covariates` (`sigmutselcovs.download`)

```python
download_covariates(
    project: str,
    data_dir: str | pathlib.Path,
    which: tuple[str, ...] = ('gexp', 'repliseq', 'roadmap', 'atac', 'encode_chromatin'),
    registry_path: str | pathlib.Path | None = None,
    force: bool = False,
    dry_run: bool = False,
    session: requests.sessions.Session | None = None,
)
```

```text
Download all covariate source data for a registered project.

Parameters
----------
project : str
    TCGA study code from the registry (e.g. 'COAD', 'BRCA').
data_dir : str | Path
    Project data directory (created as needed) laid out per
    `ProjectPaths`.
which : tuple[str, ...]
    Sources to fetch, any of gexp, repliseq, roadmap, atac,
    encode_chromatin (default all five). A source the project has
    no entry for is skipped.
registry_path : str or Path, optional
    A registry file; default the packaged ``data/projects.json``.
force : bool, default False
    Download again files that are already present.
dry_run : bool, default False
    Only report what would be fetched.
session : requests.Session, optional
    Reused for every request.

Returns
-------
DownloadReport
    Per source, its status and details;
    ``print(report.summary())`` for a table.

Notes
-----
MAF files are not covariates and stay with
``sigmutsel.download_tcga_data``. Downloads are idempotent and
resumable (``.part`` files survive an interruption). The raw
tracks of one cohort run to tens of GB; most users fetch the
published matrices instead (:func:`fetch_covariate_matrix`).

Examples
--------
>>> from sigmutselcovs import download_covariates
>>> report = download_covariates("HNSC", "hnsc_data", dry_run=True)
>>> print(report.summary())
>>> download_covariates("HNSC", "hnsc_data", which=("repliseq",))
```

### `CovariateMatrices` (`sigmutselcovs.builder`)

```python
CovariateMatrices(*args, **kwargs)
```

```text
The three covariate matrices; unpacks as the historical 3-tuple.

Attributes
----------
full : pandas.DataFrame
    Every column (genes x covariates), with ``attrs`` recording
    each column's source.
simple : pandas.DataFrame
    One representative column per source.
tcga : pandas.DataFrame
    The TCGA-derived columns only (expression, ATAC-seq).

Examples
--------
>>> from sigmutselcovs import build_covariate_matrix
>>> matrices = build_covariate_matrix("HNSC", "hnsc_data")
>>> full, simple, tcga = matrices      # or matrices.full, ...
```

### `build_combined_matrix` (`sigmutselcovs.builder`)

```python
build_combined_matrix(
    project: str,
    data_dir: str | pathlib.Path,
    generic_dir: str | pathlib.Path,
    **build_kwargs,
)
```

```text
A cohort's own covariates plus the ``GENERIC`` pool.

Builds the cohort's ``cov_matrix_full`` and ``GENERIC``'s with
:func:`build_covariate_matrix` and joins them with
:func:`combine_with_generic` (``drop_own_tracks=True``): every pool
column except those summarising a chromatin track the cohort
already has. This is the matrix sigmutsel's covariate model is
fitted on in production, and the one the published PCA artifact
reduces (:func:`sigmutselcovs.pca_artifact.build_combined_pca_artifact`).

Parameters
----------
project : str
    TCGA study code, e.g. ``"COAD"``.
data_dir : str | Path
    The cohort's project data directory.
generic_dir : str | Path
    ``GENERIC``'s project data directory.
**build_kwargs
    Forwarded to both :func:`build_covariate_matrix` calls (e.g.
    ``force_generation``, ``validate_output``).

Returns
-------
pandas.DataFrame
    Gene-indexed; ``attrs["column_sources"]`` records every
    column's source, and ``attrs["combined_from"]`` the column
    counts of the two inputs and of the pool columns dropped.

Examples
--------
>>> from sigmutselcovs import build_combined_matrix
>>> combined = build_combined_matrix("HNSC", "hnsc_data", "generic_data")
>>> combined.attrs["combined_from"]
```

### `build_covariate_matrix` (`sigmutselcovs.builder`)

```python
build_covariate_matrix(
    project: str,
    data_dir: str | pathlib.Path,
    registry_path: str | pathlib.Path | None = None,
    gencode_gtfs: collections.abc.Mapping[str, str | pathlib.Path] | None = None,
    gtex_gct: str | pathlib.Path | None = None,
    force_generation: bool = False,
    include: collections.abc.Sequence[str] | None = None,
    exclude: collections.abc.Sequence[str] = (),
    apply_fixes: bool = True,
    cache_matrices: bool = False,
    return_reports: bool = False,
    validate_output: bool = True,
    strict_validation: bool = False,
    chromatin_windows: collections.abc.Sequence[str] | None = None,
)
```

```text
Build the covariate matrices for a registered project.

Parameters
----------
project : str
    TCGA study code registered in ``data/projects.json``
    (e.g. 'COAD', 'BRCA').
data_dir : str | Path
    Project data directory laid out as `ProjectPaths` expects
    (the historical ``coad_data/`` structure).
registry_path : str | Path | None
    Alternative registry JSON; defaults to the packaged one.
gencode_gtfs : Mapping[str, str | Path] | None
    Assembly -> GENCODE GTF path, e.g. ``{"hg19": ..., "hg38":
    ...}``.  Defaults to the GTFs bundled with sigmutsel.  Each
    source block picks its GTF by its registry ``assembly``.
gtex_gct : str | Path | None
    GTEx gene-median-TPM GCT; defaults to the packaged location.
force_generation : bool
    Recompute the per-gene caches instead of loading them.
include : Sequence[str] | None
    Sources to include (subset of gtex, gexp, repliseq, roadmap,
    atac).  None means all sources the registry defines.
exclude : Sequence[str]
    Sources to drop from the selection.
apply_fixes : bool
    Run `fix_all` (variance + skewness) on the concatenated
    matrix, as the COAD pipeline always did.
cache_matrices : bool
    Write the three matrices and a build manifest under
    ``<data_dir>/covariate_matrices/``.
return_reports : bool
    Also return the `fix_all` reports dict.
validate_output : bool
    Run `sigmutselcovs.validate.validate_covariates` on the raw
    matrix at the end of the build (results are logged).
strict_validation : bool
    Raise when a validation check fails.
chromatin_windows : Sequence[str] | None
    Windows for every chromatin source (roadmap, encode_chromatin,
    atac), replacing the registry's, e.g. ``["cds_span",
    "promoter"]`` to add the promoter to a CDS-span build. Each
    option set has its own caches. None keeps the registry's.

Returns
-------
CovariateMatrices, or (CovariateMatrices, reports) when
``return_reports`` — a NamedTuple that unpacks as the historical
``(cov_matrix_full, cov_matrix_simple, cov_matrix_tcga)``.

Examples
--------
After :func:`download_covariates` for the project:

>>> from sigmutselcovs import build_covariate_matrix
>>> full, simple, tcga = build_covariate_matrix(
...     "HNSC", "hnsc_data", cache_matrices=True)
>>> full.attrs["column_sources"]["mrt"]
'mrt'
```

### `combine_with_generic` (`sigmutselcovs.builder`)

```python
combine_with_generic(
    cov_matrix_full: pandas.DataFrame,
    generic_matrix: pandas.DataFrame,
    drop_own_tracks: bool = False,
)
```

```text
Concatenate a cohort's ``cov_matrix_full`` with a tissue-
agnostic pool (e.g. the ``GENERIC`` pseudo-project's
``cov_matrix_full``, built the same way via
``build_covariate_matrix("GENERIC", ...)``).

Both matrices are indexed by ``ensembl_gene_id``; the join is
outer, same as every other source block in
`build_covariate_matrix` -- a gene present in one matrix but not
the other gets NaN in the missing matrix's columns, not a dropped
row. A column the cohort's matrix already has is taken from the
cohort's matrix and left out of the pool's: a cohort with no
tissue of its own in GTEx can use the pool's own pan-tissue
median as its expression column, and the combined matrix must
not carry it twice.

With ``drop_own_tracks``, a pool column summarising a chromatin
track the cohort's matrix already summarises is left out too,
matched by track identity (`chromatin_track_identity`: Roadmap
epigenome and mark, ENCODE file accession) rather than by column
name, so it holds whatever windows and transforms each side
uses. Only columns of track sources are matched; with no recorded
``column_sources`` every column is a candidate.

Parameters
----------
cov_matrix_full : pandas.DataFrame
    The cohort's full matrix (genes x columns).
generic_matrix : pandas.DataFrame
    The pool's full matrix.
drop_own_tracks : bool, default False
    Also leave out the pool's columns of chromatin tracks the
    cohort already has (what the published combined matrix does).

Returns
-------
pandas.DataFrame
    The outer join, the cohort's columns first; ``attrs`` carry
    both matrices' ``column_sources``.

Examples
--------
>>> from sigmutselcovs import build_covariate_matrix
>>> from sigmutselcovs import combine_with_generic
>>> own = build_covariate_matrix("HNSC", "hnsc_data").full
>>> pool = build_covariate_matrix("GENERIC", "generic_data").full
>>> combined = combine_with_generic(own, pool, drop_own_tracks=True)
```

### `covariate_column_blocks` (`sigmutselcovs.builder`)

```python
covariate_column_blocks(matrix: pandas.DataFrame)
```

```text
Map each column of a built ``full`` matrix to its block.

Reads the ``column_sources`` that `build_covariate_matrix` (and
`combine_with_generic`) record in ``matrix.attrs`` and groups the
sources by `SOURCE_BLOCKS`. A column with no recorded source is
``"other"``.

Parameters
----------
matrix : pandas.DataFrame
    A ``full`` matrix as :func:`build_covariate_matrix` (or
    :func:`combine_with_generic`) returns it, with its ``attrs``.

Returns
-------
pandas.Series
    Column -> block (``gtex``, ``expression``,
    ``replication_timing``, ``atac``, ``chromatin``, ``other``).

Raises
------
ValueError
    If ``matrix`` carries no ``column_sources`` -- e.g. it was read
    back from a parquet cache, which does not keep ``attrs``.

Examples
--------
>>> from sigmutselcovs import build_covariate_matrix
>>> from sigmutselcovs import covariate_column_blocks
>>> full = build_covariate_matrix("HNSC", "hnsc_data").full
>>> covariate_column_blocks(full).value_counts()

A matrix fetched from Zenodo has no ``attrs``: its blocks come
from the record's column dictionary instead
(``fetch_component_basis(project)["column_blocks"]``).
```

### `ProjectPaths` (`sigmutselcovs.paths`)

```python
ProjectPaths(root: pathlib.Path)
```

```text
Standard locations inside a project data directory.

Each property is one directory or file of the layout the
downloaders write and the builders read (``gexp_dir``,
``rt_dir``, ``matrices_dir``, ...); build it with
:func:`project_paths`.

Examples
--------
>>> from sigmutselcovs import project_paths
>>> paths = project_paths("hnsc_data")
>>> paths.rt_dir.relative_to(paths.root)
PosixPath('replication_timing')
```

### `bigwig_files` (`sigmutselcovs.paths`)

```python
bigwig_files(directory: str | pathlib.Path)
```

```text
Return the bigWig files in a directory, in canonical order.

The order (pattern list, then sorted within each pattern) is the
one the historical COAD pipeline used, and covariate column order
depends on it — do not change.

Parameters
----------
directory : str or Path
    A directory of downloaded tracks (e.g. a project's
    ``chromatin/roadmap/``).

Returns
-------
list of Path
    The bigWig files, in that order; empty if the directory does
    not exist.

Examples
--------
>>> from sigmutselcovs import bigwig_files, project_paths
>>> paths = project_paths("hnsc_data")
>>> tracks = bigwig_files(paths.root / "chromatin" / "roadmap")
```

### `project_paths` (`sigmutselcovs.paths`)

```python
project_paths(data_dir: str | pathlib.Path)
```

```text
Return the standard layout for a project data directory.

Parameters
----------
data_dir : str or Path
    The project's data directory (need not exist yet).

Returns
-------
ProjectPaths
    Every location the downloaders and builders use inside it.

Examples
--------
>>> from sigmutselcovs import project_paths
>>> paths = project_paths("hnsc_data")
>>> paths.root.name
'hnsc_data'
```

## Checking

### `print_validation_report` (`sigmutselcovs.validate`)

```python
print_validation_report(frame: pandas.DataFrame)
```

```text
Print the validation report in a compact fixed-width form.

Parameters
----------
frame : pandas.DataFrame
    A :func:`validate_covariates` result.

Returns
-------
None

Examples
--------
>>> from sigmutselcovs import print_validation_report
>>> from sigmutselcovs import validate_covariates
>>> print_validation_report(validate_covariates("HNSC", "hnsc_data"))
```

### `validate_covariates` (`sigmutselcovs.validate`)

```python
validate_covariates(
    project: str,
    data_dir: str | pathlib.Path | None = None,
    cov_matrix_raw: pandas.DataFrame | None = None,
    registry_path: str | pathlib.Path | None = None,
    nan_warn: float = 0.5,
    nan_fail: float = 0.95,
    strict: bool = False,
    gencode_gtfs=None,
)
```

```text
Validate a project's covariate matrix.

Parameters
----------
project : str
    Registered TCGA study code.
data_dir : str | Path | None
    Project data directory; used to (re)build the raw matrix
    from caches when ``cov_matrix_raw`` is not given.
cov_matrix_raw : pd.DataFrame | None
    The raw (pre-fix_all) full matrix, if already in hand.
strict : bool
    Raise ValueError when any check fails.

Returns
-------
pd.DataFrame
    One row per check: check, scope, status (pass|warn|fail),
    value, threshold, note.

Examples
--------
>>> from sigmutselcovs import print_validation_report
>>> from sigmutselcovs import validate_covariates
>>> report = validate_covariates("HNSC", "hnsc_data")
>>> print_validation_report(report)
>>> report[report.status != "pass"]
```

### `check_all` (`sigmutselcovs.covariates_checks`)

```python
check_all(
    df: pandas.DataFrame,
    columns: list[str] | None = None,
    cv_threshold: float = 0.01,
    dominant_pct_threshold: float = 0.95,
    skew_threshold: float = 1.0,
    max_median_ratio_threshold: float = 10.0,
    missing_threshold: float = 0.5,
    corr_threshold: float = 0.95,
)
```

```text
Run all covariate quality checks and return a report dictionary.

Parameters
----------
df : pd.DataFrame
    Covariate matrix (genes × features).
columns : list[str] or None
    Columns to inspect.  ``None`` checks all numeric columns.
cv_threshold, dominant_pct_threshold
    Forwarded to :func:`check_variance`.
skew_threshold, max_median_ratio_threshold
    Forwarded to :func:`check_skewness`.
missing_threshold
    Forwarded to :func:`check_missingness`.
corr_threshold
    Forwarded to :func:`check_collinearity`.

Returns
-------
dict[str, pd.DataFrame]
    Keys: ``"variance"``, ``"skewness"``, ``"missingness"``,
    ``"collinearity"``.

Examples
--------
>>> from sigmutselcovs import check_all
>>> import numpy as np, pandas as pd
>>> rng = np.random.default_rng(0)
>>> df = pd.DataFrame({"expr": rng.lognormal(0, 2, 500),
...                    "const": np.ones(500)})
>>> reports = check_all(df)
>>> sorted(reports)
['collinearity', 'missingness', 'skewness', 'variance']
```

### `check_collinearity` (`sigmutselcovs.covariates_checks`)

```python
check_collinearity(
    df: pandas.DataFrame,
    columns: list[str] | None = None,
    corr_threshold: float = 0.95,
)
```

```text
Flag pairs of columns with near-perfect Pearson correlation.

High correlation indicates redundant features.  PCA absorbs
redundancy, but non-linear dimensionality reduction (e.g. Riemannian
stats) can be dominated by groups of near-identical columns.

Note: for large numbers of ATAC-seq samples from the same tissue,
many pairs may be flagged — this is expected and informative rather
than actionable in all cases.

Parameters
----------
df : pd.DataFrame
    Covariate matrix (genes × features).
columns : list[str] or None
    Columns to include.  ``None`` uses all numeric columns.
corr_threshold : float, default 0.95
    Absolute Pearson r above which a pair is flagged.

Returns
-------
pd.DataFrame
    One row per flagged pair.  Columns:

    ``col_a``, ``col_b``
        The two column names.
    ``correlation``
        Pearson r between the pair.

    Empty DataFrame if no pairs exceed the threshold.

Examples
--------
>>> import numpy as np, pandas as pd
>>> from sigmutselcovs import check_collinearity
>>> x = np.arange(100.0)
>>> df = pd.DataFrame({"a": x, "b": 2 * x + 1, "c": np.sin(x)})
>>> check_collinearity(df)[["col_a", "col_b"]].values.tolist()
[['a', 'b']]
```

### `check_missingness` (`sigmutselcovs.covariates_checks`)

```python
check_missingness(
    df: pandas.DataFrame,
    columns: list[str] | None = None,
    missing_threshold: float = 0.5,
)
```

```text
Report the fraction of missing values per column.

Parameters
----------
df : pd.DataFrame
    Covariate matrix (genes × features).
columns : list[str] or None
    Columns to inspect.  ``None`` checks all columns.
missing_threshold : float, default 0.5
    Columns with a higher missing fraction are flagged.

Returns
-------
pd.DataFrame
    Index = column name.  Fields:

    ``n_missing``
        Count of NaN entries.
    ``pct_missing``
        Fraction of entries that are NaN.
    ``flag``
        True if ``pct_missing > missing_threshold``.

Examples
--------
>>> import numpy as np, pandas as pd
>>> from sigmutselcovs import check_missingness
>>> df = pd.DataFrame({"a": [1.0, np.nan, np.nan], "b": [1.0, 2.0, 3.0]})
>>> check_missingness(df)["flag"].to_dict()
{'a': True, 'b': False}
```

### `check_skewness` (`sigmutselcovs.covariates_checks`)

```python
check_skewness(
    df: pandas.DataFrame,
    columns: list[str] | None = None,
    skew_threshold: float = 1.0,
    max_median_ratio_threshold: float = 10.0,
)
```

```text
Report skewness statistics and log-transform recommendations per column.

A log transform is recommended when a column is non-negative, has at
least one positive value, and is right-skewed by either criterion:
skewness coefficient > *skew_threshold*, or
``max / median`` > *max_median_ratio_threshold*.

The pseudo-count ``c`` in ``log(c + x)`` follows the half-minimum
rule: ``c = min_positive / 2`` when zeros are present, keeping zeros
one unit below the detection floor in log space.  When there are no
zeros, ``c = 0`` (plain ``log(x)``).

Parameters
----------
df : pd.DataFrame
    Covariate matrix (genes × features).
columns : list[str] or None
    Columns to inspect.  ``None`` checks all numeric columns.
skew_threshold : float, default 1.0
    Fisher skewness above which a log transform is recommended.
max_median_ratio_threshold : float, default 10.0
    ``max / median`` above which a log transform is recommended
    regardless of the skewness coefficient.

Returns
-------
pd.DataFrame
    Index = column name.  Fields:

    ``skewness``
        Fisher skewness coefficient.
    ``max_median_ratio``
        ``max(x) / median(x)``; ``inf`` when median is zero.
    ``all_nonneg``
        True if no value is strictly negative.
    ``apply_log``
        True if a log transform is recommended.
    ``pseudo_count``
        ``c`` in ``log(c + x)``.  Zero means plain ``log(x)``
        (no zeros present).

Examples
--------
>>> from sigmutselcovs import check_skewness
>>> import numpy as np, pandas as pd
>>> rng = np.random.default_rng(0)
>>> df = pd.DataFrame({"expr": rng.lognormal(0, 2, 500),
...                    "const": np.ones(500)})
>>> check_skewness(df, columns=["expr"])["apply_log"].to_dict()
{'expr': True}
```

### `check_variance` (`sigmutselcovs.covariates_checks`)

```python
check_variance(
    df: pandas.DataFrame,
    columns: list[str] | None = None,
    cv_threshold: float = 0.01,
    dominant_pct_threshold: float = 0.95,
)
```

```text
Flag constant and near-constant columns.

A column is flagged as **constant** when it has exactly one unique
non-NaN value (variance zero).  It is flagged as **near-constant**
when either:

* the coefficient of variation ``std / |mean|`` falls below
  *cv_threshold* (evaluated only when ``|mean| > 0``), or
* one value accounts for more than *dominant_pct_threshold* of all
  non-NaN entries.

Constant columns cause division-by-zero during PCA standardisation.
Near-constant columns add noise without contributing signal.

Parameters
----------
df : pd.DataFrame
    Covariate matrix (genes × features).
columns : list[str] or None
    Columns to inspect.  ``None`` checks all numeric columns.
cv_threshold : float, default 0.01
    Coefficient-of-variation threshold for near-constant detection.
dominant_pct_threshold : float, default 0.95
    Fraction of non-NaN entries that must share the most common
    value to flag a column as near-constant by dominance.

Returns
-------
pd.DataFrame
    Index = column name.  Fields:

    ``variance``
        Sample variance (``NaN`` if fewer than two values).
    ``cv``
        ``std / |mean|``; ``NaN`` when mean is zero.
    ``pct_most_common``
        Fraction of non-NaN entries equal to the most common value.
    ``is_constant``
        True if the column has at most one unique non-NaN value.
    ``is_near_constant``
        True if near-constant by CV or dominance (but not constant).
    ``drop``
        True if the column should be removed (constant or near-constant).

Examples
--------
>>> from sigmutselcovs import check_variance
>>> import numpy as np, pandas as pd
>>> rng = np.random.default_rng(0)
>>> df = pd.DataFrame({"expr": rng.lognormal(0, 2, 500),
...                    "const": np.ones(500)})
>>> check_variance(df)["drop"].to_dict()
{'expr': False, 'const': True}
```

### `fix_all` (`sigmutselcovs.covariates_checks`)

```python
fix_all(
    df: pandas.DataFrame,
    columns: list[str] | None = None,
    cv_threshold: float = 0.01,
    dominant_pct_threshold: float = 0.95,
    skew_threshold: float = 1.0,
    max_median_ratio_threshold: float = 10.0,
    skip_skewness: collections.abc.Sequence[str] = (),
)
```

```text
Drop low-variance columns then apply log transforms.

Applies fixes in order:

1. :func:`fix_variance` — drop constant / near-constant columns.
2. :func:`fix_skewness` — log-transform right-skewed columns.

Missingness and collinearity are reported by :func:`check_all` but
not automatically fixed, as the right action is context-dependent.

Parameters
----------
df : pd.DataFrame
    Covariate matrix (genes × features).
columns : list[str] or None
    Columns to inspect.  ``None`` processes all numeric columns.
cv_threshold, dominant_pct_threshold
    Forwarded to :func:`fix_variance`.
skew_threshold, max_median_ratio_threshold
    Forwarded to :func:`fix_skewness`.
skip_skewness : sequence of str, default ()
    Columns the skewness fix leaves alone: ones already on the
    scale they are meant to have (e.g. ``log1p`` of a mean signal,
    which the half-minimum ``log(c + x)`` would log again).

Returns
-------
fixed_df : pd.DataFrame
    Cleaned covariate matrix.
reports : dict[str, pd.DataFrame]
    ``"variance"`` and ``"skewness"`` reports from each fix step.

Examples
--------
>>> from sigmutselcovs import fix_all
>>> import numpy as np, pandas as pd
>>> rng = np.random.default_rng(0)
>>> df = pd.DataFrame({"expr": rng.lognormal(0, 2, 500),
...                    "const": np.ones(500)})
>>> fixed, reports = fix_all(df)
>>> list(fixed.columns)
['expr']
```

### `fix_skewness` (`sigmutselcovs.covariates_checks`)

```python
fix_skewness(
    df: pandas.DataFrame,
    columns: list[str] | None = None,
    skew_threshold: float = 1.0,
    max_median_ratio_threshold: float = 10.0,
    iterative: bool = True,
    max_iter: int = 5,
)
```

```text
Apply log transforms to right-skewed non-negative columns.

Calls :func:`check_skewness` and applies ``log(c + x)`` to each
flagged column, where ``c`` is determined by the half-minimum rule.

Parameters
----------
df : pd.DataFrame
    Covariate matrix (genes × features).
columns : list[str] or None
    Columns to inspect.  ``None`` checks all numeric columns.
skew_threshold, max_median_ratio_threshold
    Forwarded to :func:`check_skewness`.
iterative : bool, default True
    If True, repeat the check-and-transform cycle until no column
    is flagged or *max_iter* passes are exhausted.  Handles rare
    cases where a single log pass leaves residual skew (e.g.        data spanning many orders of magnitude).
max_iter : int, default 5
    Maximum number of passes when *iterative* is True.

Returns
-------
fixed_df : pd.DataFrame
    Copy of *df* with recommended transforms applied.
    Non-flagged and non-numeric columns are unchanged.
report : pd.DataFrame
    Output of :func:`check_skewness` from the final pass.  Its
    ``.attrs["applied"]`` maps each transformed column to the
    list of pseudo-counts used, one per ``log(c + x)`` pass
    (columns transformed twice have two entries).

Examples
--------
>>> from sigmutselcovs import fix_skewness
>>> import numpy as np, pandas as pd
>>> rng = np.random.default_rng(0)
>>> df = pd.DataFrame({"expr": rng.lognormal(0, 2, 500),
...                    "const": np.ones(500)})
>>> fixed, report = fix_skewness(df, columns=["expr"])
>>> report.attrs["applied"]  # each column's log pseudo-counts
{'expr': [0.0]}
```

### `fix_variance` (`sigmutselcovs.covariates_checks`)

```python
fix_variance(
    df: pandas.DataFrame,
    columns: list[str] | None = None,
    cv_threshold: float = 0.01,
    dominant_pct_threshold: float = 0.95,
)
```

```text
Drop constant and near-constant columns.

Parameters
----------
df : pd.DataFrame
    Covariate matrix (genes × features).
columns, cv_threshold, dominant_pct_threshold
    Forwarded to :func:`check_variance`.

Returns
-------
fixed_df : pd.DataFrame
    Copy of *df* with flagged columns removed.
report : pd.DataFrame
    Full output of :func:`check_variance`.

Examples
--------
>>> from sigmutselcovs import fix_variance
>>> import numpy as np, pandas as pd
>>> rng = np.random.default_rng(0)
>>> df = pd.DataFrame({"expr": rng.lognormal(0, 2, 500),
...                    "const": np.ones(500)})
>>> fixed, report = fix_variance(df)
>>> list(fixed.columns)
['expr']
```

### `check_updates` (`sigmutselcovs.updates`)

```python
check_updates(
    sources: list[str] | None = None,
    sources_path: str | pathlib.Path | None = None,
    update_file: bool = False,
    session: requests.sessions.Session | None = None,
    timeout: int = 30,
)
```

```text
Compare covariate sources against their recorded state.

Parameters
----------
sources : list[str] | None
    Restrict to these source names; None checks all.
sources_path : str | Path | None
    Alternative sources.json; defaults to the packaged one.
update_file : bool
    Rewrite the ``known`` blocks (and the ``checked`` date) with
    the current values, so the diff can be reviewed and
    committed.  Only useful on a writable checkout.
timeout : int
    Per-request timeout in seconds.

Returns
-------
pd.DataFrame
    Columns: source, status (ok|changed|unknown|unreachable),
    current, known, notes.  ``unknown`` means there was no
    recorded state yet (first run).

Examples
--------
>>> from sigmutselcovs import check_updates, print_update_report
>>> report = check_updates()
>>> report[report.status == "changed"]
>>> print_update_report(report)
```

### `print_update_report` (`sigmutselcovs.updates`)

```python
print_update_report(frame: pandas.DataFrame)
```

```text
Print the update report in a compact form.

Parameters
----------
frame : pandas.DataFrame
    A :func:`check_updates` result.

Returns
-------
None

Examples
--------
>>> from sigmutselcovs import check_updates, print_update_report
>>> print_update_report(check_updates())
```

## Publishing (maintainers)

### `build_combined_pca_artifact` (`sigmutselcovs.pca_artifact`)

```python
build_combined_pca_artifact(
    project: str,
    data_dir,
    generic_dir,
    variance_threshold: float = 0.99,
    build_kwargs: dict | None = None,
    **pca_kwargs,
)
```

```text
The published PCA artifact: :func:`build_pca_artifact` of the
cohort's combined matrix (its own covariates plus the ``GENERIC``
pool, own tracks dropped; :func:`sigmutselcovs.builder.
build_combined_matrix`), the matrix sigmutsel's covariate model is
fitted on. Its leading components are that model's, up to the set
of genes the PCA sees.

Parameters
----------
project : str
    The cohort's study code.
data_dir, generic_dir : str or Path
    The cohort's and the ``GENERIC`` pool's data directories, both
    downloaded (:func:`download_covariates`).
variance_threshold : float, default 0.99
    Keep components up to this cumulative explained variance.
build_kwargs : dict, optional
    Passed to both matrix builds (:func:`build_covariate_matrix`).
**pca_kwargs
    Passed to :func:`build_pca_artifact`.

Returns
-------
pandas.DataFrame
    Genes x components. Its ``attrs`` add ``matrix``
    (``"combined"``) and ``combined_from`` (column counts) to
    :func:`build_pca_artifact`'s.

Examples
--------
>>> from sigmutselcovs import build_combined_pca_artifact
>>> from sigmutselcovs import project_paths, save_pca_artifact
>>> scores = build_combined_pca_artifact(
...     "HNSC", "hnsc_data", "generic_data")
>>> save_pca_artifact(scores, project_paths("hnsc_data"),
...                   project="HNSC")
```

### `build_pca_artifact` (`sigmutselcovs.pca_artifact`)

```python
build_pca_artifact(
    cov_matrix_full: pandas.DataFrame,
    variance_threshold: float = 0.99,
    **pca_kwargs,
)
```

```text
Reduce a covariate matrix to the components needed for
``variance_threshold`` cumulative explained variance.

Fits PCA at full rank once (``sigmutsel.utils.
run_pca_on_covariates`` with ``n_components=None``) and slices
the leading columns -- PCA components are nested, so the first
*k* columns of a full-rank fit equal a direct *k*-component fit,
up to sign. No reference to any fitting task's outcome is made
anywhere in this function.

Parameters
----------
cov_matrix_full : pandas.DataFrame
    Gene-indexed covariate matrix, e.g. ``sigmutselcovs.
    build_covariate_matrix(...).full``.
variance_threshold : float, default 0.99
    Cumulative explained-variance ratio to reach. Must be in
    (0, 1).
**pca_kwargs
    Forwarded to ``run_pca_on_covariates`` (e.g. ``standardize``,
    ``dropna``, ``random_state``).

Returns
-------
pandas.DataFrame
    Gene-indexed PC scores, truncated to the selected number of
    components. ``result.attrs`` carries ``n_components_selected``,
    ``variance_threshold``, ``cumulative_variance_at_selection``,
    ``raw_columns`` (the input's column count), and
    ``explained_variance_ratio`` (truncated to match).

Raises
------
ValueError
    If ``variance_threshold`` is not in (0, 1).

Examples
--------
Needs sigmutsel installed.

>>> from sigmutselcovs import build_covariate_matrix, build_pca_artifact
>>> full = build_covariate_matrix("HNSC", "hnsc_data").full
>>> scores = build_pca_artifact(full, variance_threshold=0.99)
>>> scores.attrs["n_components_selected"]
```

### `save_pca_artifact` (`sigmutselcovs.pca_artifact`)

```python
save_pca_artifact(
    scores: pandas.DataFrame,
    paths: sigmutselcovs.paths.ProjectPaths,
    project: str,
)
```

```text
Write a :func:`build_pca_artifact` result and its metadata to
``<data_dir>/covariate_matrices/`` (``cov_matrix_pca.parquet`` +
``pca_manifest.json``), matching the file-naming convention used
by ``build_covariate_matrix``'s own cached outputs.

Parameters
----------
scores : pandas.DataFrame
    A :func:`build_pca_artifact` (or
    :func:`build_combined_pca_artifact`) result, with its
    ``attrs``.
paths : ProjectPaths
    The project's layout (:func:`project_paths`).
project : str
    The study code, recorded in the manifest.

Returns
-------
None

Examples
--------
>>> from sigmutselcovs import build_pca_artifact, project_paths
>>> from sigmutselcovs import save_pca_artifact
>>> scores = build_pca_artifact(full)
>>> save_pca_artifact(scores, project_paths("hnsc_data"),
...                   project="HNSC")
```

### `get_deposition` (`sigmutselcovs.publish`)

```python
get_deposition(
    deposit_id: int | str,
    token: str,
    api_url: str = 'https://zenodo.org/api/deposit/depositions',
    session: requests.sessions.Session | None = None,
    timeout: int = 30,
)
```

```text
Fetch a deposition's current state (metadata, files, bucket URL).

Parameters
----------
deposit_id : int | str
    The Zenodo deposition id.
token : str
    Zenodo personal access token (``deposit:write`` and
    ``deposit:actions`` scopes); never write it to a file in the
    repository.
api_url : str
    The depositions endpoint (Zenodo's, or its sandbox's).
session : requests.Session, optional
    Reused for every request.
timeout : int
    Seconds per request.

Returns
-------
dict
    Zenodo's deposition JSON: ``metadata``, ``files`` (name, size,
    checksum), ``links`` (``bucket`` for uploads), ``state``.

Examples
--------
>>> import os
>>> from sigmutselcovs import get_deposition
>>> dep = get_deposition(1234567, os.environ["ZENODO_TOKEN"])
>>> [(f["filename"], f["checksum"]) for f in dep["files"]]
```

### `publish_deposition` (`sigmutselcovs.publish`)

```python
publish_deposition(
    deposit_id: int | str,
    token: str,
    api_url: str = 'https://zenodo.org/api/deposit/depositions',
    session: requests.sessions.Session | None = None,
    timeout: int = 30,
)
```

```text
Publish a deposition -- **irreversible**.

Only call this once the uploaded files have been verified (e.g.
via :func:`get_deposition`'s file listing/checksums). A published
Zenodo record cannot be unpublished, only superseded by a new
version.

Parameters
----------
deposit_id : int | str
    The draft deposition's id.
token : str
    Zenodo personal access token (``deposit:write`` and
    ``deposit:actions`` scopes); never write it to a file in the
    repository.
api_url : str
    The depositions endpoint (Zenodo's, or its sandbox's).
session : requests.Session, optional
    Reused for every request.
timeout : int
    Seconds per request.

Returns
-------
dict
    The published record's JSON (its ``doi`` and ``links``).

Examples
--------
>>> import os
>>> from sigmutselcovs import publish_deposition
>>> record = publish_deposition(1234567, os.environ["ZENODO_TOKEN"])
>>> record["doi"]
```

### `upload_artifact_files` (`sigmutselcovs.publish`)

```python
upload_artifact_files(
    deposit_id: int | str,
    matrices_dir: str | pathlib.Path,
    token: str,
    filenames: tuple[str, ...] = ('cov_matrix_pca.parquet', 'cov_matrix_full.parquet', 'cov_matrix_columns.csv', 'build_manifest.json', 'pca_manifest.json'),
    api_url: str = 'https://zenodo.org/api/deposit/depositions',
    session: requests.sessions.Session | None = None,
    timeout: int = 600,
)
```

```text
Upload/replace files in an existing (draft) deposition's bucket.

Parameters
----------
deposit_id : int | str
    The Zenodo deposition id (same numeric id the published
    record will use).
matrices_dir : str | Path
    A project's ``covariate_matrices/`` directory (as written by
    ``build_covariate_matrix(..., cache_matrices=True)`` and
    :func:`pca_artifact.save_pca_artifact`).
token : str
    Zenodo personal access token with ``deposit:write`` scope.
filenames : tuple[str, ...]
    Which artifact filenames to look for and upload.
api_url, session, timeout
    As in :func:`get_deposition`.

Returns
-------
dict[str, dict]
    Filename -> {"size": int, "checksum": str} for each file
    actually uploaded. Filenames not found in ``matrices_dir``
    are logged and skipped, not raised.

Examples
--------
>>> import os
>>> from sigmutselcovs import upload_artifact_files
>>> uploaded = upload_artifact_files(
...     1234567, "hnsc_data/covariate_matrices",
...     os.environ["ZENODO_TOKEN"])
```

## Other

### `build_combined_component_basis` (`sigmutselcovs.pca_basis`)

```python
build_combined_component_basis(
    project: str,
    data_dir: str | pathlib.Path,
    generic_dir: str | pathlib.Path,
    genes: collections.abc.Sequence[str] | pandas.Index | str | pathlib.Path | None = None,
    variance_threshold: float = 0.99,
    min_components: int | None = None,
    build_kwargs: dict | None = None,
)
```

```text
The published decomposition of a cohort, from its data.

:func:`build_component_basis` of the cohort's joined matrix (its
own covariates plus the ``GENERIC`` pool's, own tracks dropped;
:func:`sigmutselcovs.build_combined_matrix`), with the blocks the
build records.

Parameters
----------
project : str
    The cohort's study code, e.g. ``"CHOL"``.
data_dir, generic_dir : str or Path
    The cohort's and the ``GENERIC`` pool's data directories, both
    downloaded (:func:`sigmutselcovs.download_covariates`).
genes : sequence of str, pandas.Index, str or Path, optional
    The gene set (:func:`build_component_basis`). To rebuild a
    published record, pass its ``pca_genes.parquet``.
variance_threshold : float, default 0.99
    Cumulative explained variance to reach.
min_components : int, optional
    Never keep fewer components; a record states the number its
    model was fitted with as ``fitted_n_components``.
build_kwargs : dict, optional
    Passed to both matrix builds
    (:func:`sigmutselcovs.build_covariate_matrix`).

Returns
-------
dict
    :func:`build_component_basis`'s result; its manifest adds
    ``project``, ``matrix`` (``"combined"``) and ``combined_from``.

Examples
--------
Rebuild a record's decomposition from the same data (needs
sigmutsel installed):

>>> from sigmutselcovs import build_combined_component_basis
>>> from sigmutselcovs import fetch_covariate_artifacts
>>> published = fetch_covariate_artifacts(
...     "CHOL", artifacts=("pca_genes", "pca_manifest"))
>>> basis = build_combined_component_basis(
...     "CHOL", "chol_data", "generic_data",
...     genes=published["pca_genes"], min_components=110)
>>> basis["scores"].shape
```

### `build_component_basis` (`sigmutselcovs.pca_basis`)

```python
build_component_basis(
    matrix: pandas.DataFrame,
    genes: collections.abc.Sequence[str] | pandas.Index | str | pathlib.Path | None = None,
    column_blocks: collections.abc.Mapping[str, str] | pandas.Series | None = None,
    variance_threshold: float = 0.99,
    min_components: int | None = None,
)
```

```text
The exact PCA of a matrix over every gene, with its basis.

Missing values are set to their column's mean, columns are
standardized, and the decomposition is the exact SVD at full rank
(module docstring); one indicator per block marks the genes that
miss part of it.

Parameters
----------
matrix : pandas.DataFrame
    Genes x raw covariate columns, e.g. the joined matrix of
    :func:`sigmutselcovs.build_combined_matrix`. Non-numeric columns
    are ignored.
genes : sequence of str, pandas.Index, str or Path, optional
    The genes to decompose over, in order; default the matrix's
    own. A gene absent from the matrix enters with every value
    missing. A path names a parquet whose index is the genes (a
    record's ``pca_genes.parquet`` reproduces its gene set) or a
    text file with one identifier per line.
column_blocks : mapping or pandas.Series, optional
    Column -> covariate block, for the indicators. Default the
    blocks the matrix's ``attrs["column_sources"]`` record
    (:func:`sigmutselcovs.covariate_column_blocks`; a freshly built
    matrix has them, one read back from parquet does not), or a
    single block when there are none. Columns the mapping does not
    name are block ``"other"``.
variance_threshold : float, default 0.99
    Keep the smallest number of components reaching this
    cumulative explained-variance ratio. Must be in (0, 1).
min_components : int, optional
    Never keep fewer components than this (e.g. the number a
    downstream model is fitted with), nor more than exist.

Returns
-------
dict
    - ``scores``: genes x kept components (``PC1``, ...);
    - ``loadings``: kept components x analysed columns, float32
      (the principal axes, in standardized units);
    - ``columns``: per analysed column its ``center`` and ``scale``,
      the decomposition's own centring ``pca_mean`` and its
      ``block``;
    - ``genes``: every gene, ``complete`` when it misses no
      covariate;
    - ``indicators``: genes x ``miss_<block>`` (0/1);
    - ``column_blocks``: column -> block (Series);
    - ``manifest``: how it was computed (``indicator_columns``,
      ``explained_variance_ratio``, ``n_components_selected``, ...).

    It is a valid ``basis`` for :func:`sigmutselcovs.project_genes`.

Raises
------
ValueError
    If ``variance_threshold`` is not in (0, 1) or no column is left
    to analyse.

Examples
--------
Needs sigmutsel installed.

>>> import numpy as np, pandas as pd
>>> from sigmutselcovs import build_component_basis
>>> rng = np.random.default_rng(0)
>>> m = pd.DataFrame(rng.normal(size=(50, 4)),
...                  columns=["mrt", "gtex_a", "h3k4me3", "h3k27ac"])
>>> m.iloc[0, 2] = np.nan
>>> basis = build_component_basis(
...     m, column_blocks={"mrt": "replication_timing",
...                       "gtex_a": "gtex", "h3k4me3": "chromatin",
...                       "h3k27ac": "chromatin"})
>>> basis["manifest"]["indicator_columns"]
['miss_chromatin']
>>> int((~basis["genes"]["complete"]).sum())
1
```

### `load_component_basis` (`sigmutselcovs.pca_basis`)

```python
load_component_basis(
    directory: str | pathlib.Path,
    column_blocks: collections.abc.Mapping[str, str] | pandas.Series | None = None,
)
```

```text
Read a component basis from a directory of its files.

Parameters
----------
directory : str or Path
    Written by :func:`save_component_basis`, or holding a record's
    files (:func:`sigmutselcovs.fetch_covariate_artifacts`). Only
    ``pca_loadings.parquet``, ``pca_columns.parquet`` and
    ``pca_manifest.json`` are required; the scores, genes and
    indicators are read when present.
column_blocks : mapping or pandas.Series, optional
    Column -> block, for the indicators of projected genes. Default
    ``pca_columns.parquet``'s ``block`` column. A record's
    ``pca_columns.parquet`` has none: use
    :func:`sigmutselcovs.fetch_component_basis` for a record, or
    pass its blocks here.

Returns
-------
dict
    The keys of :func:`build_component_basis` that were found; a
    valid ``basis`` for :func:`sigmutselcovs.project_genes`.

Examples
--------
>>> from sigmutselcovs import load_component_basis, project_genes
>>> basis = load_component_basis("chol_basis")
>>> scores = project_genes("CHOL", rows, basis=basis)
```

### `save_component_basis` (`sigmutselcovs.pca_basis`)

```python
save_component_basis(
    basis: dict,
    out_dir: str | pathlib.Path,
    project: str | None = None,
)
```

```text
Write a component basis as a release publishes it.

Parameters
----------
basis : dict
    A :func:`build_component_basis` (or
    :func:`build_combined_component_basis`) result.
out_dir : str or Path
    Directory to write into (created if needed). Existing files of
    the same names are replaced.
project : str, optional
    Recorded in the manifest (``project``).

Returns
-------
dict
    File key (``scores``, ``loadings``, ``columns``, ``genes``,
    ``indicators``, ``manifest``) -> path written: the files of
    :data:`BASIS_FILES`.

Examples
--------
>>> from sigmutselcovs import build_component_basis
>>> from sigmutselcovs import save_component_basis
>>> basis = build_component_basis(matrix)
>>> files = save_component_basis(basis, "chol_basis", project="CHOL")
>>> sorted(files)
['columns', 'genes', 'indicators', 'loadings', 'manifest', 'scores']
```
