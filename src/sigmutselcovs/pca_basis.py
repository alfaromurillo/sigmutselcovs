"""The published decomposition with its basis (releases of 2026-11-19 on).

Since the release of 2026-11-19 a project's record publishes the exact
principal component analysis of its joined matrix (the project's own
covariates plus the ``GENERIC`` pool's) over **every** gene, not only
over the genes with every covariate observed, together with the basis
it was computed with. This module builds that decomposition:

1. The matrix is reindexed to the gene set (by default its own genes;
   a gene absent from the matrix gets a row with every value missing).
2. Columns with no observed value, or with a single value, are left
   out of the analysis.
3. Each missing value is set to its column's mean over the genes that
   have it; every column is then centred on its mean and divided by its
   standard deviation, so a missing value is 0 after standardizing.
4. The principal components are computed by the exact (full) singular
   value decomposition, at full rank, so the first *k* components do
   not depend on how many are kept. The release keeps the smallest
   number reaching 99% cumulative explained variance, and never fewer
   than ``min_components``.
5. One 0/1 indicator per covariate block (``gtex``, ``expression``,
   ``replication_timing``, ``atac``, ``chromatin``) marks the genes that
   miss at least one of its columns; a block no gene misses has no
   indicator, and blocks missing on exactly the same genes share one.

A covariate model fits its coefficients on the components and the
indicators together. These are the components sigmutsel's covariate
model computes when it handles incomplete genes by imputation
(``Model.assign_cov_matrix(..., incomplete="impute")``), and the files
:func:`save_component_basis` writes are those of the release:
``cov_matrix_pca.parquet``, ``pca_loadings.parquet``,
``pca_columns.parquet``, ``pca_genes.parquet``,
``pca_indicators.parquet`` and ``pca_manifest.json``.

The result of :func:`build_component_basis` (or of
:func:`load_component_basis` on a saved directory) can be handed to
:func:`sigmutselcovs.project_genes` as its ``basis``, to place genes
that were not in the decomposition.

:mod:`sigmutselcovs.pca_artifact` keeps building the previous kind
(the genes with complete covariates, scores only), published on
2026-10-26.

Needs ``sigmutsel`` installed (imported lazily): the decomposition is
``sigmutsel.utils.run_pca_on_covariates``, so it is the one the
covariate model computes, to the last digit.
"""

import json
import logging
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from .pca_artifact import DEFAULT_VARIANCE_THRESHOLD, _package_version

logger = logging.getLogger(__name__)

BASIS_FILES = {
    "scores": "cov_matrix_pca.parquet",
    "loadings": "pca_loadings.parquet",
    "columns": "pca_columns.parquet",
    "genes": "pca_genes.parquet",
    "indicators": "pca_indicators.parquet",
    "manifest": "pca_manifest.json",
}

MISSING_VALUES = (
    "set to the column's mean before standardizing (0 after it)"
)
STANDARDIZE = (
    "each column centred on its mean and divided by its standard "
    "deviation (pca_columns center, scale) over the genes in the PCA, "
    "after the imputation"
)
SCORES = "((x - center) / scale - pca_mean) @ loadings.T"


def _column_blocks(matrix, column_blocks, columns):
    """Column -> block for ``columns``: the mapping given, else the
    matrix's recorded sources, else one block for every column."""
    if column_blocks is None:
        if matrix.attrs.get("column_sources") is not None:
            from .builder import covariate_column_blocks

            column_blocks = covariate_column_blocks(matrix)
        else:
            logger.warning(
                "No column blocks given and the matrix records no "
                "column sources: every column is one block "
                "('covariates')."
            )
            return pd.Series(
                "covariates", index=columns, dtype=object
            )
    return (
        pd.Series(column_blocks, dtype=object)
        .reindex(columns)
        .fillna("other")
    )


def _read_genes(genes):
    """A gene list from a sequence, an Index, or a file: a parquet
    (its index, e.g. a record's ``pca_genes.parquet``) or text with one
    identifier per line."""
    if genes is None or isinstance(genes, (pd.Index, list, tuple)):
        return None if genes is None else pd.Index(genes)
    path = Path(genes)
    if path.suffix == ".parquet":
        return pd.read_parquet(path).index
    lines = path.read_text().split()
    return pd.Index([g for g in lines if g])


def build_component_basis(
    matrix: pd.DataFrame,
    *,
    genes: Sequence[str] | pd.Index | str | Path | None = None,
    column_blocks: Mapping[str, str] | pd.Series | None = None,
    variance_threshold: float = DEFAULT_VARIANCE_THRESHOLD,
    min_components: int | None = None,
) -> dict:
    """The exact PCA of a matrix over every gene, with its basis.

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
    """
    if not 0 < variance_threshold < 1:
        raise ValueError(
            f"variance_threshold must be in (0, 1), got "
            f"{variance_threshold!r}"
        )
    from sigmutsel.utils import run_pca_on_covariates

    gene_index = _read_genes(genes)
    raw = matrix if gene_index is None else matrix.reindex(gene_index)
    numeric = [
        c
        for c in raw.columns
        if pd.api.types.is_numeric_dtype(raw[c])
    ]
    usable = [
        c
        for c in numeric
        if raw[c].notna().any() and raw[c].nunique(dropna=True) > 1
    ]
    if not usable:
        raise ValueError(
            "No column with two distinct values to analyse."
        )
    pcs = run_pca_on_covariates(
        raw,
        columns=usable,
        n_components=None,
        dropna="none",
        svd_solver="full",
    )
    attrs = pcs.attrs

    blocks = _column_blocks(matrix, column_blocks, numeric)
    by_block = raw[numeric].isna().T.groupby(blocks).any().T
    by_block = by_block.loc[:, by_block.any()]
    # Blocks missing on the same genes give identical indicators, whose
    # coefficients are not separately identifiable: keep the first.
    indicators = by_block.T.drop_duplicates().T.astype(float)
    indicators = indicators.add_prefix("miss_")
    complete = ~indicators.to_numpy().any(axis=1)

    ratio = np.asarray(attrs["explained_variance_ratio"], dtype=float)
    k = int(np.searchsorted(np.cumsum(ratio), variance_threshold)) + 1
    k = min(k, len(ratio))
    if min_components is not None:
        k = min(max(k, int(min_components)), len(ratio))
    names = [f"PC{i + 1}" for i in range(k)]

    scores = pcs[names].copy()
    scores.attrs = {}
    loadings = pd.DataFrame(
        np.asarray(attrs["components"])[:k].astype(np.float32),
        index=names,
        columns=list(attrs["input_columns"]),
    )
    columns = pd.DataFrame(
        {
            "center": pd.Series(attrs["center"]).reindex(usable),
            "scale": pd.Series(attrs["scale"]).reindex(usable),
            "pca_mean": np.asarray(attrs["pca_mean"], dtype=float),
            "block": blocks.reindex(usable).to_numpy(),
        },
        index=pd.Index(usable, name="column"),
    )
    gene_table = pd.DataFrame(
        {"complete": complete}, index=pd.Index(raw.index, name="gene")
    )
    manifest = {
        "shape": [int(scores.shape[0]), k],
        "raw_columns": int(matrix.shape[1]),
        "columns_in_pca": len(usable),
        "variance_threshold": variance_threshold,
        "n_components_selected": k,
        "cumulative_variance_at_selection": float(ratio[:k].sum()),
        "min_components": (
            None if min_components is None else int(min_components)
        ),
        "n_genes": int(scores.shape[0]),
        "n_genes_incomplete": int((~complete).sum()),
        "svd_solver": attrs["svd_solver"],
        "random_state": attrs["random_state"],
        "missing_values": MISSING_VALUES,
        "standardize": STANDARDIZE,
        "scores": SCORES,
        "indicator_columns": list(indicators.columns),
        "explained_variance_ratio": [float(v) for v in ratio[:k]],
    }
    if "combined_from" in matrix.attrs:
        manifest["combined_from"] = matrix.attrs["combined_from"]
    logger.info(
        "Component basis: %d genes (%d incomplete), %d of %d columns, "
        "%d components (%.2f%% of the variance)",
        manifest["n_genes"],
        manifest["n_genes_incomplete"],
        len(usable),
        matrix.shape[1],
        k,
        100 * manifest["cumulative_variance_at_selection"],
    )
    return {
        "scores": scores,
        "loadings": loadings,
        "columns": columns,
        "genes": gene_table,
        "indicators": indicators,
        "column_blocks": blocks,
        "manifest": manifest,
    }


def build_combined_component_basis(
    project: str,
    data_dir: str | Path,
    generic_dir: str | Path,
    *,
    genes: Sequence[str] | pd.Index | str | Path | None = None,
    variance_threshold: float = DEFAULT_VARIANCE_THRESHOLD,
    min_components: int | None = None,
    build_kwargs: dict | None = None,
) -> dict:
    """The published decomposition of a cohort, from its data.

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
    """
    from .builder import build_combined_matrix

    combined = build_combined_matrix(
        project, data_dir, generic_dir, **(build_kwargs or {})
    )
    basis = build_component_basis(
        combined,
        genes=genes,
        variance_threshold=variance_threshold,
        min_components=min_components,
    )
    basis["manifest"] = {
        "project": project,
        "matrix": "combined",
        **basis["manifest"],
    }
    return basis


def save_component_basis(
    basis: dict, out_dir: str | Path, *, project: str | None = None
) -> dict[str, Path]:
    """Write a component basis as a release publishes it.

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
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = {key: out / name for key, name in BASIS_FILES.items()}
    for key in (
        "scores",
        "loadings",
        "columns",
        "genes",
        "indicators",
    ):
        table = basis[key].copy()
        table.attrs = {}
        table.to_parquet(paths[key])
    manifest = dict(basis["manifest"])
    if project is not None:
        manifest = {"project": project, **manifest}
    manifest.update(
        {
            "files": {
                BASIS_FILES["scores"]: "genes x components (scores)",
                BASIS_FILES[
                    "loadings"
                ]: "components x columns (float32)",
                BASIS_FILES["columns"]: (
                    "center, scale, pca_mean and block per column"
                ),
                BASIS_FILES["genes"]: "every gene, complete (bool)",
                BASIS_FILES["indicators"]: (
                    "every gene x block, 1 where the gene misses (part "
                    "of) the block"
                ),
            },
            "sigmutselcovs_version": _package_version(
                "sigmutselcovs"
            ),
            "sigmutsel_version": _package_version("sigmutsel"),
            "built": pd.Timestamp.now(tz="UTC").isoformat(),
        }
    )
    paths["manifest"].write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    logger.info(
        "Wrote the component basis (%d components) to %s",
        manifest["n_components_selected"],
        out,
    )
    return paths


def load_component_basis(
    directory: str | Path,
    *,
    column_blocks: Mapping[str, str] | pd.Series | None = None,
) -> dict:
    """Read a component basis from a directory of its files.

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
    """
    directory = Path(directory)
    out = {
        "loadings": pd.read_parquet(
            directory / BASIS_FILES["loadings"]
        ),
        "columns": pd.read_parquet(
            directory / BASIS_FILES["columns"]
        ),
        "manifest": json.loads(
            (directory / BASIS_FILES["manifest"]).read_text()
        ),
    }
    for key in ("scores", "genes", "indicators"):
        path = directory / BASIS_FILES[key]
        if path.exists():
            out[key] = pd.read_parquet(path)
    if column_blocks is not None:
        out["column_blocks"] = pd.Series(column_blocks, dtype=object)
    elif "block" in out["columns"].columns:
        out["column_blocks"] = out["columns"]["block"]
    else:
        out["column_blocks"] = None
    return out


__all__ = [
    "BASIS_FILES",
    "build_combined_component_basis",
    "build_component_basis",
    "load_component_basis",
    "save_component_basis",
]
