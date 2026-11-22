"""Place genes in a published record's principal components.

Since the release of 2026-11-19 a project's Zenodo record publishes,
beside the component scores (``cov_matrix_pca.parquet``), the basis
they were computed with:

- ``pca_loadings.parquet``: one row per component, one column per
  covariate column of the joined matrix (the project's own columns
  plus the GENERIC pool's), in standardized units;
- ``pca_columns.parquet``: each column's ``center`` and ``scale`` (the
  mean and standard deviation it was standardized with) and the
  decomposition's own centring ``pca_mean``;
- ``pca_manifest.json``: how the decomposition was computed, including
  ``indicator_columns``, the missing-block indicators that a covariate
  model fits beside the components.

A gene's scores are ``((x - center) / scale - pca_mean) @ loadings.T``
with every missing value set to 0 after standardizing (the column's
mean): :func:`project_onto_components` computes them, and the
indicator of each block the gene misses (part of).
:func:`project_genes` fetches a record's basis and applies it.
"""

import json
from collections.abc import Mapping
from pathlib import Path

import pandas as pd

from .builder import SOURCE_BLOCKS

BASIS_ARTIFACTS = ("pca_loadings", "pca_columns", "pca_manifest")


def project_onto_components(
    rows: pd.DataFrame,
    loadings: pd.DataFrame,
    columns: pd.DataFrame,
    *,
    column_blocks: Mapping[str, str] | pd.Series | None = None,
    indicator_columns: tuple[str, ...] | list[str] = (),
) -> pd.DataFrame:
    """Scores of ``rows`` in a published basis, plus block indicators.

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
    """
    names = list(loadings.columns)
    table = columns.reindex(names)
    if table[["center", "scale"]].isna().any().any():
        raise ValueError(
            "pca_columns lacks a center or scale for some loading "
            "columns: the basis files do not belong together."
        )
    raw = rows.reindex(columns=names).astype(float)
    z = (raw - table["center"].to_numpy()) / table["scale"].to_numpy()
    z = (
        z.fillna(0.0).to_numpy()
        - table["pca_mean"].fillna(0.0).to_numpy()
    )
    scores = z @ loadings.to_numpy(dtype=float).T
    out = pd.DataFrame(
        scores, index=rows.index, columns=loadings.index
    )
    if indicator_columns:
        blocks = (
            pd.Series(column_blocks, dtype=object)
            if column_blocks is not None
            else pd.Series(dtype=object)
        )
        block_of = blocks.reindex(names).fillna("other")
        missing = raw.isna()
        for name in indicator_columns:
            block = name.removeprefix("miss_")
            in_block = (block_of == block).to_numpy()
            out[name] = (
                missing.loc[:, in_block].any(axis=1).astype(float)
            )
    return out


def _dictionary_blocks(dictionary: pd.DataFrame) -> pd.Series:
    """Column -> block from a record's ``cov_matrix_columns.csv``."""
    return pd.Series(
        dictionary["source"]
        .map(SOURCE_BLOCKS)
        .fillna("other")
        .to_numpy(),
        index=dictionary["column"].to_numpy(),
    )


def fetch_component_basis(
    project: str,
    *,
    generic: str = "GENERIC",
    dest: str | Path | None = None,
    force: bool = False,
    **kwargs,
) -> dict:
    """A record's published basis, ready for :func:`project_onto_components`.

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
    """
    from .fetch import fetch_covariate_artifacts

    paths = fetch_covariate_artifacts(
        project,
        artifacts=(*BASIS_ARTIFACTS, "cov_matrix_columns"),
        dest=dest,
        force=force,
        **kwargs,
    )
    generic_dest = (
        None if dest is None else Path(dest) / generic.upper()
    )
    generic_dictionary = fetch_covariate_artifacts(
        generic,
        artifacts=("cov_matrix_columns",),
        dest=generic_dest,
        force=force,
        **kwargs,
    )["cov_matrix_columns"]
    own = _dictionary_blocks(pd.read_csv(paths["cov_matrix_columns"]))
    pool = _dictionary_blocks(pd.read_csv(generic_dictionary))
    blocks = pd.concat([own, pool[~pool.index.isin(own.index)]])
    return {
        "loadings": pd.read_parquet(paths["pca_loadings"]),
        "columns": pd.read_parquet(paths["pca_columns"]),
        "manifest": json.loads(
            Path(paths["pca_manifest"]).read_text()
        ),
        "column_blocks": blocks,
    }


def project_genes(
    project: str,
    rows: pd.DataFrame,
    *,
    n_components: int | None = None,
    basis: dict | None = None,
    **kwargs,
) -> pd.DataFrame:
    """Place new genes in a project's published components.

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
    """
    basis = (
        basis
        if basis is not None
        else fetch_component_basis(project, **kwargs)
    )
    loadings = basis["loadings"]
    if n_components is not None:
        loadings = loadings.iloc[:n_components]
    return project_onto_components(
        rows,
        loadings,
        basis["columns"],
        column_blocks=basis["column_blocks"],
        indicator_columns=tuple(
            basis["manifest"].get("indicator_columns", ())
        ),
    )


__all__ = [
    "BASIS_ARTIFACTS",
    "fetch_component_basis",
    "project_genes",
    "project_onto_components",
]
