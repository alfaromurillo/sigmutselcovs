"""Generalized covariate-matrix builder.

`build_covariate_matrix` assembles the three covariate matrices
(full, simple, tcga) for any project registered in
``data/projects.json``, from data already present in the project's
data directory (see `sigmutselcovs.download.download_covariates`).

The assembly reproduces the historical COAD pipeline exactly (same
loaders, same caches, same concatenation order), so building COAD
from an existing ``coad_data/`` tree is bit-for-bit identical to the
old ``coad_analysis/code/covariates.py`` ``build()``.
"""

import dataclasses
import hashlib
import json
import logging
import re
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import NamedTuple

import pandas as pd

from .covariates_checks import fix_all
from .covariates_chromatin import (
    _PEAK_SUFFIXES,
    _WINDOW_SUFFIXES,
    _collapse_by_assay,
    chromatin_cache_path,
    chromatin_track_identity,
    load_or_generate_chromatin_covariates,
    load_or_generate_peak_covariates,
    split_transform_suffix,
)
from .covariates_gene_expression import (
    import_gtex,
    load_or_generate_mean_tcga_gexp,
    load_or_generate_tcga_gexp_per_sample,
)
from .covariates_locations import location_gtex_tcga_mapping
from .covariates_replication_timing import (
    generate_mrt_per_gene,
    generate_rt_wavelet_per_gene,
    load_or_generate_mrt,
    load_or_generate_rt_fractions,
    load_or_generate_rt_wavelet,
    pool_rt_profiles,
)
from .covariates_utilities import clr_transform, load_chrom_sizes
from .paths import ProjectPaths, project_paths
from .registry import (
    DEFAULT_CHROMATIN_WINDOWS,
    PEAK_TYPES,
    TRANSFORM_SUFFIXES,
    ProjectSpec,
    chromatin_transforms,
    get_project,
    location_projects_registry,
)

logger = logging.getLogger(__name__)

_SOURCES = (
    "gtex",
    "gexp",
    "repliseq",
    "roadmap",
    "atac",
    "encode_chromatin",
)


class CovariateMatrices(NamedTuple):
    """The three covariate matrices; unpacks as the historical 3-tuple.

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
    """

    full: pd.DataFrame
    simple: pd.DataFrame
    tcga: pd.DataFrame


# Sources whose columns summarise one chromatin track each, so that a
# cohort's track and the same track in a pool can be matched.
_TRACK_SOURCES = (
    "atac",
    "roadmap",
    "encode_chromatin",
    "roadmap_peaks",
    "encode_chromatin_peaks",
)


def combine_with_generic(
    cov_matrix_full: pd.DataFrame,
    generic_matrix: pd.DataFrame,
    *,
    drop_own_tracks: bool = False,
) -> pd.DataFrame:
    """Concatenate a cohort's ``cov_matrix_full`` with a tissue-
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
    """
    generic_sources = dict(
        generic_matrix.attrs.get("column_sources", {})
    )
    if drop_own_tracks:
        own_sources = cov_matrix_full.attrs.get("column_sources")

        def track_columns(matrix, sources):
            return [
                c
                for c in matrix.columns
                if sources is None or sources.get(c) in _TRACK_SOURCES
            ]

        own_tracks = {
            chromatin_track_identity(c)
            for c in track_columns(cov_matrix_full, own_sources)
        }
        duplicates = [
            c
            for c in track_columns(
                generic_matrix, generic_sources or None
            )
            if chromatin_track_identity(c) in own_tracks
        ]
        if duplicates:
            logger.info(
                "combine_with_generic: %d pool column(s) summarise "
                "tracks the cohort's matrix has; left out",
                len(duplicates),
            )
            generic_matrix = generic_matrix.drop(columns=duplicates)
            generic_sources = {
                k: v
                for k, v in generic_sources.items()
                if k not in duplicates
            }
    shared = generic_matrix.columns.intersection(
        cov_matrix_full.columns
    )
    if len(shared):
        logger.info(
            "combine_with_generic: %d column(s) already in the "
            "cohort's matrix, kept from it: %s",
            len(shared),
            ", ".join(shared),
        )
        generic_matrix = generic_matrix.drop(columns=shared)
    combined = pd.concat(
        [cov_matrix_full, generic_matrix], axis=1, join="outer"
    )
    combined.attrs["column_sources"] = {
        **{
            k: v
            for k, v in generic_sources.items()
            if k not in shared
        },
        **cov_matrix_full.attrs.get("column_sources", {}),
    }
    return combined


def build_combined_matrix(
    project: str,
    data_dir: str | Path,
    generic_dir: str | Path,
    **build_kwargs,
) -> pd.DataFrame:
    """A cohort's own covariates plus the ``GENERIC`` pool.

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
    """
    own = build_covariate_matrix(
        project, data_dir, **build_kwargs
    ).full
    generic = build_covariate_matrix(
        "GENERIC", generic_dir, **build_kwargs
    ).full
    combined = combine_with_generic(
        own, generic, drop_own_tracks=True
    )
    combined.attrs["combined_from"] = {
        "own_columns": int(own.shape[1]),
        "generic_columns": int(generic.shape[1]),
        "generic_columns_dropped": int(
            own.shape[1] + generic.shape[1] - combined.shape[1]
        ),
    }
    return combined


# Which covariate block each source belongs to, for callers that treat
# a gene's missing covariates by block (a gene missing its chromatin
# columns is a different case from one missing its expression). The
# block is the kind of measurement, so the three chromatin sources are
# one block and the three replication-timing encodings another.
SOURCE_BLOCKS = {
    "gtex": "gtex",
    "gexp_mean": "expression",
    "gexp_per_sample": "expression",
    "mrt": "replication_timing",
    "clr": "replication_timing",
    "wavelet": "replication_timing",
    "rt_pool": "replication_timing",
    "atac": "atac",
    "roadmap": "chromatin",
    "encode_chromatin": "chromatin",
    "roadmap_peaks": "chromatin",
    "encode_chromatin_peaks": "chromatin",
    "chromatin_collapsed": "chromatin",
}


def covariate_column_blocks(matrix: pd.DataFrame) -> pd.Series:
    """Map each column of a built ``full`` matrix to its block.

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
    """
    sources = matrix.attrs.get("column_sources")
    if sources is None:
        raise ValueError(
            "matrix.attrs has no 'column_sources': pass the matrix "
            "build_covariate_matrix returned, not a reloaded copy."
        )
    return pd.Series(
        {
            column: SOURCE_BLOCKS.get(sources.get(column), "other")
            for column in matrix.columns
        },
        name="block",
    )


def _default_gencode_gtfs() -> dict[str, Path]:
    """GENCODE GTFs, downloading them to a shared external location
    if not already present there (see `download.ensure_gencode_gtf`).
    """
    from .download import ensure_gencode_gtf

    return {
        "hg19": ensure_gencode_gtf("hg19"),
        "hg38": ensure_gencode_gtf("hg38"),
    }


def _selected(
    include: Sequence[str] | None, exclude: Sequence[str]
) -> set[str]:
    selected = set(include) if include is not None else set(_SOURCES)
    selected -= set(exclude)
    unknown = selected - set(_SOURCES)
    if unknown:
        raise ValueError(
            f"Unknown sources: {sorted(unknown)}; "
            f"valid: {_SOURCES}"
        )
    return selected


def _skip(source: str, reason: str) -> None:
    logger.warning("Skipping %s covariates: %s", source, reason)


def _load_pooled_rt(
    spec, paths: ProjectPaths, gtf_for, force_generation: bool
) -> list[pd.DataFrame]:
    """The single ``rt_pool_z`` frame of a ``pooled_mrt`` source.

    Each profile's per-gene timing is cached under ``rt_pool_dir`` and
    computed with the same functions a single-source project uses, on
    its own assembly's GTF; profiles whose files are missing are
    skipped with a warning.
    """
    if paths.rt_pool_csv.exists() and not force_generation:
        pooled = pd.read_csv(paths.rt_pool_csv, index_col=0).iloc[
            :, 0
        ]
        return [pooled.astype(float).rename("rt_pool_z").to_frame()]
    paths.rt_pool_dir.mkdir(parents=True, exist_ok=True)
    profiles = []
    for i, profile in enumerate(spec.profiles):
        label = re.sub(r"[^a-z0-9]+", "_", profile.cell_line.lower())
        cache = (
            paths.rt_pool_dir / f"{i:03d}_{label}_{profile.type}.csv"
        )
        if cache.exists() and not force_generation:
            series = pd.read_csv(cache, index_col=0).iloc[:, 0]
            profiles.append((profile.cell_line, series))
            continue
        gtf = gtf_for(profile.assembly)
        if profile.type == "mat":
            source = paths.rt_dir / profile.filename
            files = [source]
        else:
            files = [
                paths.rt_encode_dir / f"{t.accession}.bigWig"
                for t in profile.tracks
            ]
            source = files
        missing = [f for f in files if not f.exists()]
        if missing:
            logger.warning(
                "pooled RT: skipping %s (%s): missing %s",
                profile.cell_line,
                profile.type,
                [f.name for f in missing],
            )
            continue
        if profile.type == "wavelet":
            series = -generate_rt_wavelet_per_gene(
                files[0], gtf, bin_size=profile.bin_size
            )
        else:
            series = generate_mrt_per_gene(
                source,
                gtf,
                source_type=profile.type,
                bin_size=profile.bin_size,
            )
        series = series.rename("rt")
        series.to_frame().to_csv(cache, float_format="%.6g")
        profiles.append((profile.cell_line, series))
    if not profiles:
        _skip("repliseq", "no pooled RT profile could be built")
        return []
    pooled = pool_rt_profiles(profiles)
    pooled.to_frame().to_csv(paths.rt_pool_csv, float_format="%.6g")
    logger.info(
        "pooled RT: %d profiles over %d biosamples, %d genes",
        len(profiles),
        len({b for b, _ in profiles}),
        int(pooled.notna().sum()),
    )
    return [pooled.to_frame()]


def _load_repliseq(
    spec, paths: ProjectPaths, gtf: str | Path, force_generation: bool
) -> list[pd.DataFrame]:
    """Return the replication-timing frames for the full matrix.

    For fraction-based sources: [mrt, clr fractions] (CLR only when
    the fraction count supports it).  Wavelet sources yield a single
    rt_wavelet frame instead.
    """
    if spec.type == "mat":
        source = paths.rt_dir / spec.filename
        source_type = "mat"
        if not source.exists() and not paths.mrt_csv.exists():
            _skip(
                "repliseq",
                f"neither {source} nor cache "
                f"{paths.mrt_csv} exists",
            )
            return []
    elif spec.type in ("fraction_bigwigs", "wavelet"):
        tracks = [
            paths.rt_encode_dir / f"{t.accession}.bigWig"
            for t in spec.tracks
        ]
        missing = [p for p in tracks if not p.exists()]
        cache = (
            paths.rt_wavelet_csv
            if spec.type == "wavelet"
            else paths.mrt_csv
        )
        if missing and not cache.exists():
            _skip(
                "repliseq",
                f"missing bigWigs {missing} and no "
                f"cache at {cache}",
            )
            return []
        if spec.type == "wavelet":
            rt_wavelet = load_or_generate_rt_wavelet(
                paths.rt_wavelet_csv,
                tracks[0],
                gtf,
                bin_size=spec.bin_size,
                force_generation=force_generation,
            )
            return [rt_wavelet.to_frame()]
        source = tracks
        source_type = "fraction_bigwigs"
    else:
        raise ValueError(f"Unknown repliseq type {spec.type!r}")

    mrt_per_gene = load_or_generate_mrt(
        paths.mrt_csv,
        source,
        gtf,
        source_type=source_type,
        bin_size=spec.bin_size,
        mrt_fraction_cols=(
            list(spec.mrt_fraction_cols)
            if spec.mrt_fraction_cols is not None
            else None
        ),
        force_generation=force_generation,
    )

    rt_fractions = load_or_generate_rt_fractions(
        paths.rt_fractions_csv,
        source,
        gtf,
        source_type=source_type,
        bin_size=spec.bin_size,
        force_generation=force_generation,
    )

    frames = [mrt_per_gene.to_frame()]
    n = rt_fractions.shape[1]
    use_clr = (
        spec.include_clr_fractions
        if spec.include_clr_fractions is not None
        else n >= 3
    )
    if use_clr:
        frames.append(clr_transform(rt_fractions).add_prefix("clr_"))
    else:
        logger.info(
            "Skipping CLR fractions: %d fractions give %s "
            "perfectly anticorrelated CLR columns; keeping mrt only",
            n,
            n,
        )
    return frames


def _cached_chromatin(
    source: str,
    covs_csv: Path,
    files: list[Path],
    force_generation: bool,
    generate,
    kind: str = "bigWig",
) -> pd.DataFrame | None:
    """Load or rebuild one chromatin cache, following its input files.

    The cache records the file names it was built from
    (``<cache>.tracks.json``). When files are present and differ from
    that record -- a registry row gained, lost or swapped a track --
    the cache is rebuilt rather than silently reused. With no files
    on disk (moved to an archive after the build) the cache is used
    as is; a cache written before the record existed is trusted, as
    before, and gains a record at its next rebuild. ``generate`` is
    called with the resolved ``force_generation``.
    """
    if not files and not covs_csv.exists():
        _skip(source, f"no {kind} files and no cache at {covs_csv}")
        return None
    if not files and force_generation:
        _skip(source, f"force_generation without {kind} files")
        return None
    record = covs_csv.parent / f"{covs_csv.name}.tracks.json"
    names = sorted(Path(b).name for b in files)
    if files and covs_csv.exists() and record.exists():
        built_from = json.loads(record.read_text())
        if built_from != names:
            logger.warning(
                "%s: cache %s was built from other tracks "
                "(gained %s, lost %s); rebuilding it.",
                source,
                covs_csv,
                sorted(set(names) - set(built_from)),
                sorted(set(built_from) - set(names)),
            )
            force_generation = True
    rebuilt = force_generation or not covs_csv.exists()
    out = generate(force_generation)
    if rebuilt and files:
        record.write_text(json.dumps(names, indent=1) + "\n")
    return out


def _load_chromatin(
    source: str,
    covs_csv: Path,
    bigwigs: list[Path],
    gtf: str | Path,
    force_generation: bool,
    *,
    windows: Sequence[str] = DEFAULT_CHROMATIN_WINDOWS,
    transform: str | None | Sequence[str | None] = None,
) -> pd.DataFrame | None:
    """Chromatin covariates for one source (roadmap or TCGA ATAC).

    ``covs_csv`` is the source's default cache; with other
    ``windows`` or a ``transform`` the summaries are cached in a file
    of their own next to it (`chromatin_cache_path`), so a cache is
    never read under options it was not built with. The cache follows
    its bigWigs as `_cached_chromatin` describes.
    """
    windows = tuple(windows)
    transforms = chromatin_transforms(transform)
    options = {}
    if windows != DEFAULT_CHROMATIN_WINDOWS or transforms != (None,):
        options = {
            "windows": list(windows),
            "transform": (
                transform
                if transform is None or isinstance(transform, str)
                else list(transforms)
            ),
        }
    covs_csv = chromatin_cache_path(
        covs_csv, windows=windows, transform=transform
    )

    def generate(force):
        return load_or_generate_chromatin_covariates(
            covs_csv,
            bigwigs,
            gtf,
            biotypes=("protein_coding",),
            include_promoter=True,
            promoter_upstream=2000,
            promoter_downstream=200,
            force_generation=force,
            average_by_assay=False,
            **options,
        )

    return _cached_chromatin(
        source, covs_csv, bigwigs, force_generation, generate
    )


def _drop_incomplete(
    source: str, frame: pd.DataFrame, min_completeness: float | None
) -> pd.DataFrame:
    """Drop the columns with values for fewer than ``min_completeness``
    of the frame's genes (all kept when it is None)."""
    if min_completeness is None or frame.empty:
        return frame
    complete = frame.notna().mean()
    drop = complete.index[complete < min_completeness]
    if len(drop):
        logger.info(
            "%s: dropping %d of %d columns with values for under "
            "%.0f%% of genes",
            source,
            len(drop),
            frame.shape[1],
            100 * min_completeness,
        )
    return frame.drop(columns=drop)


def _chrom_sizes(assembly: str | None) -> dict[str, int] | None:
    """The packaged chromosome sizes of an assembly, or None (with a
    warning) when there is no table for it."""
    if assembly is None:
        return None
    try:
        return load_chrom_sizes(assembly)
    except ValueError as exc:
        logger.warning("%s; peak windows not clipped at the end", exc)
        return None


def _load_chromatin_peaks(
    source: str,
    covs_csv: Path,
    peak_files: list[Path],
    gtf: str | Path,
    force_generation: bool,
    *,
    windows: Sequence[str],
    peak_types: Sequence[str],
    assembly: str | None = None,
) -> pd.DataFrame | None:
    """Peak-coverage covariates for one source, cached next to its
    signal cache under a name keyed on the peak types and windows.
    Windows are clipped to the chromosomes of ``assembly`` (the
    packaged `load_chrom_sizes` table)."""
    covs_csv = chromatin_cache_path(
        covs_csv, windows=windows, peak_types=peak_types
    )

    def generate(force):
        return load_or_generate_peak_covariates(
            covs_csv,
            peak_files,
            gtf,
            windows=windows,
            biotypes=("protein_coding",),
            promoter_upstream=2000,
            promoter_downstream=200,
            force_generation=force,
            chrom_sizes=_chrom_sizes(assembly),
        )

    return _cached_chromatin(
        source,
        covs_csv,
        peak_files,
        force_generation,
        generate,
        kind="peak",
    )


def _chromatin_source_frames(
    source: str,
    chrom_spec,
    covs_csv: Path,
    bigwigs: list[Path],
    peak_types: Sequence[str],
    peak_files: list[Path],
    gtf: str | Path,
    force_generation: bool,
) -> list[tuple[str, pd.DataFrame]]:
    """The (column source, frame) pairs of a roadmap/encode_chromatin
    source: its signal summaries, then its peak coverage (as source
    ``<source>_peaks``) when the registry names peaks."""
    out = []
    signal = _load_chromatin(
        source,
        covs_csv,
        bigwigs,
        gtf,
        force_generation,
        windows=chrom_spec.windows,
        transform=chrom_spec.transform,
    )
    if signal is not None:
        signal = _drop_incomplete(
            source, signal, chrom_spec.min_completeness
        )
        out.append((source, signal))
    if peak_types:
        peaks = _load_chromatin_peaks(
            f"{source}_peaks",
            covs_csv,
            peak_files,
            gtf,
            force_generation,
            windows=chrom_spec.windows,
            peak_types=peak_types,
            assembly=chrom_spec.assembly,
        )
        if peaks is not None:
            peaks = _drop_incomplete(
                f"{source}_peaks", peaks, chrom_spec.min_completeness
            )
            out.append((f"{source}_peaks", peaks))
    return out


def _atac_prefix(spec, atac_covs: pd.DataFrame) -> str:
    """Column prefix for the ATAC block of cov_matrix_tcga."""
    prefix = spec.column_prefix.lower()
    if any(c.startswith(prefix + "_") for c in atac_covs.columns):
        return prefix
    stems = [c.split("_")[0] for c in atac_covs.columns]
    fallback = (
        stems[0]
        if stems and all(s == stems[0] for s in stems)
        else prefix
    )
    logger.warning(
        "No ATAC column starts with %r; falling back to prefix %r "
        "derived from the bigWig names",
        prefix + "_",
        fallback,
    )
    return fallback


def _describe_block(
    source: str, spec: ProjectSpec, frame: pd.DataFrame
) -> dict:
    """Block-level constants for the column dictionary."""
    if source == "gtex":
        return {
            "description": "GTEx median gene expression",
            "cell_line_or_epigenome": "",
            "assembly": "",
            "units": "median TPM",
        }
    if source == "gexp_mean":
        return {
            "description": "Mean TCGA gene expression over "
            "samples of one tissue type",
            "cell_line_or_epigenome": "",
            "assembly": "",
            "units": "TPM",
        }
    if source == "gexp_per_sample":
        return {
            "description": "Per-sample TCGA STAR expression "
            "metric ({barcode}_{metric})",
            "cell_line_or_epigenome": "",
            "assembly": "",
            "units": "STAR metric",
        }
    if source in ("mrt", "clr", "wavelet", "rt_pool"):
        rt = spec.repliseq
        desc = {
            "mrt": "Mean replication time over gene body "
            "(0 = early, 1 = late)",
            "clr": "CLR-transformed S-phase fraction over gene body",
            "wavelet": "Wavelet-smoothed early/late replication "
            "signal over gene body",
            "rt_pool": "Pooled replication timing: per-gene timing "
            "z-scored per profile, averaged within and then across "
            "biosamples (larger = later)",
        }[source]
        return {
            "description": desc,
            "cell_line_or_epigenome": rt.cell_line if rt else "",
            "assembly": rt.assembly if rt else "",
            "units": {
                "mrt": "MRT (0..1)",
                "clr": "CLR(fraction)",
                "wavelet": "signal",
                "rt_pool": "z",
            }[source],
        }
    if source == "atac":
        return {
            "description": "TCGA ATAC-seq insertions, mean over "
            + _windows_phrase(spec.atac),
            "cell_line_or_epigenome": "TCGA tumor samples",
            "assembly": spec.atac.assembly if spec.atac else "",
            "units": "normalized insertions",
        }
    if source == "roadmap":
        return {
            "description": "Roadmap histone-mark ChIP fold-change "
            "signal, mean over " + _windows_phrase(spec.roadmap),
            "cell_line_or_epigenome": "Roadmap epigenomes "
            + (", ".join(spec.roadmap.eids) if spec.roadmap else ""),
            "assembly": spec.roadmap.assembly if spec.roadmap else "",
            "units": "fold-change signal",
        }
    if source == "encode_chromatin":
        ec = spec.encode_chromatin
        return {
            "description": "ENCODE-native histone ChIP-seq or "
            "DNase-seq signal, mean over " + _windows_phrase(ec),
            "cell_line_or_epigenome": "ENCODE tracks "
            + (
                ", ".join(
                    f"{t.label}:{t.accession}" for t in ec.tracks
                )
                if ec
                else ""
            ),
            "assembly": ec.assembly if ec else "",
            "units": "signal",
        }
    if source in ("roadmap_peaks", "encode_chromatin_peaks"):
        roadmap = source == "roadmap_peaks"
        chrom_spec = (
            spec.roadmap if roadmap else spec.encode_chromatin
        )
        if roadmap:
            where = "Roadmap epigenomes " + (
                ", ".join(chrom_spec.eids) if chrom_spec else ""
            )
        else:
            where = "ENCODE peak files " + (
                ", ".join(
                    f"{t.label}:{t.accession}"
                    for t in chrom_spec.peak_tracks
                )
                if chrom_spec
                else ""
            )
        return {
            "description": ("Roadmap" if roadmap else "ENCODE-native")
            + " peak calls: fraction of the gene window covered by "
            "the union of the track's peaks",
            "cell_line_or_epigenome": where,
            "assembly": chrom_spec.assembly if chrom_spec else "",
            "units": "fraction of bases",
        }
    if source == "chromatin_collapsed":
        eids = spec.roadmap.eids if spec.roadmap else ()
        tracks = (
            spec.encode_chromatin.tracks
            if spec.encode_chromatin
            else ()
        )
        return {
            "description": "One averaged column per chromatin mark, "
            "pooled across every roadmap/atac/encode_chromatin track "
            "and collapsed by average_by_assay -- see roadmap/atac/"
            "encode_chromatin above for the pooled tracks' own "
            "per-source description",
            "cell_line_or_epigenome": (
                f"{len(eids)} Roadmap epigenomes + {len(tracks)} "
                "ENCODE tracks, averaged"
            ),
            "assembly": "",
            "units": "mean signal",
        }
    return {
        "description": source,
        "cell_line_or_epigenome": "",
        "assembly": "",
        "units": "",
    }


def _windows_phrase(chrom_spec) -> str:
    """How a chromatin source's columns summarise its signal."""
    transforms = (
        chromatin_transforms(chrom_spec.transform)
        if chrom_spec is not None
        else (None,)
    )
    if chrom_spec is None or (
        tuple(chrom_spec.windows) == DEFAULT_CHROMATIN_WINDOWS
        and transforms == (None,)
    ):
        return "gene body or promoter window"
    phrase = "gene windows (" + ", ".join(chrom_spec.windows) + ")"
    described = {
        "log1p": "the mean of log1p(signal) per base",
        "log1p_mean": "log1p of the mean signal",
    }
    if len(transforms) == 1 and transforms[0] is not None:
        phrase += ", " + described[transforms[0]]
    else:
        for t in transforms:
            if t is not None:
                phrase += ", and " + described[t]
    return phrase


_WINDOW_DETAILS = {
    "_body": "gene body [TSS+200, TES]",
    "_promoter": "promoter [TSS-2000, TSS+200]",
    "_cds_span": "CDS span [first, last coding base]",
    "_cds_span2k": "CDS span +-2 kb",
}


def _column_detail(source: str, column: str) -> str:
    if source in (
        "atac",
        "roadmap",
        "encode_chromatin",
        "roadmap_peaks",
        "encode_chromatin_peaks",
        "chromatin_collapsed",
    ):
        name, transform = split_transform_suffix(column)
        window = next(
            (w for w in _WINDOW_SUFFIXES if name.endswith(w)), None
        )
        if window is not None:
            detail = _WINDOW_DETAILS[window]
            base = name[: -len(window)]
            for suffix, peak_type in zip(_PEAK_SUFFIXES, PEAK_TYPES):
                if base.endswith(suffix):
                    detail += (
                        f", fraction covered by {peak_type} peaks"
                    )
            if transform == "log1p":
                detail += ", mean of log1p(signal) per base"
            elif transform == "log1p_mean":
                detail += ", log1p of the mean signal"
            return detail
    if source == "clr":
        return f"S-phase fraction {column.removeprefix('clr_rt_s')}"
    return ""


def _write_column_dictionary(
    paths: ProjectPaths,
    spec: ProjectSpec,
    blocks: list[tuple[str, list[str]]],
    final_columns: pd.Index,
    skew_report: pd.DataFrame | None,
) -> None:
    """One row per column of the built matrix (partial builds get a
    correct partial dictionary; fix-dropped columns are omitted)."""
    applied = {}
    if skew_report is not None:
        applied = skew_report.attrs.get("applied", {})
    final = set(final_columns)
    rows = []
    for source, columns in blocks:
        meta = _describe_block(source, spec, None)
        for column in columns:
            if column not in final:
                continue  # dropped by fix_variance
            transforms = applied.get(column)
            transform = (
                "; ".join(f"log({c:.6g} + x)" for c in transforms)
                if transforms
                else "none"
            )
            rows.append(
                {
                    "column": column,
                    "source": source,
                    "description": meta["description"],
                    "detail": _column_detail(source, column),
                    "cell_line_or_epigenome": meta[
                        "cell_line_or_epigenome"
                    ],
                    "assembly": meta["assembly"],
                    "units": meta["units"],
                    "transform": transform,
                }
            )
    frame = pd.DataFrame(rows)
    frame.to_csv(paths.column_dictionary_csv, index=False)
    logger.info(
        "Wrote column dictionary (%d rows) to %s",
        len(frame),
        paths.column_dictionary_csv,
    )


def _registry_hash(registry_path: str | Path | None) -> str:
    path = (
        Path(registry_path)
        if registry_path is not None
        else location_projects_registry
    )
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


def _write_manifest(
    paths: ProjectPaths,
    spec: ProjectSpec,
    included: set[str],
    matrices: "CovariateMatrices",
    registry_path: str | Path | None,
) -> None:
    try:
        from importlib.metadata import version

        pkg_version = version("sigmutselcovs")
    except Exception:  # noqa: BLE001 - version is informational only
        pkg_version = "unknown"
    manifest = {
        "project": spec.code,
        "sigmutselcovs_version": pkg_version,
        "registry_sha256_16": _registry_hash(registry_path),
        "sources_included": sorted(included),
        "shapes": {
            name: list(getattr(matrices, name).shape)
            for name in ("full", "simple", "tcga")
        },
        "built": pd.Timestamp.now(tz="UTC").isoformat(),
    }
    paths.build_manifest_json.write_text(
        json.dumps(manifest, indent=2) + "\n"
    )


def _with_chromatin_windows(
    spec: ProjectSpec, windows: Sequence[str]
) -> ProjectSpec:
    """``spec`` with every chromatin source summarised over ``windows``."""
    from .covariates_chromatin import check_windows

    windows = check_windows(windows)
    changes = {
        key: dataclasses.replace(source, windows=windows)
        for key in ("roadmap", "encode_chromatin", "atac")
        if (source := getattr(spec, key)) is not None
    }
    return dataclasses.replace(spec, **changes)


def build_covariate_matrix(
    project: str,
    data_dir: str | Path,
    *,
    registry_path: str | Path | None = None,
    gencode_gtfs: Mapping[str, str | Path] | None = None,
    gtex_gct: str | Path | None = None,
    force_generation: bool = False,
    include: Sequence[str] | None = None,
    exclude: Sequence[str] = (),
    apply_fixes: bool = True,
    cache_matrices: bool = False,
    return_reports: bool = False,
    validate_output: bool = True,
    strict_validation: bool = False,
    chromatin_windows: Sequence[str] | None = None,
) -> CovariateMatrices | tuple[CovariateMatrices, dict]:
    """Build the covariate matrices for a registered project.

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
    """
    spec = get_project(project, registry_path)
    if chromatin_windows is not None:
        spec = _with_chromatin_windows(spec, chromatin_windows)
    paths = project_paths(data_dir)
    selected = _selected(include, exclude)
    gtfs = dict(gencode_gtfs) if gencode_gtfs is not None else None

    def gtf_for(assembly: str) -> str | Path:
        nonlocal gtfs
        if gtfs is None:
            gtfs = _default_gencode_gtfs()
        if assembly not in gtfs:
            raise ValueError(
                f"No GENCODE GTF configured for assembly {assembly!r}"
            )
        return gtfs[assembly]

    # Concatenation order must stay identical to the historical
    # covariates.py: gtex, mean tumor, mean normal, per-sample, mrt,
    # clr fractions, ATAC, Roadmap, ENCODE chromatin (this last block
    # added after the historical pipeline, so it is appended rather
    # than interleaved -- order among the new source only matters for
    # column ordering, not correctness).
    frames: list[pd.DataFrame] = []
    included: set[str] = set()
    blocks: list[tuple[str, list[str]]] = []

    if "gtex" in selected:
        from .download import resolve_gtex_gct

        gtex = import_gtex(
            resolve_gtex_gct(gtex_gct),
            mapping_path=location_gtex_tcga_mapping,
            columns=spec.gtex.mapping_key,
            reduce=spec.gtex.reduce,
        )
        frames.append(gtex)
        blocks.append(("gtex", list(gtex.columns)))
        included.add("gtex")

    if "gexp" in selected:
        if spec.gexp is None:
            _skip(
                "gexp",
                "not defined in the registry for " f"{spec.code}",
            )
        else:
            metrics = (
                list(spec.gexp.metrics)
                if spec.gexp.metrics is not None
                else None
            )
            for tissue_type in spec.gexp.tissue_types:
                location_csv = (
                    paths.mean_gexp_csv
                    if tissue_type == "Tumor"
                    else paths.mean_gexp_normal_csv
                )
                mean_gexp = load_or_generate_mean_tcga_gexp(
                    location_csv=location_csv,
                    tcga_dir=paths.gexp_tcga_dir,
                    tissue_type=tissue_type,
                    force_generation=force_generation,
                )
                if tissue_type != "Tumor":
                    mean_gexp = mean_gexp.rename(
                        f"{mean_gexp.name}_{tissue_type.lower()}"
                    )
                frames.append(mean_gexp.to_frame())
                blocks.append(("gexp_mean", [mean_gexp.name]))
            per_sample = load_or_generate_tcga_gexp_per_sample(
                location_parquet=paths.gexp_per_sample_parquet,
                tcga_dir=paths.gexp_tcga_dir,
                metrics=metrics,
                force_generation=force_generation,
            )
            frames.append(per_sample)
            blocks.append(
                ("gexp_per_sample", list(per_sample.columns))
            )
            included.add("gexp")

    if "repliseq" in selected:
        if spec.repliseq is None:
            _skip(
                "repliseq",
                "not defined in the registry for " f"{spec.code}",
            )
        else:
            if spec.repliseq.type == "pooled_mrt":
                rt_frames = _load_pooled_rt(
                    spec.repliseq, paths, gtf_for, force_generation
                )
            else:
                rt_frames = _load_repliseq(
                    spec.repliseq,
                    paths,
                    gtf_for(spec.repliseq.assembly),
                    force_generation,
                )
            if rt_frames:
                frames.extend(rt_frames)
                for frame in rt_frames:
                    first = frame.columns[0]
                    kind = (
                        "clr"
                        if first.startswith("clr_")
                        else (
                            "wavelet"
                            if first == "rt_wavelet"
                            else (
                                "rt_pool"
                                if first == "rt_pool_z"
                                else "mrt"
                            )
                        )
                    )
                    blocks.append((kind, list(frame.columns)))
                included.add("repliseq")

    # When average_by_assay is set, roadmap/atac/encode_chromatin's
    # raw per-track columns are pooled here and collapsed together
    # (once, below) instead of each source contributing its own
    # per-track columns -- e.g. GENERIC's native-Roadmap DNase and
    # ENCODE's 83 DNase tracks must average into one shared
    # "dnase_body" column, not two separately-collapsed ones that
    # would collide on the same column name after concat.
    chromatin_frames_to_collapse: list[pd.DataFrame] = []

    atac_covs = None
    if "atac" in selected:
        if spec.atac is None:
            _skip(
                "atac", f"not defined in the registry for {spec.code}"
            )
        else:
            atac_covs = _load_chromatin(
                "atac",
                paths.atac_covs_csv,
                paths.atac_bigwig_files(),
                gtf_for(spec.atac.assembly),
                force_generation,
                windows=spec.atac.windows,
                transform=spec.atac.transform,
            )
            if atac_covs is not None:
                atac_covs = _drop_incomplete(
                    "atac", atac_covs, spec.atac.min_completeness
                )
                if spec.average_by_assay:
                    chromatin_frames_to_collapse.append(atac_covs)
                else:
                    frames.append(atac_covs)
                    blocks.append(("atac", list(atac_covs.columns)))
                included.add("atac")

    if "roadmap" in selected:
        if spec.roadmap is None:
            _skip(
                "roadmap",
                "not defined in the registry for " f"{spec.code}",
            )
        else:
            roadmap_frames = _chromatin_source_frames(
                "roadmap",
                spec.roadmap,
                paths.roadmap_covs_csv,
                paths.roadmap_bigwig_files(),
                spec.roadmap.peaks,
                paths.roadmap_peak_files(spec.roadmap.peaks),
                gtf_for(spec.roadmap.assembly),
                force_generation,
            )
            for name, frame in roadmap_frames:
                if spec.average_by_assay:
                    chromatin_frames_to_collapse.append(frame)
                else:
                    frames.append(frame)
                    blocks.append((name, list(frame.columns)))
            if roadmap_frames:
                included.add("roadmap")

    if "encode_chromatin" in selected:
        if spec.encode_chromatin is None:
            _skip(
                "encode_chromatin",
                "not defined in the registry for " f"{spec.code}",
            )
        else:
            ec = spec.encode_chromatin
            ec_peak_types = tuple(
                t
                for t in PEAK_TYPES
                if any(p.peak_type == t for p in ec.peak_tracks)
            )
            encode_frames = _chromatin_source_frames(
                "encode_chromatin",
                ec,
                paths.encode_chromatin_covs_csv,
                paths.encode_chromatin_bigwig_files(),
                ec_peak_types,
                paths.encode_chromatin_peak_files(ec_peak_types),
                gtf_for(ec.assembly),
                force_generation,
            )
            for name, frame in encode_frames:
                if spec.average_by_assay:
                    chromatin_frames_to_collapse.append(frame)
                else:
                    frames.append(frame)
                    blocks.append((name, list(frame.columns)))
            if encode_frames:
                included.add("encode_chromatin")

    if chromatin_frames_to_collapse:
        pooled = [
            f if f.index.is_unique else f.groupby(level=0).mean()
            for f in chromatin_frames_to_collapse
        ]
        combined = pd.concat(pooled, axis=1, join="outer")
        collapsed = _collapse_by_assay(combined)
        frames.append(collapsed)
        blocks.append(
            ("chromatin_collapsed", list(collapsed.columns))
        )

    if not frames:
        raise ValueError(
            f"No covariate sources available for "
            f"{spec.code} in {paths.root}"
        )

    cov_matrix_full_raw = pd.concat(frames, axis=1, join="outer")

    duplicated = cov_matrix_full_raw.columns[
        cov_matrix_full_raw.columns.duplicated()
    ].unique()
    if len(duplicated):
        logger.warning(
            "Duplicated covariate columns after concat: %s",
            list(duplicated),
        )

    reports: dict = {}
    if apply_fixes:
        # log1p of a mean signal is already on its scale; the
        # skewness fix's log(c + x) would log it a second time.
        already_log = [
            c
            for c in cov_matrix_full_raw.columns
            if split_transform_suffix(c)[1] == "log1p_mean"
        ]
        cov_matrix_full, reports = fix_all(
            cov_matrix_full_raw, skip_skewness=already_log
        )
    else:
        cov_matrix_full = cov_matrix_full_raw

    # Where each surviving column came from, for callers that need it
    # after the build (see `covariate_column_blocks`).
    source_of = {
        column: source
        for source, columns in blocks
        for column in columns
    }
    cov_matrix_full.attrs["column_sources"] = {
        column: source_of.get(column, "other")
        for column in cov_matrix_full.columns
    }

    # Simple interpretable model: one variable per major covariate
    # type. H3K4me3 marks active transcription (lower mutation rate);
    # H3K9me3 marks heterochromatin/late replication (higher mutation
    # rate). Each of these is a mean across several individual raw
    # tracks (tissues/samples) that are themselves columns of
    # cov_matrix_full_raw, so fix_all above already ran the skewness
    # test and applied log(pseudo_count + x) to each one individually,
    # before this averaging step. Do not log-transform again here:
    # these columns can be negative post-transform, and applying
    # log(1 + x) a second time is undefined once x < -1, which is
    # exactly what produced NaN for TTN and MUC16's gene expression.
    simple_cols: dict[str, pd.Series] = {}
    sm = spec.simple_matrix
    if sm.gtex_column in cov_matrix_full.columns:
        simple_cols[sm.gtex_column] = cov_matrix_full[sm.gtex_column]
    else:
        logger.warning(
            "cov_matrix_simple: %r not in the full matrix "
            "(dropped by fixes or gtex not built); omitting",
            sm.gtex_column,
        )
    if sm.include_mrt:
        if "mrt" in cov_matrix_full.columns:
            simple_cols["mrt"] = cov_matrix_full["mrt"]
        else:
            logger.warning(
                "cov_matrix_simple: no mrt column; omitting"
            )

    # A pattern names linear-mean columns unless it carries a
    # transform suffix: "h3k4me3_fc_signal_body" is also a substring of
    # the log columns "..._fc_signal_body_log" and "..._body_logmean",
    # which must not be averaged in.
    def matches(pattern: str, column: str) -> bool:
        base, transform = split_transform_suffix(column)
        p_base, p_transform = split_transform_suffix(pattern)
        return p_base in base and transform == p_transform

    body_cols = [
        c
        for c in cov_matrix_full.columns
        if matches(sm.body_pattern, c)
    ]
    if body_cols:
        simple_cols["h3k4me3_body"] = cov_matrix_full[body_cols].mean(
            axis=1
        )
    else:
        logger.warning(
            "cov_matrix_simple: no columns match %r; omitting",
            sm.body_pattern,
        )
    promoter_cols = [
        c
        for c in cov_matrix_full.columns
        if matches(sm.promoter_pattern, c)
    ]
    if promoter_cols:
        simple_cols["h3k9me3_prom"] = cov_matrix_full[
            promoter_cols
        ].mean(axis=1)
    else:
        logger.warning(
            "cov_matrix_simple: no columns match %r; omitting",
            sm.promoter_pattern,
        )
    cov_matrix_simple = pd.DataFrame(simple_cols)

    # TCGA-only matrix: gene expression + ATAC-seq
    tcga_cols: dict[str, pd.Series] = {}
    if "tpm_unstranded" in cov_matrix_full.columns:
        tcga_cols["gexp"] = cov_matrix_full["tpm_unstranded"]
    else:
        logger.warning(
            "cov_matrix_tcga: no tpm_unstranded column; "
            "omitting gexp"
        )
    if atac_covs is not None and spec.atac is not None:
        prefix = _atac_prefix(spec.atac, atac_covs) + "_"
        summaries = [
            f"_{w}{TRANSFORM_SUFFIXES[t]}"
            for t in chromatin_transforms(spec.atac.transform)
            for w in spec.atac.windows
        ]
        for suffix, name in ((s, f"atac{s}") for s in summaries):
            cols = [
                c
                for c in cov_matrix_full.columns
                if c.startswith(prefix) and c.endswith(suffix)
            ]
            if cols:
                tcga_cols[name] = cov_matrix_full[cols].mean(axis=1)
            else:
                logger.warning(
                    "cov_matrix_tcga: no %s* columns ending "
                    "in %s; omitting %s",
                    prefix,
                    suffix,
                    name,
                )
    cov_matrix_tcga = pd.DataFrame(tcga_cols)

    matrices = CovariateMatrices(
        full=cov_matrix_full,
        simple=cov_matrix_simple,
        tcga=cov_matrix_tcga,
    )

    if cache_matrices:
        paths.matrices_dir.mkdir(parents=True, exist_ok=True)
        matrices.full.to_parquet(paths.matrix_full_parquet)
        matrices.simple.to_csv(paths.matrix_simple_csv)
        matrices.tcga.to_csv(paths.matrix_tcga_csv)
        _write_manifest(
            paths, spec, included, matrices, registry_path
        )
        _write_column_dictionary(
            paths,
            spec,
            blocks,
            cov_matrix_full.columns,
            reports.get("skewness"),
        )
        logger.info(
            "Cached covariate matrices under %s", paths.matrices_dir
        )

    if validate_output:
        from .validate import validate_covariates

        validate_covariates(
            spec.code,
            cov_matrix_raw=cov_matrix_full_raw,
            registry_path=registry_path,
            strict=strict_validation,
        )

    if return_reports:
        return matrices, reports
    return matrices
