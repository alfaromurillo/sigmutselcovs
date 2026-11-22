"""Per-cancer-type registry of covariate data sources.

The registry maps a TCGA study code (e.g. ``COAD``, ``BRCA``) to the
data sources needed to download and build its covariate matrix: GTEx
tissue columns, TCGA gene expression (GDC query parameters), TCGA
ATAC-seq (GDC tarball UUID), Roadmap Epigenomics chromatin tracks,
and replication timing (one of three source types).

The registry lives in ``data/projects.json``, which has a
``defaults`` block (merged under every project's per-source entries)
and a ``projects`` block with one row per study code.  Any of the
sources ``gexp``, ``atac``, ``roadmap``, ``repliseq`` may be ``null``
for a project, in which case the builder skips that block; ``gtex``
is required.

Replication timing source types:

- ``mat``: a single transposed bins x fractions text table (the
  16-fraction Gaussian-smoothed Repli-seq MAT files from GEO
  GSE137764, e.g. HCT116 for COAD).
- ``fraction_bigwigs``: N >= 2 per-fraction bigWig tracks ordered
  early to late (the UW 6-fraction Repli-seq on ENCODE, e.g. MCF-7
  for BRCA).
- ``wavelet``: a single wavelet-smoothed early/late signal bigWig
  (the Gilbert-lab ENCODE series, e.g. LNCaP, Caki2, A549); yields
  one per-gene column, no MRT or CLR fractions.
"""

import json
import logging
from dataclasses import dataclass, fields
from pathlib import Path

from .covariates_locations import (
    location_covariates_data,
    location_gtex_tcga_mapping,
)

logger = logging.getLogger(__name__)

location_projects_registry = (
    location_covariates_data / "projects.json"
)

_REPLISEQ_TYPES = ("mat", "fraction_bigwigs", "wavelet", "pooled_mrt")
_OPTIONAL_SOURCES = (
    "gexp",
    "atac",
    "roadmap",
    "repliseq",
    "encode_chromatin",
)
_GTEX_REDUCE_METHODS = ("median",)

# Per-gene windows a chromatin track can be summarised over (see
# `covariates_chromatin.gene_windows`), the per-base transforms of a
# bigWig mean, and the peak-call formats read as a track source.
# Defined here, not in `covariates_chromatin`, so the registry never
# imports pyBigWig.
CHROMATIN_WINDOWS = ("body", "promoter", "cds_span", "cds_span2k")
DEFAULT_CHROMATIN_WINDOWS = ("body", "promoter")
CHROMATIN_TRANSFORMS = ("log1p", "log1p_mean")
# Column suffix of each transform (`covariates_chromatin.window_column`):
# the per-base log mean keeps the historical ``_log``; the log of the
# linear mean is ``_logmean``.
TRANSFORM_SUFFIXES = {
    None: "",
    "log1p": "_log",
    "log1p_mean": "_logmean",
}
PEAK_TYPES = ("narrowPeak", "broadPeak")


def chromatin_transforms(transform) -> tuple[str | None, ...]:
    """A chromatin source's ``transform`` field as a tuple.

    A scalar (``None`` for the linear mean, ``"log1p"`` for the mean
    of ``log1p(signal)`` per base, ``"log1p_mean"`` for ``log1p`` of
    the linear mean) is one transform; a list or tuple (e.g. ``[None, "log1p"]``) asks for one
    set of signal columns per transform, in that order.
    """
    if transform is None or isinstance(transform, str):
        return (transform,)
    return tuple(transform)


@dataclass(frozen=True, slots=True)
class GtexSpec:
    """GTEx gene expression source (always required).

    ``reduce`` is for pseudo-projects with no single representative
    tissue (e.g. a pan-tissue ``GENERIC`` covariate pool): when set,
    every column ``mapping_key`` resolves to (via the JSON mapping
    file, same as any other code) is collapsed into one column via
    that reduction instead of being kept as separate per-tissue
    columns. ``None`` (the default) keeps today's one-cohort-one-
    column behavior unchanged.
    """

    mapping_key: str
    representative_column: str
    reduce: str | None = None


@dataclass(frozen=True, slots=True)
class GexpSpec:
    """TCGA gene expression source (GDC files-API query)."""

    tcga_project_id: str
    data_type: str = "Gene Expression Quantification"
    workflow_type: str = "STAR - Counts"
    metrics: tuple[str, ...] | None = None
    tissue_types: tuple[str, ...] = ("Tumor", "Normal")


@dataclass(frozen=True, slots=True)
class AtacSpec:
    """TCGA ATAC-seq source (Corces et al. bigWig tarball on GDC).

    ``windows``, ``transform`` and ``min_completeness`` are as for
    `RoadmapSpec`.
    """

    gdc_uuid: str
    column_prefix: str
    assembly: str = "hg38"
    windows: tuple[str, ...] = DEFAULT_CHROMATIN_WINDOWS
    transform: str | None | tuple[str | None, ...] = None
    min_completeness: float | None = None


@dataclass(frozen=True, slots=True)
class RoadmapSpec:
    """Roadmap Epigenomics chromatin fold-change signal tracks.

    ``windows`` and ``transform`` choose the per-gene summaries of
    each signal track (see `covariates_chromatin.gene_windows` and
    `covariates_chromatin.summarize_bigwig_windows`): one column
    ``<label>_<window>`` per window, with ``_log`` appended under
    ``transform="log1p"`` and ``_logmean`` under ``"log1p_mean"``; a list such as ``[None, "log1p"]`` emits
    both the linear and the log columns (see `chromatin_transforms`). ``peaks`` names peak-call types
    (``"narrowPeak"``, ``"broadPeak"``) to also summarise, as the
    fraction of each window covered by the (eid, mark)'s peaks, in
    columns ``<eid>_<mark>_<peaktype>_<window>``; peak files are
    fetched from ``peaks_url_template``. ``min_completeness`` drops
    any summary column with values for fewer than that fraction of
    the source's genes (a track missing whole chromosomes, or a gene
    set of another assembly). The defaults (body and promoter means,
    no transform, no peaks, every column kept) are the original
    summaries.
    """

    eids: tuple[str, ...]
    marks: tuple[str, ...]
    required_marks: tuple[str, ...] = ()
    assembly: str = "hg19"
    url_template: str = (
        "https://egg2.wustl.edu/roadmap/data/byFileType/signal/"
        "consolidated/macs2signal/foldChange/"
        "{eid}-{mark}.fc.signal.bigwig"
    )
    windows: tuple[str, ...] = DEFAULT_CHROMATIN_WINDOWS
    transform: str | None | tuple[str | None, ...] = None
    peaks: tuple[str, ...] = ()
    peaks_url_template: str = (
        "https://egg2.wustl.edu/roadmap/data/byFileType/peaks/"
        "consolidated/{peak_type}/{eid}-{mark}.{peak_type}.gz"
    )
    min_completeness: float | None = None


@dataclass(frozen=True, slots=True)
class TrackRef:
    """One replication-timing fraction track (ENCODE accession).

    Also reused by `EncodeChromatinSpec` below, where ``label`` holds
    the mark name (e.g. ``"H3K23ac"``, ``"DNase"``) rather than a
    fraction name.
    """

    label: str
    accession: str
    source: str = "encode"
    url: str | None = None


@dataclass(frozen=True, slots=True)
class PeakRef:
    """One ENCODE peak-call file (narrowPeak or broadPeak BED).

    ``label`` holds the mark name (as `TrackRef.label` does for
    `EncodeChromatinSpec`'s signal tracks) and ``accession`` the
    peak file's own accession; ``url`` overrides the portal lookup.
    """

    label: str
    accession: str
    peak_type: str = "narrowPeak"
    url: str | None = None


@dataclass(frozen=True, slots=True)
class EncodeChromatinSpec:
    """ENCODE-native chromatin tracks (histone marks or DNase-seq).

    Structurally identical to `RoadmapSpec` -- one bigWig per
    biosample x mark, averaged over gene body/promoter -- but sourced
    from the ENCODE portal's native-GRCh38 processed tracks instead of
    Roadmap's hg19 fold-change-signal URL template. This is the
    mechanism for: tissues Roadmap's 127-panel never covered (no
    matched Roadmap epigenome exists), additional matched epigenomes
    for a tissue Roadmap does cover, DNase-seq (Roadmap's consolidated
    signal set doesn't include it), and the pooled tracks behind a
    tissue-agnostic ``GENERIC`` covariate matrix.

    ``tracks``' ``TrackRef.label`` holds the mark name (e.g.
    ``"H3K23ac"``, ``"DNase"``); the built matrix has two columns per
    track (body, promoter), same convention as `RoadmapSpec`/
    `AtacSpec`. ``windows`` and ``transform`` change the signal
    summaries as for `RoadmapSpec`; ``peak_tracks`` adds peak
    coverage columns ``<mark>_<accession>_<peaktype>_<window>``, and
    ``min_completeness`` is as for `RoadmapSpec`.
    """

    tracks: tuple[TrackRef, ...]
    assembly: str = "hg38"
    windows: tuple[str, ...] = DEFAULT_CHROMATIN_WINDOWS
    transform: str | None | tuple[str | None, ...] = None
    peak_tracks: tuple[PeakRef, ...] = ()
    min_completeness: float | None = None


@dataclass(frozen=True, slots=True)
class RepliseqSpec:
    """Replication timing source.

    ``pooled_mrt`` pools many biosamples into one column: ``profiles``
    holds one ``mat``/``fraction_bigwigs``/``wavelet`` spec per
    profile, ``cell_line`` naming the biosample (profiles sharing one
    are averaged first). Each profile's per-gene timing is oriented
    larger = later (wavelets are log2 early/late, so they are negated),
    z-scored across genes, averaged within a biosample and then across
    biosamples, giving one vote per biosample. Replication timing is
    largely conserved across cell types, which is what makes a pool a
    reasonable tissue-agnostic covariate.
    """

    type: str
    assembly: str
    cell_line: str
    filename: str | None = None
    url: str | None = None
    tracks: tuple[TrackRef, ...] = ()
    n_fractions: int | None = None
    mrt_fraction_cols: tuple[str, ...] | None = None
    include_clr_fractions: bool | None = None
    bin_size: int = 50_000
    profiles: tuple["RepliseqSpec", ...] = ()


@dataclass(frozen=True, slots=True)
class SimpleMatrixSpec:
    """Recipe for the reduced covariate matrix (cov_matrix_simple)."""

    gtex_column: str
    body_pattern: str = "h3k4me3_fc_signal_body"
    promoter_pattern: str = "h3k9me3_fc_signal_promoter"
    include_mrt: bool = True


@dataclass(frozen=True, slots=True)
class ProjectSpec:
    """All covariate sources for one TCGA study code.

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
    """

    code: str
    description: str
    gtex: GtexSpec
    simple_matrix: SimpleMatrixSpec
    gexp: GexpSpec | None = None
    atac: AtacSpec | None = None
    roadmap: RoadmapSpec | None = None
    repliseq: RepliseqSpec | None = None
    encode_chromatin: EncodeChromatinSpec | None = None
    average_by_assay: bool = False


def _tupled(value):
    """Convert lists (from JSON) to tuples for the frozen dataclasses."""
    if isinstance(value, list):
        return tuple(_tupled(v) for v in value)
    return value


def _build_spec(cls, raw: dict):
    """Instantiate a spec dataclass from a raw dict, tupling lists."""
    known = {f.name for f in fields(cls)}
    unknown = set(raw) - known
    if unknown:
        raise ValueError(
            f"Unknown keys for {cls.__name__}: {sorted(unknown)}"
        )
    kwargs = {k: _tupled(v) for k, v in raw.items()}
    if cls is RepliseqSpec and raw.get("profiles"):
        kwargs["profiles"] = tuple(
            _build_spec(RepliseqSpec, dict(p))
            for p in raw["profiles"]
        )
    if cls in (RepliseqSpec, EncodeChromatinSpec) and kwargs.get(
        "tracks"
    ):
        kwargs["tracks"] = tuple(
            TrackRef(**dict(t)) if isinstance(t, dict) else t
            for t in raw["tracks"]
        )
    if cls is EncodeChromatinSpec and kwargs.get("peak_tracks"):
        kwargs["peak_tracks"] = tuple(
            PeakRef(**dict(t)) if isinstance(t, dict) else t
            for t in raw["peak_tracks"]
        )
    return cls(**kwargs)


def _merge_defaults(
    entry: dict | None, defaults: dict | None
) -> dict | None:
    """Merge a project's per-source entry over the defaults block.

    ``entry`` is None when the project explicitly disables the source
    (JSON null); an absent source key in the project row also yields
    None.  Defaults only apply when the project provides an entry.
    """
    if entry is None:
        return None
    merged = dict(defaults or {})
    merged.update(entry)
    return merged


def validate_registry(raw: dict) -> None:
    """Validate the raw registry dict; raise ValueError on problems."""
    if raw.get("schema_version") != 1:
        raise ValueError(
            "Unsupported registry schema_version: "
            f"{raw.get('schema_version')!r} (expected 1)"
        )
    projects = raw.get("projects")
    if not projects:
        raise ValueError("Registry has no projects")

    with open(location_gtex_tcga_mapping) as fh:
        gtex_mapping = {str(k).upper() for k in json.load(fh)}
    defaults = raw.get("defaults") or {}

    for code, row in projects.items():
        if row.get("gtex") is None:
            raise ValueError(f"{code}: gtex source is required")
        mapping_key = row["gtex"].get("mapping_key", "").upper()
        if mapping_key not in gtex_mapping:
            raise ValueError(
                f"{code}: gtex.mapping_key {mapping_key!r} not in "
                f"{location_gtex_tcga_mapping.name}"
            )
        gtex_reduce = row["gtex"].get("reduce")
        if (
            gtex_reduce is not None
            and gtex_reduce not in _GTEX_REDUCE_METHODS
        ):
            raise ValueError(
                f"{code}: gtex.reduce {gtex_reduce!r} not one of "
                f"{_GTEX_REDUCE_METHODS}"
            )
        encode_chromatin = row.get("encode_chromatin")
        if encode_chromatin is not None and not encode_chromatin.get(
            "tracks"
        ):
            raise ValueError(
                f"{code}: encode_chromatin needs at least one track"
            )
        for key in ("roadmap", "encode_chromatin", "atac"):
            merged = _merge_defaults(row.get(key), defaults.get(key))
            if merged is not None:
                _validate_chromatin_options(code, key, merged)
        if row.get("average_by_assay") and not any(
            row.get(k) is not None
            for k in ("roadmap", "atac", "encode_chromatin")
        ):
            raise ValueError(
                f"{code}: average_by_assay needs at least one of "
                "roadmap/atac/encode_chromatin"
            )
        repliseq = row.get("repliseq")
        if repliseq is not None:
            _validate_repliseq(code, repliseq)


def _validate_names(
    code: str, field: str, value, allowed: tuple[str, ...], empty_ok
) -> None:
    """A JSON list of distinct names, each one of ``allowed``."""
    if not isinstance(value, list):
        # every registry problem is a ValueError, see validate_registry
        raise ValueError(  # noqa: TRY004
            f"{code}: {field} must be a list, not {value!r}"
        )
    if not value and not empty_ok:
        raise ValueError(f"{code}: {field} must not be empty")
    unknown = [v for v in value if v not in allowed]
    if unknown:
        raise ValueError(
            f"{code}: {field} has unknown names {unknown}; valid: "
            f"{allowed}"
        )
    if len(set(value)) != len(value):
        raise ValueError(f"{code}: {field} repeats a name: {value}")


def _validate_chromatin_options(code: str, key: str, entry: dict):
    """Check a chromatin source's windows, transform and peaks."""
    if "windows" in entry:
        _validate_names(
            code,
            f"{key}.windows",
            entry["windows"],
            CHROMATIN_WINDOWS,
            empty_ok=False,
        )
    transform = entry.get("transform")
    transforms = (
        [transform] if not isinstance(transform, list) else transform
    )
    if not transforms:
        raise ValueError(f"{code}: {key}.transform must not be empty")
    for t in transforms:
        if t is not None and t not in CHROMATIN_TRANSFORMS:
            raise ValueError(
                f"{code}: {key}.transform {t!r} not one of "
                f"{CHROMATIN_TRANSFORMS} (or null)"
            )
    if len(set(transforms)) != len(transforms):
        raise ValueError(
            f"{code}: {key}.transform repeats a transform: "
            f"{transforms}"
        )
    if "peaks" in entry:
        _validate_names(
            code, f"{key}.peaks", entry["peaks"], PEAK_TYPES, True
        )
    completeness = entry.get("min_completeness")
    if completeness is not None and not (
        isinstance(completeness, (int, float))
        and not isinstance(completeness, bool)
        and 0 < completeness <= 1
    ):
        raise ValueError(
            f"{code}: {key}.min_completeness must be a fraction in "
            f"(0, 1], not {completeness!r}"
        )
    for ref in entry.get("peak_tracks") or []:
        if not isinstance(ref, dict) or not {
            "label",
            "accession",
        } <= set(ref):
            raise ValueError(
                f"{code}: {key}.peak_tracks entries need a label and "
                f"an accession, got {ref!r}"
            )
        peak_type = ref.get("peak_type", "narrowPeak")
        if peak_type not in PEAK_TYPES:
            raise ValueError(
                f"{code}: {key}.peak_tracks {ref['accession']} "
                f"peak_type {peak_type!r} not one of {PEAK_TYPES}"
            )


def _validate_repliseq(code: str, repliseq: dict, nested=False):
    """Check one repliseq block, recursing into a pool's profiles."""
    rtype = repliseq.get("type")
    allowed = _REPLISEQ_TYPES[:-1] if nested else _REPLISEQ_TYPES
    if rtype not in allowed:
        raise ValueError(
            f"{code}: repliseq.type {rtype!r} not one of {allowed}"
        )
    if rtype == "mat" and not repliseq.get("filename"):
        raise ValueError(
            f"{code}: repliseq type 'mat' needs a filename"
        )
    if rtype == "fraction_bigwigs" and not repliseq.get("tracks"):
        raise ValueError(
            f"{code}: repliseq type 'fraction_bigwigs' needs tracks"
        )
    if rtype == "wavelet" and not repliseq.get("tracks"):
        raise ValueError(
            f"{code}: repliseq type 'wavelet' needs one track"
        )
    if rtype == "pooled_mrt":
        profiles = repliseq.get("profiles") or []
        if not profiles:
            raise ValueError(
                f"{code}: repliseq type 'pooled_mrt' needs profiles"
            )
        for profile in profiles:
            _validate_repliseq(code, profile, nested=True)


def load_registry(
    path: str | Path | None = None,
) -> dict[str, ProjectSpec]:
    """Load and validate the project registry.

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
    """
    path = (
        Path(path) if path is not None else location_projects_registry
    )
    with open(path) as fh:
        raw = json.load(fh)
    validate_registry(raw)

    defaults = raw.get("defaults", {})
    registry = {}
    for code, row in raw["projects"].items():
        code = code.upper()

        def source(key, cls, *, row=row):
            merged = _merge_defaults(row.get(key), defaults.get(key))
            return (
                None if merged is None else _build_spec(cls, merged)
            )

        gtex = _build_spec(GtexSpec, row["gtex"])
        simple_raw = _merge_defaults(
            row.get("simple_matrix", {}),
            defaults.get("simple_matrix"),
        )
        simple_raw.setdefault(
            "gtex_column", gtex.representative_column
        )
        registry[code] = ProjectSpec(
            code=code,
            description=row.get("description", code),
            gtex=gtex,
            simple_matrix=_build_spec(SimpleMatrixSpec, simple_raw),
            gexp=source("gexp", GexpSpec),
            atac=source("atac", AtacSpec),
            roadmap=source("roadmap", RoadmapSpec),
            repliseq=source("repliseq", RepliseqSpec),
            encode_chromatin=source(
                "encode_chromatin", EncodeChromatinSpec
            ),
            average_by_assay=bool(row.get("average_by_assay", False)),
        )
    return registry


def available_projects(path: str | Path | None = None) -> list[str]:
    """Return the study codes available in the registry, sorted.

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
    """
    return sorted(load_registry(path))


def get_project(
    code: str, path: str | Path | None = None
) -> ProjectSpec:
    """Return the spec for one study code.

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
    """
    registry = load_registry(path)
    code_up = code.upper()
    if code_up not in registry:
        raise ValueError(
            f"Unknown project {code!r}; available: "
            f"{', '.join(sorted(registry))}"
        )
    return registry[code_up]
