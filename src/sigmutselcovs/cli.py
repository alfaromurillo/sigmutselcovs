"""Console entry point: the ``sigmutselcovs`` command.

Subcommands:

- ``projects`` — list registered cancer types
- ``download <PROJECT> --data-dir DIR [--which ...]`` — fetch source
  data
- ``build <PROJECT> --data-dir DIR [--chromatin-windows ...]`` —
  build and cache the matrices
- ``stream-chromatin <PROJECT> --data-dir DIR --source roadmap`` —
  build a chromatin source's cache by streaming its tracks
- ``validate <PROJECT> --data-dir DIR`` — run the sanity and
  plausibility checks
- ``fetch <PROJECT> [--which pca] [--columns ...] [--blocks ...]
  [--out FILE]`` — download pre-built matrices from Zenodo, or only
  some columns of the full one
- ``pca-basis <PROJECT> --data-dir DIR --generic-dir DIR [--genes
  FILE] [--min-components N] [--out DIR]`` — build the published
  decomposition with its basis (releases of 2026-11-19 on)
- ``pca-artifact <PROJECT> --data-dir DIR --generic-dir DIR`` — build
  the previous kind (complete genes, scores only; 2026-10-26)
- ``check-updates`` — compare covariate sources to their recorded
  state
- ``download-gtex`` — fetch the GTEx GCT into the user cache
"""

import argparse
import logging
import sys
from pathlib import Path


def _add_project_arg(parser):
    parser.add_argument(
        "project", help="TCGA study code (e.g. COAD, BRCA)"
    )


def _add_data_dir_arg(parser):
    parser.add_argument(
        "--data-dir", required=True, help="project data directory"
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="sigmutselcovs",
        description="Tissue-specific covariate matrices for "
        "sigmutsel",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="debug logging"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("projects", help="list registered cancer types")

    p = sub.add_parser("download", help="download source data")
    _add_project_arg(p)
    _add_data_dir_arg(p)
    p.add_argument(
        "--which",
        nargs="+",
        choices=[
            "gexp",
            "repliseq",
            "roadmap",
            "atac",
            "encode_chromatin",
        ],
        default=[
            "gexp",
            "repliseq",
            "roadmap",
            "atac",
            "encode_chromatin",
        ],
    )
    p.add_argument("--force", action="store_true")
    p.add_argument("--dry-run", action="store_true")

    p = sub.add_parser("build", help="build the covariate matrices")
    _add_project_arg(p)
    _add_data_dir_arg(p)
    p.add_argument(
        "--force-generation",
        action="store_true",
        help="recompute the per-gene caches",
    )
    p.add_argument(
        "--include",
        nargs="+",
        default=None,
        choices=[
            "gtex",
            "gexp",
            "repliseq",
            "roadmap",
            "atac",
            "encode_chromatin",
        ],
    )
    p.add_argument(
        "--exclude",
        nargs="+",
        default=(),
        choices=[
            "gtex",
            "gexp",
            "repliseq",
            "roadmap",
            "atac",
            "encode_chromatin",
        ],
    )
    p.add_argument(
        "--no-cache",
        action="store_true",
        help="do not write covariate_matrices/",
    )
    p.add_argument(
        "--strict",
        action="store_true",
        help="fail on validation errors",
    )
    p.add_argument(
        "--chromatin-windows",
        nargs="+",
        default=None,
        help="windows for every chromatin source, replacing the "
        "registry's (e.g. cds_span promoter)",
    )

    p = sub.add_parser(
        "stream-chromatin",
        help="build a chromatin source's cache by streaming its "
        "tracks (no bigWig kept)",
    )
    _add_project_arg(p)
    _add_data_dir_arg(p)
    p.add_argument(
        "--source",
        required=True,
        choices=["roadmap", "encode_chromatin"],
    )
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--chromatin-windows", nargs="+", default=None)

    p = sub.add_parser("validate", help="run covariate checks")
    _add_project_arg(p)
    _add_data_dir_arg(p)
    p.add_argument("--strict", action="store_true")

    p = sub.add_parser(
        "fetch", help="download pre-built matrices from Zenodo"
    )
    _add_project_arg(p)
    p.add_argument(
        "--which",
        default="pca",
        choices=["pca", "full", "simple", "tcga"],
    )
    p.add_argument("--dest", default=None)
    p.add_argument("--force", action="store_true")
    p.add_argument(
        "--columns",
        nargs="+",
        default=None,
        help="read only these columns of the full matrix "
        "(implies --which full)",
    )
    p.add_argument(
        "--blocks",
        nargs="+",
        default=None,
        help="read only these blocks of the full matrix: gtex, "
        "expression, replication_timing, atac, chromatin "
        "(implies --which full)",
    )
    p.add_argument(
        "--out",
        default=None,
        help="also write the matrix to this file (.parquet or .csv); "
        "needed to keep a --columns/--blocks read, which is not "
        "cached",
    )

    p = sub.add_parser(
        "pca-artifact",
        help="build the published PCA artifact (own + GENERIC)",
    )
    _add_project_arg(p)
    _add_data_dir_arg(p)
    p.add_argument(
        "--generic-dir",
        default=None,
        help="GENERIC's project data directory (required unless "
        "--own-only)",
    )
    p.add_argument(
        "--own-only",
        action="store_true",
        help="reduce the cohort's own matrix alone, as artifacts "
        "published before 2026-10-26 did",
    )
    p.add_argument(
        "--variance-threshold",
        type=float,
        default=None,
        help="cumulative explained variance to reach (default 0.99)",
    )

    p = sub.add_parser(
        "pca-basis",
        help="build the published decomposition over every gene, "
        "with its basis (releases of 2026-11-19 on)",
    )
    _add_project_arg(p)
    _add_data_dir_arg(p)
    p.add_argument(
        "--generic-dir",
        required=True,
        help="GENERIC's project data directory",
    )
    p.add_argument(
        "--genes",
        default=None,
        help="the gene set: a parquet whose index is the genes (a "
        "record's pca_genes.parquet reproduces its gene set) or a text "
        "file with one identifier per line; default the matrix's genes",
    )
    p.add_argument(
        "--min-components",
        type=int,
        default=None,
        help="never keep fewer components (a record's "
        "fitted_n_components)",
    )
    p.add_argument(
        "--variance-threshold",
        type=float,
        default=None,
        help="cumulative explained variance to reach (default 0.99)",
    )
    p.add_argument(
        "--out",
        default=None,
        help="output directory (default "
        "<data-dir>/covariate_matrices/pca_basis)",
    )

    p = sub.add_parser(
        "check-updates", help="compare sources to recorded state"
    )
    p.add_argument(
        "--update-file",
        action="store_true",
        help="rewrite known states in sources.json",
    )
    p.add_argument("--sources", nargs="+", default=None)

    p = sub.add_parser(
        "download-gtex", help="fetch the GTEx GCT into the user cache"
    )
    p.add_argument("--force", action="store_true")

    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s %(name)s: %(message)s",
    )

    if args.command == "projects":
        from .registry import load_registry

        for code, spec in sorted(load_registry().items()):
            sources = [
                s
                for s in (
                    "gtex",
                    "gexp",
                    "repliseq",
                    "roadmap",
                    "atac",
                )
                if getattr(spec, s) is not None
            ]
            print(
                f"{code}: {spec.description} "
                f"[{', '.join(sources)}]"
            )
        return 0

    if args.command == "download":
        from .download import download_covariates

        report = download_covariates(
            args.project,
            args.data_dir,
            which=tuple(args.which),
            force=args.force,
            dry_run=args.dry_run,
        )
        print(report.summary())
        failed = any(
            info["status"] == "failed"
            for info in report.sources.values()
        )
        return 1 if failed else 0

    if args.command == "build":
        from .builder import build_covariate_matrix

        matrices = build_covariate_matrix(
            args.project,
            args.data_dir,
            force_generation=args.force_generation,
            include=args.include,
            exclude=tuple(args.exclude),
            cache_matrices=not args.no_cache,
            strict_validation=args.strict,
            chromatin_windows=args.chromatin_windows,
        )
        for name in ("full", "simple", "tcga"):
            shape = getattr(matrices, name).shape
            print(
                f"cov_matrix_{name}: {shape[0]} genes x "
                f"{shape[1]} columns"
            )
        return 0

    if args.command == "pca-basis":
        from .paths import project_paths
        from .pca_artifact import DEFAULT_VARIANCE_THRESHOLD
        from .pca_basis import (
            build_combined_component_basis,
            save_component_basis,
        )

        basis = build_combined_component_basis(
            args.project,
            args.data_dir,
            args.generic_dir,
            genes=args.genes,
            variance_threshold=(
                args.variance_threshold or DEFAULT_VARIANCE_THRESHOLD
            ),
            min_components=args.min_components,
        )
        out = (
            Path(args.out)
            if args.out is not None
            else project_paths(args.data_dir).matrices_dir
            / "pca_basis"
        )
        save_component_basis(basis, out, project=args.project)
        m = basis["manifest"]
        print(
            f"{args.project}: {m['n_components_selected']} components "
            f"of {m['columns_in_pca']} columns over {m['n_genes']} genes "
            f"({m['n_genes_incomplete']} incomplete) at "
            f"{m['cumulative_variance_at_selection']:.2%} variance; "
            f"written to {out}"
        )
        return 0

    if args.command == "pca-artifact":
        from .builder import build_covariate_matrix
        from .paths import project_paths
        from .pca_artifact import (
            DEFAULT_VARIANCE_THRESHOLD,
            build_combined_pca_artifact,
            build_pca_artifact,
            save_pca_artifact,
        )

        threshold = (
            args.variance_threshold or DEFAULT_VARIANCE_THRESHOLD
        )
        if args.own_only:
            full = build_covariate_matrix(
                args.project, args.data_dir, cache_matrices=True
            ).full
            scores = build_pca_artifact(
                full, variance_threshold=threshold
            )
        else:
            if args.generic_dir is None:
                raise SystemExit(
                    "--generic-dir is required (or --own-only)"
                )
            # The cohort's own full matrix is published beside the
            # artifact, so write it from this same build.
            build_covariate_matrix(
                args.project, args.data_dir, cache_matrices=True
            )
            scores = build_combined_pca_artifact(
                args.project,
                args.data_dir,
                args.generic_dir,
                variance_threshold=threshold,
            )
        save_pca_artifact(
            scores, project_paths(args.data_dir), project=args.project
        )
        print(
            f"{args.project}: {scores.attrs['n_components_selected']} "
            f"components ({scores.attrs.get('matrix', 'own')} matrix, "
            f"{scores.attrs['raw_columns']} columns) at "
            f"{scores.attrs['cumulative_variance_at_selection']:.2%} "
            "variance"
        )
        return 0

    if args.command == "stream-chromatin":
        from .chromatin_stream import stream_chromatin_cache

        cache = stream_chromatin_cache(
            args.project,
            args.data_dir,
            args.source,
            workers=args.workers,
            chromatin_windows=args.chromatin_windows,
        )
        print(cache)
        return 0

    if args.command == "validate":
        from .validate import (
            print_validation_report,
            validate_covariates,
        )

        frame = validate_covariates(
            args.project, args.data_dir, strict=False
        )
        print_validation_report(frame)
        failed = (frame["status"] == "fail").any()
        if args.strict and failed:
            return 1
        return 0

    if args.command == "fetch":
        from .fetch import fetch_covariate_matrix

        which = args.which
        if args.columns or args.blocks:
            which = "full"
        frame = fetch_covariate_matrix(
            args.project,
            which,
            columns=args.columns,
            blocks=args.blocks,
            dest=args.dest,
            force=args.force,
        )
        print(
            f"cov_matrix_{which}: {frame.shape[0]} genes x "
            f"{frame.shape[1]} columns"
        )
        if args.out:
            out = Path(args.out)
            if out.suffix == ".parquet":
                frame.to_parquet(out)
            else:
                frame.to_csv(out)
            print(f"written to {out}")
        return 0

    if args.command == "check-updates":
        from .updates import check_updates, print_update_report

        frame = check_updates(
            sources=args.sources, update_file=args.update_file
        )
        print_update_report(frame)
        return 1 if (frame["status"] == "changed").any() else 0

    if args.command == "download-gtex":
        from .download import ensure_gtex_gct

        path = ensure_gtex_gct(force=args.force)
        print(path)
        return 0

    raise AssertionError(f"unhandled command {args.command}")


if __name__ == "__main__":
    sys.exit(main())
