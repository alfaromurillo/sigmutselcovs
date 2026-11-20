"""Placing genes in a published record's components (sigmutselcovs.basis)."""

import hashlib
import io
import json

import numpy as np
import pandas as pd
import pytest

from sigmutselcovs.basis import (
    fetch_component_basis,
    project_genes,
    project_onto_components,
)
from sigmutselcovs.fetch import fetch_covariate_artifacts


def _raw(seed=0, n=80):
    rng = np.random.default_rng(seed)
    latent = rng.normal(size=(n, 3))
    x = latent @ rng.normal(size=(3, 6)) + 0.2 * rng.normal(
        size=(n, 6)
    )
    df = pd.DataFrame(
        x,
        index=[f"ENSG{i:011d}" for i in range(n)],
        columns=[
            "gtex_a",
            "mrt",
            "atac_a",
            "h3k4me3",
            "h3k27ac",
            "tpm",
        ],
    )
    df.iloc[3, 3] = np.nan  # misses part of chromatin
    df.iloc[5, 2] = np.nan  # misses atac
    df.iloc[7, [3, 4]] = np.nan  # misses all of chromatin
    return df


BLOCKS = {
    "gtex_a": "gtex",
    "mrt": "replication_timing",
    "atac_a": "atac",
    "h3k4me3": "chromatin",
    "h3k27ac": "chromatin",
    "tpm": "expression",
}


def _basis(raw, k=4, dtype=np.float32):
    """The published files of ``raw``'s decomposition, as a release
    writes them: missing values mean-filled, standardized, exact SVD.
    """
    from sigmutsel.utils import run_pca_on_covariates

    pcs = run_pca_on_covariates(
        raw, n_components=k, dropna="none", svd_solver="full"
    )
    a = pcs.attrs
    loadings = pd.DataFrame(
        np.asarray(a["components"]).astype(dtype),
        index=pcs.columns,
        columns=a["input_columns"],
    )
    columns = pd.DataFrame(
        {
            "center": a["center"],
            "scale": a["scale"],
            "pca_mean": np.asarray(a["pca_mean"]),
        }
    )
    return pcs, loadings, columns


def test_projection_reproduces_the_published_scores():
    raw = _raw()
    pcs, loadings, columns = _basis(raw, dtype=np.float64)
    got = project_onto_components(raw, loadings, columns)
    np.testing.assert_allclose(
        got.to_numpy(), pcs.to_numpy(), atol=1e-10
    )
    # Published loadings are float32: agreement to that precision.
    _, loadings32, _ = _basis(raw)
    got32 = project_onto_components(raw, loadings32, columns)
    np.testing.assert_allclose(
        got32.to_numpy(), pcs.to_numpy(), atol=1e-4
    )


def test_a_new_gene_with_missing_columns_projects_from_what_it_has():
    raw = _raw()
    _, loadings, columns = _basis(raw, dtype=np.float64)
    new = pd.DataFrame(
        {"gtex_a": [1.0], "mrt": [0.5]}, index=["ENSGNEW"]
    )
    got = project_onto_components(new, loadings, columns)
    z = np.zeros(len(columns))
    for j, c in enumerate(loadings.columns):
        if c in new:
            z[j] = (
                new[c].iloc[0] - columns.loc[c, "center"]
            ) / columns.loc[c, "scale"]
    z -= columns["pca_mean"].to_numpy()
    np.testing.assert_allclose(
        got.iloc[0].to_numpy(), z @ loadings.to_numpy().T
    )


def test_indicators_follow_the_blocks():
    raw = _raw()
    _, loadings, columns = _basis(raw)
    got = project_onto_components(
        raw,
        loadings,
        columns,
        column_blocks=BLOCKS,
        indicator_columns=("miss_chromatin", "miss_atac"),
    )
    assert list(got.columns[-2:]) == ["miss_chromatin", "miss_atac"]
    flagged = got.index[got.miss_chromatin == 1].tolist()
    assert flagged == [raw.index[3], raw.index[7]]
    assert got.index[got.miss_atac == 1].tolist() == [raw.index[5]]
    # A column the rows lack is missing for every gene.
    partial = project_onto_components(
        raw.drop(columns=["atac_a"]),
        loadings,
        columns,
        column_blocks=BLOCKS,
        indicator_columns=("miss_atac",),
    )
    assert (partial.miss_atac == 1).all()


def test_basis_files_that_do_not_belong_together_raise():
    raw = _raw()
    _, loadings, columns = _basis(raw)
    with pytest.raises(ValueError, match="do not belong together"):
        project_onto_components(
            raw, loadings, columns.drop(index="mrt")
        )


def test_project_genes_keeps_the_first_components():
    raw = _raw()
    pcs, loadings, columns = _basis(raw, dtype=np.float64)
    basis = {
        "loadings": loadings,
        "columns": columns,
        "manifest": {"indicator_columns": ["miss_chromatin"]},
        "column_blocks": pd.Series(BLOCKS),
    }
    got = project_genes("COAD", raw, n_components=2, basis=basis)
    assert list(got.columns) == ["PC1", "PC2", "miss_chromatin"]
    np.testing.assert_allclose(
        got[["PC1", "PC2"]], pcs[["PC1", "PC2"]], atol=1e-10
    )


# --- fetching a record's basis (no network) ---


class _Response:
    def __init__(self, payload=None, content=b""):
        self._payload = payload
        self.content = content
        self.status_code = 200

    def raise_for_status(self):
        pass

    def json(self):
        return self._payload

    def iter_content(self, chunk_size):
        yield self.content

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


class _Session:
    def __init__(self, records, files):
        self.records, self.files = records, files

    def get(self, url, stream=False, headers=None, timeout=None):
        for rid, record in self.records.items():
            if url.endswith(f"/{rid}"):
                return _Response(payload=record)
        return _Response(content=self.files[url])


def _parquet(df):
    buf = io.BytesIO()
    df.to_parquet(buf)
    return buf.getvalue()


def _record(rid, files):
    return {
        "id": rid,
        "files": [
            {
                "key": key,
                "size": len(blob),
                "checksum": "md5:" + hashlib.md5(blob).hexdigest(),
                "links": {"self": f"http://zenodo/{rid}/{key}"},
            }
            for key, blob in files.items()
        ],
    }


def _published(raw):
    _, loadings, columns = _basis(raw)
    own = pd.DataFrame(
        {
            "column": ["gtex_a", "mrt", "atac_a", "tpm"],
            "source": ["gtex", "mrt", "atac", "gexp_per_sample"],
        }
    )
    pool = pd.DataFrame(
        {
            "column": ["h3k4me3", "h3k27ac"],
            "source": ["roadmap", "roadmap"],
        }
    )
    coad = {
        "pca_loadings.parquet": _parquet(loadings),
        "pca_columns.parquet": _parquet(columns),
        "pca_genes.parquet": _parquet(
            pd.DataFrame({"complete": raw.notna().all(axis=1)})
        ),
        "pca_indicators.parquet": _parquet(
            pd.DataFrame({"miss_chromatin": [0.0]}, index=["ENSG1"])
        ),
        "pca_manifest.json": json.dumps(
            {"indicator_columns": ["miss_chromatin", "miss_atac"]}
        ).encode(),
        "cov_matrix_columns.csv": own.to_csv(index=False).encode(),
    }
    generic = {
        "cov_matrix_columns.csv": pool.to_csv(index=False).encode()
    }
    records = {111: _record(111, coad), 222: _record(222, generic)}
    files = {
        f"http://zenodo/{rid}/{f['key']}": blob
        for rid, src in ((111, coad), (222, generic))
        for f in records[rid]["files"]
        for key, blob in src.items()
        if key == f["key"]
    }
    config = {
        "api_url": "http://zenodo/api/records",
        "records": {"COAD": 111, "GENERIC": 222},
        "layout_version": "v1",
    }
    return _Session(records, files), config, loadings, columns


def test_fetch_artifacts_knows_the_basis_files(tmp_path):
    raw = _raw()
    session, config, _, _ = _published(raw)
    got = fetch_covariate_artifacts(
        "COAD",
        artifacts=(
            "pca_loadings",
            "pca_columns",
            "pca_genes",
            "pca_indicators",
            "pca_manifest",
        ),
        dest=tmp_path,
        config=config,
        session=session,
    )
    assert sorted(p.name for p in got.values()) == [
        "pca_columns.parquet",
        "pca_genes.parquet",
        "pca_indicators.parquet",
        "pca_loadings.parquet",
        "pca_manifest.json",
    ]


def test_fetch_component_basis_and_project(tmp_path):
    raw = _raw()
    session, config, loadings, _ = _published(raw)
    basis = fetch_component_basis(
        "coad", dest=tmp_path, config=config, session=session
    )
    pd.testing.assert_frame_equal(basis["loadings"], loadings)
    # Blocks from both dictionaries: own and the GENERIC pool's.
    assert basis["column_blocks"].to_dict() == {
        "gtex_a": "gtex",
        "mrt": "replication_timing",
        "atac_a": "atac",
        "tpm": "expression",
        "h3k4me3": "chromatin",
        "h3k27ac": "chromatin",
    }
    got = project_genes("COAD", raw, basis=basis)
    assert list(got.columns[-2:]) == ["miss_chromatin", "miss_atac"]
    assert got.miss_chromatin.sum() == 2 and got.miss_atac.sum() == 1
