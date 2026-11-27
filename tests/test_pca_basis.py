"""The published decomposition over every gene (sigmutselcovs.pca_basis)."""

import json
import types

import numpy as np
import pandas as pd
import pytest

from sigmutselcovs.basis import project_genes, project_onto_components
from sigmutselcovs.pca_basis import (
    BASIS_FILES,
    build_component_basis,
    load_component_basis,
    save_component_basis,
)

pytest.importorskip("sigmutsel")

BLOCKS = {
    "gtex_a": "gtex",
    "mrt": "replication_timing",
    "atac_a": "atac",
    "h3k4me3": "chromatin",
    "h3k27ac": "chromatin",
    "tpm": "expression",
    "rt_pool": "replication_timing",
}


def _matrix(seed=0, n=120):
    """Correlated covariates with missing values in three blocks;
    replication timing is never missing."""
    rng = np.random.default_rng(seed)
    latent = rng.normal(size=(n, 3))
    x = latent @ rng.normal(size=(3, 7)) + 0.3 * rng.normal(
        size=(n, 7)
    )
    df = pd.DataFrame(
        x,
        index=[f"ENSG{i:011d}" for i in range(n)],
        columns=list(BLOCKS),
    )
    df.iloc[3, 3] = np.nan  # part of chromatin
    df.iloc[7, [3, 4]] = np.nan  # all of chromatin
    df.iloc[[5, 9], 2] = np.nan  # atac
    df.iloc[11, 5] = np.nan  # expression, on its own
    df.iloc[[5, 9], 0] = np.nan  # gtex, on atac's genes
    return df


def test_scores_are_the_exact_mean_imputed_decomposition():
    from sigmutsel.utils import run_pca_on_covariates

    m = _matrix()
    basis = build_component_basis(m, column_blocks=BLOCKS)
    ref = run_pca_on_covariates(
        m, n_components=None, dropna="none", svd_solver="full"
    )
    k = basis["manifest"]["n_components_selected"]
    np.testing.assert_allclose(
        basis["scores"].to_numpy(), ref.iloc[:, :k].to_numpy()
    )
    assert basis["loadings"].dtypes.eq(np.float32).all()
    np.testing.assert_allclose(
        basis["loadings"].to_numpy(),
        ref.attrs["components"][:k],
        rtol=1e-6,
        atol=1e-7,
    )
    cols = basis["columns"]
    np.testing.assert_allclose(cols["center"], m.mean())
    assert np.abs(cols["pca_mean"]).max() < 1e-12
    assert list(cols["block"]) == [BLOCKS[c] for c in m.columns]
    assert basis["manifest"]["svd_solver"] == "full"


def test_indicators_by_block_deduplicated_and_complete_flag():
    m = _matrix()
    basis = build_component_basis(m, column_blocks=BLOCKS)
    ind = basis["indicators"]
    # gtex is missing on exactly atac's genes: one indicator for both;
    # replication timing is never missing: none.
    assert list(ind.columns) == [
        "miss_atac",
        "miss_chromatin",
        "miss_expression",
    ]
    assert basis["manifest"]["indicator_columns"] == list(ind.columns)
    genes = m.index
    assert ind.loc[genes[3], "miss_chromatin"] == 1.0
    assert ind.loc[genes[7], "miss_chromatin"] == 1.0
    assert ind.loc[genes[5], "miss_atac"] == 1.0
    assert ind.loc[genes[11]].tolist() == [0.0, 0.0, 1.0]
    incomplete = set(genes[[3, 5, 7, 9, 11]])
    flags = basis["genes"]["complete"]
    assert set(flags.index[~flags]) == incomplete
    assert basis["manifest"]["n_genes_incomplete"] == 5


def test_gene_set_reindexes_and_absent_genes_miss_everything():
    m = _matrix()
    extra = "ENSG99999999999"
    genes = [*m.index[::-1], extra]
    basis = build_component_basis(
        m, genes=genes, column_blocks=BLOCKS
    )
    assert list(basis["scores"].index) == genes
    assert basis["indicators"].loc[extra].eq(1.0).all()
    assert not basis["genes"].loc[extra, "complete"]
    # Every value missing is every value at its mean: the origin.
    assert np.abs(basis["scores"].loc[extra]).max() < 1e-10


def test_gene_set_read_from_parquet_or_text(tmp_path):
    m = _matrix()
    genes = list(m.index[:60])
    pd.DataFrame({"complete": True}, index=genes).to_parquet(
        tmp_path / "pca_genes.parquet"
    )
    (tmp_path / "genes.txt").write_text("\n".join(genes) + "\n")
    a = build_component_basis(
        m, genes=tmp_path / "pca_genes.parquet", column_blocks=BLOCKS
    )
    b = build_component_basis(
        m, genes=str(tmp_path / "genes.txt"), column_blocks=BLOCKS
    )
    assert list(a["scores"].index) == genes
    pd.testing.assert_frame_equal(a["scores"], b["scores"])


def test_unusable_columns_left_out_of_the_analysis():
    m = _matrix()
    m["constant"] = 1.0
    m["empty"] = np.nan
    m["label"] = "x"
    basis = build_component_basis(
        m,
        column_blocks={**BLOCKS, "constant": "gtex", "empty": "gtex"},
    )
    assert list(basis["loadings"].columns) == list(BLOCKS)
    assert basis["manifest"]["raw_columns"] == m.shape[1]
    assert basis["manifest"]["columns_in_pca"] == len(BLOCKS)


def test_component_count_threshold_and_minimum():
    m = _matrix()
    basis = build_component_basis(
        m, column_blocks=BLOCKS, variance_threshold=0.5
    )
    ratio = np.cumsum(basis["manifest"]["explained_variance_ratio"])
    k = basis["manifest"]["n_components_selected"]
    assert ratio[-1] >= 0.5 and (k == 1 or ratio[-2] < 0.5)
    more = build_component_basis(
        m,
        column_blocks=BLOCKS,
        variance_threshold=0.5,
        min_components=5,
    )
    assert more["manifest"]["n_components_selected"] == 5
    capped = build_component_basis(
        m, column_blocks=BLOCKS, min_components=50
    )
    assert capped["manifest"]["n_components_selected"] == len(BLOCKS)
    with pytest.raises(ValueError, match="variance_threshold"):
        build_component_basis(m, variance_threshold=1.0)


def test_blocks_default_to_recorded_sources_else_one_block():
    m = _matrix()
    sources = {
        "gtex_a": "gtex",
        "mrt": "mrt",
        "atac_a": "atac",
        "h3k4me3": "roadmap",
        "h3k27ac": "roadmap",
        "tpm": "gexp_mean",
        "rt_pool": "rt_pool",
    }
    recorded = m.copy()
    recorded.attrs["column_sources"] = sources
    a = build_component_basis(recorded)
    b = build_component_basis(m, column_blocks=BLOCKS)
    assert a["manifest"]["indicator_columns"] == (
        b["manifest"]["indicator_columns"]
    )
    c = build_component_basis(m)
    assert c["manifest"]["indicator_columns"] == ["miss_covariates"]


def test_project_genes_takes_the_built_basis():
    """Projecting the decomposition's own genes from their raw rows,
    missing values included, gives back their scores and indicators.
    """
    m = _matrix()
    basis = build_component_basis(m, column_blocks=BLOCKS)
    projected = project_genes("ANY", m, basis=basis)
    k = basis["manifest"]["n_components_selected"]
    np.testing.assert_allclose(
        projected.iloc[:, :k].to_numpy(),
        basis["scores"].to_numpy(),
        atol=1e-5,
    )
    pd.testing.assert_frame_equal(
        projected[basis["indicators"].columns], basis["indicators"]
    )


def test_save_and_load_round_trip(tmp_path):
    m = _matrix()
    basis = build_component_basis(m, column_blocks=BLOCKS)
    paths = save_component_basis(
        basis, tmp_path / "out", project="TEST"
    )
    assert {p.name for p in paths.values()} == set(
        BASIS_FILES.values()
    )
    manifest = json.loads(paths["manifest"].read_text())
    assert manifest["project"] == "TEST"
    assert manifest["scores"] == (
        "((x - center) / scale - pca_mean) @ loadings.T"
    )
    loaded = load_component_basis(tmp_path / "out")
    for key in (
        "scores",
        "loadings",
        "columns",
        "genes",
        "indicators",
    ):
        pd.testing.assert_frame_equal(
            loaded[key], basis[key], check_names=False
        )
    projected = project_genes("TEST", m, basis=loaded)
    pd.testing.assert_frame_equal(
        projected[basis["indicators"].columns],
        basis["indicators"],
        check_names=False,
    )
    # A record's pca_columns has no block column: blocks are passed.
    loaded["columns"].drop(columns="block").to_parquet(
        tmp_path / "out" / BASIS_FILES["columns"]
    )
    bare = load_component_basis(tmp_path / "out")
    assert bare["column_blocks"] is None
    given = load_component_basis(
        tmp_path / "out", column_blocks=BLOCKS
    )
    out = project_onto_components(
        m,
        given["loadings"],
        given["columns"],
        column_blocks=given["column_blocks"],
        indicator_columns=given["manifest"]["indicator_columns"],
    )
    pd.testing.assert_frame_equal(
        out[basis["indicators"].columns], basis["indicators"]
    )


def test_matches_sigmutsel_models_imputed_covariates():
    """The decomposition is the one sigmutsel's covariate model
    computes with ``incomplete="impute"``, scores and basis alike."""
    from sigmutsel import Model

    if not hasattr(Model, "_assign_imputed_covariates"):
        pytest.skip("this sigmutsel has no incomplete='impute'")
    m = _matrix()
    genes = [*m.index, "ENSG99999999999"]
    raw = m.reindex(genes)
    ns = types.SimpleNamespace()
    Model._assign_imputed_covariates(ns, raw, pd.Series(BLOCKS), {})
    ind = ns._fallback_indicators
    ns.covariate_incomplete_genes = ind.index[
        ind.to_numpy().any(axis=1)
    ]
    model_basis = Model.pca_basis.fget(ns)

    basis = build_component_basis(
        m,
        genes=genes,
        column_blocks=BLOCKS,
        variance_threshold=0.999999,
    )
    k = basis["manifest"]["n_components_selected"]
    np.testing.assert_array_equal(
        basis["scores"].to_numpy(),
        ns.cov_matrix.iloc[:, :k].to_numpy(),
    )
    np.testing.assert_array_equal(
        basis["loadings"].to_numpy(),
        model_basis["loadings"].iloc[:k].to_numpy(),
    )
    pd.testing.assert_frame_equal(
        basis["columns"].drop(columns="block"),
        model_basis["columns"],
    )
    pd.testing.assert_frame_equal(
        basis["genes"], model_basis["genes"]
    )
    assert basis["manifest"]["indicator_columns"] == (
        model_basis["meta"]["indicator_columns"]
    )
    pd.testing.assert_frame_equal(
        basis["indicators"],
        ns.cov_matrix[model_basis["meta"]["indicator_columns"]],
    )
