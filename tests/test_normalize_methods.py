"""Normalization methods (scran pooling, SCTransform) and HVG methods (deviance, scran modelGeneVar)."""
import numpy as np
import pytest
import scipy.sparse as sp

from ursoumap import tools
from ursoumap.steps.core import _deviance


def test_deviance_matches_direct_formula():
    rng = np.random.default_rng(0)
    Y = rng.poisson(rng.gamma(0.5, 1, (1, 40)) * rng.uniform(0.5, 2, (300, 1)), (300, 40)).astype(float)
    Y[:, 0] = 0
    n = Y.sum(1, keepdims=True); pi = Y.sum(0) / Y.sum()
    with np.errstate(divide="ignore", invalid="ignore"):
        ref = 2 * (np.where(Y > 0, Y * np.log(Y / (n * pi)), 0) + np.where(n > Y, (n - Y) * np.log((n - Y) / (n * (1 - pi))), 0)).sum(0)
    got = _deviance(sp.csr_matrix(Y))
    assert np.allclose(got[1:], ref[1:], rtol=1e-10) and got[0] == 0
    b = np.array(["a", "b"] * 150)   # batches: sum of per-batch deviances
    assert np.allclose(_deviance(sp.csr_matrix(Y), b), _deviance(sp.csr_matrix(Y[b == "a"])) + _deviance(sp.csr_matrix(Y[b == "b"])))


def _run(tmp_path, demo_h5ad, **norm):
    from ursoumap.project import Project
    p = Project(tmp_path / "p"); p.params["data"]["path"] = str(demo_h5ad); p.params["normalize"].update(norm)
    p.run_all(["data", "qc", "doublets", "normalize", "reduce"])
    return p


def test_deviance_hvg(tmp_path, demo_h5ad):
    p = _run(tmp_path, demo_h5ad, hvg_flavor="deviance", n_top_genes=500)
    assert p.adata.var["highly_variable"].sum() == 500 and "deviance" in p.adata.var and "X_umap" in p.adata.obsm


@pytest.mark.parametrize("norm", [dict(method="scran"), dict(method="sct"), dict(method="log1p", hvg_flavor="scran")])
def test_r_methods(tmp_path, demo_h5ad, norm):
    need = "Seurat" if norm["method"] == "sct" else "scran"
    if not tools.has(need):
        pytest.skip(f"R package {need} not installed")
    p = _run(tmp_path, demo_h5ad, n_top_genes=500, **norm)
    a = p.adata
    assert 0 < a.var["highly_variable"].sum() <= 500 and "X_umap" in a.obsm
    if norm["method"] == "scran":
        assert (a.obs["size_factor"] > 0).all()
    if norm["method"] == "sct":
        assert a.obsm["X_sct_residuals"].shape == (a.n_obs, int(a.var["highly_variable"].sum()))
