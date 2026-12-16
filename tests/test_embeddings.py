"""Step 5 options: PaCMAP / TriMAP as the 2-D picture, and the scVI latent space as the basis."""
import pytest


def _run(tmp_path, demo_h5ad, **reduce):
    from ursoumap.project import Project
    p = Project(tmp_path / "p", name="e")
    p.params["data"]["path"] = str(demo_h5ad)
    p.params["reduce"].update(reduce)
    p.run_all(["data", "qc", "doublets", "normalize", "reduce"])
    return p


@pytest.mark.parametrize("method,label", [("pacmap", "PaCMAP"), ("trimap", "TriMAP")])
def test_pacmap_trimap(tmp_path, demo_h5ad, method, label):
    pytest.importorskip(method)
    from ursoumap.plots import figures as F
    p = _run(tmp_path, demo_h5ad, embedding=method)
    a = p.adata
    assert a.obsm["X_umap"].shape == (a.n_obs, 2) and f"X_{method}" in a.obsm
    assert F._basis_label("X_umap", a) == label
    assert F.auto_title(p, "embedding", {"basis": "X_umap"}).startswith(label)
    from ursoumap.report.session import used_packages
    py, _ = used_packages(p)
    assert method in py


def test_scvi_basis(tmp_path, demo_h5ad):
    pytest.importorskip("scvi")
    p = _run(tmp_path, demo_h5ad, basis="scvi", basis_epochs=3, basis_latent=10)
    a = p.adata
    assert a.obsm["X_scvi_basis"].shape == (a.n_obs, 10)
    assert a.uns["urso"]["rep"] == "X_scvi_basis" and "X_pca" in a.obsm
    p.params["cluster"].update(res_min=0.4, res_max=0.4, res_step=0.4)
    p.run_all(["cluster"])
    assert "leiden" in p.adata.obs
