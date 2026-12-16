"""Step 8 methods: Louvain (sweep), k-means, MiniBatch k-means, hierarchical (Ward), HDBSCAN (noise = 'unassigned')."""
import copy

import pytest


@pytest.fixture(scope="module")
def reduced(tmp_path_factory, demo_h5ad):
    from ursoumap.project import Project
    p = Project(tmp_path_factory.mktemp("cm"), name="c")
    p.params["data"]["path"] = str(demo_h5ad)
    p.params["integrate"].update(methods=["harmony"], benchmark=False)
    p.run_all(["data", "qc", "doublets", "normalize", "reduce", "cellcycle", "integrate"])
    return p


@pytest.mark.parametrize("prm,col", [
    (dict(method="louvain", res_min=0.2, res_max=0.6, res_step=0.4), "louvain"),
    (dict(method="kmeans", k=6, kmeans_mini="no"), "kmeans"),
    (dict(method="kmeans", k=6, kmeans_mini="yes"), "kmeans"),
    (dict(method="hclust", k=5), "hclust"),
    (dict(method="hdbscan", min_cluster_size=20), "hdbscan"),
])
def test_cluster_method(reduced, prm, col):
    from ursoumap.steps.cluster import clusters_key
    from ursoumap.plots import figures as F, standard_figures
    from ursoumap.report.session import used_packages, project_methods
    p = reduced
    p.params["cluster"].update(prm)
    p.run_all(["cluster", "markers"])
    a = p.adata
    assert clusters_key(a) == col and col in a.obs
    if prm["method"] in ("kmeans", "hclust"):
        assert a.obs[col].nunique() == prm["k"]
    if prm["method"] == "louvain":
        assert len(a.uns["urso"]["resolutions"]) and any(c.startswith("louvain_r") for c in a.obs)
        F.make(p, "clustree", {}, copy.deepcopy(p.style))
    else:
        assert not len(a.uns["urso"]["resolutions"])
    assert p.params["markers"]["groupby"] == col
    assert (p.outdir / "tables" / f"markers_{col}.csv").exists()
    F.make(p, "embedding", {"basis": "X_umap"}, copy.deepcopy(p.style))
    F.make(p, "dotplot", {}, copy.deepcopy(p.style))
    py, _ = used_packages(p)
    assert "scikit-learn" in py
    assert any(("Louvain" if prm["method"] == "louvain" else "k-means" if prm["method"] == "kmeans" else
                "Ward" if prm["method"] == "hclust" else "HDBSCAN") in t for t in [str(project_methods(p))])


def test_use_resolution_without_rerun(reduced):
    p = reduced
    p.params["cluster"].update(method="leiden", res_min=0.2, res_max=1.0, res_step=0.4, resolution=0)
    p.run_all(["cluster", "markers"])
    d = p.done["cluster"]
    assert d["suggest_reason"].startswith("most stable") and "stability" in d["sweep"][0]
    other = next(r["resolution"] for r in d["sweep"] if r["resolution"] != d["resolution"])
    before = d["at"]
    info = p.use_resolution(other)
    a = p.adata
    assert info["resolution"] == other == p.params["cluster"]["resolution"] == a.uns["urso"]["resolution"]
    assert (a.obs["leiden"].astype(str).values == a.obs[f"leiden_r{other:g}"].astype(str).values).all()
    assert p.done["cluster"]["n_clusters"] == a.obs["leiden"].nunique() and p.done["markers"].get("stale")
    assert p.done["cluster"]["at"] == before   # nothing re-run


def test_use_resolution_web(reduced):
    from ursoumap.web.server import create_app
    p = reduced
    p.params["cluster"].update(method="leiden", res_min=0.2, res_max=0.6, res_step=0.4, resolution=0)
    p.run_all(["cluster"])
    c = create_app().test_client()
    assert c.post("/api/project/open", json={"path": str(p.outdir)}).status_code == 200
    j = c.post("/api/use_resolution", json={"resolution": 0.6}).get_json()
    assert j["done"]["cluster"]["resolution"] == 0.6 and j["params"]["cluster"]["resolution"] == 0.6
    assert c.post("/api/use_resolution", json={"resolution": "x"}).status_code == 400


def test_save_as_file(reduced):
    f = reduced.save_as("my subset", "h5ad")
    assert f.exists() and f.suffix == ".h5ad" and f.parent == reduced.outdir
    import pytest
    with pytest.raises(ValueError):
        reduced.save_as("", "h5ad")
