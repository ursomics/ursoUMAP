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
