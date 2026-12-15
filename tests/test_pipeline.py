"""Full Scanpy pipeline on synthetic data, then figures, labels, report, subset."""
import pandas as pd
import pytest

from ursoumap import schema as S


def test_all_steps_done(project):
    p = project
    for s in S.STEP_KEYS:
        assert s in p.done and not p.done[s].get("stale"), s
    a = p.adata
    assert "counts" in a.layers and "X_pca" in a.obsm and "X_umap" in a.obsm and "leiden" in a.obs
    assert a.obs["leiden"].nunique() >= 3
    assert "phase" in a.obs and "doublet_score" in a.obs


def test_qc_tables(project):
    t = project.outdir / "tables"
    assert (t / "qc_summary.csv").exists() and (t / "qc_all_cells.csv").exists()


def test_clusters_match_types(project):
    from sklearn.metrics import adjusted_rand_score
    a = project.adata
    assert adjusted_rand_score(a.obs["true_type"], a.obs["leiden"]) > 0.5


def test_marker_exports(project):
    t = project.outdir / "tables"
    for ext in ("csv", "tsv"):
        assert (t / f"markers_leiden.{ext}").exists()
        assert (t / f"annotation_template_leiden.{ext}").exists()
    m = pd.read_csv(t / "markers_leiden.tsv", sep="\t")
    assert {"cluster", "gene"} <= set(m.columns) or len(m.columns) >= 3
    tpl = pd.read_csv(t / "annotation_template_leiden.csv")
    assert list(tpl.columns) == ["groupby", "cluster", "n_cells", "top_markers", "cell_type"]


def test_labels_import_and_rerun_stale(project, tmp_path):
    p = project
    a = p.adata
    truth = a.obs.groupby("leiden", observed=True)["true_type"].agg(lambda s: s.value_counts().index[0])
    f = tmp_path / "ursotype.tsv"
    pd.DataFrame({"cluster": truth.index.astype(str), "cell_type": truth.values}).to_csv(f, sep="\t", index=False)
    p.import_labels(f, column="cell_type")
    assert "cell_type" in p.adata.obs and set(p.adata.obs["cell_type"]) <= set(truth.values)
    assert (p.outdir / "tables" / "labels_cell_type.csv").exists()


@pytest.mark.parametrize("kind", ["embedding", "feature", "qc_violin", "elbow", "dotplot", "marker_table", "composition", "sweep"])
def test_preview(project, kind):
    from ursoumap.plots import preview_png
    args = {"color": "leiden"} if kind == "embedding" else {}
    if kind == "feature":
        args = {"genes": list(project.adata.var_names[:2])}
    png = preview_png(project, kind, args, project.style, dpi=60)
    assert png[:4] == b"\x89PNG"


def test_figure_style_and_report(project):
    from ursoumap.plots import save_figure, standard_figures
    from ursoumap import report
    st = {**project.style, "fmt": "pdf", "axes": "arrows", "outline": True, "legend": "on data", "dpi": 150}
    rec = save_figure(project, "embedding", {"color": "leiden"}, st, name="umap_test")
    assert rec["files"]["pdf"].endswith(".pdf")
    standard_figures(project)
    ids = [f["id"] for f in project.figures][:5] + ["__markers__"]
    out = report.build(project, ids, {"title": "Test"})
    from pptx import Presentation
    assert len(Presentation(out).slides) >= 6


def test_subset_branch_and_write_back(project):
    from ursoumap.project import make_branch, write_back
    p = project
    big = p.adata.obs["leiden"].value_counts().index[:2].tolist()
    b = make_branch(p, "sub", groupby="leiden", groups=big)
    assert b.adata.n_obs == int(p.adata.obs["leiden"].isin(big).sum())
    b.params["integrate"]["benchmark"] = False
    b.params["cluster"].update(res_min=0.2, res_max=0.6, res_step=0.4)
    b.run_all([s for s in S.STEP_KEYS if s not in ("data", "qc", "doublets")])
    assert "leiden" in b.adata.obs and "parent_leiden" in b.adata.obs
    write_back(p, b, "leiden", "sub_leiden")
    assert "sub_leiden" in p.adata.obs
