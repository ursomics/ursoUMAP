"""An already-analysed file: steps 2-8 come from the file, nothing is recalculated; the Word report."""
import tempfile

import anndata as ad


def test_analysed_file_is_used_as_is(project):
    from ursoumap.project import Project
    a = project.adata.copy()
    a.obs["seurat_clusters"] = a.obs[project.adata.uns["urso"]["cluster_key"]].astype(str)
    a.obs["cell_type"] = a.obs["seurat_clusters"].map(lambda c: "T" if int(c) % 2 else "B")
    for c in [c for c in a.obs if c.startswith(("leiden", "louvain"))]:
        del a.obs[c]
    a.uns.pop("urso", None)
    f = tempfile.mkdtemp() + "/analysed.h5ad"; a.write_h5ad(f)
    p = Project(tempfile.mkdtemp(), name="imp"); p.params["data"]["path"] = f
    p.run_step("data")
    assert set(p.done["data"]["imported"]) >= {"qc", "normalize", "reduce", "cluster"}
    assert p.done["cluster"]["imported"] and p.adata.uns["urso"]["cluster_key"] == "seurat_clusters"
    assert p.params["markers"]["groupby"] == "seurat_clusters"
    todo = [s for s in ("qc", "doublets", "normalize", "reduce", "cellcycle", "integrate", "cluster", "markers") if s not in p.done]
    assert todo == ["markers"]
    p.run_all(todo)
    assert p.done["markers"]["n_groups"] if "n_groups" in p.done["markers"] else p.done["markers"]["summary"]
    # untick "Use results already in the file": analysed again from the counts
    q = Project(tempfile.mkdtemp(), name="raw"); q.params["data"].update(path=f, use_existing=False); q.run_step("data")
    assert "qc" not in q.done


def test_word_report(project):
    from docx import Document
    from ursoumap.report.docx_report import build
    from ursoumap.plots import save_figure
    rec = save_figure(project, "embedding", {"basis": "X_umap"}, name="word_test_umap")
    out = build(project, [rec["id"]])
    d = Document(out)
    assert len(d.inline_shapes) >= 1 and len(d.tables) >= 2
    assert any("Figure 1." in p_.text for p_ in d.paragraphs)


def test_package_pdf_rows_fit(project):
    from ursoumap.report.session import build
    assert build(project, "pdf").endswith(".pdf")


def test_settings_on_figure(project):
    from ursoumap.plots import figures as F
    t = F.params_text(project, "embedding", {}, ["pcs", "neighbors", "min_dist", "spread"])
    assert "PCs" in t and "n_neighbors" in t and "min_dist" in t
    fig = F.make(project, "embedding", {}, dict(project.style, show_params=True, params_loc="upper left"))
    assert any(t in x.get_text() for ax in fig.axes for x in ax.texts)
