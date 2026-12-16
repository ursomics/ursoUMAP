"""Package report (DOCX / PDF) and "Save after this step"."""
import time

import anndata as ad
import pytest

from ursoumap.report import session as SR


def test_package_report_pdf_and_docx(project, tmp_path):
    info = SR.collect(project, only_used=False)
    names = {x["name"] for x in info["python"]}
    assert {"scanpy", "anndata", "harmonypy", "python-pptx", "python-docx"} <= names
    assert {x["name"] for x in info["r_packages"]} >= {"Seurat", "scDblFinder", "scran"}
    assert next(x for x in info["python"] if x["name"] == "harmonypy")["used"]          # the fixture ran Harmony
    assert not next(x for x in info["python"] if x["name"] == "scvi-tools")["used"]
    keys = [m["key"] for m in info["project"]["methods"]]
    assert keys[:3] == ["data", "qc", "doublets"] and "markers" in keys
    assert any("Leiden" in m["method"] for m in info["project"]["methods"] if m["key"] == "cluster")
    assert SR.session_text(info)[0].startswith("ursoUMAP ")
    used = SR.collect(project)                                                       # default: only what this analysis used
    assert used["only_used"] and all(x["used"] for x in used["python"] + used["r_packages"])
    un = {x["name"] for x in used["python"]}
    assert {"scanpy", "harmonypy"} <= un and "scvi-tools" not in un and "PySide6" not in un
    assert used["r_packages"] == []                                                  # the fixture ran the Scanpy path only
    pdf = SR.build(project, "pdf", out=tmp_path / "r.pdf")
    assert open(pdf, "rb").read(4) == b"%PDF"
    pytest.importorskip("docx")
    f = SR.build(project, "docx", out=tmp_path / "r.docx")
    import docx
    text = "\n".join(p.text for p in docx.Document(f).paragraphs)
    assert "Methods and settings used in this project" in text and "Session info" in text


def test_package_report_without_project(tmp_path):
    f = SR.build(None, "pdf", out=tmp_path / "x.pdf")
    assert open(f, "rb").read(4) == b"%PDF"


def test_save_after_step_overwrites_one_file(project):
    try:
        project.set_autosave("markers", "h5ad")
        out = project.latest_file("h5ad")
        project.run_step("markers")
        assert out.exists() and project.done["markers"]["saved"]["path"] == str(out)
        t1 = out.stat().st_mtime
        time.sleep(1.1)
        project.run_step("markers")
        assert out.stat().st_mtime > t1                                   # same file, updated
        assert len(list(project.outdir.glob("*_latest*"))) == 1            # no extra copies or temp files left
        a = ad.read_h5ad(out)
        assert a.n_obs == project.adata.n_obs and a.uns["urso"]["saved_after"] == "markers"
        from ursoumap.project import Project
        assert Project.load(project.outdir, load_data=False).autosave == {"markers": "h5ad"}
    finally:
        project.set_autosave("markers", "")
    assert "markers" not in project.autosave


def test_web_autosave_and_report(project):
    from ursoumap.web.server import create_app
    c = create_app().test_client()
    assert c.post("/api/project/open", json={"path": str(project.outdir)}).status_code == 200
    r = c.post("/api/autosave", json={"step": "qc", "fmt": "rds"}).get_json()
    assert r["autosave"]["qc"] == "rds"
    assert c.post("/api/autosave", json={"step": "qc", "fmt": "zip"}).status_code == 400
    assert "qc" not in c.post("/api/autosave", json={"step": "qc", "fmt": ""}).get_json()["autosave"]
    j = c.post("/api/packages_report", json={"fmt": "pdf"}).get_json()["job"]
    for _ in range(300):
        s = c.get(f"/api/jobs/{j}").get_json()
        if s["status"] != "running":
            break
        time.sleep(0.2)
    assert s["status"] == "done", s
    assert any(x.endswith("_packages.pdf") for x in c.get("/api/project").get_json()["pkg_reports"])


def test_step_figure_keeps_studio_edit(project):
    """Edit… on a step figure, change it in Plot studio, go back: the step shows the edited figure (desktop app)."""
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6.QtWidgets", exc_type=ImportError)
    import copy
    from PySide6.QtWidgets import QApplication
    from ursoumap.qt import app as A
    from ursoumap.project import preview_key
    QApplication.instance() or QApplication([])
    m = A.Main(); m.p = m.root = project; m.style = copy.deepcopy(project.style)
    m.go("cellcycle")
    key = preview_key("cellcycle", "cellcycle", {})
    m.edit_in_studio("cellcycle", {}, key)
    m.go("cellcycle")
    assert key not in project.preview_edits                       # opened and went back without a change: nothing kept
    m.edit_in_studio("cellcycle", {}, key)
    m.style["legend"] = "none" if m.style.get("legend") != "none" else "right"
    m.go("cellcycle")
    try:
        assert project.preview_edits[key]["style"]["legend"] == m.style["legend"]
    finally:
        project.set_preview_edit(key)
