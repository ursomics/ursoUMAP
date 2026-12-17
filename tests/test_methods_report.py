"""Methods section (Word / PowerPoint) written from the project's steps and settings."""
import pytest

from ursoumap.report import methods as M


def test_methods_text_and_files(project, tmp_path):
    w = M.write(project)
    heads = [h for h, _ in w["sections"]]
    assert heads[0] == "Software" and "Quality control" in heads and "Clustering" in heads and "Statistical analysis" in heads
    body = " ".join(t for _, t in w["sections"])
    assert "Scanpy v" in body and "Harmony" in body and "Benjamini–Hochberg" in body and "Leiden" in body
    assert "cell type" not in body.replace("no cell types were assigned", "")       # methods only, no annotation claims
    assert any(r.startswith("Wolf FA") for r in w["references"]) and any("Benjamini" in r for r in w["references"])
    pytest.importorskip("docx")
    f = M.build(project, "docx", out=tmp_path / "m.docx")
    import docx
    d = docx.Document(f)
    runs = [r for para in d.paragraphs for r in para.runs if r.text]
    assert all(r.font.name == "Arial" for r in runs) and all(str(r.font.color.rgb) == "000000" for r in runs)
    assert "w:shd" not in d.element.xml                                               # no shading anywhere
    pytest.importorskip("pptx")
    f = M.build(project, "pptx", out=tmp_path / "m.pptx")
    from pptx import Presentation
    prs = Presentation(f)
    assert len(prs.slides) >= len(w["sections"]) + 2
    for s in prs.slides:
        for sh in s.shapes:
            for para in sh.text_frame.paragraphs:
                for r in para.runs:
                    assert r.font.name == "Arial" and str(r.font.color.rgb) == "000000"


def test_methods_without_steps(tmp_path):
    from ursoumap.project import Project
    w = M.write(Project(tmp_path, name="empty"))
    assert "No analysis step" in w["sections"][0][1]


def test_web_methods(project):
    import time
    from ursoumap.web.server import create_app
    c = create_app().test_client()
    assert c.post("/api/project/open", json={"path": str(project.outdir)}).status_code == 200
    assert "Quality control" in c.get("/api/methods_text").get_json()["text"]
    assert c.post("/api/methods", json={"fmt": "pdf"}).status_code == 400
    j = c.post("/api/methods", json={"fmt": "pptx"}).get_json()["job"]
    for _ in range(300):
        s = c.get(f"/api/jobs/{j}").get_json()
        if s["status"] != "running":
            break
        time.sleep(0.2)
    assert s["status"] == "done", s
    st = c.get("/api/project").get_json()
    assert any(x.endswith("_methods.pptx") for x in st["methods_reports"]) and not any("_methods" in x for x in st["reports"])


def test_methods_endnote_fields_follow_the_methods_used(project, tmp_path):
    pytest.importorskip("docx")
    f = M.build(project, "docx", out=tmp_path / "e.docx")
    import docx
    xml = docx.Document(f).element.xml
    assert xml.count("ADDIN EN.CITE") >= 5 and "ADDIN EN.REFLIST" in xml
    ris = (tmp_path / "e_references.ris").read_text()
    keys = M.write(project)["ref_keys"]
    assert ris.count("TY  - ") == len(keys) and "harmony" in keys and "scvi" not in keys and "pacmap" not in keys
    assert "DO  - 10.1186/s13059-017-1382-0" in ris                              # Scanpy, with its DOI
