"""Save all figures, multi-panel figures with automatic legends, and PowerPoint templates."""
import zipfile

from pptx import Presentation

from ursoumap import report as R
from ursoumap.report import panels as PN


def test_save_all_and_compose(project):
    made, bad = PN.save_all(project)
    assert made and not bad
    kinds = {f["kind"] for f in project.figures}
    assert {"qc_violin", "embedding", "composition"} <= kinds
    ids = [f["id"] for f in project.figures if f["kind"] in ("qc_violin", "embedding")][:3]
    rec = PN.compose(project, ids, number=7)
    assert rec["id"] == "Figure_7" and rec["title"].startswith("Figure 7. ") and rec["kind"] == "composite"
    assert rec["caption"].startswith("(A) ") and "(C) " in rec["caption"] and "cells" in rec["caption"]
    assert all(__import__("pathlib").Path(rec["files"][x]).exists() for x in ("png", "pdf"))
    own = PN.compose(project, ids[:1], number=7, title="My title", legend_text="(A) mine")
    assert own["title"] == "Figure 7. My title" and own["caption"] == "(A) mine"
    assert len([f for f in project.figures if f["id"] == "Figure_7"]) == 1
    assert PN.figures_pdf(project).endswith("Figures.pdf")


def test_template_report(project, tmp_path):
    t = Presentation(); t.slides.add_slide(t.slide_layouts[0]).shapes.title.text = "old"
    t.save(tmp_path / "lab.pptx")
    with zipfile.ZipFile(tmp_path / "lab.pptx") as zi, zipfile.ZipFile(tmp_path / "lab.potx", "w") as zo:
        for it in zi.infolist():
            b = zi.read(it.filename)
            if it.filename == "[Content_Types].xml":
                b = b.replace(b"presentationml.presentation.main+xml", b"presentationml.template.main+xml")
            zo.writestr(it, b)
    name = R.add_template(project, tmp_path / "lab.potx")
    assert name in R.templates(project)
    ids = [f["id"] for f in project.figures][:2]
    out = R.build(project, ids, dict(template=name, marker_slides=False, file_name="tpl_test"))
    prs = Presentation(out)
    titles = [s.shapes.title.text for s in prs.slides if s.shapes.title is not None]
    assert "old" not in titles and prs.slide_width == t.slide_width
    assert not any(ph.has_text_frame and not ph.text_frame.text.strip() for s in prs.slides for ph in s.placeholders)


def test_publication_layout_and_write_up(project):
    from docx import Document
    from pptx import Presentation
    from ursoumap.plots import save_figure
    from ursoumap.report import build, panels as PN
    a = save_figure(project, "embedding", {"basis": "X_umap"}, name="lay_a")
    b = save_figure(project, "qc_violin", {"stage": "before"}, name="lay_b")
    rec = PN.compose(project, [a["id"], b["id"]], 7, layout=dict(width_mm=89, label_case="lower", label_color="#ff0000", rows="A/B"))
    assert rec["size_mm"][0] == 89 and rec["layout"]["label_case"] == "lower"
    assert rec["results"] and rec["summary"] and isinstance(rec["key_findings"], list)
    PN.set_texts(project, rec["id"], {"results": "My own results.", "key_findings": "one\ntwo"})
    f = next(x for x in project.figures if x["id"] == rec["id"])
    assert f["results"] == "My own results." and f["key_findings"] == ["one", "two"]
    d = Document(PN.figures_docx(project, [rec["id"]]))
    txt = "\n".join(x.text for x in d.paragraphs)
    assert "My own results." in txt and "Key findings" in txt
    prs = Presentation(build(project, [rec["id"]], dict(title_slide=False, summary_slide=False, params_slide=False, marker_slides=False)))
    assert any("My own results." in s.notes_slide.notes_text_frame.text for s in prs.slides if s.has_notes_slide)
