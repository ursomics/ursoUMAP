"""Results report as a Word document (python-docx): title, data summary, settings, then each figure with its title and legend
(multi-panel figures with their "(A) … (B) …" legend), and the top marker genes per cluster. Same figures and order as the PPTX."""
from __future__ import annotations
import time
from pathlib import Path

import pandas as pd

from .. import schema as S

ACCENT = (0, 0, 0)   # black Arial text only; colours stay inside the figures
MUTE = (0, 0, 0)


def build(p, figure_ids, options=None, out=None, log=None):
    import importlib.util
    if importlib.util.find_spec("docx") is None:
        raise RuntimeError("python-docx is not installed. Install it from the 'Packages in this machine' list.")
    from docx import Document
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Inches, Pt, RGBColor
    from . import DEFAULTS, _ck, _fmt
    o = dict(DEFAULTS); o.update(options or {})
    log = log or p.log
    a = p.adata
    doc = Document()
    sec = doc.sections[0]
    sec.left_margin = sec.right_margin = Inches(0.8); sec.top_margin = sec.bottom_margin = Inches(0.8)
    width = sec.page_width - sec.left_margin - sec.right_margin
    st = doc.styles["Normal"]; st.font.name = "Arial"; st.font.size = Pt(10)

    def shade(cell, hex_):
        tcPr = cell._tc.get_or_add_tcPr(); sh = OxmlElement("w:shd")
        sh.set(qn("w:val"), "clear"); sh.set(qn("w:color"), "auto"); sh.set(qn("w:fill"), hex_); tcPr.append(sh)

    def table(rows, widths=None, size=9):
        t = doc.add_table(rows=len(rows), cols=len(rows[0])); t.alignment = WD_TABLE_ALIGNMENT.LEFT; t.style = "Table Grid"
        for i, r in enumerate(rows):
            for j, v in enumerate(r):
                c = t.cell(i, j); c.text = ""
                run = c.paragraphs[0].add_run(str(v)); run.font.size = Pt(size)
                if i == 0:
                    run.bold = True; shade(c, "E6E6E6")
                elif i % 2 == 0:
                    shade(c, "F2F2F2")
                if widths:
                    c.width = widths[j]
        doc.add_paragraph()
        return t

    def muted(s, size=9):
        para = doc.add_paragraph(); r = para.add_run(s); r.font.size = Pt(size); r.font.color.rgb = RGBColor(*MUTE); return para

    # title
    h = doc.add_heading(o["title"] or f"{p.name}: single-cell analysis", 0)
    for st_ in ("Title", "Heading 1", "Heading 2", "Heading 3"):   # Word's blue headings: black Arial
        try:
            hs = doc.styles[st_]; hs.font.name = "Arial"; hs.font.color.rgb = RGBColor(0, 0, 0)
        except KeyError:
            pass
    for r_ in h.runs:
        r_.font.color.rgb = RGBColor(0, 0, 0); r_.font.name = "Arial"
    from . import report_defaults
    sub = o["subtitle"] or report_defaults(p)["subtitle"]
    muted(sub, 11)
    muted((o["author"] + " · " if o["author"] else "") + time.strftime("%d %B %Y") + (f" · subset {p.branch}" if p.branch else ""), 10)
    if o["summary_slide"]:
        doc.add_heading("Data summary", 1)
        muted(str(p.params["data"].get("path", "")))
        table([("Step", "Result")] + [(S.STEP[k]["title"], ("(out of date) " if v.get("stale") else "") + str(v.get("summary", "")))
                                      for k, v in p.done.items() if k in S.STEP], [Inches(2.0), width - Inches(2.0)])
        qs = p.outdir / "tables" / "qc_summary.csv"
        if qs.exists():
            q = pd.read_csv(qs)
            if len(q) <= 30:
                doc.add_heading("Cells per sample", 2)
                table([tuple(q.columns)] + [tuple(str(x) for x in r) for r in q.values])
    if o["params_slide"]:
        doc.add_heading("Settings", 1)
        lines = []
        for k in S.STEP_KEYS:
            if k in p.done and not p.done[k].get("skipped"):
                prm = p.done[k].get("params", p.params[k])
                show = {f["key"]: prm.get(f["key"]) for f in S.STEP[k]["fields"] if f["key"] not in ("outdir", "checkpoints", "path", "name")}
                lines.append((S.STEP[k]["title"], "; ".join(f"{kk}={_fmt(v)}" for kk, v in show.items())))
        table([("Step", "Settings")] + lines, [Inches(1.8), width - Inches(1.8)], 8)
    figs = {f["id"]: f for f in p.figures}
    ids = [i for i in figure_ids if i in figs]
    if ids:
        doc.add_heading("Figures", 1)
    n = 0
    for fid in ids:
        f = figs[fid]; png = f["files"].get("png")
        if not png or not Path(png).exists():
            log(f"No PNG for {fid}, skipped"); continue
        n += 1
        title = f.get("title") or fid
        if f.get("kind") != "composite":
            title = f"Figure {n}. {title}" if not title.lower().startswith("figure") else title
        doc.add_heading(title, 2)
        doc.add_picture(png, width=width)
        doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
        if o["captions"] and f.get("caption"):
            para = doc.add_paragraph(); r = para.add_run(f["caption"]); r.font.size = Pt(9)
            if f.get("kind") == "composite":   # a figure legend, then its Summary / Key findings / Results as in a manuscript
                para.paragraph_format.space_after = Pt(6)
                from .panels import add_write_up
                add_write_up(doc, f, Pt)
    if o["marker_slides"]:
        gb = o["marker_groupby"] or p.params["markers"].get("groupby") or _ck(a)
        from ..project import slug
        f = p.outdir / "tables" / f"markers_{slug(gb)}.csv"
        if f.exists():
            from ..steps.cluster import top_table
            m = pd.read_csv(f, dtype={"cluster": str})
            k = int(o["marker_top"] or 10)
            doc.add_heading(f"Top {k} marker genes per {gb}", 1)
            rows = [("Group", "Cells", f"Top {k} genes")]
            sizes = a.obs[gb].astype(str).value_counts() if gb in a.obs else {}
            for c, g in m.groupby("cluster", sort=False):
                rows.append((c, f"{int(sizes.get(c, 0)):,}" if len(sizes) else "", ", ".join(g["gene"].head(k).astype(str))))
            table(rows, [Inches(1.0), Inches(0.8), width - Inches(1.8)], 8.5)
    muted(f"Made with ursoUMAP · {time.strftime('%Y-%m-%d %H:%M')} · © 2026 J. Ursus (@ursomics)", 8)
    out = Path(out) if out else p.path("report", (o["file_name"] or slug_(p)) + ".docx")
    out.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out))
    log(f"Report (Word): {n} figures → {out}")
    return str(out)


def slug_(p):
    from ..project import slug
    return slug(f"{p.name}_report")
