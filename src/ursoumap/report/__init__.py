"""PowerPoint report from the figures you pick (python-pptx). 16:9, light theme in ursoDATA colors."""
from __future__ import annotations
import time
from pathlib import Path

import pandas as pd

from .. import schema as S

ACCENT = (0xE8, 0x47, 0x8B)
DARK = (0x1F, 0x23, 0x28)
MUTE = (0x6B, 0x72, 0x80)

DEFAULTS = dict(title="", subtitle="", author="", title_slide=True, summary_slide=True, params_slide=True, marker_slides=True,
                marker_groupby="", marker_top=10, clusters_per_slide=8, label_col="", captions=True, extra_images=[], file_name="")


def _rgb(t):
    from pptx.dml.color import RGBColor
    return RGBColor(*t)


def build(p, figure_ids, options=None, out=None, log=None):
    from pptx import Presentation
    from pptx.util import Inches, Pt, Emu
    from PIL import Image
    o = dict(DEFAULTS); o.update(options or {})
    log = log or p.log
    prs = Presentation(); prs.slide_width = Inches(13.333); prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]
    W, H = prs.slide_width, prs.slide_height

    def text(slide, x, y, w, h, s, size=18, bold=False, color=DARK, align=None):
        tb = slide.shapes.add_textbox(x, y, w, h); tf = tb.text_frame; tf.word_wrap = True
        for i, line in enumerate(str(s).split("\n")):
            para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            r = para.add_run(); r.text = line; r.font.size = Pt(size); r.font.bold = bold; r.font.color.rgb = _rgb(color); r.font.name = "Arial"
            if align:
                para.alignment = align
        return tb

    def header(slide, title, sub=""):
        bar = slide.shapes.add_shape(1, 0, 0, W, Inches(0.12)); bar.fill.solid(); bar.fill.fore_color.rgb = _rgb(ACCENT); bar.line.fill.background()
        text(slide, Inches(0.5), Inches(0.25), W - Inches(1), Inches(0.7), title, 26, True)
        if sub:
            text(slide, Inches(0.5), Inches(0.85), W - Inches(1), Inches(0.4), sub, 13, False, MUTE)
        foot = f"{p.name}" + (f" · {p.branch}" if p.branch else "") + f" · ursoUMAP · {time.strftime('%Y-%m-%d')}"
        text(slide, Inches(0.5), H - Inches(0.45), W - Inches(1), Inches(0.3), foot, 9, False, MUTE)

    a = p.adata
    n_slides = 0
    if o["title_slide"]:
        s = prs.slides.add_slide(blank)
        bg = s.shapes.add_shape(1, 0, 0, W, H); bg.fill.solid(); bg.fill.fore_color.rgb = _rgb((0xF6, 0xF4, 0xF0)); bg.line.fill.background()
        bar = s.shapes.add_shape(1, Inches(0.8), Inches(2.6), Inches(1.2), Inches(0.1)); bar.fill.solid(); bar.fill.fore_color.rgb = _rgb(ACCENT); bar.line.fill.background()
        text(s, Inches(0.8), Inches(2.8), W - Inches(1.6), Inches(1.2), o["title"] or f"{p.name}: single-cell analysis", 40, True)
        sub = o["subtitle"] or (f"{a.n_obs:,} cells · {a.n_vars:,} genes" + (f" · {a.obs[_ck(a)].nunique()} clusters" if _ck(a) in a.obs else ""))
        text(s, Inches(0.8), Inches(4.0), W - Inches(1.6), Inches(0.6), sub, 18, False, MUTE)
        text(s, Inches(0.8), Inches(4.6), W - Inches(1.6), Inches(0.6), (o["author"] + " · " if o["author"] else "") + time.strftime("%d %B %Y"), 14, False, MUTE)
        n_slides += 1
    if o["summary_slide"]:
        s = prs.slides.add_slide(blank); header(s, "Data summary", str(p.params["data"].get("path", "")))
        rows = [("Step", "Result")] + [(S.STEP[k]["title"], ("(stale) " if v.get("stale") else "") + str(v.get("summary", ""))) for k, v in p.done.items() if k in S.STEP]
        _table(s, rows, Inches(0.5), Inches(1.4), W - Inches(1), [Inches(3.2), W - Inches(4.2)], 12)
        qs = p.outdir / "tables" / "qc_summary.csv"
        if qs.exists():
            q = pd.read_csv(qs)
            if len(q) <= 12:
                s2 = prs.slides.add_slide(blank); header(s2, "Cells per sample", "Before and after quality control")
                _table(s2, [tuple(q.columns)] + [tuple(str(x) for x in r) for r in q.values], Inches(0.5), Inches(1.4), W - Inches(1), None, 12)
                n_slides += 1
        n_slides += 1
    if o["params_slide"]:
        s = prs.slides.add_slide(blank); header(s, "Settings", "What was run, with which settings")
        lines = []
        for k in S.STEP_KEYS:
            if k in p.done and not p.done[k].get("skipped"):
                prm = p.done[k].get("params", p.params[k])
                show = {f["key"]: prm.get(f["key"]) for f in S.STEP[k]["fields"] if f["key"] not in ("outdir", "checkpoints", "path", "name")}
                lines.append((S.STEP[k]["title"], "; ".join(f"{kk}={_fmt(v)}" for kk, v in show.items())))
        _table(s, [("Step", "Settings")] + lines, Inches(0.5), Inches(1.4), W - Inches(1), [Inches(3.0), W - Inches(4.0)], 10)
        n_slides += 1
    figs = {f["id"]: f for f in p.figures}
    marker_done = False
    for fid in figure_ids:
        if fid == "__markers__":
            n_slides += _marker_slides(prs, p, o, header, blank); marker_done = True; continue
        f = figs.get(fid)
        if not f:
            log(f"Figure {fid} not found, skipped"); continue
        png = f["files"].get("png")
        if not png or not Path(png).exists():
            log(f"No PNG for {fid}, skipped"); continue
        s = prs.slides.add_slide(blank); header(s, f.get("title") or fid)
        _picture(s, png, Inches(0.5), Inches(1.05), W - Inches(1), H - Inches(1.05) - Inches(0.55 if o["captions"] else 0.4) - Inches(0.35))
        if o["captions"] and f.get("caption"):
            text(s, Inches(0.5), H - Inches(0.85), W - Inches(1), Inches(0.35), f["caption"], 11, False, MUTE)
        n_slides += 1
    for img in o.get("extra_images") or []:
        if Path(img).exists():
            s = prs.slides.add_slide(blank); header(s, Path(img).stem)
            _picture(s, img, Inches(0.5), Inches(1.05), W - Inches(1), H - Inches(1.9)); n_slides += 1
    if o["marker_slides"] and not marker_done:
        n_slides += _marker_slides(prs, p, o, header, blank)
    from ..project import slug
    out = Path(out) if out else p.path("report", (o["file_name"] or slug(f"{p.name}_report")) + ".pptx")
    out.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(out))
    log(f"Report: {n_slides} slides → {out}")
    return str(out)


def _fmt(v):
    if isinstance(v, float):
        return f"{v:g}"
    if isinstance(v, (list, tuple)):
        return "+".join(map(str, v)) or "none"
    return str(v) if v not in ("", None) else "–"


def _picture(slide, path, x, y, w, h):
    from PIL import Image
    with Image.open(path) as im:
        iw, ih = im.size
    r = min(w / iw, h / ih)
    pw, ph = int(iw * r), int(ih * r)
    slide.shapes.add_picture(str(path), x + (w - pw) // 2, y + (h - ph) // 2, pw, ph)


def _table(slide, rows, x, y, w, col_w=None, size=11):
    from pptx.util import Pt, Emu
    nr, nc = len(rows), len(rows[0])
    rh = Emu(int(Pt(size).emu * 2.0))
    shp = slide.shapes.add_table(nr, nc, x, y, w, rh * nr)
    t = shp.table
    if col_w:
        for i, cw in enumerate(col_w):
            t.columns[i].width = cw
    for i, r in enumerate(rows):
        for j, v in enumerate(r):
            c = t.cell(i, j); c.text = str(v)
            for para in c.text_frame.paragraphs:
                for run in para.runs:
                    run.font.size = Pt(size); run.font.name = "Arial"; run.font.bold = (i == 0)
                    run.font.color.rgb = _rgb((0xFF, 0xFF, 0xFF) if i == 0 else DARK)
            c.fill.solid(); c.fill.fore_color.rgb = _rgb(ACCENT if i == 0 else ((0xFF, 0xFF, 0xFF) if i % 2 else (0xF6, 0xF4, 0xF0)))
            c.margin_top = c.margin_bottom = Pt(2)
    return t


def _marker_slides(prs, p, o, header, blank):
    from pptx.util import Inches
    from ..steps.cluster import top_table
    gb = o.get("marker_groupby") or p.params["markers"].get("groupby") or _ck(p.adata)
    f = p.outdir / "tables" / f"markers_{gb}.csv"
    if not f.exists():
        p.log(f"No marker table for '{gb}'; marker slides skipped"); return 0
    df = pd.read_csv(f, dtype={"cluster": str})
    t = top_table(df, int(o.get("marker_top", 10)))
    lab = p.labels.get(o.get("label_col") or "", {}).get("map", {})
    cols = list(t.columns); k = int(o.get("clusters_per_slide", 8)) or 8
    W = prs.slide_width
    n = 0
    for i in range(0, len(cols), k):
        part = cols[i:i + k]
        s = prs.slides.add_slide(blank)
        header(s, f"Top {len(t)} markers per {gb}" + (f" ({i // k + 1}/{(len(cols) + k - 1) // k})" if len(cols) > k else ""),
               f"{p.params['markers']['method']} test, log2FC ≥ {p.params['markers']['min_logfc']:g}, adj. p ≤ {p.params['markers']['max_padj']:g}")
        hdr = [f"{c}" + (f"\n{lab[c]}" if c in lab else "") for c in part]
        rows = [hdr] + [[t.iloc[r][c] for c in part] for r in range(len(t))]
        _table(s, rows, Inches(0.5), Inches(1.4), W - Inches(1), None, 11 if len(t) <= 12 else 9)
        n += 1
    return n


def _ck(a):
    from ..steps.cluster import clusters_key
    return clusters_key(a)
