"""PowerPoint report from the figures you pick (python-pptx). 16:9, light theme in ursoDATA colors."""
from __future__ import annotations
import time
from pathlib import Path

import pandas as pd

from .. import schema as S

# reports use black Arial text only (colours stay inside the figures); table headers a light grey band
ACCENT = (0x00, 0x00, 0x00)
DARK = (0x00, 0x00, 0x00)
MUTE = (0x00, 0x00, 0x00)
HEAD = (0xE6, 0xE6, 0xE6)
STRIPE = (0xF2, 0xF2, 0xF2)

DEFAULTS = dict(title="", subtitle="", author="", title_slide=True, summary_slide=True, params_slide=True, marker_slides=True,
                marker_groupby="", marker_top=10, clusters_per_slide=8, label_col="", captions=True, extra_images=[], file_name="", template="")

TEMPLATE_DIR = ("report", "templates")


def _rgb(t):
    from pptx.dml.color import RGBColor
    return RGBColor(*t)


def report_defaults(p):
    """What the report uses when Title / Subtitle / File name are left empty (shown greyed in those boxes)."""
    from ..project import slug
    a = p.adata
    sub = (f"{a.n_obs:,} cells · {a.n_vars:,} genes" + (f" · {a.obs[_ck(a)].nunique()} clusters" if _ck(a) in a.obs else "")) if a is not None else ""
    return dict(title=f"{p.name}: single-cell analysis", subtitle=sub, file_name=slug(f"{p.name}_report"),
                author="optional, e.g. your name (left out when empty)")


def visible(files):
    """Leave out Office lock files (~$…) and hidden or temporary files (.…) from the file lists."""
    return [x for x in files if not Path(x).name.startswith(("~$", ".", "~"))]


def templates(p):
    """PowerPoint templates added to this project (report/templates)."""
    d = p.outdir.joinpath(*TEMPLATE_DIR)
    return sorted(str(f.name) for f in d.glob("*") if f.suffix.lower() in (".pptx", ".potx")) if d.exists() else []


def add_template(p, src, data=None):
    """Copy a .pptx / .potx into report/templates (or write `data` bytes under the name `src`). Returns the file name."""
    from ..project import slug
    name = Path(src).name
    if Path(name).suffix.lower() not in (".pptx", ".potx"):
        raise ValueError("A template must be a .pptx or .potx file.")
    out = p.outdir.joinpath(*TEMPLATE_DIR, slug(Path(name).stem) + Path(name).suffix.lower()); out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(data if data is not None else Path(src).read_bytes())
    _open_template(out)   # fails here, not at build time, if it is not a PowerPoint file
    return out.name


def _open_template(path):
    """Presentation from a .pptx or .potx template, with its own slides removed (its masters, layouts, fonts, colours and logo stay)."""
    import io, zipfile
    from pptx import Presentation
    path = Path(path)
    if path.suffix.lower() == ".potx":   # python-pptx opens .pptx only: relabel the template's main part
        buf = io.BytesIO()
        with zipfile.ZipFile(path) as zi, zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zo:
            for it in zi.infolist():
                b = zi.read(it.filename)
                if it.filename == "[Content_Types].xml":
                    b = b.replace(b"presentationml.template.main+xml", b"presentationml.presentation.main+xml")
                zo.writestr(it, b)
        buf.seek(0); prs = Presentation(buf)
    else:
        prs = Presentation(str(path))
    lst = prs.slides._sldIdLst
    for sid in list(lst):
        prs.part.drop_rel(sid.rId); lst.remove(sid)
    return prs


def _layout(prs, *names, fallback=None):
    for n in names:
        for l in prs.slide_layouts:
            if l.name.lower() == n.lower():
                return l
    ls = list(prs.slide_layouts)
    return ls[fallback] if fallback is not None and fallback < len(ls) else ls[-1]


def _clear_placeholders(slide, keep_title=True):
    """Remove empty placeholders a template layout adds ("Click to add text"), keeping the title."""
    for ph in list(slide.placeholders):
        if keep_title and ph.placeholder_format.type is not None and "TITLE" in str(ph.placeholder_format.type) and ph.placeholder_format.idx == 0:
            continue
        if not (ph.has_text_frame and ph.text_frame.text.strip()):
            ph._element.getparent().remove(ph._element)


def build(p, figure_ids, options=None, out=None, log=None):
    from pptx import Presentation
    from pptx.util import Inches, Pt, Emu
    from PIL import Image
    o = dict(DEFAULTS); o.update(options or {})
    log = log or p.log
    tpl = None
    if o.get("template"):
        tpl = Path(o["template"])
        tpl = tpl if tpl.is_absolute() else p.outdir.joinpath(*TEMPLATE_DIR, tpl.name)
        if not tpl.exists():
            raise FileNotFoundError(f"Template not found: {tpl}")
    if tpl:
        prs = _open_template(tpl); log(f"Using the template {tpl.name}")
        content = _layout(prs, "Title Only", "Title only", fallback=5)
        blank_l = _layout(prs, "Blank", fallback=6)
        title_l = _layout(prs, "Title Slide", fallback=0)
    else:
        prs = Presentation(); prs.slide_width = Inches(13.333); prs.slide_height = Inches(7.5)
        content = blank_l = title_l = prs.slide_layouts[6]
    blank = content
    W, H = prs.slide_width, prs.slide_height

    def text(slide, x, y, w, h, s, size=18, bold=False, color=DARK, align=None):
        tb = slide.shapes.add_textbox(x, y, w, h); tf = tb.text_frame; tf.word_wrap = True
        for i, line in enumerate(str(s).split("\n")):
            para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            r = para.add_run(); r.text = line; r.font.size = Pt(size); r.font.bold = bold
            if not tpl:   # with a template, its theme fonts and colours apply
                r.font.color.rgb = _rgb(color); r.font.name = "Arial"
            elif color == MUTE:
                r.font.color.rgb = _rgb(color)
            if align:
                para.alignment = align
        return tb

    def header(slide, title, sub=""):
        if tpl:
            if slide.shapes.title is not None:
                slide.shapes.title.text = title
            else:
                text(slide, Inches(0.5), Inches(0.25), W - Inches(1), Inches(0.7), title, 26, True)
            _clear_placeholders(slide)
        else:
            text(slide, Inches(0.5), Inches(0.25), W - Inches(1), Inches(0.7), title, 26, True)
        top = Inches(1.05)
        if tpl and slide.shapes.title is not None:   # content goes under the template's own title box
            t_ = slide.shapes.title; top = max(top, t_.top + t_.height + Inches(0.1)) if t_.top is not None and t_.height is not None else top
        if sub:
            sy = Inches(0.85) if top <= Inches(1.05) else top
            text(slide, Inches(0.5), sy, W - Inches(1), Inches(0.4), sub, 13, False, MUTE)
            top = max(Inches(1.3), sy + Inches(0.45))
        foot = f"{p.name}" + (f" · {p.branch}" if p.branch else "") + f" · ursoUMAP · {time.strftime('%Y-%m-%d')}"
        text(slide, Inches(0.5), H - Inches(0.45), W - Inches(1), Inches(0.3), foot, 9, False, MUTE)
        return top

    a = p.adata
    n_slides = 0
    if o["title_slide"]:
        dflt = report_defaults(p)
        ttl = o["title"] or dflt["title"]
        sub = o["subtitle"] or dflt["subtitle"]
        by = (o["author"] + " · " if o["author"] else "") + time.strftime("%d %B %Y")
        if tpl:
            s = prs.slides.add_slide(title_l)
            phs = {ph.placeholder_format.idx: ph for ph in s.placeholders}
            if 0 in phs:
                phs[0].text = ttl
            else:
                text(s, Inches(0.8), Inches(2.8), W - Inches(1.6), Inches(1.2), ttl, 40, True)
            if 1 in phs:
                phs[1].text = f"{sub}\n{by}"
            else:
                text(s, Inches(0.8), Inches(4.0), W - Inches(1.6), Inches(1.0), f"{sub}\n{by}", 18, False, MUTE)
            _clear_placeholders(s)
        else:
            s = prs.slides.add_slide(blank)
            text(s, Inches(0.8), Inches(2.8), W - Inches(1.6), Inches(1.2), ttl, 40, True)
            text(s, Inches(0.8), Inches(4.0), W - Inches(1.6), Inches(0.6), sub, 18, False, MUTE)
            text(s, Inches(0.8), Inches(4.6), W - Inches(1.6), Inches(0.6), by, 14, False, MUTE)
        n_slides += 1
    if o["summary_slide"]:
        s = prs.slides.add_slide(blank); y0 = header(s, "Data summary", str(p.params["data"].get("path", "")))
        rows = [("Step", "Result")] + [(S.STEP[k]["title"], ("(stale) " if v.get("stale") else "") + str(v.get("summary", ""))) for k, v in p.done.items() if k in S.STEP]
        _table(s, rows, Inches(0.5), max(Inches(1.4), y0), W - Inches(1), [Inches(3.2), W - Inches(4.2)], 12)
        qs = p.outdir / "tables" / "qc_summary.csv"
        if qs.exists():
            q = pd.read_csv(qs)
            if len(q) <= 12:
                s2 = prs.slides.add_slide(blank); y2 = header(s2, "Cells per sample", "Before and after quality control")
                _table(s2, [tuple(q.columns)] + [tuple(str(x) for x in r) for r in q.values], Inches(0.5), max(Inches(1.4), y2), W - Inches(1), None, 12)
                n_slides += 1
        n_slides += 1
    if o["params_slide"]:
        s = prs.slides.add_slide(blank); y0 = header(s, "Settings", "What was run, with which settings")
        lines = []
        for k in S.STEP_KEYS:
            if k in p.done and not p.done[k].get("skipped"):
                prm = p.done[k].get("params", p.params[k])
                show = {f["key"]: prm.get(f["key"]) for f in S.STEP[k]["fields"] if f["key"] not in ("outdir", "checkpoints", "path", "name")}
                lines.append((S.STEP[k]["title"], "; ".join(f"{kk}={_fmt(v)}" for kk, v in show.items())))
        _table(s, [("Step", "Settings")] + lines, Inches(0.5), max(Inches(1.4), y0), W - Inches(1), [Inches(3.0), W - Inches(4.0)], 10)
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
        s = prs.slides.add_slide(blank); y0 = header(s, f.get("title") or fid)
        cap = o["captions"] and f.get("caption")
        if f.get("kind") == "composite" and cap:   # a multi-panel figure: its legend (A) … (B) … under it, smaller
            lines = max(2, min(7, len(f["caption"]) // 230 + 1)); ch = Inches(0.19 * lines + 0.1)
            _picture(s, png, Inches(0.5), y0, W - Inches(1), H - y0 - ch - Inches(0.55))
            text(s, Inches(0.5), H - ch - Inches(0.45), W - Inches(1), ch, f["caption"], 9, False, MUTE)
        else:
            _picture(s, png, Inches(0.5), y0, W - Inches(1), H - y0 - Inches(0.55 if cap else 0.4) - Inches(0.35))
            if cap:
                text(s, Inches(0.5), H - Inches(0.85), W - Inches(1), Inches(0.35), f["caption"], 11, False, MUTE)
        if f.get("results") or f.get("summary"):   # a multi-panel figure: its write-up in the speaker notes
            parts = [f.get("title", ""), "", "Legend: " + f.get("caption", "")] if f.get("caption") else [f.get("title", "")]
            if f.get("summary"):
                parts += ["", "Summary", f["summary"]]
            if f.get("key_findings"):
                parts += ["", "Key findings"] + [f"• {k}" for k in f["key_findings"]]
            if f.get("results"):
                parts += ["", "Results", f["results"]]
            s.notes_slide.notes_text_frame.text = "\n".join(parts)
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
                    run.font.color.rgb = _rgb(DARK)
            c.fill.solid(); c.fill.fore_color.rgb = _rgb(HEAD if i == 0 else ((0xFF, 0xFF, 0xFF) if i % 2 else STRIPE))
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
