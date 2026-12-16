"""Save every step's figure at once, and put saved figures together as multi-panel figures (Figure 1 A, B, C …) with a title and a
figure legend written from the real settings and numbers (results only: no cell-type calls)."""
from __future__ import annotations
import json, math, time
from pathlib import Path

from .. import schema as S

# every figure a step shows in its Result (the desktop and web apps show the same list)
STEP_FIGS = {
    "data": [("top_genes", {}), ("qc_violin", {"stage": "before", "groupby": "@sample"}), ("qc_scatter", {"stage": "before"})],
    "qc": [("qc_violin", {"stage": "before", "groupby": "@sample"}), ("qc_scatter", {"stage": "before"}),
           ("qc_violin", {"stage": "after", "groupby": "@sample"}), ("qc_scatter", {"stage": "after"})],
    "doublets": [("doublet_hist", {})], "normalize": [("hvg", {})],
    "reduce": [("elbow", {}), ("pca_loadings", {}), ("embedding", {"basis": "X_pca", "color": "@sample"}), ("embedding", {"basis": "X_umap", "color": "@sample"})],
    "cellcycle": [("cellcycle", {})], "integrate": [("scib", {}), ("integration", {})],
    "cluster": [("sweep", {}), ("clustree", {}), ("embedding", {"basis": "X_umap", "color": "@clusters"}), ("composition", {"groupby": "@composition", "split": "@sample"}),
                ("umap_grid", {})],
    "markers": [("dotplot", {"groupby": "@groupby", "n_genes": 3}), ("embedding", {"basis": "X_umap", "color": "@groupby"}),
                ("heatmap", {"groupby": "@groupby", "n_genes": 3}), ("matrixplot", {"groupby": "@groupby", "n_genes": 3})],
}
SWEEP_FIGS = ("sweep", "clustree", "umap_grid")   # only a Leiden / Louvain sweep makes these


def resolve(p, args):
    """Fill in @sample, @groupby, @clusters and @composition for this project."""
    from ..steps.cluster import clusters_key, composition_key
    ck = clusters_key(p.adata)
    sk = p.params["data"].get("sample_key"); gb = p.params["markers"].get("groupby") or ck
    rep = {"@sample": sk or ck, "@groupby": gb, "@clusters": ck}
    return {k: (composition_key(p) if v == "@composition" else rep.get(v, v)) if isinstance(v, str) else v for k, v in args.items()}


def step_figures(p):
    """(step, kind, args, style or None) for every figure of every step that has run; a Plot studio edit replaces the default."""
    from ..project import preview_key
    out, seen = [], set()
    u = p.adata.uns.get("urso", {}) if p.adata is not None else {}
    for step, figs in STEP_FIGS.items():
        d = p.done.get(step)
        if not d or d.get("skipped"):
            continue
        for kind, a in figs:
            if step == "cluster" and kind in SWEEP_FIGS and not len(u.get("resolutions", [])):
                continue
            if kind == "scib" and not d.get("scib"):   # benchmark was off
                continue
            a0 = resolve(p, a); ed = p.preview_edits.get(preview_key(step, kind, a0))
            args, st = (ed["args"], ed["style"]) if ed else (a0, None)
            key = (kind, json.dumps(args, sort_keys=True, default=str))
            if key in seen:
                continue
            seen.add(key); out.append((step, kind, args, st))
    return out


def save_all(p, log=None):
    """Save every step's figure (PNG/PDF/SVG as set in the style) into figures/ and the report list. Returns (saved records, problems)."""
    from ..plots import save_figure
    log = log or p.log
    made, bad = [], []
    for step, kind, args, st in step_figures(p):
        try:
            made.append(save_figure(p, kind, args, st if st is not None else p.style))
        except Exception as e:  # noqa: one figure failing should not stop the rest
            bad.append(f"{S.STEP[step]['title']} · {S.PLOT[kind]['label']}: {e}")
    log(f"Saved {len(made)} figures to {p.outdir / 'figures'}" + (f"; not made: {'; '.join(bad)}" if bad else ""))
    return made, bad


# ---------------------------------------------------------------------------------------------- multi-panel figures
TOPIC = {   # what a panel shows, for the figure title
    "top_genes": "highly expressed genes", "qc_violin": "quality control", "qc_scatter": "quality control", "doublet_hist": "doublet detection",
    "hvg": "variable genes", "elbow": "principal components", "pca_loadings": "principal components", "cellcycle": "cell-cycle scores",
    "integration": "batch integration", "scib": "integration benchmark", "sweep": "clustering resolution", "clustree": "clustering resolution",
    "umap_grid": "clustering resolution", "composition": "composition per sample", "dotplot": "marker genes", "heatmap": "marker genes",
    "matrixplot": "marker genes", "marker_table": "marker genes", "violin": "gene expression", "feature": "gene expression",
}
STEP_OF = {"top_genes": "data", "qc_violin": "qc", "qc_scatter": "qc", "doublet_hist": "doublets", "hvg": "normalize", "elbow": "reduce",
           "pca_loadings": "reduce", "cellcycle": "cellcycle", "integration": "integrate", "scib": "integrate", "sweep": "cluster",
           "clustree": "cluster", "umap_grid": "cluster", "composition": "cluster", "dotplot": "markers", "heatmap": "markers",
           "matrixplot": "markers", "marker_table": "markers"}


def _topic(f):
    k = f.get("kind")
    if k == "embedding":
        b = (f.get("args") or {}).get("basis") or "X_umap"
        return "principal components" if b == "X_pca" else "UMAP embedding"
    return TOPIC.get(k, S.PLOT.get(k, {}).get("label", k).lower())


def auto_title(figs):
    seen = []
    for f in figs:
        t = _topic(f)
        if t not in seen:
            seen.append(t)
    if not seen:
        return ""
    s = seen[0] if len(seen) == 1 else ", ".join(seen[:-1]) + " and " + seen[-1]
    return s[0].upper() + s[1:]


def _panel_text(p, f):
    """One panel of the legend: its title, the step's result and the settings that made it."""
    bits = [f.get("title") or S.PLOT.get(f.get("kind"), {}).get("label", f.get("id"))]
    step = STEP_OF.get(f.get("kind"))
    if f.get("kind") == "embedding":
        step = "cluster" if str((f.get("args") or {}).get("color", "")).startswith(("leiden", "louvain", "kmeans", "hclust", "hdbscan")) else "reduce"
    res = (p.done.get(step) or {}).get("summary") if step else None
    txt = bits[0].rstrip(".") + "."
    if res:
        txt += f" {str(res).strip().rstrip('.')}."
    if f.get("caption"):
        txt += f" {str(f['caption']).strip().rstrip('.')}."
    return txt


def _steps_of(figs):
    out = []
    for f in figs:
        k = f.get("kind"); st = STEP_OF.get(k)
        if k in ("embedding", "feature", "violin"):
            col = str((f.get("args") or {}).get("color", ""))
            st = "cluster" if col.startswith(("leiden", "louvain", "kmeans", "hclust", "hdbscan")) else "markers" if k != "embedding" else "reduce"
        if k == "composition":
            st = "composition"
        out.append(st)
    return out


def write_up(p, figs, letters=None, number=None):
    """Summary, key findings and a manuscript-style Results paragraph for a multi-panel figure, written only from this project's numbers
    and settings (no cell-type calls). Returns dict(summary=str, key_findings=[str], results=str)."""
    import pandas as pd
    letters = letters or [chr(65 + i) for i in range(len(figs))]
    fn = f"Fig. {number}" if number else "Fig."
    def ref(st):
        ls = [L for L, s_ in zip(letters, _steps_of(figs)) if s_ == st]
        return f"({fn}{', '.join(ls)})" if ls else ""
    steps = set(_steps_of(figs)); d = p.done; a = p.adata
    u = a.uns.get("urso", {}) if a is not None else {}
    res, keys = [], []
    if steps & {"data", "qc"} and "data" in d:
        n0 = d["data"].get("n_cells"); ns = d["data"].get("samples")
        txt = f"We analysed {n0:,} cells" + (f" from {ns} samples" if ns else "")
        if "qc" in d:
            kept = n0 - d["qc"].get("removed", 0)
            txt += f"; quality control kept {kept:,} cells ({kept / n0:.0%}) and {d['qc'].get('n_genes', a.n_vars):,} genes"
            keys.append(f"{kept / n0:.0%} of cells passed quality control ({kept:,} of {n0:,}).")
        res.append(txt + " " + ref("qc" if "qc" in steps else "data") + ".")
    if "doublets" in steps and "doublets" in d:
        ps = d["doublets"].get("per_sample") or []
        rng = f" ({min(x['pct'] for x in ps):.1f}–{max(x['pct'] for x in ps):.1f}% per sample)" if ps else ""
        res.append(f"{d['doublets'].get('doublets', 0):,} likely doublets were removed{rng} {ref('doublets')}.")
        keys.append(f"{d['doublets'].get('doublets', 0):,} doublets removed{rng}.")
    if "normalize" in steps and "normalize" in d:
        res.append(f"After normalization, {d['normalize'].get('n_hvg', 0):,} highly variable genes were selected {ref('normalize')}.")
    if "reduce" in steps and "reduce" in d:
        rp = d["reduce"].get("params") or p.params["reduce"]
        res.append(f"The first {d['reduce'].get('n_pcs')} principal components (n_neighbors = {rp.get('n_neighbors')}) were used for the "
                   f"neighbour graph and the 2-D embedding {ref('reduce')}.")
    if "cellcycle" in steps and "cellcycle" in d and d["cellcycle"].get("phase"):
        ph = d["cellcycle"]["phase"]; tot = sum(ph.values()) or 1
        res.append("Cell-cycle scoring assigned " + ", ".join(f"{v / tot:.0%} of cells to {k}" for k, v in ph.items()) + f" {ref('cellcycle')}.")
    if "integrate" in steps and "integrate" in d:
        from ..steps.integrate import LABEL
        rep = u.get("rep")
        sc = d["integrate"].get("scib") or []
        best = max(sc, key=lambda r: r.get("Total", 0) or 0) if sc and any("Total" in r for r in sc) else None
        t = f"Samples were integrated with {LABEL.get(rep, rep)}" if rep and rep != "X_pca" else "Samples were compared without integration"
        if best:
            t += f"; in the scIB benchmark {LABEL.get(best['embedding'], best['embedding'])} scored highest (total {best['Total']:.2f})"
            keys.append(f"Best integration in the benchmark: {LABEL.get(best['embedding'], best['embedding'])} (scIB total {best['Total']:.2f}).")
        res.append(t + f" {ref('integrate')}.")
    if steps & {"cluster", "composition"} and "cluster" in d and a is not None:
        from ..steps.cluster import METHODS, clusters_key
        ck = clusters_key(a); m = u.get("cluster_method", "leiden")
        if ck in a.obs:
            nc = a.obs[ck].nunique(); r_ = u.get("resolution")
            t = f"{METHODS.get(m, m)} clustering" + (f" at resolution {r_:g}" if r_ is not None and m in ("leiden", "louvain") else "") + f" gave {nc} clusters"
            sw = d["cluster"].get("sweep") or []
            if len(sw) > 1:
                t += f" (resolutions {min(x['resolution'] for x in sw):g}–{max(x['resolution'] for x in sw):g} gave "                      f"{min(x['n_clusters'] for x in sw)}–{max(x['n_clusters'] for x in sw)} clusters)"
            sizes = a.obs[ck].value_counts()
            t += f"; cluster sizes ranged from {sizes.min():,} to {sizes.max():,} cells"
            res.append(t + f" {ref('cluster') if 'cluster' in steps else ref('composition')}.")
            keys.append(f"{nc} clusters ({METHODS.get(m, m)}" + (f", r = {r_:g}" if r_ is not None and m in ("leiden", "louvain") else "") + ").")
            sk = p.params["data"].get("sample_key")
            if "composition" in steps and sk and sk in a.obs and a.obs[sk].nunique() > 1:
                ct = pd.crosstab(a.obs[ck], a.obs[sk], normalize="columns") * 100
                spread = (ct.max(axis=1) - ct.min(axis=1)).sort_values(ascending=False)
                c0 = spread.index[0]
                t = (f"Cluster proportions were similar across samples except cluster {c0}, which made up {ct.loc[c0].min():.1f}–{ct.loc[c0].max():.1f}% "
                     f"of cells per sample" if spread.iloc[0] >= 5 else "Cluster proportions were similar across samples (all within 5 percentage points)")
                res.append(t + f" {ref('composition')}.")
                keys.append(f"Largest difference between samples: cluster {c0} ({ct.loc[c0].min():.1f}–{ct.loc[c0].max():.1f}% of cells)."
                            if spread.iloc[0] >= 5 else "Cluster proportions similar across samples.")
    if "markers" in steps and "markers" in d:
        from ..project import slug
        gb = d["markers"].get("groupby") or ""
        fcsv = p.outdir / "tables" / f"markers_{slug(gb)}.csv"
        t = f"Differential expression ({d['markers'].get('summary', '')}) found marker genes for every {gb} group"
        if fcsv.exists():
            mk = pd.read_csv(fcsv, dtype={"cluster": str})
            tops = [f"{c}: {', '.join(g['gene'].head(3).astype(str))}" for c, g in list(mk.groupby("cluster", sort=False))[:4]]
            t += "; top genes included " + "; ".join(tops)
        res.append(t + f" {ref('markers')}.")
    res = [x.replace(" ().", ".") for x in res]
    summary = (f"This figure shows {auto_title(figs)[:1].lower() + auto_title(figs)[1:]}. " if figs else "") + " ".join(keys[:3])
    return dict(summary=summary.strip(), key_findings=keys, results=" ".join(res))


def legend(p, figs, letters=None):
    letters = letters or [chr(65 + i) for i in range(len(figs))]
    return " ".join(f"({L}) {_panel_text(p, f)}" for L, f in zip(letters, figs))


def _grid(n, ncols=None):
    c = int(ncols) if ncols else (1 if n == 1 else 2 if n in (2, 4) else 3)
    c = max(1, min(c, n)); return c, math.ceil(n / c)


# Layout of a multi-panel figure, as a journal wants it: one final width, panels in a row the same height (each keeps its shape), white
# margins trimmed, text in every panel the same printed size, panel letters styled. Every option can be changed in both apps.
LAYOUT = dict(width_mm=180, rows="", text_pt=7, gap_mm=3, redraw=True, same_text=False,
              label_font="Arial", label_size=10, label_weight="bold", label_color="#000000", label_case="upper", label_pos="outside",
              label_dx=0.0, label_dy=0.0)
WIDTHS = ((89, "89 mm · one column"), (120, "120 mm · 1.5 columns"), (180, "180 mm · two columns (full page)"))
MM = 1 / 25.4
_ch = S.ch
LAYOUT_FIELDS = [   # the desktop app's form (the web page has the same options)
    dict(key="width_mm", label="Final width", type="choice", default=180, choices=[[89, "89 mm · one column"], [120, "120 mm · 1.5 columns"], [180, "180 mm · two columns"]]),
    dict(key="rows", label="Rows (optional)", type="text", default="", help="Empty = automatic, or e.g. AB/CDE."),
    dict(key="text_pt", label="Text in panels (pt)", type="float", default=7, min=4, max=14, step=0.5),
    dict(key="gap_mm", label="Space between panels (mm)", type="float", default=3, min=0, max=20, step=0.5),
    dict(key="redraw", label="Draw panels again at the final size", type="bool", default=True),
    dict(key="same_text", label="Exactly the same text size in every panel", type="bool", default=False),
    dict(key="label_case", label="Letters", type="choice", default="upper", choices=_ch(("upper", "A, B, C"), ("lower", "a, b, c"))),
    dict(key="label_font", label="Letter font", type="choice", default="Arial", choices=_ch("Arial", "Helvetica", "Calibri", "Times New Roman", "DejaVu Sans")),
    dict(key="label_size", label="Letter size (pt)", type="float", default=10, min=5, max=36, step=0.5),
    dict(key="label_weight", label="Letter weight", type="choice", default="bold", choices=_ch(("bold", "Bold"), ("normal", "Normal"))),
    dict(key="label_color", label="Letter colour", type="color", default="#000000"),
    dict(key="label_pos", label="Letter position", type="choice", default="outside", choices=_ch(("outside", "Above the panel (own space)"), ("inside", "On the panel corner"))),
    dict(key="label_dx", label="Letter offset → (mm)", type="float", default=0, min=-20, max=20, step=0.5),
    dict(key="label_dy", label="Letter offset ↓ (mm)", type="float", default=0, min=-20, max=20, step=0.5),
]


def layout_options(o=None):
    out = dict(LAYOUT)
    for k, v in (o or {}).items():
        if k in LAYOUT and v not in (None, ""):
            d = LAYOUT[k]
            try:
                out[k] = (str(v).lower() in ("1", "true", "yes", "on")) if isinstance(d, bool) and not isinstance(v, bool) else type(d)(v)
            except (TypeError, ValueError):
                pass
    return out


def _trim(im, pad=4):
    """Cut the white margin around a picture."""
    from PIL import Image, ImageChops
    bg = Image.new(im.mode, im.size, (255, 255, 255))
    box = ImageChops.difference(im, bg).convert("L").point(lambda x: 255 if x > 12 else 0).getbbox()
    if not box:
        return im
    l, t, r, b = box
    return im.crop((max(0, l - pad), max(0, t - pad), min(im.width, r + pad), min(im.height, b + pad)))


def _rows(n, aspects, ncols=None, rows=""):
    """Panel indices per row: typed rows ("AB/CD", "A/BCD") or automatic (a wide panel gets its own row)."""
    out, used = [], set()
    for part in [x for x in str(rows or "").upper().replace(",", "/").replace(";", "/").replace(" ", "").split("/") if x]:
        r = [ord(ch) - 65 for ch in part if "A" <= ch <= "Z" and ord(ch) - 65 < n and ord(ch) - 65 not in used]
        if r:
            out.append(r); used.update(r)
    rest = [i for i in range(n) if i not in used]
    if ncols:   # a fixed number per row
        c = int(ncols)
        return out + [rest[i:i + c] for i in range(0, len(rest), c)]
    # automatic: fill each row until its height gets close to the target (a tall narrow panel and a wide one share a row,
    # several small ones share another), like a justified photo layout
    target = 1 / 3.2   # row height as a share of the figure width
    cur = []
    for i in rest:
        if not cur:
            cur = [i]; continue
        h_now, h_add = 1 / sum(aspects[j] for j in cur), 1 / (sum(aspects[j] for j in cur) + aspects[i])
        if h_now <= target or abs(math.log(h_add / target)) > abs(math.log(h_now / target)):
            out.append(cur); cur = [i]
        else:
            cur.append(i)
    if cur:
        out.append(cur)
    return out


def _slots(rows, aspects, W, gap, c):
    """Justified rows: each row as wide as the figure, its panels the same height. A short last row is not blown up."""
    out = []
    for r in rows:
        a = [aspects[i] for i in r]
        h = (W - gap * (len(r) - 1)) / sum(a)
        if r is rows[-1] and len(rows) > 1:   # a short last row is not blown up to the full width
            h = min(h, max(x[1] for x in out))
        h = min(h, W / 1.5)
        out.append((r, h, [x * h for x in a]))
    return out


def _render(p, f, w_in, h_in, k, dpi):
    """Draw a saved figure again at its place in the final figure (k times larger, so its text prints at the chosen size)."""
    import io
    import matplotlib.pyplot as plt
    from PIL import Image
    from ..plots.figures import MAKERS, make
    if f.get("kind") not in MAKERS:
        raise KeyError(f["kind"])
    st = S.coerce_style(f.get("style") or p.style)
    want = w_in / h_in; ww, hh = w_in * k, h_in * k
    for _ in range(3):   # some plots size themselves from the width (e.g. one violin per metric): correct until the shape fits the slot
        s_ = dict(st, width=max(1.0, ww), height=max(1.0, hh), font=st.get("font") or "Arial")
        fig = make(p, f["kind"], f.get("args") or {}, s_)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight", pad_inches=0.02, facecolor="white"); plt.close(fig)
        buf.seek(0); im = Image.open(buf).convert("RGB")
        got = im.width / im.height
        if abs(got / want - 1) < 0.12:
            break
        ww = max(1.0, ww * want / got)
    return im


def compose(p, fig_ids, number=None, title="", ncols=None, legend_text=None, layout=None, texts=None):
    """Put saved figures together as one figure with panel letters A, B, C … Saved as figures/Figure_<n>.png and .pdf and added to the
    report list (one slide, its legend as the caption). Returns the figure record."""
    import matplotlib
    import matplotlib.pyplot as plt
    from PIL import Image
    o = layout_options(layout)
    figs_by_id = {f["id"]: f for f in p.figures}
    figs = [figs_by_id[i] for i in fig_ids if i in figs_by_id and figs_by_id[i].get("kind") != "composite"]
    figs = [f for f in figs if f["files"].get("png") and Path(f["files"]["png"]).exists()]
    if not figs:
        raise ValueError("Pick at least one saved figure for the panels.")
    if number is None:
        used = [int(f["id"].split("_")[1]) for f in p.figures if f.get("kind") == "composite" and f["id"].split("_")[-1].isdigit()]
        number = (max(used) + 1) if used else 1
    number = int(number)
    n = len(figs)
    letters = [chr(65 + i) for i in range(n)]
    shown = [L if o["label_case"] == "upper" else L.lower() for L in letters]
    W = max(40.0, float(o["width_mm"])) * MM; gap = max(0.0, float(o["gap_mm"])) * MM
    lab_h = (o["label_size"] * 1.25 / 72) if o["label_pos"] == "outside" else 0.0
    c, _ = _grid(n, ncols)
    # first pass: the shapes of the saved figures (white margins cut), to lay the rows out
    saved = [_trim(Image.open(f["files"]["png"]).convert("RGB")) for f in figs]
    aspects = [im.width / im.height for im in saved]
    rows = _rows(n, aspects, ncols, o["rows"])
    imgs = list(saved)
    if o["redraw"]:   # draw each panel again at its final size, so its text prints at the chosen size
        plan0 = [(i, w, h) for r, h, ws in _slots(rows, aspects, W, gap, c) for i, w in zip(r, ws)]
        ks = {}
        for i, w, h in plan0:
            st = S.coerce_style(figs[i].get("style") or p.style)
            k = float(st.get("font_size", 10)) / max(4.0, float(o["text_pt"]))
            # never squeeze a plot far below the size it was drawn at (its own layout would overlap): then its text prints smaller
            nat_w = Image.open(figs[i]["files"]["png"]).width / float(st.get("dpi", 300) or 300)
            ks[i] = max(k, 0.85 * nat_w / w)
        if o["same_text"]:   # one scale for all panels: the same text size everywhere (the smallest one any panel needs)
            ks = {i: max(ks.values()) for i in ks}
        for i, w, h in plan0:
            f = figs[i]; k = ks[i]
            if True:
                try:
                    imgs[i] = _trim(_render(p, f, w, h, k, max(100, int(320 / k))))
                except Exception as e:   # not redrawable (e.g. an old figure): use the saved picture
                    p.log(f"Panel {letters[i]}: kept the saved picture ({e})")
        aspects = [im.width / im.height for im in imgs]
        p.log("Panel shapes after redraw: " + ", ".join(f"{L} {a_:.2f}" for L, a_ in zip(letters, aspects)))
    # second pass: the real shapes, rows justified to the final width
    plan = _slots(rows, aspects, W, gap, c)
    H = sum(h + lab_h for _, h, _ in plan) + gap * (len(plan) - 1)
    rc = {"font.family": "sans-serif", "font.sans-serif": [o["label_font"], "Arial", "Helvetica", "DejaVu Sans"]}
    with matplotlib.rc_context(rc):
        fig = plt.figure(figsize=(W, H))
        y = 0.0
        for r, h, ws in plan:
            x = (W - (sum(ws) + gap * (len(r) - 1))) / 2   # a short row is centred
            for i, w in zip(r, ws):
                top = y + lab_h
                ax = fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H]); ax.imshow(imgs[i], aspect="auto", interpolation="lanczos"); ax.set_axis_off()
                lx = x + float(o["label_dx"]) * MM; ly = (y if o["label_pos"] == "outside" else top) + float(o["label_dy"]) * MM
                fig.text(lx / W, 1 - ly / H, shown[i], fontsize=o["label_size"], fontweight=o["label_weight"], color=o["label_color"],
                         family=o["label_font"], va="top", ha="left")
                x += w + gap
            y += lab_h + h + gap
        base = f"Figure_{number}"
        out = p.path("figures", base)
        files = {}
        for ext in ("png", "pdf"):
            fp = Path(f"{out}.{ext}"); fp.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(fp, dpi=300, facecolor="white", bbox_inches=None); files[ext] = str(fp)
        plt.close(fig)
    t = (title or "").strip() or auto_title(figs)
    leg = (legend_text or "").strip() or legend(p, figs, shown)
    wu = write_up(p, figs, shown, number)
    for k_, v_ in (texts or {}).items():
        if k_ in wu and v_:
            wu[k_] = [x.strip(" -•") for x in v_.splitlines() if x.strip()] if k_ == "key_findings" and isinstance(v_, str) else v_
    rec = dict(id=base, kind="composite", title=f"Figure {number}. {t}", short_title=t, caption=leg, files=files, panels=[f["id"] for f in figs],
               summary=wu["summary"], key_findings=wu["key_findings"], results=wu["results"], ncols=c, layout=o, size_mm=[round(W / MM), round(H / MM)], args={}, style={}, at=time.strftime("%Y-%m-%d %H:%M"))
    p.add_figure(rec)
    p.log(f"Made Figure {number} ({round(W / MM)} × {round(H / MM)} mm) with panels {', '.join(f'{L}={f['id']}' for L, f in zip(letters, figs))}")
    return rec


def add_write_up(doc, f, Pt):
    """Summary, Key findings and Results of a multi-panel figure, as in a manuscript draft (under the legend)."""
    last = None
    for head, body in (("Summary", f.get("summary")), ("Key findings", f.get("key_findings")), ("Results", f.get("results"))):
        if not body:
            continue
        h = doc.add_paragraph(); r = h.add_run(head); r.bold = True; r.font.size = Pt(10); h.paragraph_format.space_before = Pt(8)
        if isinstance(body, list):
            for b in body:
                last = doc.add_paragraph(str(b), style="List Bullet")
        else:
            last = doc.add_paragraph(str(body))
    return last


def set_texts(p, fid, d):
    """Replace the summary / key findings / results / legend of a multi-panel figure with the user's text."""
    f = next((x for x in p.figures if x["id"] == fid and x.get("kind") == "composite"), None)
    if f is None:
        raise KeyError(f"No multi-panel figure {fid}")
    for k in ("summary", "results", "caption"):
        if k in d and d[k] is not None:
            f[k] = str(d[k]).strip()
    if "key_findings" in d and d["key_findings"] is not None:
        v = d["key_findings"]
        f["key_findings"] = [x.strip(" -•") for x in (v.splitlines() if isinstance(v, str) else v) if str(x).strip()]
    p.add_figure(f)
    return f


def figures_pptx(p, fig_ids=None, name="Figures"):
    """Every multi-panel figure as one slide with its legend; summary, key findings and results in the speaker notes."""
    from . import build
    figs = _picked(p, fig_ids)
    return build(p, [f["id"] for f in figs], dict(title_slide=True, summary_slide=False, params_slide=False, marker_slides=False, file_name=name,
                                                  title=f"{p.name}: figures"), out=p.path("figures", f"{name}.pptx"))


def table_preview(path, n=200):
    """First rows of a table (CSV / TSV / TXT) for a preview: columns, rows as text, and the total number of rows."""
    import pandas as pd
    path = Path(path)
    if path.suffix.lower() not in (".csv", ".tsv", ".txt", ".tab"):
        raise ValueError("Only .csv, .tsv and .txt tables can be previewed.")
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(path, sep=sep, nrows=n, dtype=str, keep_default_na=False)
    with open(path, "rb") as fh:
        total = max(0, sum(1 for _ in fh) - 1)
    return dict(columns=[str(c) for c in df.columns], rows=df.astype(str).values.tolist(), n_rows=total)


def figures_docx(p, fig_ids=None, name="Figures", write=True):
    """One Word file with each multi-panel figure on its own page, manuscript style: the figure, then 'Figure N. Title.' in bold and its
    legend under it."""
    import importlib.util
    if importlib.util.find_spec("docx") is None:
        raise RuntimeError("python-docx is not installed.")
    from docx import Document
    from docx.enum.text import WD_BREAK, WD_ALIGN_PARAGRAPH
    from docx.shared import Inches, Pt
    figs = _picked(p, fig_ids)
    doc = Document()
    sec = doc.sections[0]; sec.left_margin = sec.right_margin = sec.top_margin = sec.bottom_margin = Inches(0.8)
    width = sec.page_width - sec.left_margin - sec.right_margin
    tall = sec.page_height - sec.top_margin - sec.bottom_margin - Inches(2.6)   # room left for the legend
    st = doc.styles["Normal"]; st.font.name = "Arial"; st.font.size = Pt(10)
    for i, f in enumerate(figs):
        from PIL import Image
        im = Image.open(f["files"]["png"]); w = width
        if w * im.height / im.width > tall:
            w = int(tall * im.width / im.height)
        doc.add_picture(f["files"]["png"], width=min(w, width))
        doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER   # the figure centred on the page; legend and text stay left-aligned
        para = doc.add_paragraph(); para.paragraph_format.space_before = Pt(8)
        t = f.get("title", ""); r = para.add_run(t if t.endswith(".") else t + "."); r.bold = True
        if f.get("caption"):
            para.add_run(" " + f["caption"])
        last = para
        if write:
            last = add_write_up(doc, f, Pt) or para
        if i < len(figs) - 1:
            last.add_run().add_break(WD_BREAK.PAGE)
    out = p.path("figures", f"{name}.docx"); Path(out).parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out))
    p.log(f"Wrote {out} ({len(figs)} figures, one per page)")
    return str(out)


def _picked(p, fig_ids=None):
    figs = [f for f in p.figures if (fig_ids is None and f.get("kind") == "composite") or (fig_ids is not None and f["id"] in fig_ids)]
    if fig_ids:
        order = {k: i for i, k in enumerate(fig_ids)}; figs.sort(key=lambda f: order.get(f["id"], 0))
    figs = [f for f in figs if f["files"].get("png") and Path(f["files"]["png"]).exists()]
    if not figs:
        raise ValueError("No multi-panel figures yet: make Figure 1 first.")
    return figs


def figures_pdf(p, fig_ids=None, name="Figures"):
    """One PDF with each figure on its own page: the figure, its title, its legend, then its summary, key findings and results.
    Text is set line by line at a fixed spacing and flows onto a new page when it does not fit."""
    import textwrap
    import matplotlib
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from PIL import Image
    figs = _picked(p, fig_ids)
    out = p.path("figures", f"{name}.pdf")
    W, H, L, B = 8.27, 11.69, 0.6, 0.6
    with matplotlib.rc_context({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"]}), PdfPages(out) as pdf:
        for f in figs:
            im = Image.open(f["files"]["png"]).convert("RGB")
            fig = plt.figure(figsize=(W, H)); y = H - B   # inches from the bottom

            def line(txt, size, bold=False, gap=1.4):
                nonlocal fig, y
                lh = size * gap / 72
                if y - lh < B:   # next page
                    pdf.savefig(fig); plt.close(fig); fig = plt.figure(figsize=(W, H)); y = H - B
                fig.text(L / W, y / H, txt, fontsize=size, fontweight="bold" if bold else "normal", va="top", color="black")
                y -= lh

            for t in textwrap.wrap(f.get("title", ""), 80):
                line(t, 13, True)
            y -= 0.08
            aw = W - 2 * L; ah = min(H * 0.6, aw * im.height / im.width)
            ax = fig.add_axes([L / W, (y - ah) / H, aw / W, ah / H]); ax.imshow(im); ax.set_axis_off()
            y -= ah + 0.15
            for t in textwrap.wrap(f.get("caption", ""), 118):
                line(t, 8.5)
            for head, body in (("Summary", f.get("summary")), ("Key findings", f.get("key_findings")), ("Results", f.get("results"))):
                if not body:
                    continue
                y -= 0.08; line(head, 9.5, True)
                for item in (body if isinstance(body, list) else [body]):
                    for i, t in enumerate(textwrap.wrap(("• " if isinstance(body, list) else "") + str(item), 112)):
                        line(("  " if i and isinstance(body, list) else "") + t, 8.5)
            pdf.savefig(fig); plt.close(fig)
    p.log(f"Wrote {out} ({len(figs)} pages)")
    return str(out)
