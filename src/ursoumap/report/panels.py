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


def legend(p, figs, letters=None):
    letters = letters or [chr(65 + i) for i in range(len(figs))]
    return " ".join(f"({L}) {_panel_text(p, f)}" for L, f in zip(letters, figs))


def _grid(n, ncols=None):
    c = int(ncols) if ncols else (1 if n == 1 else 2 if n in (2, 4) else 3)
    c = max(1, min(c, n)); return c, math.ceil(n / c)


def compose(p, fig_ids, number=None, title="", ncols=None, legend_text=None):
    """Put saved figures together as one figure with panel letters A, B, C … Saved as figures/Figure_<n>.png and .pdf and added to the
    report list (one slide, its legend as the caption). Returns the figure record."""
    import matplotlib
    import matplotlib.pyplot as plt
    from PIL import Image
    figs_by_id = {f["id"]: f for f in p.figures}
    figs = [figs_by_id[i] for i in fig_ids if i in figs_by_id and figs_by_id[i].get("kind") != "composite"]
    figs = [f for f in figs if f["files"].get("png") and Path(f["files"]["png"]).exists()]
    if not figs:
        raise ValueError("Pick at least one saved figure for the panels.")
    if number is None:
        used = [int(f["id"].split("_")[1]) for f in p.figures if f.get("kind") == "composite" and f["id"].split("_")[-1].isdigit()]
        number = (max(used) + 1) if used else 1
    number = int(number)
    letters = [chr(65 + i) for i in range(len(figs))]
    c, r = _grid(len(figs), ncols)
    imgs = [Image.open(f["files"]["png"]).convert("RGB") for f in figs]
    W = 14.0; cw = W / c
    row_h = []
    for i in range(r):
        row = imgs[i * c:(i + 1) * c]
        row_h.append(max(cw * im.height / im.width for im in row))
    with matplotlib.rc_context({"font.family": "sans-serif"}):
        fig = plt.figure(figsize=(W, sum(row_h) + 0.2 * r))
        y = 1.0; H = sum(row_h) + 0.2 * r
        for i in range(r):
            h = (row_h[i] + 0.2) / H; y -= h
            for j, im in enumerate(imgs[i * c:(i + 1) * c]):
                k = i * c + j
                ax = fig.add_axes([j / c + 0.012, y, 1 / c - 0.015, h - 0.2 / H * 0.5]); ax.imshow(im); ax.set_axis_off()
                ax.set_anchor("NW")
                fig.text(j / c + 0.002, y + h - 0.004, letters[k], fontsize=20, fontweight="bold", va="top", ha="left")
        from ..project import slug
        base = f"Figure_{number}"
        out = p.path("figures", base)
        files = {}
        for ext, dpi in (("png", 200), ("pdf", 300)):
            fp = Path(f"{out}.{ext}"); fp.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(fp, dpi=dpi, facecolor="white"); files[ext] = str(fp)
        plt.close(fig)
    t = (title or "").strip() or auto_title(figs)
    leg = (legend_text or "").strip() or legend(p, figs, letters)
    rec = dict(id=base, kind="composite", title=f"Figure {number}. {t}", short_title=t, caption=leg, files=files, panels=[f["id"] for f in figs],
               ncols=c, args={}, style={}, at=time.strftime("%Y-%m-%d %H:%M"))
    p.add_figure(rec)
    p.log(f"Made Figure {number} with panels {', '.join(f'{L}={f['id']}' for L, f in zip(letters, figs))}")
    return rec


def figures_pdf(p, fig_ids=None, name="Figures"):
    """One PDF with each figure on its own page: the figure, its title and its legend under it."""
    import textwrap
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from PIL import Image
    figs = [f for f in p.figures if (fig_ids is None and f.get("kind") == "composite") or (fig_ids is not None and f["id"] in fig_ids)]
    if fig_ids:
        order = {k: i for i, k in enumerate(fig_ids)}; figs.sort(key=lambda f: order.get(f["id"], 0))
    figs = [f for f in figs if f["files"].get("png") and Path(f["files"]["png"]).exists()]
    if not figs:
        raise ValueError("No multi-panel figures yet: make Figure 1 first.")
    out = p.path("figures", f"{name}.pdf")
    with PdfPages(out) as pdf:
        for f in figs:
            im = Image.open(f["files"]["png"]).convert("RGB")
            fig = plt.figure(figsize=(8.27, 11.69))   # A4 portrait
            aw = 0.86; ah = min(0.62, aw * im.height / im.width * 8.27 / 11.69)
            fig.text(0.07, 0.96, f.get("title", ""), fontsize=13, fontweight="bold", va="top", wrap=True)
            ax = fig.add_axes([0.07, 0.92 - ah, aw, ah]); ax.imshow(im); ax.set_axis_off()
            leg = "\n".join(textwrap.wrap(f.get("caption", ""), 105))
            fig.text(0.07, 0.90 - ah, leg, fontsize=8.5, va="top", linespacing=1.4)
            pdf.savefig(fig); plt.close(fig)
    p.log(f"Wrote {out} ({len(figs)} pages)")
    return str(out)
