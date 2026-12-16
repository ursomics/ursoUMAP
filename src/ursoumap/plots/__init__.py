"""Plot studio: preview a figure, save it as PNG/PDF/SVG and remember it for the report."""
from __future__ import annotations
import copy, time

import matplotlib.pyplot as plt

from . import style as ST
from .figures import make, auto_title, caption, MAKERS
from .. import schema as S


def preview_png(p, kind, args=None, style=None, dpi=None):
    st = S.coerce_style(style if style is not None else p.style)
    fig = make(p, kind, args, st)
    w, h = fig.get_size_inches()
    d = dpi or max(60, min(130, int(900 / max(w, h, 1))))
    return ST.png_bytes(fig, dpi=d, transparent=bool(st.get("transparent")))


def save_figure(p, kind, args=None, style=None, name=None, title=None):
    """Make the figure, write it to <outdir>/figures/<name>.<fmt> and add it to the project's figure list."""
    from ..project import slug
    args = dict(args or {})
    st = S.coerce_style(style if style is not None else p.style)
    fig = make(p, kind, args, st)
    branch = f"{p.branch}_" if p.branch else ""
    base = name or slug(f"{branch}{kind}_" + "_".join(str(v) for k, v in sorted(args.items()) if v not in (None, "", [], {}) and k in (
        "basis", "color", "genes", "groupby", "split", "stage"))[:90])
    base = slug(base.replace("X_", ""))
    files = ST.save(fig, p.path("figures", base), st)
    # the report always needs a PNG, even if only PDF was asked for
    if "png" not in files:
        files["png"] = ST.save(fig, p.path("figures", "_png", base), dict(st, dpi=200), ["png"])["png"]
    plt.close(fig)
    rec = dict(id=base, kind=kind, title=title or auto_title(p, kind, args), caption=caption(p, kind, args), files=files,
               args=args, style=copy.deepcopy(st), at=time.strftime("%Y-%m-%d %H:%M"))
    p.add_figure(rec)
    p.log(f"Saved figure {base}: " + ", ".join(files))
    return rec


# the standard set made by "Make standard figures" (after a full run)
STANDARD = [
    ("qc_violin", dict(stage="before")), ("qc_scatter", dict(stage="before")), ("qc_violin", dict(stage="after")),
    ("doublet_hist", {}), ("hvg", {}), ("elbow", {}), ("embedding", dict(basis="X_pca", color="__clusters__")),
    ("cellcycle", {}), ("integration", {}), ("scib", {}), ("sweep", {}), ("clustree", {}),
    ("embedding", dict(basis="X_umap", color="__clusters__")), ("embedding", dict(basis="X_umap", color="__sample__")),
    ("dotplot", dict(groupby="__clusters__", n_genes=3)), ("marker_table", dict(groupby="__clusters__", n_genes=10)), ("composition", dict(groupby="__composition__")),
]


def standard_figures(p, log=None):
    made, skipped = [], []
    sk = p.params["data"].get("sample_key")
    from ..steps.cluster import clusters_key
    ck = clusters_key(p.adata)
    for kind, args in STANDARD:
        from ..steps.cluster import composition_key
        args = {k: (ck if v == "__clusters__" else composition_key(p) if v == "__composition__" else v) for k, v in args.items()}
        if args.get("color") == "__sample__":
            if not sk:
                continue
            args["color"] = sk
        try:
            made.append(save_figure(p, kind, args))
        except Exception as e:  # a step was skipped, e.g. no integration
            skipped.append(f"{kind}: {e}")
    if skipped:
        p.log("Not made (step not run): " + "; ".join(skipped))
    return made
