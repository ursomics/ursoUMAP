"""Colors, fonts and saving: the Plot-studio settings applied to matplotlib."""
from __future__ import annotations
import io
import logging
from pathlib import Path

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)   # fallback fonts that are not installed are skipped quietly

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
import numpy as np

SCANPY_20 = ["#1f77b4", "#ff7f0e", "#279e68", "#d62728", "#aa40fc", "#8c564b", "#e377c2", "#b5bd61", "#17becf", "#aec7e8",
             "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5", "#c49c94", "#f7b6d2", "#dbdb8d", "#9edae5", "#ad494a", "#8c6d31"]
GODSNOT_102 = ["#FFFF00", "#1CE6FF", "#FF34FF", "#FF4A46", "#008941", "#006FA6", "#A30059", "#FFDBE5", "#7A4900", "#0000A6", "#63FFAC",
               "#B79762", "#004D43", "#8FB0FF", "#997D87", "#5A0007", "#809693", "#6A3A4C", "#1B4400", "#4FC601", "#3B5DFF", "#4A3B53",
               "#FF2F80", "#61615A", "#BA0900", "#6B7900", "#00C2A0", "#FFAA92", "#FF90C9", "#B903AA", "#D16100", "#DDEFFF", "#000035",
               "#7B4F4B", "#A1C299", "#300018", "#0AA6D8", "#013349", "#00846F", "#372101", "#FFB500", "#C2FFED", "#A079BF", "#CC0744",
               "#C0B9B2", "#C2FF99", "#001E09", "#00489C", "#6F0062", "#0CBD66", "#EEC3FF", "#456D75", "#B77B68", "#7A87A1", "#788D66",
               "#885578", "#FAD09F", "#FF8A9A", "#D157A0", "#BEC459", "#456648", "#0086ED", "#886F4C", "#34362D", "#B4A8BD", "#00A6AA",
               "#452C2C", "#636375", "#A3C8C9", "#FF913F", "#938A81", "#575329", "#00FECF", "#B05B6F", "#8CD0FF", "#3B9700", "#04F757",
               "#C8A1A1", "#1E6E00", "#7900D7", "#A77500", "#6367A9", "#A05837", "#6B002C", "#772600", "#D790FF", "#9B9700", "#549E79",
               "#FFF69F", "#201625", "#72418F", "#BC23FF", "#99ADC0", "#3A2465", "#922329", "#5B4534", "#FDE8DC", "#404E55", "#0089A3",
               "#CB7E98", "#A4E804", "#324E72"]
OKABE = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000", "#999999"]
URSUS = ["#d19a66", "#8a5a2b", "#4f7cac", "#6aa84f", "#c0504d", "#8e7cc3", "#e2c08d", "#3d85c6", "#a64d79", "#76a5af", "#b45f06", "#93c47d",
         "#674ea7", "#e06666", "#45818e", "#bf9000"]


def palette(name, n):
    if name == "okabe":
        base = OKABE
    elif name == "ursus":
        base = URSUS
    elif name == "glasbey":
        base = GODSNOT_102
    elif name in ("tab20", "set1", "set2", "dark2", "paired"):
        cm = plt.get_cmap({"tab20": "tab20", "set1": "Set1", "set2": "Set2", "dark2": "Dark2", "paired": "Paired"}[name])
        base = [mcolors.to_hex(cm(i)) for i in range(cm.N)]
    else:  # scanpy default
        base = SCANPY_20 if n <= 20 else GODSNOT_102
    if n > len(base):
        base = base + [c for c in GODSNOT_102 if c not in base]
    return [base[i % len(base)] for i in range(n)]


def group_colors(style, groups, adata=None, key=None):
    """Colors for the groups: per-group choices from the style, then colors stored in adata.uns[key_colors], then the palette."""
    pal = palette(style.get("palette", "scanpy"), len(groups))
    stored = {}
    if adata is not None and key and f"{key}_colors" in adata.uns and style.get("palette", "scanpy") == "scanpy":
        cats = list(adata.obs[key].cat.categories) if str(adata.obs[key].dtype) == "category" else []
        stored = dict(zip(map(str, cats), adata.uns[f"{key}_colors"]))
    own = (style.get("colors") or {}).get(key or "", {})   # {obs column: {group: color}}
    own = own if isinstance(own, dict) else {}
    out = {}
    for i, g in enumerate(groups):
        g = str(g)
        c = own.get(g) if isinstance(own, dict) else None
        out[g] = c if isinstance(c, str) and c else stored.get(g, pal[i])
    return out


def cmap(name):
    if name == "reds":
        return mcolors.LinearSegmentedColormap.from_list("grey_red", ["#d9d9d9", "#fcbba1", "#fb6a4a", "#cb181d", "#67000d"])
    return plt.get_cmap(name)


def apply_rc(style):
    fs = float(style.get("font_size", 10))
    plt.rcParams.update({
        "font.size": fs, "axes.titlesize": fs * 1.15, "axes.labelsize": fs, "xtick.labelsize": fs * 0.9, "ytick.labelsize": fs * 0.9,
        "legend.fontsize": float(style.get("legend_size", 9)),
        "font.family": [style.get("font") or "Arial", "Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False,
        "figure.dpi": 100, "savefig.bbox": "tight", "axes.grid": False,
    })


def new_fig(style, w=None, h=None, nrows=1, ncols=1, **kw):
    apply_rc(style)
    fig, ax = plt.subplots(nrows, ncols, figsize=(w or style["width"], h or style["height"]), squeeze=False, **kw)
    return fig, ax


def lim(values, spec):
    """'p99' -> 99th percentile, '3' -> 3.0, '' -> None."""
    spec = str(spec or "").strip()
    if not spec:
        return None
    try:
        if spec.lower().startswith("p"):
            return float(np.nanpercentile(values, float(spec[1:])))
        return float(spec)
    except ValueError:
        return None


def save(fig, base: Path, style, formats=None):
    """Write the figure as PNG / PDF / SVG next to `base` (no suffix). Returns {fmt: path}."""
    base = Path(base); base.parent.mkdir(parents=True, exist_ok=True)
    out = {}
    for fmt in formats or style.get("fmt") or ["png"]:
        f = base.with_suffix("." + fmt)
        fig.savefig(f, dpi=int(style.get("dpi", 300)), transparent=bool(style.get("transparent")), bbox_inches="tight", pad_inches=0.05,
                    facecolor="none" if style.get("transparent") else "white")
        out[fmt] = str(f)
    return out


def png_bytes(fig, dpi=110, transparent=False):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight", pad_inches=0.05, transparent=transparent, facecolor="none" if transparent else "white")
    plt.close(fig)
    return buf.getvalue()
