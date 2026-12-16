"""Every figure ursoUMAP can make. make(project, kind, args, style) -> matplotlib Figure.

args (all optional, depending on the kind): basis, color, genes (list), groupby, split, groups (list to highlight), stage (before/after),
ncols, n_genes, title.
"""
from __future__ import annotations
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import style as ST
from .. import schema as S

BASIS_LABEL = {"X_umap": "UMAP", "X_pca": "PC", "X_tsne": "tSNE", "X_harmony": "Harmony", "X_scVI": "scVI", "X_pacmap": "PaCMAP",
               "X_trimap": "TriMAP", "X_scvi_basis": "scVI"}


# ======================================================================================== helpers
def _basis_label(b, adata=None):
    """Axis name. obsm['X_umap'] (and the per-method pictures) hold whatever 2-D method step 5 used: UMAP, PaCMAP or TriMAP."""
    if b.startswith("X_umap"):
        if adata is None or b == "X_umap_bbknn":   # BBKNN has only a graph, so its picture is always a UMAP
            return "UMAP"
        from ..steps.core import embedding_name
        return embedding_name(adata)
    return BASIS_LABEL.get(b, b.replace("X_", ""))


def _auto_size(n):
    """Small dots for big atlases, bigger for small ones (area in points²)."""
    return float(np.clip(20000 / max(n, 1), 0.3, 4))


def gene_values(adata, gene, layer=None):
    if gene not in adata.var_names:
        raise KeyError(f"Gene '{gene}' is not in the data")
    i = adata.var_names.get_loc(gene)
    m = adata.layers[layer] if layer else adata.X
    col = m[:, i]
    return np.asarray(col.toarray()).ravel() if sp.issparse(col) else np.asarray(col).ravel()


def values(adata, key):
    """(values, kind) for an obs column or a gene. kind = 'cat' or 'num'."""
    if key in adata.obs:
        s = adata.obs[key]
        if str(s.dtype) in ("category", "object", "bool") or (s.dtype.kind in "iu" and s.nunique() <= 40 and key not in (
                "n_genes_by_counts", "total_counts", "n_counts", "n_genes")):
            s = s.astype(str) if str(s.dtype) != "category" else s
            return s, "cat"
        return s.values.astype(float), "num"
    return gene_values(adata, key), "num"


def _cats(adata, key, s):
    if str(adata.obs[key].dtype) == "category":
        return [str(c) for c in adata.obs[key].cat.categories if (s.astype(str) == str(c)).any()]
    from ..project import _natkey
    return sorted(pd.unique(s.astype(str)), key=_natkey)


def _axes_style(ax, style, basis, dims=(0, 1), adata=None):
    mode = style.get("axes", "arrows")
    lab = _basis_label(basis, adata)
    xl, yl = style.get("xlabel") or f"{lab}{dims[0] + 1}", style.get("ylabel") or f"{lab}{dims[1] + 1}"
    sx, sy = style.get("show_xlabel", True), style.get("show_ylabel", True)
    ax.set_aspect("auto")
    if mode in ("arrows", "none"):
        ax.set_aspect("equal", adjustable="datalim")
    if mode == "full":
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.set_xlabel(xl if sx else ""); ax.set_ylabel(yl if sy else "")
        return
    ax.set_xticks([]); ax.set_yticks([])
    if mode == "frame":
        for s_ in ax.spines.values():
            s_.set_visible(True); s_.set_linewidth(0.8)
        ax.set_xlabel(xl if sx else ""); ax.set_ylabel(yl if sy else "")
        return
    for s_ in ax.spines.values():
        s_.set_visible(False)
    if mode == "arrows":
        L = float(style.get("arrow_len", 0.12)); fs = float(style.get("font_size", 10))
        o = 0.02   # L-shaped key in the bottom-left corner
        kw = dict(xycoords="axes fraction", textcoords="axes fraction", arrowprops=dict(arrowstyle="-|>", lw=1.2, color="black", shrinkA=0, shrinkB=0,
                                                                                       mutation_scale=10))
        ax.annotate("", xy=(o + L, o), xytext=(o, o), **kw); ax.annotate("", xy=(o, o + L), xytext=(o, o), **kw)
        if sx:
            ax.text(o + 0.01, o - 0.025, xl, transform=ax.transAxes, ha="left", va="top", fontsize=fs)
        if sy:
            ax.text(o - 0.025, o + 0.01, yl, transform=ax.transAxes, ha="right", va="bottom", rotation=90, fontsize=fs)


def _scatter(ax, xy, c, style, size, order=None, cmap=None, vmin=None, vmax=None, rasterized=True, **kw):
    if order is not None:
        xy = xy[order]; c = c[order] if isinstance(c, np.ndarray) and len(c) == len(order) else c
    a = float(style.get("alpha", 1.0))
    edge = dict(edgecolors=style.get("edge_color", "#000000"), linewidths=float(style.get("edge_width", 0.2))) if style.get("edge") else dict(linewidths=0, edgecolors="none")
    if style.get("outline"):
        # every cell as a big black dot, then a slightly smaller white dot: only the outer rim stays, tracing the whole cloud
        oc = style.get("outline_color", "#000000"); r = np.sqrt(size)
        ax.scatter(xy[:, 0], xy[:, 1], s=(r + 1.3) ** 2, c=oc, linewidths=0, rasterized=rasterized, zorder=0)
        ax.scatter(xy[:, 0], xy[:, 1], s=(r + 0.8) ** 2, c="white", linewidths=0, rasterized=rasterized, zorder=0)
    return ax.scatter(xy[:, 0], xy[:, 1], s=size, c=c, alpha=a, cmap=cmap, vmin=vmin, vmax=vmax, rasterized=rasterized, plotnonfinite=True, **edge, **kw)


def _title(ax, style, auto):
    if not style.get("show_title", True):
        return
    ax.set_title(style.get("title") or auto, loc="center")


def _legend(ax, fig, cats, colors, style, counts=None, title=None):
    mode = style.get("legend", "right")
    if mode in ("right", "both"):
        handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=colors[c], markersize=7, markeredgewidth=0,
                          label=f"{c} ({counts.get(c, 0):,})" if (counts is not None and style.get("show_counts")) else c) for c in cats]
        nc = int(style.get("legend_cols") or 0) or (1 if len(cats) <= 14 else 2 if len(cats) <= 30 else 3)
        ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, ncol=nc, handletextpad=0.2, columnspacing=0.8,
                  borderaxespad=0.2, fontsize=float(style.get("legend_size", 9)), title=title,
                  title_fontsize=float(style.get("legend_size", 9)) if title else None, alignment="left")


def _labels_on_data(ax, xy, s, cats, style):
    """One label per group at the median of its cells; optionally pushed apart with gray leader lines (adjustText)."""
    if style.get("legend", "right") not in ("on data", "both"):
        return
    fx = [pe.withStroke(linewidth=3, foreground="white")] if style.get("label_outline", True) else None
    mn = int(style.get("label_min_cells", 10) or 0)
    texts = []
    for c in cats:
        m = (s == c)
        if m.sum() == 0 or m.sum() < mn:
            continue
        x, y = np.median(xy[m, 0]), np.median(xy[m, 1])
        texts.append(ax.text(x, y, c, ha="center", va="center", fontsize=float(style.get("legend_size", 9)),
                             fontweight="bold" if style.get("label_bold") else "normal", path_effects=fx, zorder=5))
    if style.get("repel", True) and len(texts) > 1:
        try:
            from adjustText import adjust_text
        except ImportError:
            return
        sub = np.random.default_rng(0).choice(len(xy), min(len(xy), 300), replace=False)
        adjust_text(texts, x=xy[sub, 0], y=xy[sub, 1], ax=ax, expand=(1.2, 1.5), force_text=(0.6, 1.0), force_static=(0.2, 0.4),
                    iter_lim=150, arrowprops=dict(arrowstyle="-", lw=0.6, color="#555555"))


def _total(ax, n, style):
    if style.get("show_total", True):
        ax.text(1.0, -0.005, f"{n:,} cells", transform=ax.transAxes, ha="right", va="top", fontsize=float(style.get("font_size", 10)) * 0.9)


# ======================================================================================== embedding / feature
def embedding(p, args, style, ax=None, fig=None, adata=None, basis=None, color=None, title=None, legend=True, total=None):
    adata = adata if adata is not None else p.adata
    basis = basis or args.get("basis") or ("X_umap" if "X_umap" in adata.obsm else "X_pca")
    from ..steps.cluster import clusters_key
    ck = clusters_key(adata)
    color = color if color is not None else args.get("color") or (ck if ck in adata.obs else None)
    if basis not in adata.obsm:
        raise KeyError(f"No '{basis}' embedding yet. Run PCA & UMAP first.")
    dims = args.get("dims") or (0, 1)
    xy = np.asarray(adata.obsm[basis])[:, list(dims)]
    standalone = fig is None
    if fig is None:
        fig, axs = ST.new_fig(style); ax = axs[0, 0]
    size = float(style.get("point_size") or 0) or _auto_size(adata.n_obs)
    rng = np.random.default_rng(0)
    rast = bool(style.get("rasterize", True))
    if color is None:
        _scatter(ax, xy, "#7f7f7f", style, size, rasterized=rast)
    else:
        v, kind = values(adata, color)
        if kind == "cat":
            s = np.asarray(v.astype(str))
            cats = _cats(adata, color, v) if color in adata.obs else sorted(set(s))
            cols = ST.group_colors(style, cats, adata, color)
            hl = [str(g) for g in (args.get("groups") or [])]
            c = np.array([cols[x] if (not hl or x in hl) else style.get("na_color", "#d9d9d9") for x in s], dtype=object)
            if style.get("order", "random") == "random":
                order = rng.permutation(len(s))
            else:
                rank = {k: i for i, k in enumerate(cats)}
                order = np.argsort([rank.get(x, -1) for x in s], kind="stable")
            if hl:  # highlighted groups on top
                order = order[np.argsort([x in hl for x in s[order]], kind="stable")]
            _scatter(ax, xy, c, style, size, order=order, rasterized=rast)
            shown = [x for x in cats if not hl or x in hl]
            if legend:
                counts = pd.Series(s).value_counts().to_dict()
                _legend(ax, fig, shown, cols, style, counts)
            _labels_on_data(ax, xy, s, shown, style)
        else:
            v = np.asarray(v, float)
            vmax = ST.lim(v, style.get("vmax", "p99")); vmin = ST.lim(v, style.get("vmin", ""))
            order = np.argsort(v, kind="stable") if style.get("order", "value") in ("value", "random") else None
            sc_ = _scatter(ax, xy, v, style, size, order=order, cmap=ST.cmap(style.get("cmap", "reds")), vmin=vmin, vmax=vmax, rasterized=rast)
            if legend and style.get("legend", "right") != "none":
                cb = fig.colorbar(sc_, ax=ax, fraction=0.04, pad=0.02, aspect=25); cb.outline.set_visible(False)
                cb.ax.tick_params(labelsize=float(style.get("legend_size", 9)))
    _axes_style(ax, style, basis, dims, adata)
    if total if total is not None else standalone:   # "N cells" only on single-panel figures
        _total(ax, adata.n_obs, style)
    _title(ax, style, title if title is not None else (color or _basis_label(basis, adata)))
    return fig


def feature(p, args, style):
    genes = [g for g in (args.get("genes") or []) if g]
    if not genes:
        raise ValueError("Type one or more genes.")
    adata = p.adata
    basis = args.get("basis") or "X_umap"
    split = args.get("split") or ""
    missing = [g for g in genes if g not in adata.var_names and g not in adata.obs]
    if missing:
        raise KeyError("Not found: " + ", ".join(missing))
    if split and split in adata.obs:
        groups = _cats(adata, split, adata.obs[split].astype(str))
        nr, nc = len(genes), len(groups)
        fig, axs = ST.new_fig(style, w=style["width"] * nc * 0.75, h=style["height"] * nr * 0.75, nrows=nr, ncols=nc)
        for i, g in enumerate(genes):
            v = gene_values(adata, g) if g in adata.var_names else adata.obs[g].values.astype(float)
            vmax = ST.lim(v, style.get("vmax", "p99"))
            for j, grp in enumerate(groups):
                sub = adata[(adata.obs[split].astype(str) == grp).values]
                st = dict(style, vmax=str(vmax) if vmax is not None else "", show_title=False)
                embedding(p, dict(basis=basis), st, ax=axs[i, j], fig=fig, adata=sub, color=g, legend=(j == nc - 1))
                axs[i, j].set_title(f"{g} · {grp}" if i == 0 or True else "")
        fig.tight_layout()
        return fig
    n = len(genes)
    nc = int(args.get("ncols") or min(n, 3)); nr = math.ceil(n / nc)
    fig, axs = ST.new_fig(style, w=style["width"] * nc * (0.8 if n > 1 else 1), h=style["height"] * nr * (0.8 if n > 1 else 1), nrows=nr, ncols=nc)
    for k, g in enumerate(genes):
        ax = axs[k // nc, k % nc]
        embedding(p, dict(basis=basis), dict(style, title=style.get("title") if n == 1 else ""), ax=ax, fig=fig, color=g, title=g, total=(n == 1))
    for k in range(n, nr * nc):
        axs[k // nc, k % nc].set_axis_off()
    fig.tight_layout()
    return fig


# ======================================================================================== QC
QC_COLS = [("n_genes_by_counts", "Genes per cell"), ("total_counts", "Counts per cell"), ("pct_counts_mt", "% mitochondrial"),
           ("pct_counts_ribo", "% ribosomal"), ("pct_counts_hb", "% hemoglobin")]


def _qc_frame(p, stage):
    sk = p.params["data"].get("sample_key")
    f = p.outdir / "tables" / "qc_all_cells.csv"
    if stage == "before" and f.exists():
        df = pd.read_csv(f, index_col=0)
    else:
        if "n_genes_by_counts" not in p.adata.obs:
            from ..steps.core import qc_metrics
            qc_metrics(p.adata)
        df = p.adata.obs.copy()
    return df, (sk if sk and sk in df else None)


def qc_violin(p, args, style):
    stage = args.get("stage", "before")
    df, sk = _qc_frame(p, stage)
    gb = args.get("groupby") or sk
    cols = [c for c in QC_COLS if c[0] in df]
    groups = sorted(df[gb].astype(str).unique()) if gb else ["all"]
    colors = ST.group_colors(style, groups, p.adata if gb in getattr(p.adata, "obs", {}) else None, gb)
    fig, axs = ST.new_fig(style, w=style["width"] * max(1.0, 0.35 * len(cols) * max(1, len(groups)) ** 0.5), h=style["height"] * 0.8, ncols=len(cols))
    ps = float(style.get("point_size") or 0) or 0.6; al = float(style.get("alpha", 1.0)); rast = bool(style.get("rasterize", True))
    thr = {}
    try:
        thr = json.loads(p.adata.uns.get("urso", {}).get("qc_thresholds", "{}")) if stage == "before" else {}
    except Exception:
        pass
    for k, (c, lab) in enumerate(cols):
        ax = axs[0, k]
        data = [df.loc[df[gb].astype(str) == g, c].values if gb else df[c].values for g in groups]
        parts = ax.violinplot([d if len(d) else [0] for d in data], showextrema=False, widths=0.8)
        for b, g in zip(parts["bodies"], groups):
            b.set_facecolor(colors[g]); b.set_alpha(0.75 * al); b.set_edgecolor("none")
        rng = np.random.default_rng(0)
        for i, d in enumerate(data):
            if len(d) > 4000:
                d = rng.choice(d, 4000, replace=False)
            ax.scatter(i + 1 + rng.uniform(-0.25, 0.25, len(d)), d, s=ps, c="black", alpha=0.35 * al, linewidths=0, rasterized=rast)
        if stage == "before" and "qc_pass" in df and (~df["qc_pass"].astype(bool)).any():
            for i, g in enumerate(groups):
                d = df[(df[gb].astype(str) == g) if gb else slice(None)]
                for key in ([c, "log1p_" + c] if c in ("n_genes_by_counts", "total_counts") else [c]):
                    t = thr.get(g, thr.get("all", {})).get(key if key in thr.get(g, thr.get("all", {})) else c)
                    if t:
                        for val in t:
                            if val:
                                ax.hlines(val, i + 0.6, i + 1.4, colors="#c53030", linestyles="--", linewidth=1)
                        break
        ax.set_xticks(range(1, len(groups) + 1)); ax.set_xticklabels(groups, rotation=45 if len(groups) > 3 else 0, ha="right" if len(groups) > 3 else "center")
        ax.set_title(lab, fontsize=float(style.get("font_size", 10))); ax.set_ylabel(lab)
        if gb:
            ax.set_xlabel(gb)
        if c == "total_counts":
            ax.set_yscale("log")
    if style.get("show_title", True):
        fig.suptitle(style.get("title") or f"QC metrics, {'before' if stage == 'before' else 'after'} filtering ({len(df):,} cells)", y=1.02)
    fig.tight_layout()
    return fig


def qc_scatter(p, args, style):
    stage = args.get("stage", "before")
    df, sk = _qc_frame(p, stage)
    fig, axs = ST.new_fig(style)
    ax = axs[0, 0]
    v = df["pct_counts_mt"].values
    order = np.argsort(v); rast = bool(style.get("rasterize", True))
    sc_ = ax.scatter(df["total_counts"].values[order], df["n_genes_by_counts"].values[order], c=v[order], s=float(style.get("point_size") or 0) or 3,
                     alpha=float(style.get("alpha", 1.0)), cmap=ST.cmap(style.get("cmap", "reds")), linewidths=0, rasterized=rast,
                     vmax=ST.lim(v, style.get("vmax", "p99")), vmin=ST.lim(v, style.get("vmin", "")))
    if stage == "before" and "qc_pass" in df:
        bad = ~df["qc_pass"].astype(bool).values
        ax.scatter(df["total_counts"].values[bad], df["n_genes_by_counts"].values[bad], s=8, facecolors="none", edgecolors="#c53030", linewidths=0.5,
                   rasterized=rast, label=f"removed by QC ({bad.sum():,})")
        ax.legend(frameon=False, loc="lower right")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Counts per cell"); ax.set_ylabel("Genes per cell")
    cb = fig.colorbar(sc_, ax=ax, fraction=0.05, pad=0.02); cb.set_label("% mitochondrial"); cb.outline.set_visible(False)
    _title(ax, style, f"Counts vs genes, {stage} filtering ({len(df):,} cells)")
    return fig


def doublet_hist(p, args, style):
    a = p.adata
    if "doublet_score" not in a.obs:
        raise RuntimeError("Run doublet detection (step 3) with 'Remove predicted doublets' off, or look before removing.")
    fig, axs = ST.new_fig(style); ax = axs[0, 0]
    s = a.obs["doublet_score"].values
    ax.hist(s, bins=60, color=ST.palette(style.get("palette", "scanpy"), 1)[0])
    t = a.uns.get("urso", {}).get("scrublet_threshold")
    if t and t == t:
        ax.axvline(t, color="#c53030", ls="--", lw=1); ax.text(t, ax.get_ylim()[1] * 0.95, f" threshold {t:.2f}", color="#c53030", va="top")
    ax.set_xlabel("Doublet score"); ax.set_ylabel("Cells")
    _title(ax, style, "Doublet scores (cells kept)")
    return fig


def top_genes(p, args, style):
    a = p.adata
    n = int(args.get("n_genes") or 20)
    m = a.layers["counts"]
    tot = np.asarray(m.sum(1)).ravel(); tot[tot == 0] = 1
    frac = sp.diags(1 / tot) @ m if sp.issparse(m) else m / tot[:, None]
    mean = np.asarray(frac.mean(0)).ravel()
    top = np.argsort(mean)[::-1][:n]
    fig, axs = ST.new_fig(style, h=max(style["height"], n * 0.22)); ax = axs[0, 0]
    data = [100 * (np.asarray(frac[:, i].toarray()).ravel() if sp.issparse(frac) else frac[:, i]) for i in top]
    bp = ax.boxplot(data[::-1], vert=False, showfliers=False, patch_artist=True, widths=0.6)
    for b in bp["boxes"]:
        b.set_facecolor(ST.palette(style.get("palette", "scanpy"), 1)[0]); b.set_alpha(0.7)
    ax.set_yticks(range(1, n + 1)); ax.set_yticklabels(list(a.var_names[top][::-1])); ax.set_ylabel("Gene")
    ax.set_xlabel("% of counts per cell")
    _title(ax, style, f"Top {n} expressed genes")
    return fig


def hvg(p, args, style):
    a = p.adata
    if "highly_variable" not in a.var:
        raise RuntimeError("Run normalization (step 4) first.")
    v = a.var
    x = v["means"] if "means" in v else np.asarray(a.X.mean(0)).ravel()
    y = next((v[c] for c in ("variances_norm", "dispersions_norm", "residual_variances", "deviance", "scran_bio") if c in v), None)
    ylab = {"deviance": "Deviance", "scran_bio": "Biological variance (scran)"}.get(next((c for c in ("variances_norm", "dispersions_norm", "residual_variances", "deviance", "scran_bio") if c in v), ""), "Normalized variance")
    fig, axs = ST.new_fig(style); ax = axs[0, 0]
    hv = v["highly_variable"].values; ps = float(style.get("point_size") or 0) or 3; al = float(style.get("alpha", 1.0)); rast = bool(style.get("rasterize", True))
    ax.scatter(np.asarray(x)[~hv], np.asarray(y)[~hv], s=ps, c="#bdbdbd", alpha=al, linewidths=0, rasterized=rast, label="other genes")
    ax.scatter(np.asarray(x)[hv], np.asarray(y)[hv], s=ps * 1.3, c="#cb181d", alpha=al, linewidths=0, rasterized=rast, label=f"variable ({hv.sum():,})")
    ax.set_xscale("log"); ax.set_xlabel("Mean expression"); ax.set_ylabel(ylab)
    if ylab == "Deviance":
        ax.set_yscale("log")
    n = int(args.get("n_genes") or 15)
    yy = np.asarray(y, float); idx = np.argsort(np.where(hv, yy, -np.inf))[::-1][:n]
    fx = [pe.withStroke(linewidth=2, foreground="white")]
    for i in idx:
        ax.text(np.asarray(x)[i], yy[i], a.var_names[i], fontsize=float(style.get("legend_size", 9)) * 0.8, path_effects=fx)
    ax.legend(frameon=False, markerscale=3)
    _title(ax, style, "Highly variable genes")
    return fig


def elbow(p, args, style):
    a = p.adata
    vr = np.asarray(a.uns["pca"]["variance_ratio"]) * 100
    u = a.uns.get("urso", {})
    fig, axs = ST.new_fig(style); ax = axs[0, 0]
    ax.plot(np.arange(1, len(vr) + 1), vr, "o-", ms=3.5, color="#4f4f4f", lw=1)
    sug, used = u.get("suggested_pcs"), u.get("n_pcs")
    if sug:
        ax.axvline(sug, color="#d19a66", ls="--", lw=1.2, label=f"suggested ({sug})")
    if used and used != sug:
        ax.axvline(used, color="#c53030", ls=":", lw=1.2, label=f"used ({used})")
    ax2 = ax.twinx(); ax2.plot(np.arange(1, len(vr) + 1), np.cumsum(vr), color="#4f7cac", lw=1, alpha=0.7)
    ax2.set_ylabel("Cumulative %", color="#4f7cac"); ax2.spines["right"].set_visible(True); ax2.spines["top"].set_visible(False)
    ax.set_xlabel("Principal component"); ax.set_ylabel("% variance explained")
    ax.legend(frameon=False, loc="center right")
    _title(ax, style, "PCA elbow plot")
    return fig


def pca_loadings(p, args, style):
    a = p.adata
    comps = args.get("components") or [1, 2, 3]
    n = int(args.get("n_genes") or 10)
    fig, axs = ST.new_fig(style, w=style["width"] * len(comps) * 0.6, ncols=len(comps))
    for k, c in enumerate(comps):
        ax = axs[0, k]; L = a.varm["PCs"][:, c - 1]
        idx = np.r_[np.argsort(L)[:n], np.argsort(L)[::-1][:n][::-1]]
        ax.barh(range(len(idx)), L[idx], color=["#4f7cac" if L[i] < 0 else "#c0504d" for i in idx])
        ax.set_yticks(range(len(idx))); ax.set_yticklabels(a.var_names[idx], fontsize=float(style.get("font_size", 10)) * 0.75)
        ax.set_title(f"PC{c}"); ax.axvline(0, color="black", lw=0.5); ax.set_xlabel("Loading")
        if k == 0:
            ax.set_ylabel("Gene")
    fig.tight_layout()
    return fig


def cellcycle(p, args, style):
    a = p.adata
    if "phase" not in a.obs:
        raise RuntimeError("Run cell-cycle scoring (step 6) first.")
    basis = args.get("basis") or "X_umap"
    has_before = "X_umap_before_regress" in a.obsm
    nc = 3 if has_before else 2
    fig, axs = ST.new_fig(style, w=style["width"] * nc * 0.8, h=style["height"] * 0.85, ncols=nc)
    ax = axs[0, 0]
    cols = {"G1": "#4f7cac", "S": "#e69f00", "G2M": "#c0504d"}
    for ph in ("G1", "S", "G2M"):
        m = (a.obs["phase"] == ph).values
        ax.scatter(a.obs["S_score"].values[m], a.obs["G2M_score"].values[m], s=float(style.get("point_size") or 0) or 3, c=cols[ph], label=ph,
                   alpha=float(style.get("alpha", 1.0)), linewidths=0, rasterized=bool(style.get("rasterize", True)))
    ax.set_xlabel("S score"); ax.set_ylabel("G2M score"); ax.set_title("Scores")
    if style.get("legend", "right") != "none":
        ax.legend(frameon=False, markerscale=3)
    st = dict(style, colors={"phase": cols}, legend=style.get("legend", "right"))
    if has_before:
        embedding(p, dict(basis="X_umap_before_regress"), dict(st, legend="none"), ax=axs[0, 1], fig=fig, color="phase", title="Phase, before regression")
        embedding(p, dict(basis=basis), st, ax=axs[0, 2], fig=fig, color="phase", title="Phase, after regression")
    else:
        embedding(p, dict(basis=basis), st, ax=axs[0, 1], fig=fig, color="phase", title="Phase")
    fig.tight_layout()
    return fig


# ======================================================================================== integration
def integration(p, args, style):
    a = p.adata
    from ..steps.integrate import LABEL
    keys = [k for k in ("X_umap_pca", "X_umap_harmony", "X_umap_scVI", "X_umap_scANVI", "X_umap_scanorama", "X_umap_fastmnn", "X_umap_seurat_rpca",
                         "X_umap_seurat_cca", "X_umap_bbknn", "X_umap_harmony_seurat") if k in a.obsm]
    if len(keys) < 2:
        raise RuntimeError("Run integration (step 7) first.")
    color = args.get("color") or a.uns.get("urso", {}).get("batch_key") or p.params["data"].get("sample_key")
    colors2 = [color] + ([args["color2"]] if args.get("color2") else [])
    nr = len(colors2)
    nc = min(len(keys), 5); per = math.ceil(len(keys) / nc)   # at most 5 panels per row; each color gets its own block of rows
    fig, axs = ST.new_fig(style, w=style["width"] * nc * 0.75, h=style["height"] * nr * per * 0.75, nrows=nr * per, ncols=nc)
    for i, col in enumerate(colors2):
        for j, k in enumerate(keys):
            emb = "X_" + k[len("X_umap_"):]
            lg = style.get("legend", "right"); lg = lg if j == len(keys) - 1 else ("on data" if lg in ("on data", "both") else "none")
            embedding(p, dict(basis=k), dict(style, legend=lg), ax=axs[i * per + j // nc, j % nc], fig=fig, color=col,
                      title=f"{LABEL.get(emb, emb)}" + (f" · {col}" if nr > 1 else ""))
        for j in range(len(keys), per * nc):
            axs[i * per + j // nc, j % nc].set_axis_off()
    fig.tight_layout()
    return fig


SCIB_BIO = ("Isolated labels", "KMeans NMI", "KMeans ARI", "Silhouette label", "cLISI", "Leiden NMI", "Leiden ARI")   # scib-metrics bio conservation


def scib(p, args, style):
    f = p.outdir / "tables" / "scib_benchmark.csv"
    if not f.exists():
        raise RuntimeError("Run integration with the scIB benchmark on (step 7) first.")
    from ..steps.integrate import LABEL
    from ..steps.integrate import GRAPH_ONLY
    df = pd.read_csv(f, index_col=0)
    agg = [c for c in ("Batch correction", "Bio conservation", "Total") if c in df]
    met = [c for c in df.columns if c not in agg]
    bio = [c for c in met if c in SCIB_BIO]; met = bio + [c for c in met if c not in SCIB_BIO]   # bio metrics first, then batch
    key = style.get("legend", "right") != "none"   # colour key, group labels and a short caption (on unless the legend is off)
    part = df.index.isin(list(GRAPH_ONLY))   # graph-only methods (BBKNN): partial scores, listed last
    df = pd.concat([df[~part].sort_values("Total", ascending=False), df[part]])
    cols = met + agg
    fig, axs = ST.new_fig(style, w=max(style["width"], 0.75 * len(cols) + 2.2), h=max(style["height"] * 0.6, 0.5 * len(df) + 1.4 + (1.1 if key else 0))); ax = axs[0, 0]
    ax.set_xlim(-0.5, len(cols) - 0.5); ax.set_ylim(len(df) - 0.5, -0.9)
    cm = plt.get_cmap("YlGnBu")
    for j, c in enumerate(cols):
        v = df[c].astype(float).values
        lo, hi = np.nanmin(v), np.nanmax(v)
        for i, x in enumerate(v):
            if not np.isfinite(x):
                ax.text(j, i, "–", ha="center", va="center", fontsize=9, color="#999"); continue
            z = 0.5 if hi == lo else (x - lo) / (hi - lo)
            if c in agg:
                fill = cm(0.35 + 0.6 * z)
                ax.barh(i, 0.9 * x, left=j - 0.45, height=0.55, color=fill)
                light = 0.299 * fill[0] + 0.587 * fill[1] + 0.114 * fill[2]   # text colour from the fill's lightness
                inside = 0.9 * x >= 0.32   # number fits on the bar; otherwise it sits on the white background
                ax.text(j - 0.4, i, f"{x:.2f}", va="center", ha="left", fontsize=8, color="white" if inside and light < 0.5 else "black")
            else:
                ax.scatter(j, i, s=520, color=cm(0.15 + 0.8 * z), edgecolors="none")
                ax.text(j, i, f"{x:.2f}", ha="center", va="center", fontsize=7, color="white" if z > 0.55 else "black")
        ax.text(j, -0.75, c, rotation=40, ha="left", va="bottom", fontsize=8)
    ax.set_yticks(range(len(df))); ax.set_yticklabels([LABEL.get(i, i) + (" · partial" if i in GRAPH_ONLY else "") for i in df.index])
    ax.set_xticks([]); [s_.set_visible(False) for s_ in ax.spines.values()]
    ax.axvline(len(met) - 0.5, color="#999", lw=0.6)
    pad = 60
    if key:
        nb = len(bio)
        from matplotlib.transforms import offset_copy
        tr = offset_copy(ax.get_xaxis_transform(), fig=fig, y=72, units="points")   # a fixed distance above the column names
        for a0, a1, name, col in ((0, nb, "Bio conservation", "#2c7fb8"), (nb, len(met), "Batch correction", "#41b6c4"), (len(met), len(cols), "Aggregate scores", "#555555")):
            if a1 > a0:
                ax.plot([a0 - 0.4, a1 - 0.6], [1, 1], transform=tr, color=col, lw=2, clip_on=False, solid_capstyle="butt")
                ax.text((a0 + a1 - 1) / 2, 1, name, transform=offset_copy(tr, fig=fig, y=3, units="points"), ha="center", va="bottom",
                        fontsize=8.5, color=col, weight="bold")
        pad = 98
        cap = (f"Rows ranked by Total (best first). Bio conservation: keeps cell types apart ({nb} metrics). Batch correction: mixes samples "
               f"({len(met) - nb} metrics). Total = 0.6 × Bio + 0.4 × Batch. Circles: single metrics; bars: aggregate scores (length = score, 0–1). "
               "Colours compare methods within each column: darker = better there.")
        fig.text(0.02, 0.05 / fig.get_figheight(), cap, ha="left", va="bottom", fontsize=7.5, color="#444", wrap=True)
        H = fig.get_figheight(); b = min(0.3, 1.05 / H)
        fig.subplots_adjust(bottom=b)
        cax = fig.add_axes([0.70, 0.55 / H, 0.2, 0.15 / H])
        cax.imshow(np.linspace(0.15, 0.95, 256)[None, :], aspect="auto", cmap=cm, vmin=0, vmax=1)
        cax.set_xticks([0, 255]); cax.set_xticklabels(["worse", "better"], fontsize=7); cax.set_yticks([])
        cax.set_title("within each column", fontsize=7, pad=2)
        for s_ in cax.spines.values():
            s_.set_visible(False)
    if style.get("show_title", True):
        ax.set_title(style.get("title") or "scIB integration benchmark", pad=pad)
    return fig


# ======================================================================================== clustering
def _ck(p):
    from ..steps.cluster import clusters_key
    return clusters_key(getattr(p, "adata", None))


def _sweep_df(p):
    f = p.outdir / "tables" / "resolution_sweep.csv"
    if not f.exists() or not len(p.adata.uns.get("urso", {}).get("resolutions", [])):
        raise RuntimeError("No resolution sweep: it is made by Leiden or Louvain (step 8).")
    return pd.read_csv(f)


def sweep(p, args, style):
    df = _sweep_df(p)
    u = p.adata.uns.get("urso", {})
    fig, axs = ST.new_fig(style, w=style["width"] * 1.2, h=style["height"] * 1.1, nrows=3, sharex=True)
    r = df["resolution"]
    axs[0, 0].plot(r, df["n_clusters"], "o-", color="#4f4f4f", ms=4); axs[0, 0].set_ylabel("Clusters")
    axs[1, 0].plot(r, df["silhouette"], "o-", color="#4f7cac", ms=4); axs[1, 0].set_ylabel("Silhouette")
    axs[2, 0].plot(r, df["ari_prev"], "o-", color="#6aa84f", ms=4); axs[2, 0].set_ylabel("ARI vs previous"); axs[2, 0].set_ylim(0, 1.05)
    axs[2, 0].set_xlabel("Resolution")
    for ax in axs[:, 0]:
        if u.get("suggested_resolution") is not None:
            ax.axvline(u["suggested_resolution"], color="#d19a66", ls="--", lw=1)
        if u.get("resolution") is not None and u.get("resolution") != u.get("suggested_resolution"):
            ax.axvline(u["resolution"], color="#c53030", ls=":", lw=1.2)
    _title(axs[0, 0], style, "Choosing a resolution  (dashed: suggested" + (", dotted: used)" if u.get("resolution") != u.get("suggested_resolution") else ")"))
    fig.tight_layout()
    return fig


def clustree(p, args, style):
    """Cluster tree: one row per resolution, one node per cluster (size = cells), edges = share of a cluster's cells from the row above."""
    a = p.adata
    from ..steps.cluster import rkey as _rkey, sweep_key
    rkey = lambda r: _rkey(r, sweep_key(a))
    res = [r for r in a.uns.get("urso", {}).get("resolutions", []) if rkey(r) in a.obs]
    maxn = int(args.get("max_res") or 12)
    if len(res) > maxn:
        step = math.ceil(len(res) / maxn); res = res[::step]
    if not res:
        raise RuntimeError("Run clustering (step 8) first.")
    fig, axs = ST.new_fig(style, w=max(style["width"], 7), h=max(style["height"], 0.55 * len(res) + 1)); ax = axs[0, 0]
    pos = {}
    N = a.n_obs
    for i, r in enumerate(res):
        lab = a.obs[rkey(r)].astype(str)
        cl = sorted(lab.unique(), key=lambda x: int(x) if x.isdigit() else x)
        # order children by the x position of their main parent, so lines cross less
        if i > 0:
            prev = a.obs[rkey(res[i - 1])].astype(str)
            def px(c):
                par = prev[lab == c].value_counts().index[0]
                return pos[(i - 1, par)][0]
            cl = sorted(cl, key=px)
        for k, c in enumerate(cl):
            pos[(i, c)] = ((k + 0.5) / len(cl), i)
        if i > 0:
            prev = a.obs[rkey(res[i - 1])].astype(str)
            ct = pd.crosstab(prev, lab)
            for c in ct.columns:
                tot = ct[c].sum()
                for par in ct.index:
                    w = ct.loc[par, c] / tot
                    if w >= 0.1:
                        x0, y0 = pos[(i - 1, par)]; x1, y1 = pos[(i, c)]
                        ax.plot([x0, x1], [y0, y1], color="#555", alpha=0.25 + 0.6 * w, lw=0.5 + 3 * w, zorder=1)
    cm = ST.cmap(style.get("cmap", "reds"))
    for (i, c), (x, y) in pos.items():
        n = (a.obs[rkey(res[i])].astype(str) == c).sum()
        ax.scatter(x, y, s=20 + 600 * n / N, color=cm(i / max(1, len(res) - 1)), edgecolors="white", linewidths=0.6, zorder=2)
        if len(pos) < 200:
            ax.text(x, y, c, ha="center", va="center", fontsize=6, color="white", zorder=3)
    ax.set_yticks(range(len(res))); ax.set_yticklabels([f"{r:g}" for r in res]); ax.set_ylabel("Resolution")
    ax.invert_yaxis(); ax.set_xticks([]); ax.spines["bottom"].set_visible(False)
    _title(ax, style, "Cluster tree")
    return fig


def umap_grid(p, args, style):
    a = p.adata
    from ..steps.cluster import rkey as _rkey, sweep_key
    rkey = lambda r: _rkey(r, sweep_key(a))
    res = [r for r in a.uns.get("urso", {}).get("resolutions", []) if rkey(r) in a.obs]
    pick = args.get("resolutions") or res
    if len(pick) > 12:
        step = math.ceil(len(pick) / 12); pick = pick[::step]
    nc = min(4, len(pick)); nr = math.ceil(len(pick) / nc)
    fig, axs = ST.new_fig(style, w=style["width"] * 0.55 * nc, h=style["height"] * 0.67 * nr, nrows=nr, ncols=nc)
    for k, r in enumerate(pick):
        ax = axs[k // nc, k % nc]
        embedding(p, dict(basis="X_umap"), dict(style, legend="none", title=""), ax=ax, fig=fig, color=rkey(r),
                  title=f"r = {r:g} · {a.obs[rkey(r)].nunique()} clusters", legend=False)
        _labels_on_data(ax, np.asarray(a.obsm["X_umap"]), a.obs[rkey(r)].astype(str).values, list(a.obs[rkey(r)].astype(str).unique()),
                        dict(style, legend="on data", repel=False))   # labels at each cluster's centre: pushing labels apart in every panel took minutes
    for k in range(len(pick), nr * nc):
        axs[k // nc, k % nc].set_axis_off()
    fig.tight_layout()
    return fig


# ======================================================================================== markers (Scanpy plotting functions)
def _marker_genes(p, args, groupby):
    genes = [g for g in (args.get("genes") or []) if g]
    if genes:
        miss = [g for g in genes if g not in p.adata.var_names]
        if miss:
            raise KeyError("Not found: " + ", ".join(miss))
        return genes
    n = int(args.get("n_genes") or 3)
    df = marker_df(p, groupby)
    out = {}
    for c, g in df.groupby("cluster", sort=False):
        out[str(c)] = [x for x in g["gene"].head(n)]
    return out


def marker_df(p, groupby=None):
    from ..project import slug
    gb = groupby or p.params["markers"].get("groupby") or _ck(p)
    f = p.outdir / "tables" / f"markers_{gb}.csv"
    if not f.exists():
        raise RuntimeError(f"No marker table for '{gb}'. Run markers (step 9) with Group by = {gb}.")
    return pd.read_csv(f, dtype={"cluster": str})


def _sc_plot(p, args, style, fn):
    import scanpy as sc
    ST.apply_rc(style)
    a = p.adata
    gb = args.get("groupby") or p.params["markers"].get("groupby") or _ck(p)
    genes = _marker_genes(p, args, gb)
    if isinstance(genes, dict):
        cats = [str(c) for c in a.obs[gb].cat.categories] if str(a.obs[gb].dtype) == "category" else list(genes)
        genes = {k: genes[k] for k in cats if k in genes and genes[k]}
        # drop genes repeated in several clusters (scanpy needs unique names inside a dict for dendrogram-free plots it is ok)
    a.obs[gb] = a.obs[gb].astype(str).astype("category") if str(a.obs[gb].dtype) != "category" else a.obs[gb]
    cats = list(a.obs[gb].cat.categories)
    a.uns[f"{gb}_colors"] = [ST.group_colors(style, cats, None, gb)[str(c)] for c in cats]
    kw = dict(groupby=gb, show=False)
    cm = ST.cmap(style.get("cmap", "reds")); fs = (style["width"] * 1.4, style["height"])
    if fn == "dotplot":
        obj = sc.pl.dotplot(a, genes, return_fig=True, cmap=cm, figsize=fs, standard_scale="var" if args.get("scale", True) else None, **kw)
    elif fn == "matrixplot":
        obj = sc.pl.matrixplot(a, genes, return_fig=True, cmap=cm, figsize=fs, standard_scale="var" if args.get("scale", True) else None, **kw)
    elif fn == "heatmap":
        flat = list(dict.fromkeys(g for v in (genes.values() if isinstance(genes, dict) else [genes]) for g in v))
        res = sc.pl.heatmap(a, genes if isinstance(genes, dict) else flat, cmap="RdBu_r" if args.get("scale", True) else cm,
                            standard_scale=None, vmin=-2 if args.get("scale", True) else None, vmax=2 if args.get("scale", True) else None,
                            layer=None, figsize=(style["width"] * 1.6, style["height"] * 1.2), swap_axes=True, show_gene_labels=True, **kw)
        fig = list(res.values())[0].figure if isinstance(res, dict) else plt.gcf()
        return fig
    elif fn == "violin":
        flat = genes if isinstance(genes, list) else list(dict.fromkeys(g for v in genes.values() for g in v))
        res = sc.pl.stacked_violin(a, flat, return_fig=True, cmap=cm, figsize=fs, **kw)
        obj = res
    obj.make_figure()
    fig = obj.fig
    w, h = fig.get_size_inches()
    return fig


def dotplot(p, args, style):
    return _sc_plot(p, args, style, "dotplot")


def matrixplot(p, args, style):
    return _sc_plot(p, args, style, "matrixplot")


def heatmap(p, args, style):
    import scanpy as sc
    a = p.adata
    if args.get("scale", True) and "_scaled_hvg" not in a.layers:
        pass
    return _sc_plot(p, args, style, "heatmap")


def violin(p, args, style):
    return _sc_plot(p, args, style, "violin")


def marker_table(p, args, style):
    gb = args.get("groupby") or p.params["markers"].get("groupby") or _ck(p)
    df = marker_df(p, gb)
    n = int(args.get("n_genes") or 10)
    from ..steps.cluster import top_table
    t = top_table(df, n)
    lab = p.labels.get(args.get("label_col", ""), {}).get("map", {}) if args.get("label_col") else {}
    fig, axs = ST.new_fig(style, w=style["width"] * max(1.0, (0.95 * len(t.columns) + 0.5) / 5.5),
                          h=style["height"] * max(0.5, (0.28 * (n + 1) + 0.6) / 4.5)); ax = axs[0, 0]
    ax.set_axis_off()
    hdr = [f"{c}\n{lab[c]}" if c in lab else str(c) for c in t.columns]
    tb = ax.table(cellText=t.values, colLabels=hdr, loc="center", cellLoc="center")
    tb.auto_set_font_size(False); tb.set_fontsize(float(style.get("font_size", 10)) * 0.75); tb.scale(1, 1.25)
    cols = ST.group_colors(style, list(t.columns), p.adata, gb)
    for (r, c), cell in tb.get_celld().items():
        cell.set_edgecolor("#dddddd")
        if r == 0:
            cell.set_facecolor(cols[str(t.columns[c])]); cell.set_text_props(color="white", weight="bold")
    _title(ax, style, f"Top {n} markers per {gb}")
    return fig


def composition(p, args, style):
    a = p.adata
    gb = args.get("groupby") or _ck(p)
    split = args.get("split") or p.params["data"].get("sample_key")
    if not split or split not in a.obs:
        raise ValueError("Choose a 'Split by' column (e.g. sample).")
    ct = pd.crosstab(a.obs[split].astype(str), a.obs[gb].astype(str))
    cats = _cats(a, gb, a.obs[gb]) if gb in a.obs else list(ct.columns)
    ct = ct.reindex(columns=[c for c in cats if c in ct.columns])
    frac = ct.div(ct.sum(axis=1), axis=0) * 100
    cols = ST.group_colors(style, list(frac.columns), a, gb)
    fig, axs = ST.new_fig(style); ax = axs[0, 0]
    left = np.zeros(len(frac))
    for c in frac.columns:
        ax.barh(frac.index, frac[c], left=left, color=cols[c], label=c, edgecolor="white", linewidth=0.3); left += frac[c].values
    from ..steps.cluster import COLUMN
    is_cl = gb in COLUMN.values() or gb == _ck(p) or gb.startswith(("leiden_r", "louvain_r"))   # clusters only, or a cell-type / label column
    ax.set_xlabel("% of clusters" if is_cl else "% of cells"); ax.set_ylabel(split); ax.set_xlim(0, 100); ax.invert_yaxis()
    lg = style.get("legend", "right")
    _legend(ax, fig, list(frac.columns), cols, dict(style, legend="none" if lg == "none" else "right"), ct.sum(axis=0).to_dict(), title=gb)
    _title(ax, style, f"Cluster per {split}" if is_cl else f"Cell composition per {split}")
    ct.to_csv(p.path("tables", f"composition_{gb}_by_{split}.csv"))
    return fig


MAKERS = dict(embedding=embedding, feature=feature, qc_violin=qc_violin, qc_scatter=qc_scatter, doublet_hist=doublet_hist, top_genes=top_genes,
              hvg=hvg, elbow=elbow, pca_loadings=pca_loadings, cellcycle=cellcycle, integration=integration, scib=scib, sweep=sweep,
              clustree=clustree, umap_grid=umap_grid, dotplot=dotplot, heatmap=heatmap, violin=violin, matrixplot=matrixplot,
              marker_table=marker_table, composition=composition)


def make(p, kind, args=None, style=None):
    if p.adata is None:
        raise RuntimeError("Open a data file first.")
    style = S.coerce_style(style if style is not None else p.style)
    fig = MAKERS[kind](p, dict(args or {}), style)
    _finish(fig, kind, style)
    if style.get("show_params") and kind in PARAMS_KINDS:
        _params_note(p, fig, kind, dict(args or {}), style)
    return fig


PARAMS_KINDS = {"embedding", "feature", "cellcycle", "integration", "umap_grid"}


def params_text(p, kind="embedding", args=None, items=None):
    """The settings that made an embedding picture, from the actual run (not the form): clustering, PCs, neighbors, UMAP min_dist / spread …"""
    import re
    a = p.adata; u = a.uns.get("urso", {}); args = args or {}
    items = items or ["clusters", "pcs", "neighbors", "min_dist", "spread", "basis"]
    rp = (p.done.get("reduce") or {}).get("params") or p.params["reduce"]
    imported = bool(u.get("imported"))
    out = []
    for it in items:
        if it == "clusters":
            from ..steps.cluster import METHODS
            col = str(args.get("color") or "") if kind == "embedding" else ""
            m_ = re.match(r"^(leiden|louvain)_r([0-9.]+)$", col)
            ck = _ck(p)
            if m_:   # a resolution of the sweep
                n = a.obs[col].nunique(); out.append(f"{METHODS[m_.group(1)]} r={float(m_.group(2)):g} · {n} clusters")
            elif ck in a.obs and kind != "umap_grid":
                m = u.get("cluster_method", "leiden")
                r = f" r={u['resolution']:g}" if u.get("resolution") is not None and m in ("leiden", "louvain") else ""
                out.append(f"{METHODS.get(m, m if m != 'imported' else ck)}{r} · {a.obs[ck].nunique()} clusters")
        elif it == "pcs" and u.get("n_pcs"):
            out.append(f"{u['n_pcs']} PCs")
        elif it == "neighbors" and not imported and rp.get("n_neighbors"):
            out.append(f"n_neighbors {rp['n_neighbors']}")
        elif it == "min_dist" and not imported and u.get("embedding", "umap") == "umap" and rp.get("min_dist") is not None:
            out.append(f"min_dist {rp['min_dist']:g}")
        elif it == "spread" and not imported and u.get("embedding", "umap") == "umap" and rp.get("spread") is not None:
            out.append(f"spread {rp['spread']:g}")
        elif it == "basis" and u.get("rep"):
            from ..steps.integrate import LABEL
            rep = u["rep"]; b = str(args.get("basis") or "")
            if b.startswith("X_umap_"):   # a per-method UMAP of the integration comparison
                tail = b[len("X_umap_"):]
                rep = "X_pca" if tail in ("pca", "unintegrated") else next((k for k in LABEL if k.lower() == f"x_{tail}".lower()), rep)
            out.append(LABEL.get(rep, rep.replace("X_", "")))
        elif it == "embedding":
            out.append({"umap": "UMAP", "pacmap": "PaCMAP", "trimap": "TriMAP"}.get(u.get("embedding", "umap"), u.get("embedding", "")))
        elif it == "cells":
            out.append(f"{a.n_obs:,} cells")
    if imported:
        out.append("from the file")
    return " · ".join(x for x in out if x)


def _params_note(p, fig, kind, args, style):
    txt = params_text(p, kind, args, style.get("params_items"))
    if not txt:
        return
    size = float(style.get("params_size", 8) or 8); loc = style.get("params_loc", "below")
    axes = [ax for ax in fig.axes if getattr(ax, "_colorbar", None) is None and ax.get_visible()]
    if loc == "below" or not axes:
        fig.text(0.5, 0.0, txt, ha="center", va="top", fontsize=size, color="#555555", wrap=True)
        return
    ax = axes[0]
    x, ha = (0.01, "left") if "left" in loc else (0.99, "right")
    y, va = (0.99, "top") if "upper" in loc else (0.01, "bottom")
    ax.text(x, y, txt, transform=ax.transAxes, ha=ha, va=va, fontsize=size, color="#444444", zorder=10,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="none", alpha=0.75))


EMBEDDING_KINDS = {"embedding", "feature", "cellcycle", "integration", "umap_grid"}   # these handle axes and legends themselves
OWN_TITLE = {"embedding", "feature", "qc_violin", "qc_scatter", "doublet_hist", "top_genes", "hvg", "elbow", "scib", "sweep", "clustree",
             "marker_table", "composition"}


def _finish(fig, kind, style):
    """Style options that work the same way on every chart: axis labels and tick labels, legend, legend font size, title."""
    axes = [ax for ax in fig.axes if getattr(ax, "_colorbar", None) is None]   # leave colorbars alone
    if kind not in EMBEDDING_KINDS:
        for which, show, text in (("x", style.get("show_xlabel", True), style.get("xlabel") or ""),
                                  ("y", style.get("show_ylabel", True), style.get("ylabel") or "")):
            get, put = (lambda a: a.get_xlabel(), lambda a, t: a.set_xlabel(t)) if which == "x" else (lambda a: a.get_ylabel(), lambda a, t: a.set_ylabel(t))
            has = [ax for ax in axes if get(ax)]
            if text and show:
                for ax in (has or axes[:1]):
                    put(ax, text)
            if not show:
                for ax in has:
                    put(ax, "")
    for ax in axes:
        if not style.get("show_xticks", True):
            ax.tick_params(axis="x", which="both", labelbottom=False, labeltop=False)
        if not style.get("show_yticks", True):
            ax.tick_params(axis="y", which="both", labelleft=False, labelright=False)
        if not style.get("show_title", True):
            ax.set_title(""); ax.set_title("", loc="left"); ax.set_title("", loc="right")
    if not style.get("show_title", True) and getattr(fig, "_suptitle", None) is not None:
        fig._suptitle.set_text("")
    if kind not in EMBEDDING_KINDS:
        for ax in fig.axes:
            lg = ax.get_legend()
            if lg is not None:
                if style.get("legend", "right") == "none":
                    lg.remove()
                else:
                    for t in lg.get_texts():
                        t.set_fontsize(float(style.get("legend_size", 9)))
    t = style.get("title") or ""
    if kind not in OWN_TITLE and t.strip() and style.get("show_title", True):
        fig.suptitle(t, y=1.02)


def auto_title(p, kind, args):
    lab = S.PLOT[kind]["label"]
    if kind == "embedding":
        return f"{_basis_label(args.get('basis') or 'X_umap', getattr(p, 'adata', None))} · {args.get('color') or _ck(p)}"
    if kind == "feature":
        return f"Feature plot · {', '.join(args.get('genes') or [])}"
    if kind in ("dotplot", "heatmap", "matrixplot", "violin", "marker_table", "composition"):
        return f"{lab} · {args.get('groupby') or _ck(p)}"
    if kind in ("qc_violin", "qc_scatter"):
        return f"{lab} ({args.get('stage', 'before')} filtering)"
    return lab


def caption(p, kind, args):
    """One line describing what made the figure (used under the slide)."""
    a = p.adata; u = a.uns.get("urso", {})
    bits = [f"{a.n_obs:,} cells"]
    if kind in ("embedding", "feature", "integration", "umap_grid", "cellcycle", "dotplot", "heatmap", "matrixplot", "marker_table", "composition"):
        if u.get("n_pcs"):
            bits.append(f"{u['n_pcs']} PCs")
        if u.get("rep") and u.get("rep") != "X_pca":
            from ..steps.integrate import LABEL
            bits.append(LABEL.get(u["rep"], u["rep"]))
        ck = _ck(p)
        if ck in a.obs and (str(args.get("color", ck)).startswith(ck) or kind != "embedding"):
            from ..steps.cluster import METHODS
            m = u.get("cluster_method", "leiden")
            bits.append(f"{METHODS.get(m, m)}" + (f" r={u['resolution']:g}" if u.get("resolution") is not None and m in ("leiden", "louvain") else "")
                        + f", {a.obs[ck].nunique()} clusters")
        if p.params["reduce"]:
            bits.append(f"{p.params['reduce']['n_neighbors']} neighbors")
    if kind in ("dotplot", "heatmap", "matrixplot", "marker_table"):
        bits.append(f"markers: {p.params['markers']['method']}")
    if kind in ("qc_violin", "qc_scatter") and "qc" in p.done:
        q = p.params["qc"]
        bits.append("MAD thresholds" if q["mode"] == "mad" else "fixed thresholds")
        bits.append(f"max {q['max_pct_mt']:g}% mito")
    if kind == "elbow" and u.get("suggested_pcs"):
        bits.append(f"suggested {u['suggested_pcs']} PCs, used {u.get('n_pcs')}")
    if kind == "sweep" and u.get("resolution") is not None:
        bits.append(f"suggested r={u.get('suggested_resolution')}, used r={u['resolution']:g}")
    return " · ".join(bits)
