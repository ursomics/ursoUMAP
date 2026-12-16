"""Every Plot-studio option shown for a figure must change that figure (STYLE_FOR in schema.py)."""
import pytest

from ursoumap import schema as S

NOT_IN_PREVIEW = {"fmt", "dpi", "rasterize"}   # only change the saved file (checked in test_saved_file_options)
PERTURB = dict(width=lambda v: v * 1.6, height=lambda v: v * 1.6, transparent=True, font_size=17, font="Times New Roman", title="Custom title",
               point_size=40, alpha=0.3, order="group", edge=True, edge_color="#00ff00", edge_width=2.5, outline=lambda v: not v, outline_color="#00ff00",
               palette="okabe", na_color="#00ff00", cmap="viridis", vmax="p50", vmin="p40", axes="full", arrow_len=0.45, show_title=False, show_xlabel=False, show_ylabel=False,
               xlabel="Custom X", ylabel="Custom Y", show_xticks=False, show_yticks=False,
               legend="none", legend_size=18, legend_cols=3, show_counts=True, label_outline=False,
               repel=lambda v: not v, label_bold=lambda v: not v, label_min_cells=100000, show_total=lambda v: not v,
               show_params=True, params_items=["pcs"], params_loc="upper left", params_size=20)
NEEDS = dict(legend_cols=dict(legend="right"), show_counts=dict(legend="right"), edge_color=dict(edge=True), edge_width=dict(edge=True), outline_color=dict(outline=True), label_outline=dict(legend="on data"), repel=dict(legend="on data"), label_bold=dict(legend="on data"), label_min_cells=dict(legend="on data"),
             arrow_len=dict(axes="arrows"), params_items=dict(show_params=True), params_loc=dict(show_params=True), params_size=dict(show_params=True), show_xticks=dict(axes="full"), show_yticks=dict(axes="full"))


def _png(p, kind, args, style):
    from ursoumap.plots import preview_png
    return preview_png(p, kind, args, style, dpi=40)


def _variants(p, kind):
    gene = str(p.adata.var_names[0])
    first = str(p.adata.obs["leiden"].cat.categories[0]) if "leiden" in p.adata.obs else None
    v = [{}]
    if kind == "embedding":
        v += [dict(color=gene), dict(color="leiden", groups=[first])]
    if kind == "feature":
        v = [dict(genes=[gene])]
    if kind in ("composition",):
        v = [dict(groupby="leiden", split="sample")]
    if kind == "violin":
        v = [dict(genes=[gene])]
    return v


@pytest.mark.parametrize("kind", [k["key"] for k in S.PLOT_KINDS])
def test_every_option_changes_the_figure(project, kind):
    p = project
    variants = [a for a in _variants(p, kind)]
    try:
        _png(p, kind, variants[0], S.coerce_style({}))
    except Exception as e:
        pytest.skip(f"{kind} not available in the test project: {e}")
    colors = {c: {str(x): "#00ff00" for x in p.adata.obs[c].astype(str).unique()} for c in p.adata.obs.columns
              if str(p.adata.obs[c].dtype) == "category" and p.adata.obs[c].nunique() <= 60}
    dead = []
    for key in sorted(S.STYLE_FOR[kind] - NOT_IN_PREVIEW):
        changed = False
        for args in variants:
            base = S.coerce_style(NEEDS.get(key, {}))
            new = dict(base)
            val = PERTURB.get(key)
            new[key] = colors if key == "colors" else val(base[key]) if callable(val) else val
            try:
                if _png(p, kind, args, base) != _png(p, kind, args, S.coerce_style(new)):
                    changed = True; break
            except Exception:
                continue
        if not changed:
            dead.append(key)
    assert not dead, f"{kind}: these options are shown but change nothing: {dead}"


def test_top_n_and_stage(project):
    p = project
    from ursoumap.plots import preview_png
    st = S.coerce_style({})
    assert preview_png(p, "top_genes", dict(n_genes=10), st, dpi=40) != preview_png(p, "top_genes", dict(n_genes=20), st, dpi=40)
    assert preview_png(p, "qc_scatter", dict(stage="before"), st, dpi=40) != preview_png(p, "qc_scatter", dict(stage="after"), st, dpi=40)
    assert preview_png(p, "qc_violin", dict(stage="before"), st, dpi=40) != preview_png(p, "qc_violin", dict(stage="after"), st, dpi=40)
