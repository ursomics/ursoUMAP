"""Step 8 (Leiden + resolution sweep) and step 9 (markers)."""
from __future__ import annotations
import numpy as np
import pandas as pd

from .. import rbridge as RB
from .core import _sc, urso


def _res_list(prm):
    a, b, s = float(prm["res_min"]), float(prm["res_max"]), float(prm["res_step"])
    n = int(round((b - a) / s)) + 1
    return [round(a + i * s, 3) for i in range(max(1, min(n, 60)))]


def rkey(r):
    return f"leiden_r{r:g}"


def run_cluster(p, adata, prm):
    sc = _sc()
    from sklearn.metrics import adjusted_rand_score, silhouette_score
    if "neighbors" not in adata.uns:
        raise RuntimeError("Run PCA & UMAP (step 5) first.")
    u = urso(adata)
    rep = u.get("rep", "X_pca")
    emb = adata.obsm[rep][:, : int(u.get("n_pcs") or 30)] if rep == "X_pca" else adata.obsm[rep]
    res = _res_list(prm)
    if prm["resolution"] and prm["resolution"] not in res:
        res = sorted(res + [round(float(prm["resolution"]), 3)])
    for c in [c for c in adata.obs if c.startswith("leiden_r")]:
        del adata.obs[c]
    if prm["engine"] == "seurat":
        st = RB.tmpdir(p.outdir, "clusters"); RB.stage(adata, st, embeddings=[rep])
        RB.run("clusters", st, dict(rep=rep, dims=int(emb.shape[1]), k=p.params["reduce"]["n_neighbors"], res=res, seed=prm["seed"]), log=p.log)
        m = RB.read_meta(st).reindex(adata.obs_names)
        for r in res:
            col = next((c for c in m.columns if c.endswith(f"_res.{r:g}") or c.endswith(f"_res.{r}")), None)
            if col is None:
                raise RuntimeError(f"Seurat did not return clusters for resolution {r}")
            adata.obs[rkey(r)] = _relabel(m[col].astype(str).values)
    else:
        for r in res:
            sc.tl.leiden(adata, resolution=r, key_added=rkey(r), flavor="igraph", n_iterations=2, directed=False, random_state=prm["seed"])
    rng = np.random.default_rng(0)
    idx = rng.choice(adata.n_obs, min(adata.n_obs, 6000), replace=False)
    rows = []
    prev = None
    for r in res:
        lab = adata.obs[rkey(r)].astype(str).values
        k = len(set(lab))
        sil = float(silhouette_score(emb[idx], lab[idx])) if 1 < len(set(lab[idx])) < len(idx) else np.nan
        ari = float(adjusted_rand_score(prev, lab)) if prev is not None else np.nan
        small = int((pd.Series(lab).value_counts() < 10).sum())
        rows.append(dict(resolution=r, n_clusters=k, silhouette=round(sil, 4), ari_prev=round(ari, 4) if ari == ari else np.nan, tiny_clusters=small))
        prev = lab
    df = pd.DataFrame(rows)
    df["ari_next"] = df["ari_prev"].shift(-1)
    sug = suggest_resolution(df)
    chosen = float(prm["resolution"]) if prm["resolution"] else sug
    chosen = min(res, key=lambda x: abs(x - chosen))
    adata.obs["leiden"] = adata.obs[rkey(chosen)].astype(str).astype("category")
    adata.obs["leiden"] = adata.obs["leiden"].cat.reorder_categories(sorted(adata.obs["leiden"].cat.categories, key=lambda x: int(x) if x.isdigit() else x))
    u["resolution"] = chosen; u["resolutions"] = res; u["suggested_resolution"] = sug
    df.to_csv(p.path("tables", "resolution_sweep.csv"), index=False)
    sizes = adata.obs["leiden"].value_counts().sort_index()
    sizes.rename_axis("cluster").rename("cells").to_csv(p.path("tables", "cluster_sizes.csv"))
    p.log(f"Suggested resolution {sug}; using {chosen} → {adata.obs['leiden'].nunique()} clusters")
    algo = "Seurat Louvain" if prm["engine"] == "seurat" else "Leiden"
    return adata, dict(summary=f"{algo} r={chosen:g} · {adata.obs['leiden'].nunique()} clusters", sweep=df.replace({np.nan: None}).to_dict("records"),
                       suggested=sug, resolution=chosen, n_clusters=int(adata.obs["leiden"].nunique()))


def _relabel(lab):
    """Cluster ids 0..k-1 ordered by size (like Scanpy)."""
    s = pd.Series(lab); order = s.value_counts().index.tolist()
    m = {c: str(i) for i, c in enumerate(order)}
    return pd.Categorical(s.map(m), categories=[str(i) for i in range(len(order))])


def suggest_resolution(df):
    """Highest silhouette among 'stable' resolutions (ARI ≥ 0.8 with both neighbours) giving at least 3 clusters and no tiny clusters.
    Falls back to the highest silhouette with ≥3 clusters, then to 0.8."""
    d = df.copy()
    ok = (d["n_clusters"] >= 3) & (d["tiny_clusters"] == 0)
    stab = ok & (d["ari_prev"].fillna(1) >= 0.8) & (d["ari_next"].fillna(1) >= 0.8)
    for mask in (stab, ok):
        if mask.any() and d.loc[mask, "silhouette"].notna().any():
            return float(d.loc[d.loc[mask, "silhouette"].idxmax(), "resolution"])
    return float(min(d["resolution"], key=lambda r: abs(r - 0.8)))


# ------------------------------------------------------------------------------------------------ markers
def run_markers(p, adata, prm):
    sc = _sc()
    gb = prm["groupby"] or "leiden"
    if gb not in adata.obs:
        raise KeyError(f"'{gb}' is not in the cell metadata. Run clustering first.")
    adata.obs[gb] = adata.obs[gb].astype(str).astype("category") if str(adata.obs[gb].dtype) != "category" else adata.obs[gb]
    keep = adata.obs[gb].value_counts()
    small = keep[keep < 3].index.tolist()
    if small:
        p.log(f"Groups with fewer than 3 cells are left out of the test: {', '.join(map(str, small))}")
    groups = [g for g in adata.obs[gb].cat.categories if g not in small]
    if prm["method"] == "seurat":
        df = _markers_seurat(p, adata, prm, gb)
    else:
        sc.tl.rank_genes_groups(adata, gb, groups=groups, method=prm["method"], pts=True, use_raw=False, key_added="rank_genes_groups", tie_correct=True)
        df = sc.get.rank_genes_groups_df(adata, group=None)
        if "group" not in df:
            df.insert(0, "group", groups[0])
        df = df.rename(columns={"group": "cluster", "names": "gene", "logfoldchanges": "log2fc", "pvals": "p_val", "pvals_adj": "p_val_adj",
                                "pct_nz_group": "pct_in", "pct_nz_reference": "pct_out", "scores": "score"})
    df["cluster"] = df["cluster"].astype(str)
    full = df.copy()
    if prm["only_pos"] and "log2fc" in df:
        df = df[df["log2fc"] > 0]
    if "log2fc" in df:
        df = df[df["log2fc"].abs() >= prm["min_logfc"]]
    if "pct_in" in df:
        df = df[df["pct_in"] >= prm["min_pct"]]
    if "p_val_adj" in df:
        df = df[df["p_val_adj"] <= prm["max_padj"]]
    sortcol = "score" if "score" in df else "log2fc"
    order = {c: i for i, c in enumerate(adata.obs[gb].cat.categories)}
    df = df.assign(_o=df["cluster"].map(order)).sort_values(["_o", sortcol], ascending=[True, False]).drop(columns="_o")
    df = df.reset_index(drop=True)
    df.insert(0, "groupby", gb)
    tag = gb if gb != "leiden" else "leiden"
    out = p.path("tables", f"markers_{tag}.csv")
    df.to_csv(out, index=False); df.to_csv(str(out).replace(".csv", ".tsv"), sep="\t", index=False)
    full.to_csv(p.path("tables", f"markers_{tag}_unfiltered.csv.gz"), index=False)
    top = top_table(df, prm["top_n"])
    top.to_csv(p.path("tables", f"markers_{tag}_top{prm['top_n']}.csv"), index=False)
    top.to_csv(p.path("tables", f"markers_{tag}_top{prm['top_n']}.tsv"), sep="\t", index=False)
    tmpl = annotation_template(adata, gb, df)
    tmpl.to_csv(p.path("tables", f"annotation_template_{tag}.csv"), index=False)
    tmpl.to_csv(p.path("tables", f"annotation_template_{tag}.tsv"), sep="\t", index=False)
    u = urso(adata); u["markers_groupby"] = gb
    adata.uns["urso_markers"] = df.head(20000).astype({c: str for c in ("cluster", "gene", "groupby")})
    n = df.groupby("cluster").size()
    return adata, dict(summary=f"{prm['method']} · {len(df):,} markers in {len(n)} groups", groupby=gb, n_markers=int(len(df)),
                       per_group=n.to_dict(), files=[str(out)])


def top_table(df, n):
    """Wide table: one column per cluster, top n genes down the rows (paste-ready for annotation tools)."""
    cols = {}
    for c, g in df.groupby("cluster", sort=False):
        cols[c] = g["gene"].head(n).tolist()
    m = max([len(v) for v in cols.values()] or [0])
    return pd.DataFrame({c: v + [""] * (m - len(v)) for c, v in cols.items()})


def annotation_template(adata, gb, df, n=10):
    sizes = adata.obs[gb].value_counts()
    rows = []
    for c in adata.obs[gb].cat.categories:
        g = df[df["cluster"] == str(c)]["gene"].head(n).tolist()
        rows.append(dict(groupby=gb, cluster=c, n_cells=int(sizes.get(c, 0)), top_markers=", ".join(g), cell_type=""))
    return pd.DataFrame(rows)


def _markers_seurat(p, adata, prm, gb):
    st = RB.tmpdir(p.outdir, "markers"); RB.stage(adata, st)
    RB.run("markers", st, dict(groupby=gb, logfc=prm["min_logfc"], min_pct=prm["min_pct"], only_pos=bool(prm["only_pos"])), log=p.log)
    m = pd.read_csv(st / "markers.csv")
    return m.rename(columns={"avg_log2FC": "log2fc", "pct.1": "pct_in", "pct.2": "pct_out"})[["cluster", "gene", "log2fc", "p_val", "p_val_adj", "pct_in", "pct_out"]]
