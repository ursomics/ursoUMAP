"""Step 8 (clustering: Leiden or Louvain with a resolution sweep; k-means, hierarchical or HDBSCAN on the step 5 basis) and step 9 (markers)."""
from __future__ import annotations
import numpy as np
import pandas as pd

from .. import rbridge as RB
from .core import _sc, urso


def _res_list(prm):
    a, b, s = float(prm["res_min"]), float(prm["res_max"]), float(prm["res_step"])
    n = int(round((b - a) / s)) + 1
    return [round(a + i * s, 3) for i in range(max(1, min(n, 60)))]


METHODS = {"leiden": "Leiden", "louvain": "Louvain", "kmeans": "k-means", "hclust": "Hierarchical (Ward)", "hdbscan": "HDBSCAN"}
SWEEP = ("leiden", "louvain")   # graph methods with a resolution sweep; the others take a number of clusters or a minimum size
COLUMN = {m: m for m in METHODS}   # result column in the cell metadata, named after the method


def rkey(r, method="leiden"):
    return f"{method}_r{r:g}"


def sweep_key(adata):
    """Prefix of the per-resolution columns of the last sweep ('leiden' or 'louvain')."""
    m = adata.uns.get("urso", {}).get("cluster_method", "leiden")
    return m if m in SWEEP else "leiden"


def clusters_key(adata) -> str:
    """The cluster column the last clustering run wrote ('leiden', 'louvain', 'kmeans', 'hclust' or 'hdbscan')."""
    if adata is None:
        return "leiden"
    k = adata.uns.get("urso", {}).get("cluster_key") or "leiden"
    return k if k in adata.obs else ("leiden" if "leiden" in adata.obs else k)


CELLTYPE_COLS = ('cell_type', 'celltype', 'cell_types', 'CellType', 'cell.type', 'predicted_celltype', 'annotation')   # common names of a cell-type column that came with the data


def composition_key(p) -> str:
    """Column for the composition chart: the newest label column you made, else a cell-type column that came with the data, else the clusters."""
    a = getattr(p, "adata", None)
    labs = [c for c in (getattr(p, "labels", None) or {}) if a is not None and c in a.obs]
    if labs:
        return labs[-1]
    for c in CELLTYPE_COLS:
        if a is not None and c in a.obs:
            return c
    return clusters_key(a)


def _emb(adata):
    u = urso(adata)
    rep = u.get("rep", "X_pca")
    if rep not in adata.obsm:   # e.g. BBKNN: clustering on its graph, distances on the PCA
        rep = "X_pca"
    return rep, (adata.obsm[rep][:, : int(u.get("n_pcs") or 30)] if rep == "X_pca" else np.asarray(adata.obsm[rep]))


def _set_clusters(p, adata, col, lab):
    adata.obs[col] = pd.Categorical(lab)
    adata.obs[col] = adata.obs[col].cat.reorder_categories(sorted(adata.obs[col].cat.categories, key=lambda x: (not x.lstrip("-").isdigit(), int(x) if x.lstrip("-").isdigit() else 0, x)))
    u = urso(adata); u["cluster_key"] = col
    mk = p.params["markers"]
    if not mk.get("groupby") or mk.get("groupby") in COLUMN.values():   # markers follow the new clusters unless you chose another column
        mk["groupby"] = col
    sizes = adata.obs[col].value_counts().sort_index()
    sizes.rename_axis("cluster").rename("cells").to_csv(p.path("tables", "cluster_sizes.csv"))


def run_cluster(p, adata, prm):
    if "neighbors" not in adata.uns:
        raise RuntimeError("Run PCA & UMAP (step 5) first.")
    m = prm.get("method", "leiden") or "leiden"
    u = urso(adata); u["cluster_method"] = m
    if m in SWEEP:
        return _run_sweep(p, adata, prm, m)
    return _run_flat(p, adata, prm, m)


def _run_flat(p, adata, prm, m):
    """k-means / MiniBatch k-means, hierarchical (Ward) or HDBSCAN on the step 5 basis (or the integrated embedding)."""
    from sklearn.metrics import silhouette_score
    rep, x = _emb(adata)
    x = np.asarray(x, dtype=np.float64)
    seed = int(prm.get("seed", 0))
    u = urso(adata)
    for c in [c for c in adata.obs if c.startswith(("leiden_r", "louvain_r"))]:
        del adata.obs[c]
    u["resolutions"] = []; u.pop("resolution", None); u.pop("suggested_resolution", None)
    if m == "kmeans":
        k = int(prm.get("k", 10))
        mini = prm.get("kmeans_mini", "auto")
        mini = (adata.n_obs > 50000) if mini == "auto" else (mini == "yes")
        if mini:
            from sklearn.cluster import MiniBatchKMeans
            lab = MiniBatchKMeans(n_clusters=k, random_state=seed, batch_size=4096, n_init=3).fit_predict(x)
            how = f"MiniBatch k-means, k={k}"
        else:
            from sklearn.cluster import KMeans
            lab = KMeans(n_clusters=k, random_state=seed, n_init=10).fit_predict(x)
            how = f"k-means, k={k}"
    elif m == "hclust":
        from sklearn.cluster import AgglomerativeClustering
        if adata.n_obs > 60000:
            raise ValueError(f"Hierarchical clustering needs memory that grows with cells²; {adata.n_obs:,} cells is too many. Use k-means or Leiden.")
        cut = float(prm.get("hclust_cut") or 0)
        if cut > 0:
            lab = AgglomerativeClustering(n_clusters=None, distance_threshold=cut, linkage="ward").fit_predict(x)
            how = f"Ward linkage, cut at distance {cut:g}"
        else:
            k = int(prm.get("k", 10))
            lab = AgglomerativeClustering(n_clusters=k, linkage="ward").fit_predict(x)
            how = f"Ward linkage, k={k}"
    elif m == "hdbscan":
        from sklearn.cluster import HDBSCAN
        mcs = int(prm.get("min_cluster_size", 30))
        ms = int(prm.get("min_samples") or 0) or None
        lab = HDBSCAN(min_cluster_size=mcs, min_samples=ms).fit_predict(x)
        how = f"HDBSCAN, min cluster size {mcs}"
    else:
        raise ValueError(f"Unknown clustering method '{m}'")
    lab = np.asarray(lab)
    noise = lab < 0
    rel = _relabel(lab[~noise].astype(str)) if (~noise).any() else pd.Categorical([])
    out = np.full(adata.n_obs, "unassigned", dtype=object)
    out[~noise] = np.asarray(rel).astype(str)
    col = COLUMN[m]
    _set_clusters(p, adata, col, out)
    n = int(len(set(out[~noise])))
    sil = np.nan
    try:
        rng = np.random.default_rng(0); idx = rng.choice(np.where(~noise)[0], min(int((~noise).sum()), 6000), replace=False)
        if 1 < len(set(out[idx])) < len(idx):
            sil = float(silhouette_score(x[idx], out[idx]))
    except Exception:
        pass
    from .integrate import LABEL
    note = f" · {int(noise.sum()):,} cells unassigned (noise)" if noise.any() else ""
    p.log(f"{METHODS[m]} on {LABEL.get(rep, rep)}: {how} → {n} clusters{note}")
    return adata, dict(summary=f"{METHODS[m]} · {n} clusters" + (f" · silhouette {sil:.2f}" if sil == sil else "") + note,
                       method=m, n_clusters=n, column=col, settings=how, unassigned=int(noise.sum()), silhouette=None if sil != sil else round(sil, 4))


def _louvain(adata, r, key, seed):
    """Louvain (igraph multilevel) on the neighbor graph at resolution r."""
    import igraph as ig
    from scanpy._utils import get_igraph_from_adjacency
    g = get_igraph_from_adjacency(adata.obsp["connectivities"], directed=False)
    import random
    random.seed(seed); ig.set_random_number_generator(random)
    part = g.community_multilevel(weights="weight" if "weight" in g.es.attributes() else None, resolution=r)
    adata.obs[key] = _relabel(np.asarray(part.membership).astype(str))


def _run_sweep(p, adata, prm, m):
    sc = _sc()
    from sklearn.metrics import adjusted_rand_score, silhouette_score
    u = urso(adata)
    rep, emb = _emb(adata)
    res = _res_list(prm)
    if prm["resolution"] and prm["resolution"] not in res:
        res = sorted(res + [round(float(prm["resolution"]), 3)])
    for c in [c for c in adata.obs if c.startswith(("leiden_r", "louvain_r"))]:
        del adata.obs[c]
    rk = lambda r: rkey(r, m)
    if prm["engine"] == "seurat":
        st = RB.tmpdir(p.outdir, "clusters"); RB.stage(adata, st, embeddings=[rep])
        RB.run("clusters", st, dict(rep=rep, dims=int(emb.shape[1]), k=p.params["reduce"]["n_neighbors"], res=res, seed=prm["seed"]), log=p.log)
        mt = RB.read_meta(st).reindex(adata.obs_names)
        for r in res:
            col = next((c for c in mt.columns if c.endswith(f"_res.{r:g}") or c.endswith(f"_res.{r}")), None)
            if col is None:
                raise RuntimeError(f"Seurat did not return clusters for resolution {r}")
            adata.obs[rk(r)] = _relabel(mt[col].astype(str).values)
    elif m == "louvain":
        for r in res:
            _louvain(adata, r, rk(r), prm["seed"])
    else:
        for r in res:
            sc.tl.leiden(adata, resolution=r, key_added=rk(r), flavor="igraph", n_iterations=2, directed=False, random_state=prm["seed"])
    rng = np.random.default_rng(0)
    idx = rng.choice(adata.n_obs, min(adata.n_obs, 6000), replace=False)
    rows = []
    prev = None
    for r in res:
        lab = adata.obs[rk(r)].astype(str).values
        k = len(set(lab))
        sil = float(silhouette_score(emb[idx], lab[idx])) if 1 < len(set(lab[idx])) < len(idx) else np.nan
        ari = float(adjusted_rand_score(prev, lab)) if prev is not None else np.nan
        small = int((pd.Series(lab).value_counts() < 10).sum())
        rows.append(dict(resolution=r, n_clusters=k, silhouette=round(sil, 4), ari_prev=round(ari, 4) if ari == ari else np.nan, tiny_clusters=small))
        prev = lab
    df = pd.DataFrame(rows)
    df["ari_next"] = df["ari_prev"].shift(-1)
    df["stability"] = df[["ari_prev", "ari_next"]].mean(axis=1, skipna=True).round(4)
    sug = suggest_resolution(df)
    why = suggest_reason(df, sug)
    chosen = float(prm["resolution"]) if prm["resolution"] else sug
    chosen = min(res, key=lambda x: abs(x - chosen))
    col = COLUMN[m]
    _set_clusters(p, adata, col, adata.obs[rk(chosen)].astype(str).values)
    u["resolution"] = chosen; u["resolutions"] = res; u["suggested_resolution"] = sug
    df.to_csv(p.path("tables", "resolution_sweep.csv"), index=False)
    n = int(adata.obs[col].nunique())
    p.log(f"Suggested resolution {sug} ({why}); using {chosen} → {n} clusters")
    algo = "Seurat Louvain" if prm["engine"] == "seurat" else METHODS[m]   # Seurat FindClusters uses its default Louvain algorithm
    return adata, dict(summary=f"{algo} r={chosen:g} · {n} clusters", sweep=df.replace({np.nan: None}).to_dict("records"),
                       suggested=sug, suggest_reason=why, resolution=chosen, n_clusters=n, method=m, column=col)


def use_resolution(p, adata, r):
    """Make one resolution of the last Leiden / Louvain sweep the active clusters, without running the sweep again.
    Every resolution stays in the cell metadata as <method>_r<resolution>. Returns the fields of the step's info to update."""
    u = urso(adata)
    m = u.get("cluster_method", "leiden")
    if m not in SWEEP:
        raise ValueError("Only a Leiden or Louvain sweep has resolutions to choose from.")
    res = [float(x) for x in u.get("resolutions", [])]
    if not res:
        raise ValueError("Run clustering (step 8) first.")
    r = min(res, key=lambda x: abs(x - float(r)))
    key = rkey(r, m)
    if key not in adata.obs:
        raise KeyError(f"No clusters for resolution {r:g}; run step 8 again.")
    col = COLUMN[m]
    _set_clusters(p, adata, col, adata.obs[key].astype(str).values)
    u["resolution"] = r
    n = int(adata.obs[col].nunique())
    algo = "Seurat Louvain" if p.params["cluster"].get("engine") == "seurat" else METHODS[m]
    p.log(f"Using resolution {r:g} → {n} clusters in '{col}' (from {key}; nothing re-run)")
    return dict(summary=f"{algo} r={r:g} · {n} clusters", resolution=r, n_clusters=n, column=col)


def _relabel(lab):
    """Cluster ids 0..k-1 ordered by size (like Scanpy)."""
    s = pd.Series(lab); order = s.value_counts().index.tolist()
    m = {c: str(i) for i, c in enumerate(order)}
    return pd.Categorical(s.map(m), categories=[str(i) for i in range(len(order))])


def _stability(d):
    return d["stability"] if "stability" in d else d[["ari_prev", "ari_next"]].mean(axis=1, skipna=True)


def suggest_resolution(df):
    """Most stable resolution: the highest stability (mean ARI with the resolution just below and just above, i.e. the clusters
    barely change when the resolution moves a little), among resolutions with at least 3 clusters and no clusters under 10 cells.
    Near-ties (within 0.01) go to the higher silhouette. Falls back to ≥3 clusters, then to the resolution closest to 0.8."""
    d = df.copy(); d["_st"] = _stability(d)
    ok = (d["n_clusters"] >= 3) & (d["tiny_clusters"] == 0)
    inner = d["ari_prev"].notna() & d["ari_next"].notna()   # compared with a resolution on both sides (the ends of the sweep only have one)
    for mask in (ok & inner, ok, d["n_clusters"] >= 3):
        c = d[mask & d["_st"].notna()]
        if len(c):
            top = c[c["_st"] >= c["_st"].max() - 0.01]
            return float(top.sort_values(["silhouette", "resolution"], ascending=[False, True], na_position="last").iloc[0]["resolution"])
    return float(min(d["resolution"], key=lambda r: abs(r - 0.8)))


def suggest_reason(df, r):
    """One line on why `r` was suggested."""
    d = df.copy(); d["_st"] = _stability(d)
    row = d.loc[(d["resolution"] - r).abs().idxmin()]
    if row["_st"] != row["_st"]:
        return "no stability score; closest to 0.8"
    return f"most stable: clusters agree {row['_st']:.2f} (ARI) with the neighbouring resolutions; {int(row['n_clusters'])} clusters"


# ------------------------------------------------------------------------------------------------ markers
def run_markers(p, adata, prm):
    sc = _sc()
    gb = prm["groupby"] or clusters_key(adata)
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
