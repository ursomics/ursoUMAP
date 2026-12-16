"""Step 7: batch integration and the scIB benchmark.

Embeddings: Harmony (Python or Seurat), scVI, scANVI (only with a label column you give), Scanorama, FastMNN (R batchelor),
Seurat RPCA / CCA (R). BBKNN corrects only the neighbor graph, so it has no embedding: it gets its own UMAP and only the
graph-based scIB metrics (marked partial)."""
from __future__ import annotations
import numpy as np
import pandas as pd

from .. import rbridge as RB
from .core import _sc, urso, neighbors_umap, sample_key

KEYS = {"harmony": "X_harmony", "scvi": "X_scVI", "scanvi": "X_scANVI", "scanorama": "X_scanorama", "fastmnn": "X_fastmnn",
        "seurat_rpca": "X_seurat_rpca", "seurat_cca": "X_seurat_cca", "harmony_r": "X_harmony_seurat", "bbknn": "X_bbknn"}
LABEL = {"X_pca": "Unintegrated (PCA)", "X_harmony": "Harmony", "X_scVI": "scVI", "X_scANVI": "scANVI", "X_scanorama": "Scanorama",
         "X_fastmnn": "FastMNN", "X_seurat_rpca": "Seurat RPCA", "X_seurat_cca": "Seurat CCA", "X_harmony_seurat": "Harmony (Seurat)",
         "X_bbknn": "BBKNN (graph)"}
GRAPH_ONLY = {"X_bbknn"}   # no embedding: neighbors come from the corrected graph
UNLABELED = {"", "nan", "none", "na", "unknown", "unassigned", "unlabeled", "unlabelled"}


def run_integrate(p, adata, prm):
    sc = _sc()
    bk = prm.get("batch_key") or p.params["data"].get("sample_key")
    if not bk or bk not in adata.obs:
        raise ValueError("Choose a batch column (or set the sample column in step 1).")
    if adata.obs[bk].nunique() < 2:
        raise ValueError(f"'{bk}' has only one value, so there is nothing to integrate.")
    adata.obs[bk] = adata.obs[bk].astype(str).astype("category")
    u = urso(adata)
    npcs = int(u.get("n_pcs") or 30)
    if "X_pca" not in adata.obsm:
        raise RuntimeError("Run PCA (step 5) first.")
    pcs = adata.obsm["X_pca"][:, :npcs]
    made = ["X_pca"]
    methods = list(prm.get("methods") or [])
    lab = prm.get("scanvi_labels") or ""
    if "scanvi" in methods and (not lab or lab not in adata.obs):
        p.log("scANVI skipped: it needs a column of cell labels you made (choose it under 'Cell labels for scANVI'). ursoUMAP does not make labels itself.")
        methods.remove("scanvi")
    scvi_model = None
    graphs = {}
    for k_ in KEYS.values():   # drop results of methods not run this time, so figures and the benchmark show only this run
        adata.obsm.pop(k_, None); adata.obsm.pop(f"X_umap_{k_[2:]}", None)
    for m in sorted(methods, key=lambda x: x == "scanvi"):   # scANVI last: it starts from the scVI model
        key = KEYS[m]
        p.log(f"Integration: {LABEL[key]} on '{bk}'")
        if m == "harmony":
            import harmonypy
            ho = harmonypy.run_harmony(pcs, adata.obs[[bk]], [bk], max_iter_harmony=20, random_state=0, verbose=False)
            z = np.asarray(ho.Z_corr)
            adata.obsm[key] = (z.T if z.shape[0] != adata.n_obs else z).astype(np.float32)
        elif m == "scvi":
            adata.obsm[key], scvi_model = _scvi(p, adata, prm, bk, lab if "scanvi" in methods else "")
        elif m == "scanvi":
            if scvi_model is None:
                _, scvi_model = _scvi(p, adata, prm, bk, lab)
            adata.obsm[key] = _scanvi(p, adata, prm, scvi_model, lab)
        elif m == "scanorama":
            adata.obsm[key] = _scanorama(adata, pcs, bk)
        elif m == "fastmnn":
            st = RB.tmpdir(p.outdir, "fastmnn"); RB.stage(adata, st)
            RB.run("fastmnn", st, dict(batch=bk, dims=npcs), log=p.log)
            adata.obsm[key] = pd.read_csv(st / "emb_out_fastmnn.csv", index_col=0).reindex(adata.obs_names).values.astype(np.float32)
        elif m in ("seurat_rpca", "seurat_cca"):
            st = RB.tmpdir(p.outdir, m); RB.stage(adata, st)
            RB.run("seurat_integrate", st, dict(batch=bk, dims=npcs, method=m.split("_")[1]), log=p.log)
            adata.obsm[key] = pd.read_csv(st / f"emb_out_{m}.csv", index_col=0).reindex(adata.obs_names).values.astype(np.float32)
        elif m == "bbknn":
            graphs[key] = _bbknn(adata, bk, npcs)
            made.append(key); continue
        elif m == "harmony_r":
            st = RB.tmpdir(p.outdir, "harmony_r"); RB.stage(adata, st, embeddings=["X_pca"])
            RB.run("harmony", st, dict(batch=bk, dims=npcs), log=p.log)
            adata.obsm[key] = pd.read_csv(st / "emb_out_harmony.csv", index_col=0).reindex(adata.obs_names).values.astype(np.float32)
        made.append(key)
    # one 2-D picture per embedding (UMAP, PaCMAP or TriMAP, as chosen in step 5), for the before / after figure
    rp = p.params["reduce"]
    reuse_base = "X_umap_unintegrated" in adata.obsm and u.get("basis", "X_pca") == "X_pca"   # the step 5 picture is the PCA one
    for key in made:
        tmp = adata.copy() if key != "X_pca" else adata
        if key == "X_pca" and reuse_base:
            continue
        if key in GRAPH_ONLY:
            _set_graph(tmp, graphs[key])
            _sc().tl.umap(tmp, min_dist=rp["min_dist"], spread=rp["spread"], random_state=rp.get("seed", 0))
            if rp.get("embedding", "umap") != "umap":
                p.log(f"{LABEL[key]} has only a graph, so its picture is a UMAP.")
        else:
            neighbors_umap(p, tmp, key, npcs if key == "X_pca" else None, rp)
        adata.obsm[f"X_umap_{key[2:]}"] = tmp.obsm["X_umap"].copy()
    if reuse_base:
        adata.obsm["X_umap_pca"] = adata.obsm["X_umap_unintegrated"].copy()
    info = dict(batch_key=bk, embeddings=made)
    table = None
    if prm.get("benchmark", True) and len(made) > 1:
        table = benchmark(p, adata, bk, prm.get("label_key"), [m for m in made if m not in GRAPH_ONLY], npcs, graphs)
        info["scib"] = table.reset_index().to_dict("records")
    use = prm.get("use", "best")
    if use == "best":
        if table is not None:
            # the unintegrated baseline is shown for reference but only chosen when it is the only option: without real cell-type labels
            # the bio-conservation scores are computed against clusters of the unintegrated data, which would favour it unfairly
            # BBKNN's score is partial (graph metrics only), so it is chosen only when you pick it
            cand = [m for m in made if m != "X_pca" and m not in GRAPH_ONLY] or [m for m in made if m != "X_pca"] or made
            use = table["Total"].astype(float).reindex(cand).idxmax()
        else:
            use = ([m for m in made if m not in GRAPH_ONLY] or made)[-1]
    if use not in adata.obsm and use not in graphs:
        p.log(f"{LABEL.get(use, use)} was not computed; using {LABEL[made[-1]]}."); use = made[-1]
    u["batch_key"] = bk
    p.log(f"Using {LABEL.get(use, use)} for neighbors, UMAP and clustering.")
    if use in GRAPH_ONLY:   # clustering runs on the BBKNN graph; the PCA stays the embedding
        u["rep"] = "X_pca"; u["graph"] = use
        _set_graph(adata, graphs[use])
    else:
        u["rep"] = use; u.pop("graph", None)
        sc.pp.neighbors(adata, n_neighbors=rp["n_neighbors"], use_rep=use, n_pcs=npcs if use == "X_pca" else None, random_state=rp.get("seed", 0))
    adata.obsm["X_umap"] = adata.obsm[f"X_umap_{use[2:]}"].copy()
    info["used"] = use
    info["summary"] = " vs ".join(LABEL[k] for k in made[1:]) + f" · using {LABEL.get(use, use)}" + (" · scIB" if table is not None else "")
    return adata, info


def _scvi(p, adata, prm, bk, lab="", latent=None, epochs=None, save_as="scvi"):
    """Train scVI; returns (latent, model). `bk` may be empty (no batch correction). `lab` is only carried along for a following scANVI."""
    import scvi
    import anndata as ad
    hv = adata.var["highly_variable"].values if "highly_variable" in adata.var else np.ones(adata.n_vars, bool)
    obs = adata.obs[[bk]].copy() if bk else pd.DataFrame(index=adata.obs_names)
    if lab:
        obs["_scanvi_labels"] = _labels_for_scanvi(adata.obs[lab])
    tmp = ad.AnnData(X=adata.layers["counts"][:, hv].copy(), obs=obs)
    tmp.layers["counts"] = tmp.X.copy()
    scvi.settings.seed = 0
    scvi.model.SCVI.setup_anndata(tmp, layer="counts", batch_key=bk or None)
    model = scvi.model.SCVI(tmp, n_latent=int(latent or prm.get("scvi_latent", 30)), n_layers=2, gene_likelihood="nb")
    kw = {}
    ep = prm.get("scvi_epochs") if epochs is None else epochs
    if ep:
        kw["max_epochs"] = int(ep)
    p.log(f"Training scVI on {tmp.n_obs:,} cells × {tmp.n_vars:,} HVGs (this can take a while on CPU)")
    model.train(early_stopping=True, enable_progress_bar=False, **kw)
    try:
        model.save(str(p.path("models", save_as)), overwrite=True)
    except Exception:
        pass
    return model.get_latent_representation().astype(np.float32), model


def _labels_for_scanvi(s):
    """Your label column; empty / 'Unknown' / NaN cells become 'Unknown' (unlabeled for scANVI)."""
    v = s.astype(str).str.strip()
    return v.where(~v.str.lower().isin(UNLABELED), "Unknown").values


def _scanvi(p, adata, prm, model, lab):
    import scvi
    labs = model.adata.obs["_scanvi_labels"] if "_scanvi_labels" in model.adata.obs else None
    if labs is None:
        raise RuntimeError("scANVI needs the label column when scVI is trained; run Integration again.")
    n_lab = int((labs != "Unknown").sum())
    if n_lab == 0:
        raise ValueError(f"Column '{lab}' has no labelled cells (all empty or Unknown).")
    p.log(f"scANVI with labels from '{lab}': {n_lab:,} labelled cells, {int((labs == 'Unknown').sum()):,} unlabelled, {labs[labs != 'Unknown'].nunique()} labels")
    sv = scvi.model.SCANVI.from_scvi_model(model, unlabeled_category="Unknown", labels_key="_scanvi_labels")
    sv.train(max_epochs=int(prm.get("scanvi_epochs") or 20), n_samples_per_label=100, enable_progress_bar=False)
    try:
        sv.save(str(p.path("models", "scanvi")), overwrite=True)
    except Exception:
        pass
    return sv.get_latent_representation().astype(np.float32)


def _scanorama(adata, pcs, bk):
    """Scanorama on the PCA of each batch; results put back in the original cell order."""
    import scanorama
    b = adata.obs[bk].astype(str).values
    order = [np.where(b == x)[0] for x in pd.unique(b)]
    out = scanorama.assemble([np.ascontiguousarray(pcs[i]) for i in order], verbose=0)
    z = np.zeros((adata.n_obs, out[0].shape[1]), np.float32)
    for i, o in zip(order, out):
        z[i] = o
    return z


def _bbknn(adata, bk, npcs):
    """BBKNN neighbor graph on the PCA: (distances, connectivities, neighbors uns)."""
    import bbknn
    tmp = adata.copy()
    tmp.obsm["X_pca"] = tmp.obsm["X_pca"][:, :npcs]
    bbknn.bbknn(tmp, batch_key=bk, use_rep="X_pca")
    return tmp.obsp["distances"].copy(), tmp.obsp["connectivities"].copy(), dict(tmp.uns["neighbors"])


def _set_graph(adata, g):
    adata.obsp["distances"], adata.obsp["connectivities"], adata.uns["neighbors"] = g[0].copy(), g[1].copy(), dict(g[2])


def _graph_scores(p, g, batches, labels):
    """scIB metrics that only need a neighbor graph (for BBKNN): iLISI, KBET, Graph connectivity, cLISI. Others are left empty."""
    import scib_metrics as M
    from scib_metrics.nearest_neighbors import NeighborsResults
    d = g[0].tocsr(); n = d.shape[0]
    k = int(np.diff(d.indptr).min())
    idx = np.zeros((n, k + 1), dtype=np.int64); dist = np.zeros((n, k + 1), dtype=np.float32)
    for i in range(n):
        lo, hi = d.indptr[i], d.indptr[i + 1]
        o = np.argsort(d.data[lo:hi])[:k]
        idx[i, 0] = i; idx[i, 1:] = d.indices[lo:hi][o]; dist[i, 1:] = d.data[lo:hi][o]
    nn = NeighborsResults(indices=idx, distances=dist)
    out = {}
    for name, fn in (("iLISI", lambda: M.ilisi_knn(nn, batches)), ("KBET", lambda: M.kbet_per_label(nn, batches, labels)),
                     ("Graph connectivity", lambda: M.graph_connectivity(nn, labels)), ("cLISI", lambda: M.clisi_knn(nn, labels))):
        try:
            out[name] = float(fn())
        except Exception as e:
            p.log(f"BBKNN {name}: not computed ({type(e).__name__}: {e})")
    return out


def benchmark(p, adata, bk, label_key, embeddings, npcs, graphs=None):
    """scib-metrics Benchmarker. Returns a table indexed by embedding with metric columns plus the aggregate scores."""
    sc = _sc()
    try:
        from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection
    except ImportError:
        p.log("scib-metrics is not installed (pip install scib-metrics); benchmark skipped.")
        return None
    if not label_key or label_key not in adata.obs:
        p.log("No cell-type labels given: using a Leiden clustering (resolution 1) of the unintegrated PCA as labels.")
        tmp = adata.copy()
        sc.pp.neighbors(tmp, use_rep="X_pca", n_pcs=npcs, n_neighbors=15)
        sc.tl.leiden(tmp, resolution=1.0, key_added="_lbl", flavor="igraph", n_iterations=2, directed=False)
        adata.obs["scib_labels"] = tmp.obs["_lbl"].values
        label_key = "scib_labels"
    adata.obs[label_key] = adata.obs[label_key].astype(str).astype("category")
    emb = list(embeddings)
    sub = adata
    if adata.n_obs > 60000:
        idx = np.random.default_rng(0).choice(adata.n_obs, 60000, replace=False)
        sub = adata[np.sort(idx)].copy(); p.log("scIB on a random 60,000-cell subsample")
    sub = sub.copy()
    sub.obsm["X_pca"] = sub.obsm["X_pca"][:, :npcs]
    p.log(f"scIB benchmark: {', '.join(LABEL.get(e, e) for e in emb)}; batch '{bk}', labels '{label_key}'")
    bm = Benchmarker(sub, batch_key=bk, label_key=label_key, embedding_obsm_keys=emb, pre_integrated_embedding_obsm_key="X_pca",
                     bio_conservation_metrics=BioConservation(), batch_correction_metrics=BatchCorrection(), n_jobs=1)
    bm.benchmark()
    df = bm.get_results(min_max_scale=False)
    df = df.drop(index="Metric Type", errors="ignore")
    df = df.apply(pd.to_numeric, errors="coerce")
    df.index.name = "embedding"
    df.to_csv(p.path("tables", "scib_benchmark.csv"))
    u = urso(adata); u["scib_label_key"] = label_key
    try:
        kinds = bm.get_results(min_max_scale=False).loc["Metric Type"].to_dict()
        u["scib_metric_types"] = {str(k): str(v) for k, v in kinds.items()}
    except Exception:
        pass
    for key, g in (graphs or {}).items():   # graph-only methods: the graph metrics, aggregated over what could be computed
        sc_ = _graph_scores(p, g if sub is adata else _sub_graph(g, adata, sub), sub.obs[bk].astype(str).values, sub.obs[label_key].astype(str).values)
        row = pd.Series(np.nan, index=df.columns, dtype=float)
        for k_, v in sc_.items():
            if k_ in row.index:
                row[k_] = v
        bt = [x for x in ("iLISI", "KBET", "Graph connectivity") if x in sc_]; bi = [x for x in ("cLISI",) if x in sc_]
        if "Batch correction" in row.index and bt:
            row["Batch correction"] = float(np.mean([sc_[x] for x in bt]))
        if "Bio conservation" in row.index and bi:
            row["Bio conservation"] = float(np.mean([sc_[x] for x in bi]))
        if "Total" in row.index and bt and bi:
            row["Total"] = 0.4 * row["Batch correction"] + 0.6 * row["Bio conservation"]
        df.loc[key] = row
        p.log(f"{LABEL.get(key, key)}: scIB scores are partial (graph metrics only: {', '.join(sc_) or 'none'}); not compared for the automatic choice.")
    if graphs:
        df.to_csv(p.path("tables", "scib_benchmark.csv"))
    p.log("scIB total: " + ", ".join(f"{LABEL.get(i, i)} {df.loc[i, 'Total']:.3f}" for i in df.index if pd.notna(df.loc[i, "Total"])))
    return df


def _sub_graph(g, adata, sub):
    """The graph restricted to the cells of a subsample (for scIB on large data)."""
    ix = adata.obs_names.get_indexer(sub.obs_names)
    return g[0][ix][:, ix], g[1][ix][:, ix], g[2]
