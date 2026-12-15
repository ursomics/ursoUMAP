"""Step 7: batch integration (Harmony, scVI, Harmony in Seurat) and the scIB benchmark."""
from __future__ import annotations
import numpy as np
import pandas as pd

from .. import rbridge as RB
from .core import _sc, urso, neighbors_umap, sample_key

KEYS = {"harmony": "X_harmony", "scvi": "X_scVI", "harmony_r": "X_harmony_seurat"}
LABEL = {"X_pca": "Unintegrated (PCA)", "X_harmony": "Harmony", "X_scVI": "scVI", "X_harmony_seurat": "Harmony (Seurat)"}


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
    for m in prm.get("methods") or []:
        key = KEYS[m]
        p.log(f"Integration: {LABEL[key]} on '{bk}'")
        if m == "harmony":
            import harmonypy
            ho = harmonypy.run_harmony(pcs, adata.obs[[bk]], [bk], max_iter_harmony=20, random_state=0, verbose=False)
            z = np.asarray(ho.Z_corr)
            adata.obsm[key] = (z.T if z.shape[0] != adata.n_obs else z).astype(np.float32)
        elif m == "scvi":
            adata.obsm[key] = _scvi(p, adata, prm, bk)
        elif m == "harmony_r":
            st = RB.tmpdir(p.outdir, "harmony_r"); RB.stage(adata, st, embeddings=["X_pca"])
            RB.run("harmony", st, dict(batch=bk, dims=npcs), log=p.log)
            adata.obsm[key] = pd.read_csv(st / "emb_out_harmony.csv", index_col=0).reindex(adata.obs_names).values.astype(np.float32)
        made.append(key)
    # one UMAP per embedding, for the before / after figure
    rp = p.params["reduce"]
    for key in made:
        tmp = adata.copy() if key != "X_pca" else adata
        if key == "X_pca" and "X_umap_unintegrated" in adata.obsm:
            continue
        neighbors_umap(p, tmp, key, npcs if key == "X_pca" else None, rp)
        adata.obsm[f"X_umap_{key[2:]}"] = tmp.obsm["X_umap"].copy()
    if "X_umap_unintegrated" in adata.obsm:
        adata.obsm["X_umap_pca"] = adata.obsm["X_umap_unintegrated"].copy()
    info = dict(batch_key=bk, embeddings=made)
    table = None
    if prm.get("benchmark", True) and len(made) > 1:
        table = benchmark(p, adata, bk, prm.get("label_key"), made, npcs)
        info["scib"] = table.reset_index().to_dict("records")
    use = prm.get("use", "best")
    if use == "best":
        if table is not None:
            # the unintegrated baseline is shown for reference but only chosen when it is the only option: without real cell-type labels
            # the bio-conservation scores are computed against clusters of the unintegrated data, which would favour it unfairly
            cand = [m for m in made if m != "X_pca"] or made
            use = table["Total"].astype(float).reindex(cand).idxmax()
        else:
            use = made[-1]
    if use not in adata.obsm:
        p.log(f"{LABEL.get(use, use)} was not computed; using {LABEL[made[-1]]}."); use = made[-1]
    u["rep"] = use; u["batch_key"] = bk
    p.log(f"Using {LABEL.get(use, use)} for neighbors, UMAP and clustering.")
    sc.pp.neighbors(adata, n_neighbors=rp["n_neighbors"], use_rep=use, n_pcs=npcs if use == "X_pca" else None, random_state=rp.get("seed", 0))
    adata.obsm["X_umap"] = adata.obsm[f"X_umap_{use[2:]}"].copy()
    info["used"] = use
    info["summary"] = " vs ".join(LABEL[k] for k in made[1:]) + f" · using {LABEL.get(use, use)}" + (" · scIB" if table is not None else "")
    return adata, info


def _scvi(p, adata, prm, bk):
    import scvi
    import anndata as ad
    hv = adata.var["highly_variable"].values if "highly_variable" in adata.var else np.ones(adata.n_vars, bool)
    tmp = ad.AnnData(X=adata.layers["counts"][:, hv].copy(), obs=adata.obs[[bk]].copy())
    tmp.layers["counts"] = tmp.X.copy()
    scvi.settings.seed = 0
    scvi.model.SCVI.setup_anndata(tmp, layer="counts", batch_key=bk)
    model = scvi.model.SCVI(tmp, n_latent=prm.get("scvi_latent", 30), n_layers=2, gene_likelihood="nb")
    kw = {}
    if prm.get("scvi_epochs"):
        kw["max_epochs"] = int(prm["scvi_epochs"])
    p.log(f"Training scVI on {tmp.n_obs:,} cells × {tmp.n_vars:,} HVGs (this can take a while on CPU)")
    model.train(early_stopping=True, enable_progress_bar=False, **kw)
    try:
        model.save(str(p.path("models", "scvi")), overwrite=True)
    except Exception:
        pass
    return model.get_latent_representation().astype(np.float32)


def benchmark(p, adata, bk, label_key, embeddings, npcs):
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
    p.log("scIB total: " + ", ".join(f"{LABEL.get(i, i)} {df.loc[i, 'Total']:.3f}" for i in df.index))
    return df
