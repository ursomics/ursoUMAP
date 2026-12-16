"""Files that are already analysed (an .h5ad or Seurat .rds with a UMAP and clusters): find what is there and use it as it is,
so steps 2-8 are not run again. Nothing is recalculated except log-normalized expression for figures (from the raw counts)."""
from __future__ import annotations
import time

import numpy as np

QC_COLS = ("n_genes_by_counts", "total_counts", "nCount_RNA", "nFeature_RNA", "pct_counts_mt", "percent.mt")
DOUBLET_COLS = ("doublet_score", "predicted_doublet", "scDblFinder.class", "scDblFinder.score", "scrublet_score")
PHASE_COLS = ("phase", "Phase", "S_score", "S.Score", "G2M_score", "G2M.Score")
CLUSTER_COLS = ("leiden", "louvain", "seurat_clusters", "clusters", "cluster", "kmeans", "hclust", "hdbscan")
INTEGRATED = ("X_harmony", "X_scVI", "X_scvi", "X_scanorama", "X_mnn", "X_fastmnn", "X_scANVI", "X_integrated", "X_rpca", "X_cca")


def _cluster_col(obs):
    for c in CLUSTER_COLS:
        if c in obs and 1 < obs[c].nunique() < max(3, len(obs) // 3):
            return c
    for c in obs.columns:   # Seurat FindClusters writes RNA_snn_res.0.8 and the like
        if str(c).startswith(("RNA_snn_res.", "SCT_snn_res.", "integrated_snn_res.", "leiden_", "louvain_")) and 1 < obs[c].nunique() < max(3, len(obs) // 3):
            return c
    return None


def detect(adata) -> dict:
    """What an analysed file already holds. 'analysed' is True when it has a 2-D embedding and a cluster column."""
    obs, obsm = adata.obs, adata.obsm
    emb = next((k for k in ("X_umap", "X_tsne", "X_pacmap", "X_trimap") if k in obsm), None)
    rep = next((k for k in INTEGRATED if k in obsm), None)
    ck = _cluster_col(obs)
    from .cluster import CELLTYPE_COLS
    found = dict(
        embedding=emb, pca="X_pca" in obsm, integrated=rep, clusters=ck,
        qc=any(c in obs for c in QC_COLS), doublets=next((c for c in DOUBLET_COLS if c in obs), None),
        phase=next((c for c in PHASE_COLS if c in obs), None), hvg="highly_variable" in adata.var,
        cell_types=[c for c in CELLTYPE_COLS if c in obs],
    )
    found["analysed"] = bool(emb and ck)
    return found


def describe(found) -> str:
    bits = []
    if found.get("embedding"):
        bits.append(found["embedding"].replace("X_", "").upper())
    if found.get("pca"):
        bits.append("PCA")
    if found.get("integrated"):
        bits.append(found["integrated"].replace("X_", ""))
    if found.get("clusters"):
        bits.append(f"clusters '{found['clusters']}'")
    if found.get("cell_types"):
        bits.append("cell types " + ", ".join(f"'{c}'" for c in found["cell_types"]))
    if found.get("doublets"):
        bits.append("doublet calls")
    if found.get("phase"):
        bits.append("cell-cycle phase")
    return ", ".join(bits)


def import_existing(p, adata):
    """Mark steps 2-8 as done from what the file holds (steps it has nothing for are marked skipped; run them to add them).
    Returns the list of steps imported, or [] when the file is not analysed."""
    import scanpy as sc
    from .core import urso
    found = detect(adata)
    if not found["analysed"]:
        return []
    u = urso(adata)
    # expression for figures: log-normalized from the raw counts (the file's own normalized values were replaced by the counts on reading)
    adata.X = adata.layers["counts"].copy(); sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
    ck = found["clusters"]
    if ck not in ("leiden", "louvain", "kmeans", "hclust", "hdbscan"):
        adata.obs[ck] = adata.obs[ck].astype(str).astype("category")
    m = "louvain" if ck in ("seurat_clusters",) or ck.startswith(("RNA_snn_res.", "SCT_snn_res.", "integrated_snn_res.", "louvain")) else \
        "leiden" if ck.startswith("leiden") else ck if ck in ("kmeans", "hclust", "hdbscan") else "imported"
    rep = found["integrated"] or ("X_pca" if found["pca"] else None)
    u.update(cluster_key=ck, cluster_method=m, imported=True, embedding=(found["embedding"] or "X_umap").replace("X_", ""), basis="X_pca")
    if rep:
        u["rep"] = rep; u["n_pcs"] = int(adata.obsm[rep].shape[1])
    if found["embedding"] and found["embedding"] != "X_umap" and "X_umap" not in adata.obsm:
        adata.obsm["X_umap"] = adata.obsm[found["embedding"]]
    n, g = int(adata.n_obs), int(adata.n_vars)
    now = time.strftime("%Y-%m-%d %H:%M")
    have = {
        "qc": (True, "from the file (already filtered)"),
        "doublets": (bool(found["doublets"]), f"from the file ('{found['doublets']}')" if found["doublets"] else ""),
        "normalize": (True, "log-normalized again from the raw counts" + ("; variable genes from the file" if found["hvg"] else "")),
        "reduce": (True, ("PCA and " if found["pca"] else "") + f"{(found['embedding'] or 'X_umap').replace('X_', '').upper()} from the file"),
        "cellcycle": (bool(found["phase"]), f"from the file ('{found['phase']}')" if found["phase"] else ""),
        "integrate": (bool(found["integrated"]), f"{found['integrated'].replace('X_', '')} from the file" if found["integrated"] else ""),
        "cluster": (True, f"'{ck}' from the file · {adata.obs[ck].nunique()} clusters"),
    }
    imported = []
    for step, (ok, what) in have.items():
        if ok:
            p.done[step] = dict(summary=what, imported=True, time=0, at=now, n_cells=n, n_genes=g, params=dict(p.params[step]))
            imported.append(step)
        else:
            p.done[step] = dict(summary="not in the file; skipped (run it to add it)", skipped=True, imported=True, at=now)
    p.done["cluster"].update(column=ck, method=m, n_clusters=int(adata.obs[ck].nunique()))
    gb = p.params["markers"].get("groupby")
    if not gb or gb not in adata.obs or gb in ("leiden", "louvain", "kmeans", "hclust", "hdbscan"):
        p.params["markers"]["groupby"] = ck   # markers (step 9) of the file's own clusters
    p.params["cluster"]["method"] = m if m in ("leiden", "louvain", "kmeans", "hclust", "hdbscan") else p.params["cluster"]["method"]
    p.log(f"This file is already analysed ({describe(found)}). Using those results as they are: "
          f"{', '.join(imported)} marked done, nothing recalculated. Run a step again to redo it with your settings.")
    return imported
