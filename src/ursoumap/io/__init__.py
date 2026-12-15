"""Reading .h5ad / .rds input and writing the final objects."""
from __future__ import annotations
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def _is_counts(m, n=2000) -> bool:
    if m is None:
        return False
    sub = m[: min(n, m.shape[0])]
    vals = sub.data if sp.issparse(sub) else np.asarray(sub).ravel()
    if vals.size == 0:
        return True
    vals = vals[: 200000]
    return bool(np.all(vals >= 0) and np.allclose(vals, np.round(vals)))


def read_input(path, counts_layer="auto", log=print, outdir=None) -> ad.AnnData:
    path = Path(str(path)).expanduser()
    if not path.exists():
        raise FileNotFoundError(f"{path} does not exist")
    suf = path.suffix.lower()
    if suf == ".rds":
        adata = read_rds(path, log=log, outdir=outdir)
    elif suf in (".h5ad", ".h5"):
        if suf == ".h5":
            import scanpy as sc
            adata = sc.read_10x_h5(str(path))
        else:
            adata = ad.read_h5ad(str(path))
    elif suf == ".loom":
        adata = ad.read_loom(str(path))
    else:
        raise ValueError(f"Unsupported file type '{suf}'. Use .h5ad or .rds (or a 10x .h5).")
    adata.var_names_make_unique(); adata.obs_names_make_unique()
    # find raw counts
    src = counts_layer
    if src == "auto":
        if "counts" in adata.layers:
            src = "counts"
        elif adata.raw is not None and _is_counts(adata.raw.X):
            src = "raw"
        elif _is_counts(adata.X):
            src = "X"
        else:
            cand = [k for k in adata.layers if _is_counts(adata.layers[k])]
            if cand:
                src = cand[0]
            else:
                raise ValueError("No raw counts found (no 'counts' layer, .raw or integer X). Pick where they are under 'Raw counts are in'.")
    if src == "raw":
        raw = adata.raw.to_adata()
        counts = raw[:, adata.var_names].X if set(adata.var_names) <= set(raw.var_names) else None
        if counts is None:  # .raw has more genes than X: use all of them
            adata = ad.AnnData(X=raw.X, obs=adata.obs, var=raw.var, obsm=adata.obsm, uns=adata.uns)
            counts = adata.X
    elif src == "X":
        counts = adata.X
    else:
        if src not in adata.layers:
            raise KeyError(f"Layer '{src}' not in the file (layers: {list(adata.layers)})")
        counts = adata.layers[src]
    counts = sp.csr_matrix(counts) if not sp.issparse(counts) else counts.tocsr()
    adata.layers["counts"] = counts.astype(np.float32)
    adata.X = adata.layers["counts"].copy()
    adata.raw = None
    log(f"Raw counts taken from {src}. {adata.n_obs:,} cells × {adata.n_vars:,} genes.")
    for c in adata.obs.columns:
        if adata.obs[c].dtype == object:
            adata.obs[c] = adata.obs[c].astype(str).astype("category")
    return adata


def read_rds(path, log=print, outdir=None) -> ad.AnnData:
    from .. import rbridge as RB
    folder = RB.tmpdir(outdir or Path(path).parent, "read_rds")
    RB.run("read_rds", folder, dict(path=str(path)), log=log)
    counts = RB.read_mtx(folder, "counts.mtx")
    genes = pd.read_csv(folder / "genes.tsv", sep="\t", header=None)[0].astype(str).values
    meta = pd.read_csv(folder / "meta.csv", index_col=0)
    meta.index = meta.index.astype(str)
    adata = ad.AnnData(X=counts, obs=meta, var=pd.DataFrame(index=genes))
    adata.layers["counts"] = counts.copy()
    for f in folder.glob("emb_*.csv"):
        e = pd.read_csv(f, index_col=0).reindex(adata.obs_names)
        name = f.stem[4:]
        key = {"pca": "X_pca", "umap": "X_umap", "harmony": "X_harmony", "tsne": "X_tsne"}.get(name.lower(), "X_" + name)
        adata.obsm[key] = e.values.astype(np.float32)
    log(f"Read Seurat object: {adata.n_obs:,} cells, {adata.n_vars:,} genes, reductions: {', '.join(adata.obsm) or 'none'}")
    return adata


def write_h5ad(adata, path):
    a = adata.copy()
    for k in list(a.uns):
        if k.startswith("_"):
            del a.uns[k]
    a.write_h5ad(str(path), compression="gzip")
    return str(path)


def write_rds(adata, path, outdir, log=print):
    from .. import rbridge as RB
    folder = RB.tmpdir(outdir, "write_rds")
    RB.stage(adata, folder, embeddings=[k for k in adata.obsm if k.startswith("X_")], with_data=True)
    RB.run("write_rds", folder, dict(out=str(path)), log=log)
    return str(path)
