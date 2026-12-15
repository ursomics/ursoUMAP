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


SAMPLE_COLS = ("sample", "sample_id", "orig.ident", "batch", "library_id", "donor")


def suggest_sample_key(obs) -> str:
    """A likely sample column: a common name with 2 .. n/20 distinct values."""
    for c in SAMPLE_COLS:
        if c in obs and 1 < obs[c].nunique() < max(2, len(obs) // 20):
            return c
    return ""


def _peek_counts(elem) -> bool:
    """Whole, non-negative numbers in the first part of a matrix stored in an .h5ad (dense or sparse)."""
    import h5py
    if isinstance(elem, h5py.Group):
        if "data" not in elem:
            return False
        vals = elem["data"][: 200000]
    else:
        vals = elem[: min(200, elem.shape[0])].ravel()
    vals = np.asarray(vals, dtype=np.float64)
    return bool(vals.size == 0 or (np.all(vals >= 0) and np.allclose(vals, np.round(vals))))


def inspect(path) -> tuple[dict, pd.DataFrame | None]:
    """Look into an input file without loading the expression matrix.
    Returns (info, obs): cells, genes, where the raw counts are, layers, columns, a likely sample column and species."""
    from .. import genes as G
    path = Path(str(path)).expanduser()
    if not path.exists():
        raise FileNotFoundError(f"{path} does not exist")
    suf = path.suffix.lower()
    info = dict(path=str(path), kind=suf.lstrip("."), size_mb=round(path.stat().st_size / 1e6, 1))
    if suf != ".h5ad":
        info["note"] = ("A Seurat .rds is opened with R when you press Run; its details show then." if suf == ".rds"
                        else "Details show after you press Run.")
        return info, None
    import h5py
    from anndata.io import read_elem
    with h5py.File(path, "r") as f:
        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
        layers = list(f["layers"].keys()) if "layers" in f else []
        has_raw = "raw" in f and "X" in f["raw"]
        if "counts" in layers:
            counts = "counts layer"
        elif has_raw and _peek_counts(f["raw"]["X"]):
            counts = ".raw"
        elif "X" in f and _peek_counts(f["X"]):
            counts = "X"
        else:
            cand = [k for k in layers if _peek_counts(f["layers"][k])]
            counts = f"layer '{cand[0]}'" if cand else ""
        obsm = list(f["obsm"].keys()) if "obsm" in f else []
    obs.index = obs.index.astype(str)
    info.update(n_cells=int(obs.shape[0]), n_genes=int(var.shape[0]), layers=layers, has_raw=bool(has_raw), counts=counts,
                obsm=obsm, sample_key=suggest_sample_key(obs), species=G.guess_species(var.index),
                barcodes=[str(x) for x in obs.index[:3]])
    return info, obs
