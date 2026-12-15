"""Running the Seurat / R steps.

Python writes the counts (Matrix Market), the cell metadata and any embeddings to a stage folder, runs
R/urso.R <task> <stage> <args.json> with Rscript, and reads back the CSV / MTX files the R task wrote.
"""
from __future__ import annotations
import json, os, shutil, subprocess, tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

R_DIR = Path(__file__).parent / "R"


def rscript() -> str | None:
    from .tools import find_rscript
    return find_rscript()


def counts_matrix(adata):
    m = adata.layers["counts"] if "counts" in adata.layers else adata.X
    return m if sp.issparse(m) else sp.csr_matrix(m)


def stage(adata, folder, embeddings=(), with_data=False):
    """Write what R needs: counts.mtx (genes x cells), genes.tsv, cells.tsv, meta.csv, emb_<name>.csv."""
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    scipy.io.mmwrite(str(folder / "counts.mtx"), counts_matrix(adata).T.tocsr().astype(np.float32), field="real")
    if with_data:
        X = adata.X if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
        scipy.io.mmwrite(str(folder / "data.mtx"), X.T.tocsr().astype(np.float32), field="real")
    pd.Series(adata.var_names).to_csv(folder / "genes.tsv", sep="\t", index=False, header=False)
    pd.Series(adata.obs_names).to_csv(folder / "cells.tsv", sep="\t", index=False, header=False)
    obs = adata.obs.copy()
    for c in obs.columns:
        if str(obs[c].dtype) == "category":
            obs[c] = obs[c].astype(str)
    obs.to_csv(folder / "meta.csv")
    for e in embeddings:
        if e in adata.obsm:
            pd.DataFrame(np.asarray(adata.obsm[e]), index=adata.obs_names).to_csv(folder / f"emb_{e}.csv")
    if "highly_variable" in adata.var:
        pd.Series(adata.var_names[adata.var["highly_variable"].values]).to_csv(folder / "hvg.tsv", sep="\t", index=False, header=False)
    return folder


def run(task: str, folder, args: dict | None = None, log=print):
    rs = rscript()
    if not rs:
        raise RuntimeError("R (Rscript) was not found. Install R and the Seurat package, or choose the Scanpy option for this step.")
    folder = Path(folder)
    (folder / "args.json").write_text(json.dumps(args or {}))
    cmd = [rs, "--vanilla", str(R_DIR / "urso.R"), task, str(folder), str(folder / "args.json")]
    log("$ " + " ".join(cmd))
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    for line in p.stdout:
        log("  R: " + line.rstrip())
    if p.wait() != 0:
        raise RuntimeError(f"R task '{task}' failed (exit {p.returncode}); see the log above.")
    return folder


def tmpdir(outdir, name):
    d = Path(outdir) / "r_stage" / name
    if d.exists():
        shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_meta(folder, name="out_meta.csv"):
    return pd.read_csv(Path(folder) / name, index_col=0)


def read_mtx(folder, name):
    """genes x cells mtx written by R -> cells x genes csr."""
    return sp.csr_matrix(scipy.io.mmread(str(Path(folder) / name)).T)
