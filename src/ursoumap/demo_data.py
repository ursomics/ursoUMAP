"""Synthetic single-cell data for the demo and the tests: cell types with marker genes, several samples with a batch effect,
mitochondrial / ribosomal / hemoglobin genes, cycling cells, a few dying cells and doublets."""
from __future__ import annotations
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

from .genes import S_GENES, G2M_GENES

TYPES = {
    "T cells": ["CD3D", "CD3E", "IL7R", "CD2", "TRAC", "LCK"],
    "CD8 T": ["CD8A", "CD8B", "GZMK", "NKG7", "CCL5", "GZMA"],
    "B cells": ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "PAX5"],
    "Monocytes": ["LYZ", "CD14", "S100A8", "S100A9", "FCN1", "VCAN"],
    "NK cells": ["GNLY", "KLRD1", "PRF1", "FCGR3A", "KLRF1", "NCAM1"],
    "DC": ["FCER1A", "CST3", "CLEC10A", "CD1C", "HLA-DQA1", "ITGAX"],
    "Platelets": ["PPBP", "PF4", "GP9", "ITGA2B", "TUBB1", "GNG11"],
}


def make(n_cells=2400, n_samples=3, n_other=1500, seed=0, batch_strength=0.35) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    markers = [g for v in TYPES.values() for g in v]
    mt = [f"MT-{g}" for g in ("ND1", "ND2", "CO1", "CO2", "ATP8", "ATP6", "CO3", "ND3", "ND4L", "ND4", "ND5", "ND6", "CYB")]
    ribo = [f"RPS{i}" for i in range(2, 30)] + [f"RPL{i}" for i in range(3, 40)]
    hb = ["HBA1", "HBA2", "HBB"]
    cc = list(dict.fromkeys(S_GENES + G2M_GENES))
    other = [f"GENE{i:05d}" for i in range(n_other)]
    genes = list(dict.fromkeys(markers + mt + ribo + hb + cc + other))
    G = len(genes); gi = {g: i for i, g in enumerate(genes)}
    base = rng.gamma(0.4, 1.0, G) * 0.4
    base[[gi[g] for g in ribo]] = rng.uniform(3, 8, len(ribo))
    base[[gi[g] for g in mt]] = rng.uniform(1, 3, len(mt))
    base[[gi[g] for g in hb]] = 0.01
    names = list(TYPES)
    props = np.array([0.3, 0.15, 0.15, 0.2, 0.1, 0.06, 0.04])
    ctype = rng.choice(len(names), n_cells, p=props / props.sum())
    sample = rng.integers(0, n_samples, n_cells)
    batch_eff = rng.lognormal(0, batch_strength, (n_samples, G))
    prog = np.zeros((len(names), G))
    for k, t in enumerate(names):
        prog[k, [gi[g] for g in TYPES[t]]] = rng.uniform(6, 14, len(TYPES[t]))
        # a few hundred type-specific background genes, so clusters exist beyond the named markers
        prog[k, rng.choice(len(other), 40, replace=False) + gi[other[0]]] = rng.uniform(1.5, 4, 40)
    mu = base[None, :] + prog[ctype]
    mu = mu * batch_eff[sample]
    # cycling cells (some T cells and B cells)
    cyc = rng.random(n_cells) < 0.12
    phase = np.where(cyc, rng.choice(["S", "G2M"], n_cells), "G1")
    for ph, gl in (("S", S_GENES), ("G2M", G2M_GENES)):
        idx = [gi[g] for g in gl if g in gi]
        mu[np.ix_(phase == ph, idx)] += rng.uniform(2, 5, len(idx))
    size = rng.lognormal(np.log(1.0), 0.35, n_cells)
    # dying cells: high MT, fewer genes
    dying = rng.random(n_cells) < 0.05
    mu[np.ix_(dying, [gi[g] for g in mt])] *= 12
    size[dying] *= 0.35
    # red blood cell contamination
    rbc = rng.random(n_cells) < 0.01
    mu[np.ix_(rbc, [gi[g] for g in hb])] = 200
    lam = mu * size[:, None] * (2500 / mu.sum(1, keepdims=True).mean())
    X = rng.poisson(lam).astype(np.float32)
    # doublets: sum of two cells of different types
    nd = int(0.04 * n_cells)
    a = rng.choice(n_cells, nd, replace=False); b = rng.choice(n_cells, nd, replace=False)
    X[a] = X[a] + X[b]
    is_dbl = np.zeros(n_cells, bool); is_dbl[a] = True
    obs = pd.DataFrame(dict(sample=[f"S{s + 1}" for s in sample], true_type=[names[k] for k in ctype], true_phase=phase,
                            true_doublet=is_dbl, true_dying=dying), index=[f"cell{i:05d}-{sample[i] + 1}" for i in range(n_cells)])
    obs["condition"] = np.where(sample % 2 == 0, "ctrl", "treated")
    adata = ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=pd.DataFrame(index=genes))
    for c in ("sample", "true_type", "true_phase", "condition"):
        adata.obs[c] = adata.obs[c].astype("category")
    return adata


def write_demo(path, **kw):
    a = make(**kw)
    a.write_h5ad(str(path))
    return str(path)
