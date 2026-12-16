"""Steps 1-6: data, QC, ambient RNA & doublets, normalization + HVG, PCA/neighbors/UMAP, cell cycle."""
from __future__ import annotations
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
from pathlib import Path

from .. import genes as G
from .. import rbridge as RB


def _sc():
    import scanpy as sc
    sc.settings.verbosity = 1
    return sc


def sample_key(p, adata):
    k = p.params["data"].get("sample_key")
    return k if k and k in adata.obs and adata.obs[k].nunique() > 1 else None


def species(p, adata):
    sp_ = p.params["data"].get("species", "auto")
    if sp_ == "auto":
        sp_ = adata.uns.get("urso", {}).get("species") or G.guess_species(adata.var_names)
    return sp_


def urso(adata) -> dict:
    if "urso" not in adata.uns or not isinstance(adata.uns["urso"], dict):
        adata.uns["urso"] = {}
    return adata.uns["urso"]


# ---------------------------------------------------------------------------------------------------- 1 data
def run_data(p, _adata, prm):
    from ..io import read_input
    if not prm.get("path"):
        raise ValueError("Choose an .h5ad or .rds file.")
    adata = read_input(prm["path"], prm.get("counts_layer", "auto"), log=p.log, outdir=p.outdir)
    if p.meta_ops:
        p.log(f"Re-applying {len(p.meta_ops)} cell metadata edit(s)")
        p._replay(adata)
    p.preview = None; p.inspect_info = None
    sk = prm.get("sample_key")
    if not sk:
        from ..io import suggest_sample_key
        sk = suggest_sample_key(adata.obs)
        if sk:
            p.params["data"]["sample_key"] = sk; p.log(f"Sample column: '{sk}' (found automatically)")
    if sk and sk not in adata.obs:
        raise KeyError(f"Sample column '{sk}' is not in the cell metadata. Columns: {', '.join(adata.obs.columns)}")
    if sk:
        adata.obs[sk] = adata.obs[sk].astype(str).astype("category")
    sp_ = prm.get("species", "auto")
    if sp_ == "auto":
        sp_ = G.guess_species(adata.var_names)
    u = urso(adata); u["species"] = sp_; u["source"] = str(prm["path"])
    if sp_ == "other" and str(prm.get("species_name") or "").strip():
        u["species_name"] = str(prm["species_name"]).strip()
    mt, ribo, hb = G.flags(adata.var_names, sp_)
    adata.var["mt"], adata.var["ribo"], adata.var["hb"] = mt, ribo, hb
    nsamp = adata.obs[sk].nunique() if sk else 1
    p.log(f"Species: {u.get('species_name') or sp_}. {int(mt.sum())} mitochondrial, {int(ribo.sum())} ribosomal, {int(hb.sum())} hemoglobin genes.")
    return adata, dict(summary=f"{adata.n_obs:,} cells · {nsamp} sample{'s' if nsamp != 1 else ''}", samples=int(nsamp), species=sp_)


# ---------------------------------------------------------------------------------------------------- 2 QC
def qc_metrics(adata):
    sc = _sc()
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], layer="counts", percent_top=None, log1p=True, inplace=True)
    return adata


def _mad(x):
    return np.median(np.abs(x - np.median(x)))


def run_qc(p, adata, prm):
    sc = _sc()
    if "mt" not in adata.var:
        mt, ribo, hb = G.flags(adata.var_names, species(p, adata)); adata.var["mt"], adata.var["ribo"], adata.var["hb"] = mt, ribo, hb
    qc_metrics(adata)
    sk = sample_key(p, adata)
    obs = adata.obs
    fail = pd.DataFrame(False, index=obs.index, columns=["low_genes", "high_genes", "low_counts", "high_counts", "high_mt", "high_hb"])
    thr = {}
    if prm["engine"] == "seurat":
        p.log("QC metrics with Seurat PercentageFeatureSet (R)")
        st = RB.tmpdir(p.outdir, "qc"); RB.stage(adata, st)
        RB.run("qc", st, dict(mt_pattern="^(MT|mt)-", ribo_pattern="^(RP[SL]|Rp[sl])[0-9]", hb_pattern="^(HB[^(P|E|S)]|Hb[^(p|e|s)])"), log=p.log)
        m = RB.read_meta(st)
        for a, b in (("percent.mt", "pct_counts_mt"), ("percent.ribo", "pct_counts_ribo"), ("percent.hb", "pct_counts_hb")):
            if a in m:
                obs[b] = m[a].reindex(obs.index).values
    groups = obs.groupby(obs[sk].astype(str), observed=True).groups if (sk and prm.get("per_sample", True)) else {"all": obs.index}
    for g, idx in groups.items():
        o = obs.loc[idx]
        t = {}
        if prm["mode"] == "mad":
            n = prm["nmads"]
            for col, lo, hi in (("log1p_n_genes_by_counts", "low_genes", "high_genes"), ("log1p_total_counts", "low_counts", "high_counts")):
                x = o[col].values; med, mad = np.median(x), _mad(x)
                t[col] = (float(np.expm1(med - n * mad)), float(np.expm1(med + n * mad)))
                fail.loc[idx, lo] = x < med - n * mad; fail.loc[idx, hi] = x > med + n * mad
            x = o["pct_counts_mt"].values; med, mad = np.median(x), _mad(x)
            mt_hi = min(prm["max_pct_mt"], med + prm["nmads_mt"] * mad) if mad > 0 else prm["max_pct_mt"]
            t["pct_counts_mt"] = (None, float(mt_hi))
            fail.loc[idx, "high_mt"] = x > mt_hi
        else:
            ng, nc = o["n_genes_by_counts"].values, o["total_counts"].values
            fail.loc[idx, "high_genes"] = (ng > prm["max_genes"]) if prm["max_genes"] else False
            fail.loc[idx, "low_counts"] = nc < prm["min_counts"]
            fail.loc[idx, "high_counts"] = (nc > prm["max_counts"]) if prm["max_counts"] else False
            fail.loc[idx, "high_mt"] = o["pct_counts_mt"].values > prm["max_pct_mt"]
            t = {"n_genes_by_counts": (prm["min_genes"], prm["max_genes"] or None), "total_counts": (prm["min_counts"], prm["max_counts"] or None),
                 "pct_counts_mt": (None, prm["max_pct_mt"])}
        thr[str(g)] = t
    fail["low_genes"] |= obs["n_genes_by_counts"].values < prm["min_genes"]
    fail["high_hb"] = obs["pct_counts_hb"].values > prm["max_pct_hb"]
    keep = ~fail.any(axis=1)
    obs["qc_pass"] = keep.values
    reason = fail.apply(lambda r: ",".join(c for c in fail.columns if r[c]), axis=1)
    obs["qc_fail_reason"] = reason.values
    # full table for before/after plots
    cols = [c for c in ["n_genes_by_counts", "total_counts", "pct_counts_mt", "pct_counts_ribo", "pct_counts_hb", "qc_pass", "qc_fail_reason"] if c in obs]
    keepcols = ([sk] if sk else []) + cols
    obs[keepcols].to_csv(p.path("tables", "qc_all_cells.csv"))
    per = obs.groupby(obs[sk].astype(str) if sk else pd.Series("all", index=obs.index), observed=True)["qc_pass"].agg(["size", "sum"])
    per.columns = ["cells_before", "cells_after"]; per["removed"] = per.cells_before - per.cells_after
    per["pct_kept"] = (100 * per.cells_after / per.cells_before).round(1)
    per.to_csv(p.path("tables", "qc_summary.csv"))
    n0 = adata.n_obs
    adata = adata[keep.values].copy()
    g0 = adata.n_vars
    if prm["min_cells"] > 0:
        sc.pp.filter_genes(adata, min_cells=prm["min_cells"])
    adata.X = adata.layers["counts"].copy()
    import json
    u = urso(adata); u["qc_thresholds"] = json.dumps(_jsonable(thr))
    reasons = fail[~keep.values].sum().to_dict()
    p.log("Removed cells by reason: " + ", ".join(f"{k} {v:,}" for k, v in reasons.items() if v))
    return adata, dict(summary=f"{adata.n_obs:,} of {n0:,} cells kept · {adata.n_vars:,} genes", removed=int(n0 - adata.n_obs),
                       genes_removed=int(g0 - adata.n_vars), thresholds=thr, per_sample=per.reset_index().to_dict("records"))


def _jsonable(d):
    import json
    return json.loads(json.dumps(d, default=lambda o: None if o is None else float(o)))


# ---------------------------------------------------------------------------------------------------- 3 ambient + doublets
def run_doublets(p, adata, prm):
    sc = _sc()
    sk = sample_key(p, adata)
    info = {}
    amb = prm["ambient"]
    if amb != "none":
        adata = _ambient(p, adata, prm, sk)
        info["ambient"] = amb
    dm = prm["doublet_method"]
    if dm == "scrublet":
        p.log("Scrublet" + (f", per {sk}" if sk else ""))
        tmp = ad.AnnData(X=adata.layers["counts"].copy(), obs=adata.obs[[sk]] if sk else pd.DataFrame(index=adata.obs_names))
        tmp.var_names = adata.var_names
        sc.pp.scrublet(tmp, batch_key=sk, expected_doublet_rate=prm["expected_rate"], random_state=0)
        adata.obs["doublet_score"] = tmp.obs["doublet_score"].values
        adata.obs["predicted_doublet"] = tmp.obs["predicted_doublet"].values.astype(bool)
        try:
            u = urso(adata); u["scrublet_threshold"] = float(tmp.uns["scrublet"].get("threshold", np.nan))
        except Exception:
            pass
    elif dm == "scdblfinder":
        st = RB.tmpdir(p.outdir, "scdblfinder"); RB.stage(adata, st)
        RB.run("scdblfinder", st, dict(sample=sk or "", dbr=prm["expected_rate"]), log=p.log)
        m = RB.read_meta(st).reindex(adata.obs_names)
        adata.obs["doublet_score"] = m["scDblFinder.score"].values
        adata.obs["predicted_doublet"] = (m["scDblFinder.class"].astype(str) == "doublet").values
    n = 0
    if dm != "none":
        n = int(adata.obs["predicted_doublet"].sum())
        tab = adata.obs.groupby(adata.obs[sk].astype(str) if sk else pd.Series("all", index=adata.obs_names), observed=True)["predicted_doublet"].agg(["size", "sum"])
        tab.columns = ["cells", "doublets"]; tab["pct"] = (100 * tab.doublets / tab.cells).round(2)
        tab.to_csv(p.path("tables", "doublets_per_sample.csv"))
        info["per_sample"] = tab.reset_index().to_dict("records")
        if prm["remove"]:
            adata = adata[~adata.obs["predicted_doublet"].values].copy()
    adata.X = adata.layers["counts"].copy()
    s = (f"{amb} · " if amb != "none" else "") + (f"{dm} · {n:,} doublets" + (" removed" if prm["remove"] else " flagged") if dm != "none" else "no doublet calls")
    info["summary"] = s; info["doublets"] = n
    return adata, info


def _ambient(p, adata, prm, sk):
    amb = prm["ambient"]
    if amb == "decontx":
        st = RB.tmpdir(p.outdir, "decontx"); RB.stage(adata, st)
        RB.run("decontx", st, dict(sample=sk or ""), log=p.log)
        corrected = RB.read_mtx(st, "decontx_counts.mtx")
        m = RB.read_meta(st).reindex(adata.obs_names)
        adata.layers["counts_raw"] = adata.layers["counts"].copy()
        adata.layers["counts"] = sp.csr_matrix(np.round(corrected)).astype(np.float32) if not sp.issparse(corrected) else corrected.astype(np.float32)
        adata.obs["decontX_contamination"] = m["decontX_contamination"].values
        p.log(f"decontX: median contamination {np.median(adata.obs['decontX_contamination']):.3f}")
    elif amb == "soupx":
        if not prm.get("raw_path"):
            raise ValueError("SoupX needs the raw (unfiltered) matrix: set 'Raw (unfiltered) matrix'.")
        st = RB.tmpdir(p.outdir, "soupx"); RB.stage(adata, st)
        RB.run("soupx", st, dict(sample=sk or "", raw=prm["raw_path"]), log=p.log)
        corrected = RB.read_mtx(st, "soupx_counts.mtx")
        adata.layers["counts_raw"] = adata.layers["counts"].copy()
        adata.layers["counts"] = corrected.astype(np.float32)
        m = RB.read_meta(st).reindex(adata.obs_names)
        if "soupx_rho" in m:
            adata.obs["soupx_rho"] = m["soupx_rho"].values
    elif amb == "cellbender":
        adata = _cellbender(p, adata, prm, sk)
    return adata


def _cellbender(p, adata, prm, sk):
    """Runs `cellbender remove-background` on each raw .h5 and replaces the counts of the cells we have."""
    import shutil
    from pathlib import Path
    from ..tools import run as runcmd
    if not shutil.which("cellbender"):
        raise RuntimeError("CellBender is not installed (pip install cellbender). Or pick decontX, which needs no raw matrix.")
    raw = Path(prm.get("raw_path") or "").expanduser()
    if not raw.exists():
        raise FileNotFoundError(f"Raw matrix '{raw}' not found")
    samples = adata.obs[sk].astype(str).unique().tolist() if sk else ["all"]
    files = {s: (raw / f"{s}.h5" if raw.is_dir() else raw) for s in samples}
    import scanpy as sc
    adata.layers["counts_raw"] = adata.layers["counts"].copy()
    new = adata.layers["counts"].tolil()
    for s, f in files.items():
        if not f.exists():
            raise FileNotFoundError(f"No raw .h5 for sample {s}: expected {f}")
        out = p.path("cellbender", s, "out.h5")
        runcmd(["cellbender", "remove-background", "--input", f, "--output", out, "--expected-cells",
                str(int((adata.obs[sk].astype(str) == s).sum()) if sk else adata.n_obs)], log=p.log)
        cb = sc.read_10x_h5(str(out).replace(".h5", "_filtered.h5"))
        cb.var_names_make_unique()
        cells = adata.obs_names[(adata.obs[sk].astype(str) == s).values] if sk else adata.obs_names
        bc = [c.split("_")[-1] if c not in cb.obs_names else c for c in cells]
        common_g = adata.var_names.intersection(cb.var_names)
        ok = [i for i, b in enumerate(bc) if b in cb.obs_names]
        sub = cb[[bc[i] for i in ok], common_g].X
        rows = adata.obs_names.get_indexer(cells[ok]); cols = adata.var_names.get_indexer(common_g)
        new[np.ix_(rows, cols)] = sub
        p.log(f"CellBender {s}: {len(ok)} of {len(cells)} cells matched")
    adata.layers["counts"] = new.tocsr().astype(np.float32)
    return adata


# ---------------------------------------------------------------------------------------------------- 4 normalize + HVG
def run_normalize(p, adata, prm):
    sc = _sc()
    sk = sample_key(p, adata)
    adata.X = adata.layers["counts"].copy()
    ts = prm["target_sum"] or None
    sc.pp.normalize_total(adata, target_sum=ts)
    sc.pp.log1p(adata)
    u = urso(adata); u["norm"] = prm["method"]
    if prm["method"] == "scran":
        _scran(p, adata, sk)
    # genes that may not be HVGs
    excl = np.zeros(adata.n_vars, bool)
    ex = set(prm.get("exclude") or [])
    for k in ("mt", "ribo", "hb"):
        if k in ex and k in adata.var:
            excl |= adata.var[k].values.astype(bool)
    if "cc" in ex:
        s, g2m = G.cell_cycle_genes(adata.var_names); excl |= adata.var_names.isin(s + g2m)
    if prm["method"] == "sct":
        return _sct(p, adata, prm, excl)
    flavor = prm["hvg_flavor"]
    if prm["method"] == "pearson" and flavor != "pearson_residuals":
        flavor = "pearson_residuals"
    bk = sk if prm.get("batch_aware", True) else None
    n = min(prm["n_top_genes"], int((~excl).sum()))
    sub = adata[:, ~excl]
    sub = ad.AnnData(X=sub.layers["counts"] if flavor in ("seurat_v3", "pearson_residuals") else sub.X, obs=adata.obs[[bk]] if bk else None,
                     var=pd.DataFrame(index=sub.var_names))
    sub.X = sub.X.copy()
    if flavor in ("deviance", "scran"):
        bks = adata.obs[bk].astype(str).to_numpy() if bk else None
        if flavor == "deviance":
            score = _deviance(adata[:, ~excl].layers["counts"], bks); col = "deviance"
        else:
            score = _scran_hvg(p, adata[:, ~excl], sk if bk else None); col = "scran_bio"
        top = np.argsort(-np.nan_to_num(score, nan=-np.inf))[:n]
        hv = np.zeros(int((~excl).sum()), bool); hv[top] = True
        full = np.full(adata.n_vars, np.nan); full[~excl] = score; adata.var[col] = full
        hvf = np.zeros(adata.n_vars, bool); hvf[np.where(~excl)[0][hv]] = True
        adata.var["highly_variable"] = hvf
        adata.var["means"] = np.asarray(adata.X.mean(0)).ravel()
        for c_ in ("variances_norm", "dispersions_norm", "residual_variances", "deviance", "scran_bio"):
            if c_ != col and c_ in adata.var:
                del adata.var[c_]
        nh = int(hvf.sum())
        pd.Series(adata.var_names[hvf]).to_csv(p.path("tables", "variable_genes.csv"), index=False, header=["gene"])
        return adata, dict(summary=f"{NORM_NAMES[prm['method']]} · {nh:,} HVG ({'deviance' if flavor == 'deviance' else 'scran'})", n_hvg=nh)
    try:
        if flavor == "pearson_residuals":
            sc.experimental.pp.highly_variable_genes(sub, flavor="pearson_residuals", n_top_genes=n, batch_key=bk)
        else:
            kw = dict(flavor=flavor, n_top_genes=n, batch_key=bk)
            if flavor == "seurat_v3":
                kw["span"] = 0.3
            sc.pp.highly_variable_genes(sub, **kw)
    except Exception as e:
        if bk:
            p.log(f"HVG per sample failed ({e}); picking HVGs on all cells together."); sub.obs = pd.DataFrame(index=sub.obs_names)
            sc.pp.highly_variable_genes(sub, flavor=flavor if flavor != "pearson_residuals" else "seurat_v3", n_top_genes=n)
        else:
            raise
    for c in ("deviance", "scran_bio"):
        if c in adata.var:
            del adata.var[c]
    for c in ("highly_variable", "means", "variances", "variances_norm", "dispersions", "dispersions_norm", "highly_variable_rank", "residual_variances",
              "highly_variable_nbatches"):
        if c in sub.var:
            col = pd.Series(np.nan if sub.var[c].dtype.kind == "f" else False, index=adata.var_names, dtype=sub.var[c].dtype if c != "highly_variable" else bool)
            col.loc[sub.var_names] = sub.var[c].values
            adata.var[c] = col.values
    adata.var["highly_variable"] = adata.var["highly_variable"].fillna(False).astype(bool)
    nh = int(adata.var["highly_variable"].sum())
    pd.Series(adata.var_names[adata.var["highly_variable"].values]).to_csv(p.path("tables", "variable_genes.csv"), index=False, header=["gene"])
    return adata, dict(summary=f"{NORM_NAMES[prm['method']]} · {nh:,} HVG", n_hvg=nh)


NORM_NAMES = dict(log1p="log1p", pearson="Pearson residuals", scran="scran pooling", sct="SCTransform v2")


def _r_names(adata, genes):
    """R (Seurat) gene names back to ours: Seurat turns '_' into '-'."""
    back = {g.replace("_", "-"): g for g in adata.var_names}
    return [back.get(g, g) for g in genes]


def _deviance(counts, batches=None):
    """Binomial deviance per gene (Townes et al. 2019, as in scry::devianceFeatureSelection); summed over batches."""
    m = sp.csc_matrix(counts, dtype=np.float64)
    groups = [np.arange(m.shape[0])] if batches is None else [np.where(batches == b)[0] for b in np.unique(batches)]
    dev = np.zeros(m.shape[1])
    for idx in groups:
        x = m[idx]; n = np.asarray(x.sum(1)).ravel(); tot = n.sum()
        if tot == 0:
            continue
        pi = np.asarray(x.sum(0)).ravel() / tot
        lq = np.log1p(-np.clip(pi, 0, 1 - 1e-12))                   # log(1 - pi)
        d = -lq * tot                                               # every cell as if y = 0: sum_i -n_i log(1 - pi)
        x = x.tocoo(); y = x.data; ni = n[x.row]; pj = pi[x.col]
        t = y * np.log(y / (ni * pj)) + np.where(ni > y, (ni - y) * np.log(np.where(ni > y, (ni - y), 1) / (ni * (1 - pj))), 0.0)
        corr = t - (-ni * lq[x.col])                                # replace the y = 0 term for nonzero entries
        d += np.bincount(x.col, weights=corr, minlength=m.shape[1])
        dev += 2 * d
    return dev


def _scran_hvg(p, adata, sk):
    """scran::modelGeneVar on the log-normalized data; returns the biological variance component per gene."""
    st = RB.tmpdir(p.outdir, "scran_hvg"); RB.stage(adata, st, with_data=True)
    RB.run("scran_hvg", st, dict(sample=sk or ""), log=p.log)
    r = pd.read_csv(Path(st, "scran_hvg.csv"), index_col=0)
    r.index = _r_names(adata, r.index)
    return r["bio"].reindex(adata.var_names).to_numpy(float)


def _scran(p, adata, sk):
    """log1p(counts / scran size factor), size factors from scran's pooling (R)."""
    st = RB.tmpdir(p.outdir, "scran"); RB.stage(adata, st)
    RB.run("scran", st, dict(sample=sk or ""), log=p.log)
    m = RB.read_meta(st).reindex(adata.obs_names)
    sf = m["size_factor"].to_numpy(float)
    if not np.all(np.isfinite(sf)) or np.any(sf <= 0):
        raise RuntimeError("scran gave missing or non-positive size factors; try Total-count + log1p.")
    cnt = adata.layers["counts"]
    X = sp.diags(1.0 / sf) @ (cnt if sp.issparse(cnt) else sp.csr_matrix(cnt))
    X = sp.csr_matrix(X, dtype=np.float32); X.data = np.log1p(X.data)
    adata.X = X; adata.obs["size_factor"] = sf


def _sct(p, adata, prm, excl):
    """SCTransform v2 in Seurat: corrected log counts -> X, residuals of its variable genes -> obsm (PCA input)."""
    st = RB.tmpdir(p.outdir, "sct"); RB.stage(adata, st)
    RB.run("sct", st, dict(n_top_genes=int(prm["n_top_genes"]), exclude=list(adata.var_names[excl]), seed=0), log=p.log)
    genes = _r_names(adata, Path(st, "sct_genes.tsv").read_text().split())
    res = np.fromfile(Path(st, "sct_residuals.bin"), dtype=np.float32).reshape(adata.n_obs, len(genes))
    hv = adata.var_names.isin(genes)
    order = pd.Index(genes).get_indexer(adata.var_names[hv])          # residual columns in adata's gene order
    adata.obsm["X_sct_residuals"] = np.ascontiguousarray(res[:, order])
    d = RB.read_mtx(st, "sct_data.mtx")                                  # cells x SCT genes
    dg = pd.Index(_r_names(adata, Path(st, "sct_data_genes.tsv").read_text().split()))
    cols = adata.var_names.get_indexer(dg); ok = cols >= 0
    X = sp.csc_matrix(adata.X, dtype=np.float32)
    D = sp.csc_matrix(d, dtype=np.float32)[:, np.where(ok)[0]]
    keep = np.setdiff1d(np.arange(adata.n_vars), cols[ok])               # genes SCT dropped keep their log1p values
    full = sp.hstack([D, X[:, keep]]).tocsc()
    perm = np.empty(adata.n_vars, int); perm[np.concatenate([cols[ok], keep])] = np.arange(adata.n_vars)
    adata.X = full[:, perm].tocsr()
    adata.var["highly_variable"] = hv
    fpath = Path(st, "sct_features.csv")
    if fpath.exists():
        fa = pd.read_csv(fpath, index_col=0); fa.index = _r_names(adata, fa.index)
        fa = fa.reindex(adata.var_names)
        if "gmean" in fa: adata.var["means"] = fa["gmean"].to_numpy(float)
        if "residual_variance" in fa: adata.var["residual_variances"] = fa["residual_variance"].to_numpy(float)
    for c in ("variances_norm", "dispersions_norm"):
        if c in adata.var:
            del adata.var[c]
    nh = int(hv.sum())
    pd.Series(adata.var_names[hv]).to_csv(p.path("tables", "variable_genes.csv"), index=False, header=["gene"])
    p.log(f"SCTransform v2: {nh:,} variable genes; residuals used for PCA.")
    return adata, dict(summary=f"SCTransform v2 · {nh:,} HVG", n_hvg=nh)


# ---------------------------------------------------------------------------------------------------- 5 PCA / neighbors / UMAP
def pca_input(adata, scale=True, regress=None, log=print):
    """Dense matrix of the HVGs used for PCA (scaled copy; X is not changed)."""
    sc = _sc()
    hv = adata.var["highly_variable"].values if "highly_variable" in adata.var else np.ones(adata.n_vars, bool)
    if urso(adata).get("norm") == "sct" and "X_sct_residuals" in adata.obsm:
        hv = adata.var["highly_variable"].values
        tmp = ad.AnnData(X=np.asarray(adata.obsm["X_sct_residuals"], np.float32).copy(), obs=adata.obs.copy())
        scale = False
    elif urso(adata).get("norm") == "pearson":
        tmp = ad.AnnData(X=adata.layers["counts"][:, hv].copy(), obs=adata.obs.copy())
        sc.experimental.pp.normalize_pearson_residuals(tmp)
        scale = False
    else:
        tmp = ad.AnnData(X=adata.X[:, hv].copy(), obs=adata.obs.copy())
    tmp.var_names = adata.var_names[hv]
    if regress:
        log("Regressing out: " + ", ".join(regress))
        sc.pp.regress_out(tmp, regress)
    if scale:
        sc.pp.scale(tmp, max_value=10)
    return tmp, hv


def suggest_pcs(var_ratio):
    """First PC after which each extra PC adds < 0.1% variance, but not fewer than 10; capped by the 90%-of-total rule."""
    vr = np.asarray(var_ratio)
    if vr.size == 0:
        return 30
    diff = vr[:-1] - vr[1:]
    k1 = next((i + 1 for i, d in enumerate(diff) if d < 0.001), len(vr))
    cum = np.cumsum(vr) / vr.sum()
    k2 = int(np.searchsorted(cum, 0.9) + 1)
    return int(max(10, min(max(k1, 10), k2, len(vr))))


def do_pca(p, adata, prm, regress=None):
    sc = _sc()
    tmp, hv = pca_input(adata, prm.get("scale", True), regress, log=p.log)
    nc = int(min(prm["n_pcs_compute"], tmp.n_obs - 1, tmp.n_vars - 1))
    sc.pp.pca(tmp, n_comps=nc, random_state=prm.get("seed", 0), svd_solver="arpack" if tmp.n_obs < 50000 else "auto")
    adata.obsm["X_pca"] = tmp.obsm["X_pca"].astype(np.float32)
    load = np.zeros((adata.n_vars, nc), np.float32); load[hv] = tmp.varm["PCs"]
    adata.varm["PCs"] = load
    adata.uns["pca"] = dict(variance=tmp.uns["pca"]["variance"], variance_ratio=tmp.uns["pca"]["variance_ratio"])
    sug = suggest_pcs(adata.uns["pca"]["variance_ratio"])
    u = urso(adata); u["suggested_pcs"] = sug
    return sug


EMBEDDINGS = {"umap": "UMAP", "pacmap": "PaCMAP", "trimap": "TriMAP"}
BASES = {"pca": "X_pca", "scvi": "X_scvi_basis"}


def neighbors_umap(p, adata, rep="X_pca", n_pcs=None, prm=None, key_suffix=""):
    """Neighbor graph on `rep`, then the 2-D picture chosen in step 5 (UMAP, PaCMAP or TriMAP) into obsm['X_umap'],
    the slot every figure reads (axis labels follow the method)."""
    sc = _sc()
    prm = prm or p.params["reduce"]
    kw = dict(n_neighbors=prm["n_neighbors"], use_rep=rep, random_state=prm.get("seed", 0))
    if rep == "X_pca" and n_pcs:
        kw["n_pcs"] = int(n_pcs)
    sc.pp.neighbors(adata, **kw)
    embed_2d(p, adata, rep, n_pcs, prm)
    if key_suffix:
        adata.obsm["X_umap" + key_suffix] = adata.obsm["X_umap"].copy()


def embed_2d(p, adata, rep, n_pcs=None, prm=None):
    """UMAP (from the neighbor graph), or PaCMAP / TriMAP (from the `rep` coordinates). Result in obsm['X_umap'];
    PaCMAP / TriMAP are also kept as obsm['X_pacmap'] / ['X_trimap'] so Plot studio can name them."""
    prm = prm or p.params["reduce"]
    m = prm.get("embedding", "umap") or "umap"
    seed = int(prm.get("seed", 0))
    if m == "umap":
        _sc().tl.umap(adata, min_dist=prm["min_dist"], spread=prm["spread"], random_state=seed)
    else:
        x = np.asarray(adata.obsm[rep], dtype=np.float32)
        if rep == "X_pca" and n_pcs:
            x = x[:, : int(n_pcs)]
        if m == "pacmap":
            import pacmap
            xy = pacmap.PaCMAP(n_components=2, n_neighbors=10, MN_ratio=0.5, FP_ratio=2.0, apply_pca=False, random_state=seed).fit_transform(x, init="pca")
        elif m == "trimap":
            import trimap
            np.random.seed(seed)
            xy = trimap.TRIMAP(n_dims=2, apply_pca=False).fit_transform(x)
        else:
            raise ValueError(f"Unknown embedding '{m}'")
        adata.obsm["X_umap"] = np.asarray(xy, dtype=np.float32)
    for k in ("pacmap", "trimap"):
        adata.obsm.pop(f"X_{k}", None)
    if m != "umap":
        adata.obsm[f"X_{m}"] = adata.obsm["X_umap"].copy()
    urso(adata)["embedding"] = m


def embedding_name(adata):
    """'UMAP', 'PaCMAP' or 'TriMAP': the method behind obsm['X_umap']."""
    try:
        return EMBEDDINGS.get(adata.uns.get("urso", {}).get("embedding", "umap"), "UMAP")
    except Exception:
        return "UMAP"


def _scvi_basis(p, adata, prm):
    """Train scVI on the counts (optionally correcting the batch column you choose) and use its latent space as the basis."""
    from .integrate import _scvi
    if "counts" not in adata.layers:
        raise RuntimeError("scVI needs the raw counts (layers['counts']); they are kept from step 1.")
    bk = prm.get("basis_batch") or ""
    if bk and bk not in adata.obs:
        raise ValueError(f"Batch column '{bk}' not found.")
    p.log("Basis: scVI latent space" + (f", correcting '{bk}'" if bk else " (no batch correction)"))
    z, _ = _scvi(p, adata, prm, bk, latent=prm.get("basis_latent", 30), epochs=prm.get("basis_epochs", 0), save_as="scvi_basis")
    adata.obsm["X_scvi_basis"] = z
    return "X_scvi_basis"


def _set_basis(p, adata, prm, npcs):
    """Neighbors + 2-D picture on the basis chosen in step 5 (PCA or scVI). Returns the rep used."""
    u = urso(adata)
    rep = _scvi_basis(p, adata, prm) if prm.get("basis", "pca") == "scvi" else "X_pca"
    if rep == "X_pca":
        adata.obsm.pop("X_scvi_basis", None)
    u["rep"] = rep; u["basis"] = rep
    neighbors_umap(p, adata, rep, npcs if rep == "X_pca" else None, prm)
    adata.obsm["X_umap_unintegrated"] = adata.obsm["X_umap"].copy()
    return rep


def run_reduce(p, adata, prm):
    if prm["engine"] == "seurat":
        return _reduce_seurat(p, adata, prm)
    sug = do_pca(p, adata, prm, regress=urso(adata).get("regress"))
    npcs = prm["n_pcs"] or sug
    npcs = min(npcs, adata.obsm["X_pca"].shape[1])
    u = urso(adata); u["n_pcs"] = int(npcs)
    p.log(f"Suggested number of PCs: {sug}. Using {npcs}.")
    rep = _set_basis(p, adata, prm, npcs)
    vr = adata.uns["pca"]["variance_ratio"]
    pd.DataFrame(dict(pc=np.arange(1, len(vr) + 1), variance_ratio=vr, cumulative=np.cumsum(vr))).to_csv(p.path("tables", "pca_variance.csv"), index=False)
    return adata, dict(summary=_reduce_summary(prm, npcs, sug, rep), suggested_pcs=int(sug), n_pcs=int(npcs), basis=rep, embedding=prm.get("embedding", "umap"))


def _reduce_summary(prm, npcs, sug, rep, prefix=""):
    b = "scVI basis" if rep == "X_scvi_basis" else f"{npcs} PCs (suggested {sug})"
    return f"{prefix}{b} · {prm['n_neighbors']} neighbors · {EMBEDDINGS.get(prm.get('embedding', 'umap'), 'UMAP')}"


def _reduce_seurat(p, adata, prm):
    st = RB.tmpdir(p.outdir, "reduce"); RB.stage(adata, st)
    RB.run("pca_umap", st, dict(npcs=prm["n_pcs_compute"], dims=prm["n_pcs"] or 0, n_neighbors=prm["n_neighbors"], min_dist=prm["min_dist"],
                                spread=prm["spread"], seed=prm["seed"], nfeatures=int(adata.var["highly_variable"].sum()) if "highly_variable" in adata.var else 2000),
           log=p.log)
    pcs = pd.read_csv(st / "emb_out_pca.csv", index_col=0).reindex(adata.obs_names).values
    um = pd.read_csv(st / "emb_out_umap.csv", index_col=0).reindex(adata.obs_names).values
    sd = pd.read_csv(st / "pca_stdev.csv")["stdev"].values
    vr = sd ** 2 / np.sum(sd ** 2)   # share of the variance held by the computed PCs (Seurat does not report the total)
    adata.obsm["X_pca"] = pcs.astype(np.float32); adata.obsm["X_umap"] = um.astype(np.float32); adata.obsm["X_umap_unintegrated"] = um.astype(np.float32)
    adata.uns["pca"] = dict(variance=sd ** 2, variance_ratio=vr)
    sug, npcs = [int(x) for x in (st / "dims.txt").read_text().split()]
    u = urso(adata); u["suggested_pcs"] = sug; u["n_pcs"] = int(npcs); u["rep"] = "X_pca"; u["basis"] = "X_pca"; u["embedding"] = "umap"
    adata.obsm.pop("X_scvi_basis", None); adata.obsm.pop("X_pacmap", None); adata.obsm.pop("X_trimap", None)
    if prm.get("basis", "pca") != "pca" or prm.get("embedding", "umap") != "umap":
        rep = _set_basis(p, adata, prm, int(npcs))   # Seurat's PCA, then scVI basis and / or PaCMAP / TriMAP in Python
    else:
        rep = "X_pca"
        _sc().pp.neighbors(adata, n_neighbors=prm["n_neighbors"], use_rep="X_pca", n_pcs=int(npcs))
    return adata, dict(summary=_reduce_summary(prm, npcs, sug, rep, "Seurat · "), suggested_pcs=int(sug), n_pcs=int(npcs), basis=rep,
                       embedding=prm.get("embedding", "umap"))


# ---------------------------------------------------------------------------------------------------- 6 cell cycle
def run_cellcycle(p, adata, prm):
    sc = _sc()
    info = {}
    if prm["score"]:
        s, g2m = G.cell_cycle_genes(adata.var_names)
        if len(s) < 5 or len(g2m) < 5:
            p.log(f"Only {len(s)} S and {len(g2m)} G2M genes found; cell-cycle scoring skipped.")
        else:
            sc.tl.score_genes_cell_cycle(adata, s_genes=s, g2m_genes=g2m, random_state=0)
            adata.obs["CC_difference"] = adata.obs["S_score"] - adata.obs["G2M_score"]
            info["phase"] = adata.obs["phase"].value_counts().to_dict()
            p.log("Phases: " + ", ".join(f"{k} {v:,}" for k, v in info["phase"].items()))
    reg = []
    for r in prm.get("regress") or []:
        if r == "cc":
            reg += ["S_score", "G2M_score"]
        elif r == "cc_diff":
            reg += ["CC_difference"]
        else:
            reg.append(r)
    reg = [r for r in dict.fromkeys(reg) if r in adata.obs]
    u = urso(adata); u["regress"] = reg
    if reg:
        rp = p.params["reduce"]
        do_pca(p, adata, rp, regress=reg)
        npcs = rp["n_pcs"] or u["suggested_pcs"]
        u["n_pcs"] = int(npcs)
        adata.obsm["X_umap_before_regress"] = adata.obsm.get("X_umap", adata.obsm["X_pca"][:, :2]).copy()
        rep = u.get("basis", "X_pca")
        if rep != "X_pca" and rep in adata.obsm:
            p.log("The basis is scVI, which is not changed by regression: only the PCA was re-run.")
        else:
            rep = "X_pca"
        neighbors_umap(p, adata, rep, npcs if rep == "X_pca" else None, rp)
        adata.obsm["X_umap_unintegrated"] = adata.obsm["X_umap"].copy()
    ph = info.get("phase", {})
    s = ("scored" if ph else "not scored") + (f" · regressed {', '.join(reg)}" if reg else " · nothing regressed")
    info["summary"] = s; info["regressed"] = reg
    return adata, info
