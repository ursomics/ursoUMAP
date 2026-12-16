"""Package report (sessionInfo style) as Word (.docx) or PDF.

Lists the machine (OS, Python, R), every Python and R package ursoUMAP uses with its version and whether it is installed,
and the methods and settings of each step run in this project. DOCX needs python-docx; PDF is drawn with matplotlib.
"""
from __future__ import annotations
import importlib.metadata as MD
import importlib.util, locale, os, platform, subprocess, sys, textwrap, time
from pathlib import Path

from .. import schema as S, __version__

ACCENT = "#000000"   # reports: black Arial text only; table headers a light grey band
DARK = "#000000"
MUTE = "#000000"
STRIPE = "#F2F2F2"
HEAD = "#E6E6E6"

# name shown, distribution names to look up, import name, what ursoUMAP uses it for
PY_PACKAGES = [
    ("scanpy", ["scanpy"], "scanpy", "Core analysis: QC metrics, normalization, HVGs, PCA, neighbors, UMAP, Leiden, markers, Scrublet"),
    ("anndata", ["anndata"], "anndata", "The .h5ad data object (reading, checkpoints, export)"),
    ("numpy", ["numpy"], "numpy", "Arrays"),
    ("scipy", ["scipy"], "scipy", "Sparse matrices, Matrix Market files for R"),
    ("pandas", ["pandas"], "pandas", "Tables and cell metadata"),
    ("h5py", ["h5py"], "h5py", "Reading .h5ad / .h5 files"),
    ("scikit-learn", ["scikit-learn"], "sklearn", "Silhouette / ARI scores; k-means, MiniBatch k-means, hierarchical (Ward) and HDBSCAN clustering"),
    ("python-igraph", ["igraph", "python-igraph"], "igraph", "Leiden (igraph flavor) and Louvain (igraph multilevel) clustering"),
    ("leidenalg", ["leidenalg"], "leidenalg", "Leiden algorithm (installed with the core packages)"),
    ("umap-learn", ["umap-learn"], "umap", "UMAP embedding (used by Scanpy)"),
    ("pynndescent", ["pynndescent"], "pynndescent", "Nearest-neighbor graph (used by Scanpy)"),
    ("numba", ["numba"], "numba", "Speeds up Scanpy, UMAP and Scrublet"),
    ("scikit-misc", ["scikit-misc"], "skmisc", "seurat_v3 highly variable genes (loess)"),
    ("scikit-image", ["scikit-image"], "skimage", "Image helpers for figures"),
    ("harmonypy", ["harmonypy"], "harmonypy", "Integration: Harmony (Python)"),
    ("scvi-tools", ["scvi-tools"], "scvi", "scVI and scANVI (integration) and the scVI basis (PCA & UMAP)"),
    ("pacmap", ["pacmap"], "pacmap", "2-D embedding: PaCMAP"),
    ("trimap", ["trimap"], "trimap", "2-D embedding: TriMAP"),
    ("annoy", ["annoy"], "annoy", "Nearest neighbors for PaCMAP / TriMAP"),
    ("scanorama", ["scanorama"], "scanorama", "Integration: Scanorama"),
    ("bbknn", ["bbknn"], "bbknn", "Integration: BBKNN (batch-balanced neighbor graph)"),
    ("torch", ["torch"], "torch", "Deep learning backend of scVI"),
    ("scib-metrics", ["scib-metrics"], "scib_metrics", "Integration: scIB benchmark"),
    ("jax", ["jax"], "jax", "Backend of scIB metrics"),
    ("matplotlib", ["matplotlib"], "matplotlib", "Figures and the PDF package report"),
    ("adjustText", ["adjustText", "adjusttext"], "adjustText", "Cluster labels pushed apart on UMAPs"),
    ("pillow", ["pillow", "Pillow"], "PIL", "Images in the PPTX report"),
    ("python-pptx", ["python-pptx"], "pptx", "PowerPoint report"),
    ("python-docx", ["python-docx"], "docx", "Word (.docx) package report"),
    ("openpyxl", ["openpyxl"], "openpyxl", "Reading Excel label and metadata tables"),
    ("flask", ["flask", "Flask"], "flask", "Web UI"),
    ("PySide6", ["PySide6"], "PySide6", "Desktop app"),
    ("cellbender", ["cellbender"], "cellbender", "Ambient RNA: CellBender"),
]

# R packages ursoUMAP calls (R/urso.R), with what they are used for
R_PACKAGES = [
    ("Seurat", "Seurat engine (QC, PCA & UMAP, clustering, markers), SCTransform, RPCA / CCA integration, reading and writing .rds"),
    ("SeuratObject", "Seurat objects (.rds input and output)"),
    ("Matrix", "Sparse matrices passed between Python and R"),
    ("jsonlite", "Settings passed from Python to R"),
    ("SingleCellExperiment", "Reading SingleCellExperiment .rds files; scDblFinder, scran, decontX, FastMNN input"),
    ("batchelor", "Integration: FastMNN"),
    ("scDblFinder", "Doublets: scDblFinder"),
    ("SoupX", "Ambient RNA: SoupX"),
    ("celda", "Ambient RNA: decontX"),
    ("scran", "Normalization: scran pooling; HVGs: scran modelGeneVar"),
    ("glmGamPoi", "Faster SCTransform (optional)"),
    ("harmony", "Integration: Harmony in Seurat"),
    ("BiocManager", "Installing Bioconductor packages"),
]


# ---------------------------------------------------------------------------------------------------- collecting
def _py_version(dists):
    for d in dists:
        try:
            return MD.version(d)
        except MD.PackageNotFoundError:
            continue
    return ""


def python_packages():
    out = []
    for name, dists, mod, what in PY_PACKAGES:
        v = _py_version(dists)
        if name == "cellbender" and not v:
            from shutil import which
            v = "installed (command line)" if which("cellbender") else ""
        ok = bool(v) or (importlib.util.find_spec(mod) is not None)
        out.append(dict(name=name, version=v or ("installed" if ok else ""), installed=ok, what=what))
    return out


_R_SCRIPT = r"""
cat("R_VERSION=", R.version.string, "\n", sep = "")
cat("R_PLATFORM=", R.version$platform, "\n", sep = "")
si <- sessionInfo()
cat("R_RUNNING=", if (is.null(si$running)) "" else si$running, "\n", sep = "")
cat("R_BLAS=", if (is.null(si$BLAS)) "" else si$BLAS, "\n", sep = "")
cat("R_LAPACK=", if (is.null(si$LAPACK)) "" else si$LAPACK, "\n", sep = "")
cat("R_LIB=", .libPaths()[1], "\n", sep = "")
bioc <- tryCatch(if (requireNamespace("BiocManager", quietly = TRUE)) suppressMessages(as.character(BiocManager::version())) else "", error = function(e) "")
cat("R_BIOC=", bioc, "\n", sep = "")
for (p in c(%s)) cat("PKG ", p, " ", tryCatch(as.character(packageVersion(p)), error = function(e) ""), "\n", sep = "")
"""


def r_info():
    """R version, platform and the version of each R package ursoUMAP uses (one Rscript call)."""
    from ..tools import find_rscript
    rs = find_rscript()
    info = dict(rscript=rs or "", version="", platform="", running="", blas="", lapack="", lib="", bioc="", packages={})
    if not rs:
        return info
    names = [n for n, _ in R_PACKAGES]
    try:
        r = subprocess.run([rs, "--vanilla", "-e", _R_SCRIPT % ",".join(f"'{n}'" for n in names)], capture_output=True, text=True, timeout=180)
        for line in r.stdout.splitlines():
            if line.startswith("PKG "):
                parts = line.split(" ")
                if len(parts) >= 2 and parts[1] in names:
                    info["packages"][parts[1]] = parts[2].strip() if len(parts) > 2 else ""
            elif line.startswith("R_") and "=" in line:
                k, v = line.split("=", 1)
                info[k[2:].lower()] = v.strip()
    except Exception as e:   # R broken or too slow: report what we have
        info["error"] = str(e)
    return info


def _mem_gb():
    try:
        if sys.platform == "darwin":
            return int(subprocess.run(["sysctl", "-n", "hw.memsize"], capture_output=True, text=True, timeout=5).stdout.strip()) / 1024 ** 3
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1024 ** 3
    except Exception:
        return None


def _os_name():
    if sys.platform == "darwin":
        v = platform.mac_ver()[0]
        return f"macOS {v}" if v else platform.platform()
    if sys.platform.startswith("linux"):
        try:
            d = dict(l.split("=", 1) for l in Path("/etc/os-release").read_text().splitlines() if "=" in l)
            return d.get("PRETTY_NAME", "Linux").strip('"')
        except Exception:
            return platform.platform()
    return f"{platform.system()} {platform.release()} ({platform.version()})"


def _git_rev():
    here = Path(__file__).resolve().parent
    try:
        r = subprocess.run(["git", "-C", str(here), "rev-parse", "--short", "HEAD"], capture_output=True, text=True, timeout=5)
        return r.stdout.strip() if r.returncode == 0 else ""
    except Exception:
        return ""


def machine_info():
    mem = _mem_gb()
    env = os.environ.get("CONDA_DEFAULT_ENV") or (Path(sys.prefix).name if (Path(sys.prefix) / "conda-meta").is_dir() else "")
    return dict(os=_os_name(), platform=platform.platform(), machine=platform.machine(), cpus=os.cpu_count() or 0,
                memory=f"{mem:.0f} GB" if mem else "", python=sys.version.split()[0], python_build=" ".join(sys.version.split()[1:]),
                python_exe=sys.executable, env=env, prefix=sys.prefix, locale=".".join(x for x in locale.getlocale() if x) or "",
                timezone=time.strftime("%Z"), ursoumap=__version__, git=_git_rev())


# ---------------------------------------------------------------------------------------------------- methods and settings
def _choice_label(f, v):
    m = {str(a): b for a, b in f.get("choices", [])}
    if isinstance(v, (list, tuple)):
        return ", ".join(m.get(str(x), str(x)) for x in v) or "none"
    return m.get(str(v), str(v))


def _fmt(f, v):
    t = f.get("type")
    if t == "bool":
        return "yes" if v else "no"
    if t in ("choice", "choice_multi"):
        return _choice_label(f, v)
    if isinstance(v, float):
        return f"{v:g}"
    if isinstance(v, (list, tuple)):
        return ", ".join(map(str, v)) or "none"
    return str(v) if v not in ("", None) else "(empty)"


def _shown(f, prm):
    w = f.get("when")
    if not w:
        return True
    for k, vals in w.items():
        cur = prm.get(k)
        if isinstance(cur, (list, tuple)):
            if not set(map(str, cur)) & set(map(str, vals)):
                return False
        elif str(cur) not in map(str, vals) and cur not in vals:
            return False
    return True


def method_text(key, prm, info, p):
    """One or two plain sentences on what the step did and with which tools."""
    g = prm.get
    if key == "data":
        src = str(g("path") or "")
        kind = Path(src).suffix.lower()
        how = "read in R (Seurat/SeuratObject) and passed to Python" if kind == ".rds" else "read with anndata/Scanpy"
        cl = g("counts_layer")
        where = "found automatically" if cl == "auto" else "taken from " + _choice_label(next(f for f in S.STEP["data"]["fields"] if f["key"] == "counts_layer"), cl)
        return f"Input {Path(src).name or '(inherited from the parent project)'} was {how}. Raw counts were {where} and kept in layers['counts'] through every step."
    if key == "qc":
        eng = "Seurat (R): PercentageFeatureSet and subset()" if g("engine") == "seurat" else "Scanpy: scanpy.pp.calculate_qc_metrics"
        thr = (f"median ± {g('nmads'):g} MADs for counts and genes and {g('nmads_mt'):g} MADs for % mitochondrial" + (", per sample" if g("per_sample") else "")
               if g("mode") == "mad" else "fixed thresholds")
        return (f"Per-cell QC metrics (genes, counts, % mitochondrial, ribosomal and hemoglobin reads) with {eng}. Cells were filtered by {thr}, "
                f"with at most {g('max_pct_mt'):g}% mitochondrial reads; genes found in fewer than {g('min_cells')} cells were removed.")
    if key == "doublets":
        amb = {"none": "No ambient RNA removal.", "decontx": "Ambient RNA was removed with decontX (celda, R).",
               "soupx": "Ambient RNA was removed with SoupX (R) using the raw matrix.",
               "cellbender": "Ambient RNA was removed with CellBender remove-background."}.get(g("ambient"), "")
        dbl = {"scrublet": "Scrublet (scanpy.pp.scrublet)", "scdblfinder": "scDblFinder (R)"}.get(g("doublet_method"))
        d = (f" Doublets were called with {dbl} (expected rate {g('expected_rate'):g}) and "
             + ("removed." if g("remove") else "flagged in the cell metadata but kept.")) if dbl else " No doublet detection."
        return amb + d
    if key == "normalize":
        m = g("method")
        norm = {"log1p": f"total-count normalization (scanpy.pp.normalize_total, target {g('target_sum') or 'median'}) and log1p",
                "pearson": "analytic Pearson residuals (Scanpy)", "scran": "scran pooling size factors (R) and log1p",
                "sct": "SCTransform v2 (Seurat, R" + (", with glmGamPoi" if _r_has("glmGamPoi") else "") + ")"}.get(m, m)
        if m == "sct":
            return f"Counts were normalized with {norm}, which also picked {g('n_top_genes'):,} variable genes."
        hv = _choice_label(next(f for f in S.STEP["normalize"]["fields"] if f["key"] == "hvg_flavor"), "pearson_residuals" if m == "pearson" else g("hvg_flavor"))
        return (f"Counts were normalized by {norm}. {g('n_top_genes'):,} highly variable genes were picked with {hv}"
                + (" per sample and combined" if g("batch_aware") else "") + ".")
    if key == "reduce":
        n = info.get("n_pcs") or g("n_pcs")
        emb = g("embedding") or "umap"
        scvi = g("basis") == "scvi"
        two_d = {"umap": f"UMAP (scanpy.tl.umap / umap-learn, min_dist {g('min_dist'):g}, spread {g('spread'):g}, seed {g('seed')})",
                 "pacmap": f"PaCMAP (pacmap, 10 neighbors, MN ratio 0.5, FP ratio 2, seed {g('seed')})",
                 "trimap": f"TriMAP (trimap, 12 inliers, 4 outliers, 3 random triplets, seed {g('seed')})"}[emb]
        basis = (f" The basis for neighbors and the 2-D embedding was the scVI latent space (scvi-tools, {g('basis_latent')} dimensions, raw counts of the "
                 f"variable genes" + (f", batch '{g('basis_batch')}' corrected" if g("basis_batch") else ", no batch correction") + ") instead of the PCA.") if scvi else ""
        if g("engine") == "seurat":
            s = f"PCA with Seurat (R): ScaleData, RunPCA ({g('n_pcs_compute')} PCs), {n} PCs used; neighbors {g('n_neighbors')}."
            s += f" 2-D embedding: {two_d}." if (emb != "umap" or scvi) else " 2-D embedding: RunUMAP."
            return s + basis
        return ((f"Variable genes were scaled to unit variance (clipped at 10). " if g("scale") else "")
                + f"PCA (scanpy.pp.pca, {g('n_pcs_compute')} PCs computed, {n} used), neighbor graph (scanpy.pp.neighbors, {g('n_neighbors')} neighbors) "
                  f"and the 2-D embedding with {two_d}." + basis)
    if key == "cellcycle":
        s = "S and G2/M scores with scanpy.tl.score_genes_cell_cycle (Tirosh et al. 2016 gene lists)." if g("score") else "No cell-cycle scoring."
        reg = g("regress") or []
        return s + (f" Regressed out (scanpy.pp.regress_out): {_choice_label(next(f for f in S.STEP['cellcycle']['fields'] if f['key'] == 'regress'), reg)}; "
                    "PCA, neighbors and UMAP were re-run." if reg else "")
    if key == "integrate":
        names = {"harmony": "Harmony (harmonypy)", "scvi": "scVI (scvi-tools)", "harmony_r": "Harmony in Seurat (R)",
                 "scanvi": f"scANVI (scvi-tools, labels from '{g('scanvi_labels')}')", "scanorama": "Scanorama", "fastmnn": "FastMNN (batchelor, R)",
                 "seurat_rpca": "Seurat RPCA (IntegrateLayers, R)", "seurat_cca": "Seurat CCA (IntegrateLayers, R)",
                 "bbknn": "BBKNN (batch-balanced neighbor graph; graph-only scIB scores)"}
        mm = [m for m in (g("methods") or []) if m != "scanvi" or g("scanvi_labels")]
        ms = ", ".join(names.get(m, m) for m in mm) or "none"
        used = info.get("used", "")
        return (f"Batches ({g('batch_key') or 'sample column'}) were integrated with {ms}; unintegrated PCA kept as the baseline."
                + (" Methods were scored with the scIB benchmark (scib-metrics)." if g("benchmark") else "")
                + (f" Clustering used {used}." if used else ""))
    if key == "cluster":
        m = g("method") or "leiden"
        basis = "the step 5 basis (or the integrated embedding chosen in step 7)"
        if m == "kmeans":
            mini = {"yes": True, "no": False}.get(g("kmeans_mini"), (info.get("settings") or "").startswith("MiniBatch"))
            return (f"{'MiniBatch k-means (scikit-learn MiniBatchKMeans)' if mini else 'k-means (scikit-learn KMeans, 10 starts)'} with k = {g('k')} "
                    f"on {basis}, seed {g('seed')}. Result: {info.get('summary', '')}.")
        if m == "hclust":
            cut = float(g("hclust_cut") or 0)
            return (f"Hierarchical clustering (scikit-learn AgglomerativeClustering, Ward linkage) on {basis}, "
                    + (f"tree cut at distance {cut:g}" if cut > 0 else f"k = {g('k')}") + f". Result: {info.get('summary', '')}.")
        if m == "hdbscan":
            return (f"HDBSCAN (scikit-learn) on {basis}, min cluster size {g('min_cluster_size')}"
                    + (f", min samples {g('min_samples')}" if g("min_samples") else "") + "; cells in no cluster are 'unassigned'. "
                    f"Result: {info.get('summary', '')}.")
        if g("engine") == "seurat":
            algo = "Seurat FindClusters (R, Louvain)"
        else:
            algo = "Louvain (igraph multilevel on the scanpy neighbor graph)" if m == "louvain" else "Leiden (scanpy.tl.leiden, igraph flavor)"
        return (f"{algo} over resolutions {g('res_min'):g} to {g('res_max'):g} in steps of {g('res_step'):g}; silhouette and ARI between "
                f"resolutions with scikit-learn. Result: {info.get('summary', '')}.")
    if key == "markers":
        if g("method") == "seurat":
            t = "Seurat FindAllMarkers (R)"
        else:
            t = f"scanpy.tl.rank_genes_groups ({_choice_label(next(f for f in S.STEP['markers']['fields'] if f['key'] == 'method'), g('method'))})"
        return (f"Markers of each {g('groupby')} group against all other cells with {t}; kept log2FC ≥ {g('min_logfc'):g}, "
                f"expressed in ≥ {g('min_pct'):g} of the group, adjusted p ≤ {g('max_padj'):g}" + (", up-regulated only." if g("only_pos") else "."))
    return ""


_R_HAVE: dict = {}


def _r_has(pkg):
    return bool(_R_HAVE.get(pkg))


def project_methods(p):
    """[{key, title, summary, when, cells, method, settings: [(label, value)]}] for each step that was run."""
    out = []
    if p is None:
        return out
    for s in S.STEPS:
        k = s["key"]; d = p.done.get(k)
        if not d or d.get("skipped"):
            if d and d.get("skipped"):
                out.append(dict(key=k, title=s["title"], summary=d.get("summary", "skipped"), when="", cells="", method="Skipped.", settings=[]))
            continue
        prm = {**p.params[k], **(d.get("params") or {})}
        rows = [(f["label"], _fmt(f, prm.get(f["key"]))) for f in s["fields"] if f["key"] not in ("name", "outdir") and _shown(f, prm)]
        if d.get("inherited"):
            meth = d.get("summary", "Inherited from the parent project.")
        else:
            try:
                meth = method_text(k, prm, d, p)
            except Exception:
                meth = ""
        out.append(dict(key=k, title=s["title"], summary=("(out of date) " if d.get("stale") else "") + str(d.get("summary", "")), when=d.get("at", ""),
                        cells=f"{d['n_cells']:,} cells × {d.get('n_genes', 0):,} genes" if d.get("n_cells") else "", method=meth, settings=rows))
    return out


def used_packages(p):
    """Names of the Python and R packages this project's settings used."""
    py, r = set(), set()
    if p is None or not p.done:
        return py, r
    done = {k for k, v in p.done.items() if not v.get("skipped")}
    prm = {k: {**p.params[k], **(p.done.get(k, {}).get("params") or {})} for k in S.STEP_KEYS}
    py |= {"scanpy", "anndata", "numpy", "scipy", "pandas", "h5py"}
    rsteps = []
    if "data" in done and str(prm["data"].get("path", "")).lower().endswith(".rds"):
        r |= {"Seurat", "SeuratObject"}; rsteps.append(1)
    if "qc" in done and prm["qc"]["engine"] == "seurat":
        r.add("Seurat")
    if "doublets" in done:
        dm, am = prm["doublets"]["doublet_method"], prm["doublets"]["ambient"]
        if dm == "scrublet":
            py.add("numba")
        if dm == "scdblfinder":
            r |= {"scDblFinder", "SingleCellExperiment"}
        if am == "decontx":
            r |= {"celda", "SingleCellExperiment"}
        if am == "soupx":
            r.add("SoupX")
        if am == "cellbender":
            py.add("cellbender")
    if "normalize" in done:
        n = prm["normalize"]
        if n["method"] == "scran" or (n["method"] != "sct" and n["hvg_flavor"] == "scran"):
            r |= {"scran", "SingleCellExperiment"}
        if n["method"] == "sct":
            r.add("Seurat")
            if _r_has("glmGamPoi"):
                r.add("glmGamPoi")
        if n["method"] in ("log1p", "scran") and n["hvg_flavor"] == "seurat_v3":
            py.add("scikit-misc")
    if "reduce" in done:
        emb = prm["reduce"].get("embedding", "umap")
        py |= {"umap-learn", "pynndescent", "numba"}   # the neighbor graph uses umap-learn even when the picture is PaCMAP / TriMAP
        if emb != "umap":
            py |= {emb, "annoy"}
        if prm["reduce"].get("basis") == "scvi":
            py |= {"scvi-tools", "torch"}
        if prm["reduce"]["engine"] == "seurat":
            r.add("Seurat")
        else:
            py.add("scikit-learn")
    if "integrate" in done:
        ms = prm["integrate"].get("methods") or []
        if "harmony" in ms:
            py.add("harmonypy")
        if "scvi" in ms or ("scanvi" in ms and prm["integrate"].get("scanvi_labels")):
            py |= {"scvi-tools", "torch"}
        if "harmony_r" in ms:
            r |= {"harmony", "Seurat"}
        if "scanorama" in ms:
            py.add("scanorama")
        if "bbknn" in ms:
            py.add("bbknn")
        if "fastmnn" in ms:
            r |= {"batchelor", "SingleCellExperiment"}
        if "seurat_rpca" in ms or "seurat_cca" in ms:
            r.add("Seurat")
        if prm["integrate"].get("benchmark"):
            py |= {"scib-metrics", "jax"}
    if "cluster" in done:
        py.add("scikit-learn")
        cm = prm["cluster"].get("method", "leiden")
        if cm in ("leiden", "louvain"):
            if prm["cluster"]["engine"] == "seurat":
                r.add("Seurat")
            else:
                py.add("python-igraph")
                if cm == "leiden":
                    py.add("leidenalg")
    if "markers" in done and prm["markers"]["method"] == "seurat":
        r.add("Seurat")
    if p.figures:
        py |= {"matplotlib", "adjustText"}
    if (p.outdir / "report").exists() and any((p.outdir / "report").glob("*.pptx")):
        py |= {"python-pptx", "pillow"}
    if p.outdir.exists() and any(p.outdir.glob("*.rds")):
        r |= {"Seurat", "SeuratObject"}
    if r:
        r |= {"Matrix", "jsonlite"}
    return py, r


def collect(p=None, log=None, only_used=True):
    """only_used: list only the packages this project's analysis used (when steps were run); otherwise every package ursoUMAP can use."""
    log = log or (lambda m: None)
    log("Package report: reading Python packages")
    m = machine_info(); py = python_packages()
    log("Package report: asking R for its version and packages (a few seconds)")
    r = r_info()
    _R_HAVE.clear(); _R_HAVE.update({k: v for k, v in r["packages"].items() if v})
    upy, ur = used_packages(p)
    for x in py:
        x["used"] = x["name"] in upy
    rp = [dict(name=n, version=r["packages"].get(n, ""), installed=bool(r["packages"].get(n)), what=w, used=n in ur) for n, w in R_PACKAGES]
    proj = None
    if p is not None:
        a = p.adata
        u = dict(a.uns.get("urso", {})) if a is not None else {}
        proj = dict(name=p.name, branch=p.branch or "", outdir=str(p.outdir), input=str(p.params["data"].get("path") or ""),
                    cells=f"{a.n_obs:,} cells × {a.n_vars:,} genes" if a is not None else "",
                    species=str(u.get("species") or p.params["data"].get("species") or ""), sample_key=p.params["data"].get("sample_key") or "",
                    labels=", ".join(f"{k} (from {v.get('groupby', '')})" for k, v in p.labels.items()), meta_ops=len(p.meta_ops),
                    branches=", ".join(p.branches), figures=len(p.figures), methods=project_methods(p))
    has = bool(p and p.done)
    only = bool(only_used and has)
    if only:
        py = [x for x in py if x["used"]]; rp = [x for x in rp if x["used"]]
    return dict(machine=m, python=py, r=r, r_packages=rp, project=proj, generated=time.strftime("%Y-%m-%d %H:%M"), has_project=has, only_used=only,
                used_col=has and not only)


def session_text(info):
    """The sessionInfo()-style block at the top of the report."""
    m, r = info["machine"], info["r"]
    lines = [f"ursoUMAP {m['ursoumap']}" + (f" (git {m['git']})" if m["git"] else ""),
             f"Python {m['python']} {m['python_build']}".rstrip(),
             f"R: {r['version'] or 'not found'}"]
    if r.get("platform"):
        lines.append(f"Platform: {r['platform']}")
    lines.append(f"Running under: {r.get('running') or m['os']} ({m['machine']}, {m['cpus']} CPUs" + (f", {m['memory']} RAM" if m["memory"] else "") + ")")
    if m["env"]:
        lines.append(f"Conda environment: {m['env']} ({m['prefix']})")
    if r.get("bioc"):
        lines.append(f"Bioconductor: {r['bioc']}")
    if r.get("blas"):
        lines.append(f"BLAS: {r['blas']}")
    if r.get("lapack"):
        lines.append(f"LAPACK: {r['lapack']}")
    lines.append(f"Locale: {m['locale'] or '-'}    Time zone: {m['timezone']}")
    lines.append("")
    lines.append("Python packages used in this analysis:" if info["only_used"] else "Python packages:")
    lines += textwrap.wrap("  ".join(f"{x['name']}_{x['version']}" for x in info["python"] if x["installed"]), 92, break_on_hyphens=False)
    if any(x["installed"] for x in info["r_packages"]):
        lines.append("")
        lines.append("R packages used in this analysis:" if info["only_used"] else "R packages:")
        lines += textwrap.wrap("  ".join(f"{x['name']}_{x['version']}" for x in info["r_packages"] if x["installed"]), 92, break_on_hyphens=False)
    return lines


def _pkg_rows(lst, used_col):
    rows = []
    for x in lst:
        row = [x["name"], x["version"] if x["installed"] else "–", "installed" if x["installed"] else "not installed"]
        if used_col:
            row.append("yes" if x.get("used") else "")
        rows.append(row + [x["what"]])
    hdr = ["Package", "Version", "Status"] + (["Used here"] if used_col else []) + ["Used for"]
    return hdr, rows


def _machine_rows(info):
    m, r = info["machine"], info["r"]
    rows = [("ursoUMAP", m["ursoumap"] + (f" (git {m['git']})" if m["git"] else "")), ("Operating system", m["os"]), ("Platform", m["platform"]),
            ("Processor", f"{m['machine']}, {m['cpus']} CPUs"), ("Memory", m["memory"] or "-"),
            ("Python", f"{m['python']} ({m['python_exe']})"), ("Conda environment", f"{m['env']} ({m['prefix']})" if m["env"] else "not a conda environment"),
            ("R", r["version"] or "not found"), ("Rscript", r["rscript"] or "-")]
    if r.get("bioc"):
        rows.append(("Bioconductor", r["bioc"]))
    if r.get("lib"):
        rows.append(("R library", r["lib"]))
    rows.append(("Locale / time zone", f"{m['locale'] or '-'} / {m['timezone']}"))
    return rows


def _project_rows(pr):
    rows = [("Project", pr["name"] + (f" (branch {pr['branch']})" if pr["branch"] else "")), ("Output folder", pr["outdir"]), ("Input file", pr["input"] or "-")]
    for k, lab in (("cells", "Current data"), ("species", "Species"), ("sample_key", "Sample column"), ("labels", "Cluster labels"), ("branches", "Branches")):
        if pr[k]:
            rows.append((lab, pr[k]))
    if pr["meta_ops"]:
        rows.append(("Cell metadata edits", str(pr["meta_ops"])))
    rows.append(("Saved figures", str(pr["figures"])))
    return rows


# ---------------------------------------------------------------------------------------------------- writers
def build(p=None, fmt="docx", out=None, log=None, only_used=True):
    fmt = fmt.lower().lstrip(".")
    if fmt not in ("docx", "pdf"):
        raise ValueError("Format must be docx or pdf")
    if fmt == "docx" and importlib.util.find_spec("docx") is None:
        raise RuntimeError("python-docx is not installed. Install it from the 'Packages in this machine' list, or choose PDF.")
    log = log or (p.log if p is not None else print)
    info = collect(p, log, only_used)
    from ..project import slug
    name = slug(p.name) if p is not None else "ursoumap"
    if out is None:
        base = (p.outdir if p is not None else Path.home() / "ursoumap_out") / "report"
        base.mkdir(parents=True, exist_ok=True)
        out = base / f"{name}_packages.{fmt}"
    out = Path(out); out.parent.mkdir(parents=True, exist_ok=True)
    (_docx if fmt == "docx" else _pdf)(info, out)
    log(f"Package report → {out}")
    return str(out)


def _subtitle(info):
    what = ("only the packages this analysis actually used" if info["only_used"] else
            "every package ursoUMAP can use" + (", with the ones this analysis used marked" if info["has_project"] else ""))
    return f"Generated {info['generated']} · sessionInfo-style record of the software behind this analysis · {what}"


def _pkg_heading(info, lang):
    return f"{lang} packages used in this analysis" if info["only_used"] else f"{lang} packages"


def _title(info):
    pr = info["project"]
    return "ursoUMAP package report" + (f": {pr['name']}" if pr else "")


def _docx(info, out):
    from docx import Document
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Pt, RGBColor, Cm

    doc = Document()
    sec = doc.sections[0]
    sec.left_margin = sec.right_margin = Cm(1.8); sec.top_margin = sec.bottom_margin = Cm(1.6)
    st = doc.styles["Normal"]; st.font.name = "Arial"; st.font.size = Pt(10)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")
    acc = RGBColor.from_string(ACCENT[1:]); mute = RGBColor.from_string(MUTE[1:])

    def heading(text, size=14, color=acc, space=10):
        para = doc.add_paragraph(); para.paragraph_format.space_before = Pt(space); para.paragraph_format.space_after = Pt(4)
        r = para.add_run(text); r.bold = True; r.font.size = Pt(size); r.font.color.rgb = color
        return para

    def shade(cell, hexcolor):
        tcpr = cell._tc.get_or_add_tcPr(); s = OxmlElement("w:shd")
        s.set(qn("w:val"), "clear"); s.set(qn("w:color"), "auto"); s.set(qn("w:fill"), hexcolor.lstrip("#")); tcpr.append(s)

    def table(hdr, rows, widths=None, size=8.5):
        t = doc.add_table(rows=1, cols=len(hdr)); t.alignment = WD_TABLE_ALIGNMENT.LEFT; t.style = "Table Grid"
        for j, h in enumerate(hdr):
            c = t.rows[0].cells[j]; c.text = ""; r = c.paragraphs[0].add_run(str(h)); r.bold = True; r.font.size = Pt(size)
            shade(c, HEAD)
        for i, row in enumerate(rows):
            cells = t.add_row().cells
            for j, v in enumerate(row):
                cells[j].text = ""; r = cells[j].paragraphs[0].add_run(str(v)); r.font.size = Pt(size)
                if j == 0:
                    r.bold = True
                if str(v) == "not installed":
                    r.italic = True
                if i % 2:
                    shade(cells[j], STRIPE)
        if widths:
            for row in t.rows:
                for j, w in enumerate(widths):
                    row.cells[j].width = Cm(w)
        return t

    p0 = doc.add_paragraph(); r = p0.add_run(_title(info)); r.bold = True; r.font.size = Pt(20)
    p1 = doc.add_paragraph(); r = p1.add_run(_subtitle(info)); r.font.size = Pt(9.5); r.font.color.rgb = mute

    heading("Session info")
    para = doc.add_paragraph(); para.paragraph_format.space_after = Pt(0)
    for i, line in enumerate(session_text(info)):
        r = para.add_run(line); r.font.name = "Menlo"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Menlo"); r.font.size = Pt(8)
        if i < len(session_text(info)) - 1:
            r.add_break()

    heading("Machine")
    table(["Item", "Value"], _machine_rows(info), [4.2, 13.2], 9)

    hp = info["used_col"]
    w = [3.2, 2.4, 2.2, 1.6, 8.0] if hp else [3.4, 2.6, 2.4, 9.0]
    heading(_pkg_heading(info, "Python"))
    table(*_pkg_rows(info["python"], hp), w)
    heading(_pkg_heading(info, "R"))
    if not info["r_packages"]:
        doc.add_paragraph("No R package was used in this analysis.")
    else:
        if not info["r"]["rscript"]:
            doc.add_paragraph("R (Rscript) was not found on this machine, so no R package is available. The Seurat / R options need it.")
        table(*_pkg_rows(info["r_packages"], hp), w)

    pr = info["project"]
    heading("Methods and settings used in this project")
    if not pr or not pr["methods"]:
        doc.add_paragraph("No analysis step has been run in this project yet.")
    else:
        table(["Item", "Value"], _project_rows(pr), [4.2, 13.2], 9)
        for m in pr["methods"]:
            n = S.STEP[m["key"]]["n"]
            heading(f"{n}. {m['title']}", 11.5, RGBColor.from_string(DARK[1:]), 8)
            meta = " · ".join(x for x in (m["summary"], m["cells"], m["when"]) if x)
            if meta:
                q = doc.add_paragraph(); r = q.add_run(meta); r.font.size = Pt(9); r.font.color.rgb = mute; q.paragraph_format.space_after = Pt(2)
            if m["method"]:
                doc.add_paragraph(m["method"]).paragraph_format.space_after = Pt(4)
            if m["settings"]:
                table(["Setting", "Value"], m["settings"], [7.0, 10.4], 8.5)

    foot = sec.footer.paragraphs[0]; r = foot.add_run(f"ursoUMAP {info['machine']['ursoumap']} · {info['generated']} · © 2026 J. Ursus (@ursomics)")
    r.font.size = Pt(8); r.font.color.rgb = mute
    doc.save(str(out))


def _pdf(info, out):
    """A4 pages drawn with matplotlib: headings, the sessionInfo block and striped tables that wrap and continue on the next page."""
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure

    W, H = 8.27, 11.69; L, R_, T, B = 0.7, 0.7, 0.75, 0.75
    CW = W - L - R_
    from matplotlib import font_manager as _fm
    _have = {x.name for x in _fm.fontManager.ttflist}
    FONT = "Arial" if "Arial" in _have else "DejaVu Sans"; MONO = "Menlo" if "Menlo" in _have else "DejaVu Sans Mono"
    pdf = PdfPages(str(out), metadata={"Title": _title(info), "Creator": f"ursoUMAP {info['machine']['ursoumap']}"})
    state = dict(fig=None, y=0.0, page=0)

    def new_page():
        if state["fig"] is not None:
            finish()
        f = Figure(figsize=(W, H)); state["fig"] = f; state["y"] = H - T; state["page"] += 1

    def finish():
        f = state["fig"]
        f.text(L / W, 0.4 / H, f"ursoUMAP {info['machine']['ursoumap']} · {info['generated']} · © 2026 J. Ursus (@ursomics)", fontsize=7, color=MUTE, family=FONT)
        f.text((W - R_) / W, 0.4 / H, f"page {state['page']}", fontsize=7, color=MUTE, family=FONT, ha="right")
        pdf.savefig(f); state["fig"] = None

    def need(h):
        if state["fig"] is None or state["y"] - h < B:
            new_page()

    def put(x, y, s, size, color=DARK, bold=False, family=FONT):
        state["fig"].text(x / W, y / H, s, fontsize=size, color=color, family=family, fontweight="bold" if bold else "normal", va="top")

    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.font_manager import FontProperties
    rend = FigureCanvasAgg(Figure(dpi=72)).get_renderer()
    _w = {}

    def width(s, size, mono=False, bold=False):
        """Width of the text in inches, measured with the font the PDF uses."""
        k = (s, size, mono, bold)
        if k not in _w:
            fp = FontProperties(family=MONO if mono else FONT, size=size, weight="bold" if bold else "normal")
            _w[k] = rend.get_text_width_height_descent(s, fp, ismath=False)[0] / 72
        return _w[k]

    def wrap(s, width_in, size, mono=False, bold=False):
        """Lines that fit `width_in`, measured (so the row and band heights always match the text)."""
        out_ = []
        for part in str(s).split("\n"):
            words, line = part.split(" "), ""
            for wd in words:
                cand = wd if not line else f"{line} {wd}"
                if width(cand, size, mono, bold) <= width_in:
                    line = cand; continue
                if line:
                    out_.append(line)
                while width(wd, size, mono, bold) > width_in and len(wd) > 1:   # a word longer than the cell: break it
                    k = len(wd)
                    while k > 1 and width(wd[:k], size, mono, bold) > width_in:
                        k -= 1
                    out_.append(wd[:k]); wd = wd[k:]
                line = wd
            out_.append(line)
        return out_ or [""]

    def para(s, size=9.5, color=DARK, bold=False, gap=0.06, mono=False):
        lh = size * 1.35 / 72
        for line in wrap(s, CW, size, mono):
            need(lh); put(L, state["y"], line, size, color, bold, MONO if mono else FONT); state["y"] -= lh
        state["y"] -= gap

    def heading(s, size=13, color=ACCENT, before=0.18):
        need(before + size * 1.6 / 72 + 0.3); state["y"] -= before
        put(L, state["y"], s, size, color, True); state["y"] -= size * 1.5 / 72

    def rule(y, lw):
        """Thin black line across the text width at height y (inches), placed in the same coordinates as the text."""
        from matplotlib.lines import Line2D
        f = state["fig"]
        f.lines.append(Line2D([L / W, (W - R_) / W], [y / H, y / H], transform=f.transFigure, color="black", linewidth=lw, figure=f))

    def table(hdr, rows, fracs, size=7.5):
        widths = [f * CW for f in fracs]; lh = size * 1.3 / 72; pad = 0.05

        def lines(cells, kind):
            return [wrap(c, w - 2 * pad, size, bold=(kind == "hdr" or j == 0)) for j, (c, w) in enumerate(zip(cells, widths))]

        def row_h(cells, kind="row"):
            return max(len(x) for x in lines(cells, kind)) * lh + 2 * pad

        def draw(cells, kind):
            h = row_h(cells, kind); f = state["fig"]; y = state["y"]
            if kind == "hdr":   # plain white table: a thin black rule above and below the header, no shading
                rule(y, 0.8); rule(y - h, 0.6)
            x = L
            for j, ((c, w), ls) in enumerate(zip(zip(cells, widths), lines(cells, kind))):
                col = DARK
                for i, ln in enumerate(ls):   # one text per line at a fixed spacing: the band height is exactly lines × lh
                    put(x + pad, y - pad - i * lh, ln, size, col, kind == "hdr" or j == 0)
                x += w
            state["y"] -= h

        need(row_h(hdr, "hdr") + row_h([str(x) for x in rows[0]]) if rows else row_h(hdr, "hdr")); draw(hdr, "hdr")
        for i, r in enumerate(rows):
            r = [str(x) for x in r]
            if state["y"] - row_h(r) < B:
                rule(state["y"], 0.6); new_page(); draw(hdr, "hdr")
            draw(r, "row")
        rule(state["y"], 0.6)
        state["y"] -= 0.12

    new_page()
    put(L, state["y"], _title(info), 18, DARK, True); state["y"] -= 0.36
    para(_subtitle(info), 9, MUTE)
    heading("Session info")
    for line in session_text(info):
        para(line, 7.5, DARK, gap=0, mono=True)
    heading("Machine")
    table(["Item", "Value"], _machine_rows(info), [0.24, 0.76], 8)
    hp = info["used_col"]
    fr = [0.17, 0.13, 0.13, 0.09, 0.48] if hp else [0.18, 0.14, 0.14, 0.54]
    heading(_pkg_heading(info, "Python")); table(*_pkg_rows(info["python"], hp), fr)
    heading(_pkg_heading(info, "R"))
    if not info["r_packages"]:
        para("No R package was used in this analysis.")
    else:
        if not info["r"]["rscript"]:
            para("R (Rscript) was not found on this machine, so no R package is available. The Seurat / R options need it.")
        table(*_pkg_rows(info["r_packages"], hp), fr)
    pr = info["project"]
    heading("Methods and settings used in this project")
    if not pr or not pr["methods"]:
        para("No analysis step has been run in this project yet.")
    else:
        table(["Item", "Value"], _project_rows(pr), [0.24, 0.76], 8)
        for m in pr["methods"]:
            heading(f"{S.STEP[m['key']]['n']}. {m['title']}", 11, DARK, 0.12)
            meta = " · ".join(x for x in (m["summary"], m["cells"], m["when"]) if x)
            if meta:
                para(meta, 8.5, MUTE, gap=0.02)
            if m["method"]:
                para(m["method"], 9)
            if m["settings"]:
                table(["Setting", "Value"], m["settings"], [0.42, 0.58])
    finish(); pdf.close()
