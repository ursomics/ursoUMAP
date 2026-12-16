"""Which optional packages are installed (Python and R), and one-click installs through conda/mamba (same approach as ursoDATA)."""
from __future__ import annotations
import importlib.util, os, platform, shlex, shutil, subprocess, sys, tempfile, threading, time
from pathlib import Path
from typing import Callable, Optional, Sequence

Logger = Callable[[str], None]

# name shown in the UI -> (kind, how to detect, description, conda packages)
TOOLS = {
    "scanpy": ("py", "scanpy", "Scanpy: the core analysis engine. Needed for every step.", ["scanpy"]),
    "harmonypy": ("py", "harmonypy", "Harmony (Python): removes sample differences. Used by Integration, method Harmony. Fast (about a minute).", ["harmonypy"]),
    "scvi-tools": ("py", "scvi", "scVI: deep-learning integration. Used by Integration, method scVI. Slow (10–30+ min; faster on a GPU or Apple Silicon).", ["scvi-tools"]),
    "scanorama": ("py", "scanorama", "Scanorama: integration by matching similar cells across batches. Used by Integration, method Scanorama. A minute or two.", ["scanorama"]),
    "bbknn": ("py", "bbknn", "BBKNN: batch-balanced neighbor graph. Used by Integration, method BBKNN. Seconds.", ["bbknn"]),
    "pacmap": ("py", "pacmap", "PaCMAP: 2-D embedding that keeps the global layout. Used by PCA & UMAP, 2-D embedding PaCMAP. Seconds to minutes.", ["pacmap"]),
    "trimap": ("py", "trimap", "TriMAP: 2-D embedding from triplets of cells. Used by PCA & UMAP, 2-D embedding TriMAP. Seconds to minutes.", ["trimap"]),
    "scib-metrics": ("py", "scib_metrics", "scIB metrics: scores the integration methods. Used by Integration, Run scIB benchmark. Slow on large data.", ["scib-metrics"]),
    "python-pptx": ("py", "pptx", "python-pptx: writes the PowerPoint report. Used by Report & export.", ["python-pptx"]),
    "python-docx": ("py", "docx", "python-docx: writes the package report as Word (.docx). Used by Package report (the PDF version needs nothing extra).", ["python-docx"]),
    "cellbender": ("bin", "cellbender", "CellBender: removes background RNA. Used by Ambient RNA & doublets, option CellBender. Very slow without a GPU (30 min to hours).", ["cellbender"]),
    "Rscript": ("bin", "Rscript", "R: needed for every Seurat / R option.", ["r-base>=4.3"]),
    "Seurat": ("r", "Seurat", "Seurat (R): the R engine choice in QC, PCA & UMAP, Clustering and Markers, and SCTransform in Normalize.", ["r-seurat>=5", "r-matrix", "r-jsonlite"]),
    "scDblFinder": ("r", "scDblFinder", "scDblFinder (R): finds doublets. Used by Ambient RNA & doublets, option scDblFinder. A few minutes.", ["bioconductor-scdblfinder"]),
    "SoupX": ("r", "SoupX", "SoupX (R): removes background RNA. Used by Ambient RNA & doublets, option SoupX. Fast (about a minute); needs the raw matrix.", ["r-soupx"]),
    "decontX": ("r", "celda", "decontX (R): removes background RNA. Used by Ambient RNA & doublets, option decontX. Fast (about a minute); needs no raw matrix.",
                ["bioconductor-celda", "bioconductor-genomeinfodbdata"]),
    "scran": ("r", "scran", "scran (R): size factors by pooling similar cells. Used by Normalize, method scran pooling. A minute or two.",
              ["bioconductor-scran"]),
    "glmGamPoi": ("r", "glmGamPoi", "glmGamPoi (R): makes SCTransform much faster. Used by Normalize, method SCTransform (optional; it runs without it, slower).",
                  ["bioconductor-glmgampoi"]),
    "batchelor": ("r", "batchelor", "batchelor (R): FastMNN integration. Used by Integration, method FastMNN. A few minutes.", ["bioconductor-batchelor"]),
    "harmony (R)": ("r", "harmony", "Harmony (R): integration inside Seurat. Used by Integration, method Harmony in Seurat.", ["r-harmony"]),
}


def _env_bin() -> Path:
    return Path(sys.prefix) / ("Scripts" if os.name == "nt" else "bin")


def _ensure_env_bin_on_path():
    b = str(_env_bin())
    if Path(b).is_dir() and b not in os.environ.get("PATH", "").split(os.pathsep):
        os.environ["PATH"] = b + os.pathsep + os.environ.get("PATH", "")


def find_rscript() -> Optional[str]:
    _ensure_env_bin_on_path()
    if os.environ.get("URSO_RSCRIPT") and Path(os.environ["URSO_RSCRIPT"]).exists():
        return os.environ["URSO_RSCRIPT"]
    p = shutil.which("Rscript")
    if p:
        return p
    for c in ("/usr/local/bin/Rscript", "/opt/homebrew/bin/Rscript", "/Library/Frameworks/R.framework/Resources/bin/Rscript"):
        if Path(c).exists():
            return c
    return None


_R_CACHE: dict = {}
_R_LOCK = threading.Lock()


def r_packages(refresh=False) -> dict:
    """{package: version or ''} for the R packages ursoUMAP can use (one R call, cached)."""
    with _R_LOCK:
        if _R_CACHE and not refresh:
            return dict(_R_CACHE)
        _R_CACHE.clear()
        rs = find_rscript()
        pk = [v[1] for v in TOOLS.values() if v[0] == "r"]
        if rs:
            expr = "for (p in c(%s)) cat(p, tryCatch(as.character(packageVersion(p)), error=function(e) ''), '\\n')" % ",".join(f"'{p}'" for p in pk)
            try:
                r = subprocess.run([rs, "--vanilla", "-e", expr], capture_output=True, text=True, timeout=120)
                for line in r.stdout.splitlines():
                    parts = line.split()
                    if parts and parts[0] in pk:
                        _R_CACHE[parts[0]] = parts[1] if len(parts) > 1 else ""
            except Exception:
                pass
        for p in pk:
            _R_CACHE.setdefault(p, "")
        return dict(_R_CACHE)


def detect(refresh=False, with_r=True) -> dict:
    """{tool: version/path or ''}."""
    _ensure_env_bin_on_path()
    out = {}
    rp = r_packages(refresh) if with_r else {}
    for name, (kind, what, _, _) in TOOLS.items():
        if kind == "py":
            out[name] = "yes" if importlib.util.find_spec(what) else ""
        elif kind == "bin":
            out[name] = (find_rscript() if what == "Rscript" else shutil.which(what)) or ""
        else:
            out[name] = rp.get(what, "")
    return out


def describe() -> dict:
    return {k: v[2] for k, v in TOOLS.items()}


def has(name: str) -> bool:
    kind, what, _, _ = TOOLS[name]
    if kind == "py":
        return importlib.util.find_spec(what) is not None
    if kind == "bin":
        return bool(find_rscript() if what == "Rscript" else shutil.which(what))
    return bool(r_packages().get(what))


def conda_exe() -> Optional[str]:
    cands = [os.environ.get("MAMBA_EXE"), os.environ.get("CONDA_EXE")] + [shutil.which(x) for x in ("mamba", "micromamba", "conda")]
    root = Path(sys.prefix)
    if root.parent.name == "envs":
        root = root.parent.parent
    for home in (root, Path.home() / "miniforge3", Path.home() / "mambaforge", Path.home() / "miniconda3", Path.home() / "anaconda3"):
        cands += [str(home / "bin" / x) for x in ("mamba", "conda")] + [str(home / "condabin" / "conda")]
    for c in cands:
        if c and Path(c).exists():
            return c
    return None


# Tools with no ready-made conda package on this platform. decontX lives in Bioconductor's celda, which has no
# Apple Silicon build on Bioconda, and its C++ code still uses Eigen's MappedSparseMatrix, which newer RcppEigen
# removed. On those Macs, Install downloads celda's source, swaps in the current name (Map<SparseMatrix>) and builds it.
UNAVAILABLE = {}
SOURCE_BUILD = {"decontX"} if (sys.platform == "darwin" and platform.machine() == "arm64") else set()
# Bioconductor packages with no conda build for Apple Silicon: installed with BiocManager inside R instead
PIP_INSTALL = {"trimap": "trimap"}   # not on conda-forge: installed with pip into the same environment
BIOC_INSTALL = {"batchelor": "batchelor"} if (sys.platform == "darwin" and platform.machine() == "arm64") else {}
_CELDA_R = r"""
options(repos = BiocManager::repositories())
td <- tempfile("celda_"); dir.create(td)
f <- download.packages("celda", td, type = "source")[1, 2]
untar(f, exdir = td); src <- file.path(td, "celda")
for (cpp in list.files(file.path(src, "src"), "[.]cpp$", full.names = TRUE)) {
  x <- readLines(cpp)
  x <- gsub("Eigen::MappedSparseMatrix<double>", "Eigen::Map<Eigen::SparseMatrix<double> >", x, fixed = TRUE)
  x <- gsub("MappedSparseMatrix<double>", "Map<SparseMatrix<double> >", x, fixed = TRUE)
  writeLines(x, cpp)
}
d <- read.dcf(file.path(src, "DESCRIPTION"), c("Depends", "Imports", "LinkingTo"))
deps <- unique(trimws(sub("[(].*", "", unlist(strsplit(d[!is.na(d)], ",")))))
deps <- setdiff(deps[deps != ""], c("R", rownames(installed.packages())))
if (length(deps)) BiocManager::install(deps, ask = FALSE, update = FALSE)
install.packages(src, repos = NULL, type = "source")
if (!requireNamespace("celda", quietly = TRUE)) stop("celda did not install")
cat("celda", as.character(packageVersion("celda")), "built from source\n")
"""


def install_info() -> dict:
    if getattr(sys, "frozen", False):
        return dict(available=False, reason="The downloadable ursoUMAP app has its Python packages built in. For the R options, install R and the "
                    "R packages yourself (see the manual, section 2.5). scVI / scANVI need the conda installation from source.",
                    conda=None, prefix=sys.prefix, packages={k: v[3] for k, v in TOOLS.items()}, unavailable=UNAVAILABLE)
    exe = conda_exe()
    reason = "" if exe else "conda/mamba was not found. Install Miniforge, then create the ursoumap environment (see README)."
    if not reason and not (Path(sys.prefix) / "conda-meta").is_dir():
        reason = "ursoUMAP is not running inside a conda environment, so Install cannot add packages to it. Use pip or conda yourself."
    return dict(available=not reason, reason=reason, conda=exe, prefix=sys.prefix, packages={k: v[3] for k, v in TOOLS.items()}, unavailable=UNAVAILABLE)


_INSTALL_LOCK = threading.Lock()


def install(names: Sequence[str], log: Optional[Logger] = None):
    log = log or print
    info = install_info()
    if not info["available"]:
        raise RuntimeError(info["reason"])
    pkgs = list(dict.fromkeys(p for n in names for p in TOOLS[n][3]))
    with _INSTALL_LOCK:
        log(f"Installing {', '.join(names)} (this can take several minutes)")
        build = [n for n in names if n in SOURCE_BUILD]
        bioc = [n for n in names if n in BIOC_INSTALL]
        if build:   # conda part: R, compilers' runtime and BiocManager; the package itself is built below
            pkgs = [p for p in pkgs if not p.startswith("bioconductor-celda")] + ["r-biocmanager"]
        if bioc:
            drop = {q for n in bioc for q in TOOLS[n][3]}
            pkgs = [p for p in pkgs if p not in drop] + ["r-biocmanager"]
        pip = [n for n in names if n in PIP_INSTALL]
        if pip:
            drop = {q for n in pip for q in TOOLS[n][3]}
            pkgs = [p for p in pkgs if p not in drop]
        pkgs = list(dict.fromkeys(pkgs))
        if pkgs:
            run([info["conda"], "install", "-y", "-p", info["prefix"], "-c", "conda-forge", "-c", "bioconda", *pkgs], log=log)
        if pip:
            run([sys.executable, "-m", "pip", "install", *[PIP_INSTALL[n] for n in pip]], log=log)
        for n in build:
            log(f"Building {n} from source (no ready-made package for this Mac; takes a few minutes)")
            rs = find_rscript()
            if not rs:
                raise RuntimeError("R (Rscript) was not found; install R first.")
            with tempfile.NamedTemporaryFile("w", suffix=".R", delete=False) as fh:
                fh.write(_CELDA_R)
            try:
                run([rs, fh.name], log=log)
            finally:
                os.unlink(fh.name)
        for n in bioc:
            log(f"Installing {n} from Bioconductor (no ready-made conda package for this Mac; a few minutes)")
            rs = find_rscript()
            if not rs:
                raise RuntimeError("R (Rscript) was not found; install R first.")
            pk = BIOC_INSTALL[n]
            run([rs, "-e", f"options(repos = BiocManager::repositories()); BiocManager::install('{pk}', ask = FALSE, update = FALSE); "
                           f"if (!requireNamespace('{pk}', quietly = TRUE)) stop('{pk} did not install')"], log=log)
        r_packages(refresh=True)
        log("Done.")


def install_each(names: Sequence[str], log: Optional[Logger] = None) -> dict:
    """Install tools one after another, so one failure does not stop the rest. Returns {name: "ok" | error text}."""
    log = log or print
    out = {}
    for i, n in enumerate(names, 1):
        log(f"── {i}/{len(names)}: {n}")
        try:
            install([n], log=log); out[n] = "ok"; log(f"✓ {n} installed")
        except Exception as e:   # keep going with the next tool
            out[n] = str(e); log(f"✗ {n} failed: {e}")
    bad = [n for n, v in out.items() if v != "ok"]
    log(f"Installed {len(names) - len(bad)} of {len(names)}." + (f" Failed: {', '.join(bad)} (see the lines above)." if bad else ""))
    return out


def run(cmd: Sequence, log: Optional[Logger] = None, cwd=None, check=True) -> int:
    log = log or print
    cmd = [str(c) for c in cmd]
    log("$ " + " ".join(shlex.quote(c) for c in cmd))
    p = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    last = [time.time()]; done = threading.Event(); t0 = time.time()

    def beat():
        while not done.wait(20):
            if time.time() - last[0] >= 20:
                log(f"… still working ({int(time.time() - t0) // 60} min)"); last[0] = time.time()
    threading.Thread(target=beat, daemon=True).start()
    try:
        for line in p.stdout:
            last[0] = time.time(); log(line.rstrip())
        rc = p.wait()
    finally:
        done.set()
    if check and rc != 0:
        raise RuntimeError(f"Command failed (exit {rc}): {cmd[0]}")
    return rc
