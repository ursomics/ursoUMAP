#!/usr/bin/env Rscript
# ursoUMAP R tasks (Seurat path). Usage: Rscript urso.R <task> <stage_dir> <args.json>
# Python (rbridge.py) writes counts.mtx (genes x cells), genes.tsv, cells.tsv, meta.csv, emb_<name>.csv, hvg.tsv; each task writes
# out_meta.csv / emb_out_<name>.csv / *.mtx / markers.csv back into the same folder.
suppressPackageStartupMessages({ library(Matrix); library(jsonlite) })
a <- commandArgs(trailingOnly = TRUE)
task <- a[1]; st <- a[2]; args <- fromJSON(a[3], simplifyVector = TRUE)
f <- function(x) file.path(st, x)
need <- function(p, how) {
  if (!nzchar(system.file(package = p))) stop(sprintf("R package '%s' is needed: %s", p, how), call. = FALSE)
  tryCatch(suppressPackageStartupMessages(loadNamespace(p)),
           error = function(e) stop(sprintf("R package '%s' is installed but does not load: %s", p, conditionMessage(e)), call. = FALSE))
}
invisible(need("Seurat", "install.packages('Seurat')  (or conda install -c conda-forge r-seurat)"))
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject) })
options(Seurat.object.assay.version = "v5", future.globals.maxSize = 8 * 1024^3)
set.seed(if (!is.null(args$seed)) args$seed else 0)
msg <- function(...) cat(sprintf(...), "\n", sep = "")

genes <- if (file.exists(f("genes.tsv"))) readLines(f("genes.tsv")) else character(0)
safe <- gsub("_", "-", genes)
write.csv(data.frame(original = genes, seurat = safe), f("gene_names.csv"), row.names = FALSE)

load_obj <- function(with_data = FALSE) {
  m <- as(readMM(f("counts.mtx")), "CsparseMatrix")
  cells <- readLines(f("cells.tsv"))
  rownames(m) <- safe; colnames(m) <- cells
  meta <- read.csv(f("meta.csv"), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- meta[cells, , drop = FALSE]
  o <- CreateSeuratObject(counts = m, meta.data = meta, min.cells = 0, min.features = 0)
  if (with_data && file.exists(f("data.mtx"))) {
    d <- as(readMM(f("data.mtx")), "CsparseMatrix"); rownames(d) <- safe; colnames(d) <- cells
    LayerData(o, assay = "RNA", layer = "data") <- d
  }
  if (file.exists(f("hvg.tsv"))) VariableFeatures(o) <- gsub("_", "-", readLines(f("hvg.tsv")))
  for (e in list.files(st, pattern = "^emb_X_.*\\.csv$")) {
    nm <- sub("^emb_X_", "", sub("\\.csv$", "", e))
    x <- as.matrix(read.csv(f(e), row.names = 1, check.names = FALSE))[cells, , drop = FALSE]
    key <- paste0(gsub("[^A-Za-z]", "", nm), "_")
    colnames(x) <- paste0(key, seq_len(ncol(x)))
    o[[tolower(nm)]] <- CreateDimReducObject(embeddings = x, key = key, assay = "RNA")
  }
  o
}
write_emb <- function(o, red, name) write.csv(Embeddings(o, red), f(paste0("emb_out_", name, ".csv")))
write_mtx <- function(m, name) writeMM(as(m, "CsparseMatrix"), f(name))
by_sample <- function(o, s) if (nzchar(s) && s %in% colnames(o@meta.data)) split(colnames(o), o@meta.data[[s]]) else list(all = colnames(o))

# ------------------------------------------------------------------------------------------------ tasks
if (task == "read_rds") {
  o <- readRDS(args$path)
  if (inherits(o, "SingleCellExperiment")) { need("SeuratObject", ""); o <- as.Seurat(o, counts = "counts", data = NULL) }
  if (!inherits(o, "Seurat")) stop("The .rds does not contain a Seurat object (found ", class(o)[1], ")")
  assay <- if ("RNA" %in% Assays(o)) "RNA" else DefaultAssay(o)
  if (inherits(o[[assay]], "Assay5")) o[[assay]] <- JoinLayers(o[[assay]])
  m <- tryCatch(LayerData(o, assay = assay, layer = "counts"), error = function(e) GetAssayData(o, assay = assay, slot = "counts"))
  if (nrow(m) == 0) stop("No counts in assay ", assay)
  writeMM(as(m, "CsparseMatrix"), f("counts.mtx"))
  writeLines(rownames(m), f("genes.tsv")); writeLines(colnames(m), f("cells.tsv"))
  write.csv(o@meta.data[colnames(m), , drop = FALSE], f("meta.csv"))
  for (r in Reductions(o)) write.csv(Embeddings(o, r)[colnames(m), , drop = FALSE], f(paste0("emb_", r, ".csv")))
  msg("Seurat object: %d cells, %d genes, assay %s, reductions: %s", ncol(m), nrow(m), assay, paste(Reductions(o), collapse = ", "))

} else if (task == "qc") {
  o <- load_obj()
  o[["percent.mt"]] <- PercentageFeatureSet(o, pattern = args$mt_pattern)
  o[["percent.ribo"]] <- PercentageFeatureSet(o, pattern = args$ribo_pattern)
  o[["percent.hb"]] <- PercentageFeatureSet(o, pattern = args$hb_pattern)
  write.csv(o@meta.data[, c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent.ribo", "percent.hb")], f("out_meta.csv"))
  msg("Seurat QC metrics for %d cells", ncol(o))

} else if (task == "scdblfinder") {
  need("scDblFinder", "BiocManager::install('scDblFinder')  (or conda install -c bioconda bioconductor-scdblfinder)")
  need("SingleCellExperiment", "BiocManager::install('SingleCellExperiment')")
  m <- as(readMM(f("counts.mtx")), "CsparseMatrix"); cells <- readLines(f("cells.tsv")); rownames(m) <- safe; colnames(m) <- cells
  meta <- read.csv(f("meta.csv"), row.names = 1, check.names = FALSE)[cells, , drop = FALSE]
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = m), colData = meta)
  samples <- if (nzchar(args$sample) && args$sample %in% colnames(meta)) args$sample else NULL
  sce <- scDblFinder::scDblFinder(sce, samples = samples, dbr = args$dbr)
  out <- data.frame(row.names = cells, `scDblFinder.score` = sce$scDblFinder.score, `scDblFinder.class` = as.character(sce$scDblFinder.class), check.names = FALSE)
  write.csv(out, f("out_meta.csv")); msg("scDblFinder: %d doublets of %d cells", sum(out$scDblFinder.class == "doublet"), nrow(out))

} else if (task == "decontx") {
  need("celda", "BiocManager::install('celda')  (or conda install -c bioconda bioconductor-celda)")
  m <- as(readMM(f("counts.mtx")), "CsparseMatrix"); cells <- readLines(f("cells.tsv")); rownames(m) <- safe; colnames(m) <- cells
  meta <- read.csv(f("meta.csv"), row.names = 1, check.names = FALSE)[cells, , drop = FALSE]
  batch <- if (nzchar(args$sample) && args$sample %in% colnames(meta)) as.character(meta[[args$sample]]) else NULL
  r <- celda::decontX(m, batch = batch, verbose = TRUE)
  write_mtx(round(r$decontXcounts), "decontx_counts.mtx")
  write.csv(data.frame(row.names = cells, decontX_contamination = r$contamination), f("out_meta.csv"))

} else if (task == "soupx") {
  need("SoupX", "install.packages('SoupX')")
  m <- as(readMM(f("counts.mtx")), "CsparseMatrix"); cells <- readLines(f("cells.tsv")); rownames(m) <- safe; colnames(m) <- cells
  meta <- read.csv(f("meta.csv"), row.names = 1, check.names = FALSE)[cells, , drop = FALSE]
  groups <- if (nzchar(args$sample) && args$sample %in% colnames(meta)) split(cells, meta[[args$sample]]) else list(all = cells)
  out <- m; rho <- setNames(rep(NA_real_, length(cells)), cells)
  for (s in names(groups)) {
    raw_path <- if (dir.exists(args$raw) && length(groups) > 1) file.path(args$raw, paste0(s, ".h5")) else args$raw
    tod <- if (grepl("\\.h5$", raw_path)) Read10X_h5(raw_path) else Read10X(raw_path)
    if (is.list(tod)) tod <- tod[[1]]
    rownames(tod) <- gsub("_", "-", make.unique(rownames(tod)))
    cs <- groups[[s]]
    bc <- ifelse(cs %in% colnames(tod), cs, sub("^.*[_:]", "", sub("-[0-9]+$", "-1", cs)))
    g <- intersect(rownames(m), rownames(tod))
    toc <- m[g, cs, drop = FALSE]; colnames(toc) <- bc
    sc <- SoupX::SoupChannel(tod[g, ], toc, calcSoupProfile = TRUE)
    # quick clusters for autoEstCont
    so <- CreateSeuratObject(toc); so <- NormalizeData(so, verbose = FALSE); so <- FindVariableFeatures(so, verbose = FALSE)
    so <- ScaleData(so, verbose = FALSE); so <- RunPCA(so, verbose = FALSE); so <- FindNeighbors(so, dims = 1:20, verbose = FALSE)
    so <- FindClusters(so, resolution = 0.8, verbose = FALSE)
    sc <- SoupX::setClusters(sc, setNames(as.character(so$seurat_clusters), colnames(so)))
    sc <- SoupX::autoEstCont(sc, doPlot = FALSE)
    adj <- SoupX::adjustCounts(sc, roundToInt = TRUE)
    colnames(adj) <- cs
    out[g, cs] <- adj
    rho[cs] <- sc$fit$rhoEst
    msg("SoupX %s: rho = %.3f", s, sc$fit$rhoEst)
  }
  write_mtx(out, "soupx_counts.mtx"); write.csv(data.frame(row.names = cells, soupx_rho = rho), f("out_meta.csv"))

} else if (task == "scran") {
  # scran pooling: size factors from pools of similar cells (quickClusters per sample), robust to composition differences.
  need("scran", "BiocManager::install('scran')  (or conda install -c bioconda bioconductor-scran)")
  m <- as(readMM(f("counts.mtx")), "CsparseMatrix"); cells <- readLines(f("cells.tsv")); rownames(m) <- safe; colnames(m) <- cells
  meta <- read.csv(f("meta.csv"), row.names = 1, check.names = FALSE)[cells, , drop = FALSE]
  block <- if (nzchar(args$sample) && args$sample %in% colnames(meta)) as.character(meta[[args$sample]]) else NULL
  cl <- scran::quickCluster(m, block = block, min.size = min(100, max(10, floor(ncol(m) / 20))))
  sf <- scran::calculateSumFactors(m, clusters = cl)
  write.csv(data.frame(row.names = cells, size_factor = sf, scran_cluster = as.character(cl)), f("out_meta.csv"))
  msg("scran: %d pre-clusters, size factors %.2f to %.2f (median %.2f)", length(unique(cl)), min(sf), max(sf), median(sf))

} else if (task == "scran_hvg") {
  need("scran", "BiocManager::install('scran')  (or conda install -c bioconda bioconductor-scran)")
  d <- as(readMM(f("data.mtx")), "CsparseMatrix"); cells <- readLines(f("cells.tsv")); rownames(d) <- safe; colnames(d) <- cells
  meta <- read.csv(f("meta.csv"), row.names = 1, check.names = FALSE)[cells, , drop = FALSE]
  block <- if (nzchar(args$sample) && args$sample %in% colnames(meta)) as.character(meta[[args$sample]]) else NULL
  v <- scran::modelGeneVar(d, block = block)
  write.csv(data.frame(row.names = rownames(v), mean = v$mean, total = v$total, bio = v$bio), f("scran_hvg.csv"))
  msg("scran modelGeneVar: %d genes with positive biological variance", sum(v$bio > 0, na.rm = TRUE))

} else if (task == "sct") {
  # SCTransform v2: Pearson residuals of a regularized negative-binomial model. Residuals of the variable genes go to PCA;
  # the corrected counts (log1p) become the normalized data for plots and markers.
  o <- load_obj()
  excl <- gsub("_", "-", as.character(unlist(args$exclude)))
  n <- as.integer(args$n_top_genes)
  if (!requireNamespace("glmGamPoi", quietly = TRUE)) msg("glmGamPoi is not installed: SCTransform runs without it (slower).")
  o <- SCTransform(o, vst.flavor = "v2", variable.features.n = n + length(intersect(excl, rownames(o))), verbose = FALSE)
  vf <- head(setdiff(VariableFeatures(o), excl), n)
  r <- GetAssayData(o, assay = "SCT", layer = "scale.data")[vf, , drop = FALSE]
  writeLines(vf, f("sct_genes.tsv"))
  fa <- tryCatch(SCTResults(o, assay = "SCT", slot = "feature.attributes"), error = function(e) NULL)
  if (!is.null(fa)) write.csv(fa[, intersect(c("gmean", "residual_variance"), colnames(fa)), drop = FALSE], f("sct_features.csv"))
  con <- file(f("sct_residuals.bin"), "wb"); writeBin(as.vector(t(r)), con, size = 4); close(con)   # cells x genes, row-major float32
  d <- GetAssayData(o, assay = "SCT", layer = "data")
  write_mtx(d, "sct_data.mtx"); writeLines(rownames(d), f("sct_data_genes.tsv"))
  msg("SCTransform v2: %d variable genes, residuals %d x %d", length(vf), ncol(r), nrow(r))

} else if (task == "pca_umap") {
  o <- load_obj()
  o <- NormalizeData(o, verbose = FALSE)
  if (length(VariableFeatures(o)) == 0) o <- FindVariableFeatures(o, nfeatures = args$nfeatures, verbose = FALSE)
  o <- ScaleData(o, verbose = FALSE)
  o <- RunPCA(o, npcs = args$npcs, verbose = FALSE)
  sd <- Stdev(o, "pca")
  vr <- sd^2 / sum(sd^2)
  k1 <- which(diff(-vr) < 0.001)[1]; if (is.na(k1)) k1 <- length(vr)
  k2 <- which(cumsum(vr) >= 0.9)[1]; if (is.na(k2)) k2 <- length(vr)
  sug <- max(10, min(max(k1, 10), k2, length(vr)))   # same rule as ursoUMAP's Python suggestion
  dims <- if (args$dims > 0) args$dims else sug
  writeLines(as.character(c(sug, dims)), f("dims.txt"))
  o <- RunUMAP(o, dims = 1:dims, n.neighbors = args$n_neighbors, min.dist = args$min_dist, spread = args$spread, seed.use = args$seed, verbose = FALSE)
  write_emb(o, "pca", "pca"); write_emb(o, "umap", "umap")
  write.csv(data.frame(pc = seq_along(sd), stdev = sd), f("pca_stdev.csv"), row.names = FALSE)
  msg("Seurat PCA (%d PCs) and UMAP on %d dims", args$npcs, dims)

} else if (task == "harmony") {
  need("harmony", "install.packages('harmony')")
  cells <- readLines(f("cells.tsv"))
  meta <- read.csv(f("meta.csv"), row.names = 1, check.names = FALSE)[cells, , drop = FALSE]
  x <- as.matrix(read.csv(f("emb_X_pca.csv"), row.names = 1, check.names = FALSE))[cells, 1:args$dims, drop = FALSE]
  h <- harmony::RunHarmony(x, meta, vars_use = args$batch, verbose = FALSE)
  colnames(h) <- paste0("harmony_", seq_len(ncol(h)))
  write.csv(h, f("emb_out_harmony.csv"))
  msg("Harmony (Seurat) on %s", args$batch)

} else if (task == "fastmnn") {
  # batchelor::fastMNN on log-normalized counts (multiBatchNorm), variable genes from ursoUMAP
  need("batchelor", "BiocManager::install('batchelor')"); need("SingleCellExperiment", "BiocManager::install('SingleCellExperiment')")
  m <- as(readMM(f("counts.mtx")), "CsparseMatrix"); cells <- readLines(f("cells.tsv")); rownames(m) <- genes; colnames(m) <- cells
  meta <- read.csv(f("meta.csv"), row.names = 1, check.names = FALSE)[cells, , drop = FALSE]
  b <- as.character(meta[[args$batch]])
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = m))
  sce <- batchelor::multiBatchNorm(sce, batch = b)
  hv <- if (file.exists(f("hvg.tsv"))) intersect(readLines(f("hvg.tsv")), rownames(sce)) else NULL
  set.seed(0)
  out <- batchelor::fastMNN(sce, batch = b, subset.row = hv, d = args$dims)
  x <- SingleCellExperiment::reducedDim(out, "corrected"); rownames(x) <- cells
  colnames(x) <- paste0("mnn_", seq_len(ncol(x)))
  write.csv(x, f("emb_out_fastmnn.csv"))
  msg("FastMNN (batchelor) on %s: %d batches, %d dims", args$batch, length(unique(b)), ncol(x))

} else if (task == "seurat_integrate") {
  # Seurat v5 IntegrateLayers with RPCA or CCA anchors: split by batch, normalize, scale the variable genes, PCA, integrate
  o <- load_obj()
  o[["RNA"]] <- split(o[["RNA"]], f = as.character(o@meta.data[[args$batch]]))
  o <- NormalizeData(o, verbose = FALSE)
  if (length(VariableFeatures(o)) == 0) o <- FindVariableFeatures(o, nfeatures = 2000, verbose = FALSE)
  o <- ScaleData(o, features = VariableFeatures(o), verbose = FALSE)
  o <- RunPCA(o, features = VariableFeatures(o), npcs = args$dims, reduction.name = "pca_r", verbose = FALSE)
  nb <- min(table(o@meta.data[[args$batch]]))
  kw <- max(5, min(100, floor(nb / 2)))
  meth <- if (args$method == "cca") CCAIntegration else RPCAIntegration
  o <- IntegrateLayers(object = o, method = meth, orig.reduction = "pca_r", new.reduction = "integrated", dims = 1:args$dims,
                       k.weight = kw, verbose = FALSE)
  write_emb(o, "integrated", paste0("seurat_", args$method))
  msg("Seurat %s integration on %s (%d dims, k.weight %d)", toupper(args$method), args$batch, args$dims, kw)

} else if (task == "clusters") {
  o <- load_obj()
  red <- tolower(sub("^X_", "", args$rep))
  o <- FindNeighbors(o, reduction = red, dims = 1:min(args$dims, ncol(Embeddings(o, red))), k.param = args$k, verbose = FALSE)
  o <- FindClusters(o, resolution = args$res, random.seed = args$seed, verbose = FALSE)
  cols <- grep("_snn_res\\.", colnames(o@meta.data), value = TRUE)
  write.csv(o@meta.data[, cols, drop = FALSE], f("out_meta.csv"))
  msg("Seurat FindClusters at %d resolutions", length(args$res))

} else if (task == "markers") {
  o <- load_obj()
  o <- NormalizeData(o, verbose = FALSE)
  Idents(o) <- factor(o@meta.data[[args$groupby]])
  mk <- FindAllMarkers(o, only.pos = isTRUE(args$only_pos), min.pct = args$min_pct, logfc.threshold = args$logfc, verbose = FALSE)
  map <- setNames(genes, safe)
  mk$gene <- ifelse(mk$gene %in% names(map), map[mk$gene], mk$gene)
  write.csv(mk, f("markers.csv"), row.names = FALSE)
  msg("FindAllMarkers: %d markers", nrow(mk))

} else if (task == "write_rds") {
  o <- load_obj(with_data = TRUE)
  meta <- o@meta.data
  for (cn in colnames(meta)) if (is.character(meta[[cn]]) && length(unique(meta[[cn]])) < 0.5 * nrow(meta)) o@meta.data[[cn]] <- factor(meta[[cn]])
  if ("leiden" %in% colnames(o@meta.data)) { Idents(o) <- o$leiden; o$seurat_clusters <- o$leiden }
  saveRDS(o, args$out)
  msg("Wrote %s (%d cells, reductions: %s)", args$out, ncol(o), paste(Reductions(o), collapse = ", "))

} else stop("Unknown task: ", task)
