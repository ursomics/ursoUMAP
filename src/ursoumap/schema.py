"""The options of every step, in one place.

The web UI, the desktop app and the CLI all build their forms and defaults from STEPS below, so a new option only needs
to be added here (and used in the step's code).

Field types: int, float, bool, choice, text, obs (a column of the cell metadata), obs_multi, genes (comma list), file.
`when` shows a field only if another field of the same step has one of the given values.
"""
from __future__ import annotations
import copy

F = dict  # a field


def ch(*pairs):
    return [list(p) if isinstance(p, (list, tuple)) else [p, p] for p in pairs]


STEPS = [
    dict(key="data", n=1, title="Data", sub="Open an .h5ad or .rds file",
         intro="Start from a Scanpy/AnnData .h5ad or a Seurat .rds (for example the files ursoDATA writes). Raw counts are kept in a "
               "'counts' layer through every step, so you can always go back and re-run a step with other settings.",
         fields=[
             F(key="path", label="Input file", type="file", default="", help=".h5ad (Scanpy/AnnData) or .rds (Seurat v4/v5). .rds needs R with Seurat."),
             F(key="counts_layer", label="Raw counts are in", type="choice", default="auto",
               choices=ch(("auto", "Find them automatically"), ("X", "X (the main matrix)"), ("counts", "layer 'counts'"), ("raw", ".raw")),
               help="Auto looks for a 'counts' layer, then .raw, then X if it holds whole numbers."),
             F(key="sample_key", label="Sample column", type="obs", default="", help="Cell metadata column that names the sample. Leave empty if there is one sample."),
             F(key="species", label="Species", type="choice", default="auto",
               choices=ch(("auto", "Guess from gene names"), ("human", "Human"), ("mouse", "Mouse"), ("rhesus", "Rhesus macaque"),
                          ("cynomolgus", "Cynomolgus macaque"), ("marmoset", "Marmoset"), ("pig", "Pig"), ("cow", "Cow"), ("sheep", "Sheep"),
                          ("dog", "Dog"), ("rat", "Rat"), ("rabbit", "Rabbit"), ("chicken", "Chicken"), ("zebrafish", "Zebrafish"),
                          ("fly", "Fruit fly (Drosophila)"), ("other", "Other (type the name)")),
               help="Used to find mitochondrial / ribosomal / hemoglobin genes and the cell-cycle genes (matched by gene symbol). "
                    "Species without 'MT-' gene names are handled too: the 13 mitochondrial genes are found by name (ND1, COX1, ATP6, CYTB …)."),
             F(key="species_name", label="Species name", type="text", default="", placeholder="e.g. Danio rerio", when={"species": ["other"]},
               help="For example 'Sus scrofa' or 'naked mole-rat'. Saved with the results; genes are found the same way as for the listed species."),
             F(key="name", label="Project name", type="text", default="project"),
             F(key="outdir", label="Output folder", type="dir", default="ursoumap_out", help="Everything ursoUMAP makes is saved here: a checkpoint after each step, tables, figures and the PPTX report. "
                    "Use one folder per dataset; open it again later (Open earlier output folder…) to continue where you stopped."),
             F(key="use_existing", label="Use results already in the file", type="bool", default=True,
               help="If the file is already analysed (it has a UMAP and a cluster column, e.g. a finished Seurat object), steps 2-8 are marked done "
                    "with its own UMAP, PCA, integration, clusters and cell types, and nothing is recalculated. Run any step again to redo it. "
                    "Untick to analyse again from the raw counts."),
             F(key="checkpoints", label="Save a checkpoint after every step", type="bool", default=True,
               help="One .h5ad per step in checkpoints/. Lets you reopen the project later at any step. Uses disk space."),
         ]),
    dict(key="qc", n=2, title="Quality control", sub="Filter low-quality cells and genes",
         intro="Each cell gets the number of genes, the number of counts and the percentage of mitochondrial, ribosomal and hemoglobin reads. "
               "MAD mode removes cells that are far from the median of their own sample (outliers), which adapts to each dataset. "
               "Fixed mode uses the numbers you type.",
         fields=[
             F(key="engine", label="Engine", type="choice", default="scanpy", choices=ch(("scanpy", "Scanpy"), ("seurat", "Seurat (R)")),
               help="Same metrics and filters either way; Seurat runs PercentageFeatureSet and subset() in R."),
             F(key="mode", label="Thresholds", type="choice", default="mad",
               choices=ch(("mad", "Automatic (median ± n × MAD, per sample)"), ("fixed", "Fixed numbers"))),
             F(key="nmads", label="MADs for counts and genes", type="float", default=5, min=1, max=10, step=0.5, when={"mode": ["mad"]},
               help="5 is lenient (the scverse best-practice default); 3 is strict."),
             F(key="nmads_mt", label="MADs for % mitochondrial", type="float", default=3, min=1, max=10, step=0.5, when={"mode": ["mad"]}),
             F(key="min_genes", label="Min genes per cell", type="int", default=200, min=0, max=10000),
             F(key="max_genes", label="Max genes per cell", type="int", default=0, min=0, max=100000, when={"mode": ["fixed"]}, help="0 = no limit"),
             F(key="min_counts", label="Min counts per cell", type="int", default=0, min=0, max=1000000, when={"mode": ["fixed"]}),
             F(key="max_counts", label="Max counts per cell", type="int", default=0, min=0, max=10000000, when={"mode": ["fixed"]}, help="0 = no limit"),
             F(key="max_pct_mt", label="Max % mitochondrial", type="float", default=20, min=0, max=100, step=1,
               help="Hard upper limit in both modes. Use 100 to switch off. Typical: 10–20 for cells, 5 for nuclei."),
             F(key="max_pct_hb", label="Max % hemoglobin", type="float", default=100, min=0, max=100, step=1, help="Removes red-blood-cell contamination. 100 = off."),
             F(key="min_cells", label="Keep genes found in at least n cells", type="int", default=3, min=0, max=1000),
             F(key="per_sample", label="Compute thresholds per sample", type="bool", default=True, when={"mode": ["mad"]}),
         ]),
    dict(key="doublets", n=3, title="Ambient RNA & doublets", sub="Background RNA, doublet calls",
         intro="Ambient RNA is free RNA in the droplet soup that ends up in every cell. Doublets are two cells captured in one droplet. "
               "Scanpy path: Scrublet (and CellBender if you have the raw matrix). Seurat/R path: scDblFinder for doublets, SoupX or decontX for ambient RNA.",
         fields=[
             F(key="ambient", label="Ambient RNA removal", type="choice", default="none",
               choices=ch(("none", "None"), ("decontx", "decontX (R, needs no raw matrix)"), ("soupx", "SoupX (R, needs the raw matrix)"),
                          ("cellbender", "CellBender (needs raw .h5, slow without a GPU)"))),
             F(key="raw_path", label="Raw (unfiltered) matrix", type="file", default="", when={"ambient": ["soupx", "cellbender"]},
               help="Cell Ranger raw_feature_bc_matrix.h5 (or folder). For several samples, a folder with one <sample>.h5 per sample."),
             F(key="doublet_method", label="Doublet detection", type="choice", default="scrublet",
               choices=ch(("scrublet", "Scrublet (Scanpy)"), ("scdblfinder", "scDblFinder (R)"), ("none", "None"))),
             F(key="expected_rate", label="Expected doublet rate", type="float", default=0.06, min=0, max=0.5, step=0.01,
               help="10x: about 0.8% per 1,000 cells recovered. 0.06 suits ~7,500 cells per sample."),
             F(key="remove", label="Remove predicted doublets", type="bool", default=True,
               help="Off = keep them and only add 'doublet_score' and 'predicted_doublet' to the cell metadata, so you can look first."),
         ]),
    dict(key="normalize", n=4, title="Normalize & variable genes", sub="Normalization, highly variable genes",
         intro="Counts are scaled so every cell has the same total, then log-transformed (log1p). Highly variable genes (HVGs) are the genes "
               "that differ most between cells; PCA uses only these. Raw counts stay in layers['counts'].",
         fields=[
             F(key="method", label="Normalization", type="choice", default="log1p",
               choices=ch(("log1p", "Total-count + log1p (standard)"), ("pearson", "Analytic Pearson residuals"),
                          ("scran", "scran pooling (R)"), ("sct", "SCTransform v2 (Seurat, R)"))),
             F(key="target_sum", label="Counts per cell after scaling", type="int", default=10000, min=0, max=1000000, when={"method": ["log1p"]},
               help="10,000 matches Seurat's NormalizeData. 0 = median of all cells."),
             F(key="hvg_flavor", label="HVG method", type="choice", default="seurat_v3", when={"method": ["log1p", "pearson", "scran"]},
               choices=ch(("seurat_v3", "seurat_v3 (on raw counts, recommended)"), ("seurat", "seurat (on log data)"),
                          ("cell_ranger", "cell_ranger"), ("pearson_residuals", "Pearson residuals"),
                          ("deviance", "Deviance (binomial, on raw counts)"), ("scran", "scran modelGeneVar (R)"))),
             F(key="n_top_genes", label="Number of variable genes", type="int", default=2000, min=200, max=20000, step=100),
             F(key="batch_aware", label="Pick HVGs per sample, then combine", type="bool", default=True, when={"method": ["log1p", "pearson", "scran"]},
               help="Avoids picking genes that only differ between samples. Uses the sample column from step 1."),
             F(key="exclude", label="Leave out of HVGs", type="choice_multi", default=["mt", "ribo"],
               choices=ch(("mt", "Mitochondrial"), ("ribo", "Ribosomal"), ("hb", "Hemoglobin"), ("cc", "Cell-cycle genes"))),
         ]),
    dict(key="reduce", n=5, title="PCA & UMAP", sub="Components, neighbors, embedding",
         intro="PCA compresses the variable genes into a few dozen components that hold most of the biological signal; clustering and UMAP "
               "work on these (or, if you choose, on an scVI latent space instead). Look at the elbow plot: the curve flattens where extra components add mostly noise. ursoUMAP suggests a number "
               "(where adding a PC explains less than 0.1% more variance, or 90% of cumulative variance in the top 50) but you decide. "
               "UMAP is a 2-D picture of the neighbor graph, for looking at the data. Clusters that are near each other are similar, but "
               "distances between far-apart clusters and cluster sizes in UMAP should not be read literally. PaCMAP and TriMAP are alternative "
               "2-D embeddings that keep the overall layout (which groups are far apart) better than UMAP.",
         fields=[
             F(key="scale", label="Scale genes (unit variance, clip at 10)", type="bool", default=True,
               help="Same as Seurat ScaleData. Done on the variable genes only, on a copy, so the data in X stays as it is."),
             F(key="n_pcs_compute", label="PCs to compute", type="int", default=50, min=10, max=200),
             F(key="n_pcs", label="PCs to use", type="int", default=0, min=0, max=200, help="0 = use the suggested number (shown after the first run)."),
             F(key="basis", label="Basis for neighbors and the 2-D embedding", type="choice", default="pca",
               choices=ch(("pca", "PCA (default)"), ("scvi", "scVI latent space (deep learning on the counts)")),
               help="PCA is the standard. scVI learns a latent space from the raw counts (slower; GPU or Apple Silicon helps) and can correct a "
                    "batch column as it goes. PCA is still computed for the elbow plot and for integration in step 7."),
             F(key="basis_batch", label="scVI batch column", type="obs", default="", when={"basis": ["scvi"]},
               help="Empty = no batch correction in the scVI basis. Pick the sample or batch column to correct it here."),
             F(key="basis_latent", label="scVI latent dimensions", type="int", default=30, min=5, max=100, when={"basis": ["scvi"]},
               help="Size of the scVI latent space (30 is the usual choice)."),
             F(key="basis_epochs", label="scVI max epochs", type="int", default=0, min=0, max=1000, when={"basis": ["scvi"]},
               help="0 = scvi-tools picks (about 400 for 10,000 cells, fewer for more)."),
             F(key="n_neighbors", label="Neighbors", type="int", default=15, min=2, max=200, help="More neighbors = more global structure, smoother UMAP."),
             F(key="embedding", label="2-D embedding", type="choice", default="umap",
               choices=ch(("umap", "UMAP (default)"), ("pacmap", "PaCMAP (keeps the global layout better)"), ("trimap", "TriMAP (global structure, a bit slower)")),
               help="UMAP: standard, local clusters. PaCMAP: better global layout. TriMAP: global, slower. Clustering unchanged."),
             F(key="min_dist", label="UMAP min_dist", type="float", default=0.3, min=0.0, max=1.0, step=0.05, when={"embedding": ["umap"]}, help="Smaller = tighter clumps."),
             F(key="spread", label="UMAP spread", type="float", default=1.0, min=0.1, max=5.0, step=0.1, when={"embedding": ["umap"]}),
             F(key="seed", label="Random seed", type="int", default=0, min=0, max=999999),
             F(key="engine", label="Engine", type="choice", default="scanpy", choices=ch(("scanpy", "Scanpy"), ("seurat", "Seurat (R): RunPCA, RunUMAP"))),
         ]),
    dict(key="cellcycle", n=6, title="Cell cycle & technical effects", sub="S / G2M scores, regress out",
         intro="Each cell is scored for S-phase and G2/M genes (Tirosh et al. 2016 lists). If cells split by cell-cycle phase instead of cell type, "
               "regress the scores out. You can also regress out total counts or % mitochondrial. Regression changes only the scaled copy used "
               "for PCA; PCA, neighbors and UMAP are then re-run.",
         fields=[
             F(key="score", label="Score cell cycle", type="bool", default=True),
             F(key="regress", label="Regress out", type="choice_multi", default=[],
               choices=ch(("cc", "S and G2M scores"), ("cc_diff", "S − G2M difference (keeps cycling vs not cycling)"),
                          ("total_counts", "Total counts"), ("pct_counts_mt", "% mitochondrial"))),
         ]),
    dict(key="integrate", n=7, title="Integration", sub="Harmony, scVI, Scanorama, FastMNN, Seurat, BBKNN, scIB",
         intro="If samples were processed in batches, the same cell type can land in different places for each batch. Integration removes "
               "these batch effects. Unintegrated PCA is always kept as the baseline. Harmony is a good first choice; scVI suits complex batches "
               "(many samples, different labs or chemistries). You can tick several methods and compare them: the scIB benchmark scores each result "
               "for batch removal and for keeping biology, and recommends the best overall.",
         fields=[
             F(key="batch_key", label="Batch column", type="obs", default="", help="Usually sample, donor or sequencing run. Empty = the sample column."),
             F(key="methods", label="Methods (multiple selection)", type="choice_multi", default=["harmony"],
               choices=ch(("harmony", "Harmony (default: fast, CPU)"), ("scvi", "scVI (complex batches; deep learning, GPU or Apple Silicon recommended)"),
                          ("scanvi", "scANVI (scVI plus your cell labels; only with a label column)"), ("scanorama", "Scanorama (Python)"),
                          ("fastmnn", "FastMNN (R, batchelor)"), ("seurat_rpca", "Seurat RPCA (R; fast, for large data)"),
                          ("seurat_cca", "Seurat CCA (R; strong correction, slower)"), ("bbknn", "BBKNN (corrects the neighbor graph only; very fast)"),
                          ("harmony_r", "Harmony in Seurat (R)")),
               help="BBKNN changes only the neighbor graph (no new embedding), so its scIB scores are partial (graph metrics only). "
                    "scANVI runs only when you choose a label column below."),
             F(key="scanvi_labels", label="Cell labels for scANVI", type="obs", default="", when={"methods": ["scanvi"]},
               help="A column of cell labels you made or imported (e.g. from ursoTYPE or an earlier annotation). Empty, 'Unknown' or NaN cells count as "
                    "unlabelled. Leave empty and scANVI is skipped: ursoUMAP never makes labels itself."),
             F(key="scanvi_epochs", label="scANVI epochs", type="int", default=20, min=1, max=500, when={"methods": ["scanvi"]},
               help="Extra training rounds for scANVI on top of the scVI model. 20 is usually enough."),
             F(key="scvi_latent", label="scVI latent dimensions", type="int", default=30, min=5, max=100, when={"methods": ["scvi"]}),
             F(key="scvi_epochs", label="scVI max epochs", type="int", default=0, min=0, max=1000, when={"methods": ["scvi"]},
               help="0 = scvi-tools picks (about 400 for 10,000 cells, fewer for more)."),
             F(key="benchmark", label="Run scIB benchmark", type="bool", default=True),
             F(key="label_key", label="Cell labels for the benchmark", type="obs", default="",
               help="A cell-type column. Empty = a quick Leiden clustering of the unintegrated data is used as labels."),
             F(key="use", label="Use for clustering", type="choice", default="best",
               choices=ch(("best", "Best scIB total score (integrated methods)"), ("X_pca", "Unintegrated PCA"), ("X_harmony", "Harmony"), ("X_scVI", "scVI"),
                          ("X_scANVI", "scANVI"), ("X_scanorama", "Scanorama"), ("X_fastmnn", "FastMNN"), ("X_seurat_rpca", "Seurat RPCA"),
                          ("X_seurat_cca", "Seurat CCA"), ("X_bbknn", "BBKNN graph"), ("X_harmony_seurat", "Harmony in Seurat")),
               help="Best never picks BBKNN on its own (its score is partial); choose it here to cluster on the BBKNN graph."),
         ]),
    dict(key="cluster", n=8, title="Clustering", sub="Leiden, Louvain, k-means, hierarchical, HDBSCAN",
         intro="Leiden finds groups of cells that are well connected in the neighbor graph. The resolution sets how many groups you get. "
               "The sweep runs several resolutions and shows the number of clusters, the silhouette score (higher = better separated), how "
               "stable clusters are from one resolution to the next (ARI), and a cluster tree of how clusters split. Pick the lowest "
               "resolution that separates the cell types you care about. Louvain works the same way. k-means, hierarchical clustering and "
               "HDBSCAN work on the cell coordinates (the step 5 basis, or the integrated embedding) instead of the graph.",
         fields=[
             F(key="method", label="Method", type="choice", default="leiden",
               choices=ch(("leiden", "Leiden (default)"), ("louvain", "Louvain"), ("kmeans", "k-means"), ("hclust", "Hierarchical (Ward)"),
                          ("hdbscan", "HDBSCAN")),
               help="Leiden / Louvain: graph-based, with a resolution sweep. k-means / hierarchical: you set the number of clusters. "
                    "HDBSCAN: finds dense groups by itself; cells in no group are 'unassigned'."),
             F(key="res_min", label="Sweep from", type="float", default=0.1, min=0.01, max=5, step=0.05, when={"method": ["leiden", "louvain"]}),
             F(key="res_max", label="Sweep to", type="float", default=2.0, min=0.05, max=10, step=0.1, when={"method": ["leiden", "louvain"]}),
             F(key="res_step", label="Step", type="float", default=0.1, min=0.01, max=2, step=0.05, when={"method": ["leiden", "louvain"]}),
             F(key="resolution", label="Resolution to use", type="float", default=0, min=0, max=10, step=0.05, when={"method": ["leiden", "louvain"]},
               help="0 = suggest one from the sweep (highest silhouette among stable resolutions)."),
             F(key="k", label="Number of clusters (k)", type="int", default=10, min=2, max=500, when={"method": ["kmeans", "hclust"]},
               help="How many clusters to make. For hierarchical, a distance cut below replaces it."),
             F(key="kmeans_mini", label="MiniBatch k-means", type="choice", default="auto", when={"method": ["kmeans"]},
               choices=ch(("auto", "Auto (over 50,000 cells)"), ("yes", "Yes (fast, large data)"), ("no", "No (standard k-means)")),
               help="MiniBatch k-means is much faster on large data, with slightly less exact clusters."),
             F(key="hclust_cut", label="Distance cut (0 = use k)", type="float", default=0, min=0, max=10000, step=1, when={"method": ["hclust"]},
               help="Cut the Ward tree at this height instead of asking for k clusters. Up to about 60,000 cells (memory grows quickly)."),
             F(key="min_cluster_size", label="Min cluster size", type="int", default=30, min=2, max=100000, when={"method": ["hdbscan"]},
               help="Smallest group HDBSCAN reports. Larger = fewer, bigger clusters and more unassigned cells."),
             F(key="min_samples", label="Min samples (0 = same as min cluster size)", type="int", default=0, min=0, max=100000, when={"method": ["hdbscan"]},
               help="Higher = more cautious: more cells are called noise (unassigned)."),
             F(key="seed", label="Random seed", type="int", default=0, min=0, max=999999),
             F(key="engine", label="Engine", type="choice", default="scanpy", when={"method": ["leiden", "louvain"]},
               choices=ch(("scanpy", "Scanpy (Leiden / Louvain)"), ("seurat", "Seurat FindClusters (R, Louvain)"))),
         ]),
    dict(key="markers", n=9, title="Markers & cluster labels", sub="Marker export, editable labels",
         intro="Marker genes are tested for each cluster against all other cells and exported as CSV and TSV for annotation tools such as "
               "ursoTYPE. ursoUMAP does not annotate cells itself: type a label next to each cluster, or import a cluster,cell_type "
               "CSV/TSV (for example ursoTYPE's result), and the labels become a cell metadata column you can plot.",
         fields=[
             F(key="groupby", label="Group by", type="obs", default="leiden",
               help="The cluster column from step 8 (set automatically when you re-cluster), or labels you made."),
             F(key="method", label="Test", type="choice", default="wilcoxon",
               choices=ch(("wilcoxon", "Wilcoxon rank-sum"), ("t-test_overestim_var", "t-test (overestimated variance)"), ("t-test", "t-test"),
                          ("logreg", "Logistic regression"), ("seurat", "Seurat FindAllMarkers (R)"))),
             F(key="min_logfc", label="Min log2 fold change", type="float", default=0.25, min=0, max=10, step=0.05),
             F(key="min_pct", label="Min fraction of cells expressing (in cluster)", type="float", default=0.1, min=0, max=1, step=0.05),
             F(key="max_padj", label="Max adjusted p-value", type="float", default=0.05, min=0, max=1, step=0.01),
             F(key="only_pos", label="Only up-regulated genes", type="bool", default=True),
             F(key="top_n", label="Top genes per cluster (tables, report)", type="int", default=10, min=1, max=200),
         ]),
]

STEP_KEYS = [s["key"] for s in STEPS]
STEP = {s["key"]: s for s in STEPS}

# pages after the analysis steps (no fields of their own here)
EXTRA_PAGES = [
    # tools: not numbered (the numbered steps make the data; these use it), each with a small symbol in the sidebar
    dict(key="subset", n="✂", title="Subset & recluster", sub="Subsets"),
    dict(key="plots", n="✎", title="Plot studio", sub="Figures, colors, export"),
    dict(key="report", n="⇩", title="Report & export", sub="PPTX, DOCX, tables, objects"),
]

# ------------------------------------------------------------------------- plot style (Plot studio)
COMMON_FONTS = ["Arial", "Helvetica", "Helvetica Neue", "Calibri", "Verdana", "Tahoma", "Trebuchet MS", "Gill Sans", "Avenir", "Avenir Next",
                "Futura", "Lucida Grande", "Myriad Pro", "Source Sans 3", "Roboto", "Open Sans", "Lato", "Liberation Sans", "DejaVu Sans",
                "Times New Roman", "Times", "Georgia", "Palatino", "Garamond", "Cambria", "Baskerville", "Charter", "Liberation Serif",
                "DejaVu Serif", "Courier New", "Menlo", "DejaVu Sans Mono"]


def _font_choices():
    """Common fonts that are installed, then every other installed font (matplotlib can draw all of them)."""
    try:
        from matplotlib import font_manager as fm
        have = {f.name for f in fm.fontManager.ttflist}
    except Exception:
        have = {"DejaVu Sans"}
    first = [f for f in COMMON_FONTS if f in have] or ["DejaVu Sans"]
    if "Arial" not in first:
        first.insert(0, "Arial")   # the default; falls back to DejaVu Sans when missing
    rest = sorted((f for f in have if f not in first and not f.startswith(".") and not f.startswith("Noto Sans ") and not f.startswith("Noto Serif ")),
                  key=str.lower)
    return [(f, f) for f in first + rest]


STYLE_FIELDS = [
    F(key="fmt", label="Format", type="choice_multi", default=["png"], choices=ch(("png", "PNG"), ("pdf", "PDF"), ("svg", "SVG")), group="Output"),
    F(key="dpi", label="Resolution (DPI)", type="int", default=300, min=72, max=1200, step=50, group="Output", help="Dots per inch, 72–1200. Screens need 72–150; journals usually ask for 300 (600 for line art). Higher = sharper but bigger files."),
    F(key="width", label="Width (inches)", type="float", default=5.5, min=1, max=30, step=0.5, group="Output", help="1–30 in. One journal column is about 3.5 in, a full page width about 7 in."),
    F(key="height", label="Height (inches)", type="float", default=4.5, min=1, max=30, step=0.5, group="Output", help="1–30 in."),
    F(key="transparent", label="Transparent background", type="bool", default=False, group="Output"),
    F(key="rasterize", label="Rasterize points in PDF/SVG", type="bool", default=True, group="Output",
      help="Keeps PDFs small and fast; text and axes stay vector."),
    F(key="font_size", label="Font size", type="float", default=10, min=4, max=40, step=1, group="Output", help="Points, 4–40. Journals usually want 6–10 pt at the printed size."),
    F(key="font", label="Font", type="choice", default="Arial", choices=_font_choices(), group="Output",
      help="Common journal fonts first, then every other font installed on this computer. PDF and SVG keep the text editable."),
    F(key="point_size", label="Point size", type="float", default=0, min=0, max=200, step=0.5, group="Points", help="Area of each dot, 0–200. 0 = automatic (smaller when there are more cells)."),
    F(key="alpha", label="Opacity", type="float", default=1.0, min=0.05, max=1, step=0.05, group="Points", help="0.05–1. 1 = solid points; lower values make points see-through (0.5 = half), so dense, overlapping areas show up darker."),
    F(key="order", label="Draw order", type="choice", default="random", choices=ch(("random", "Random (no group hides another)"), ("group", "By group"), ("value", "High values on top")), group="Points"),
    F(key="edge", label="Point edges", type="bool", default=False, group="Points"),
    F(key="edge_color", label="Edge color", type="color", default="#000000", group="Points"),
    F(key="edge_width", label="Edge width", type="float", default=0.2, min=0, max=5, step=0.05, group="Points", help="Line width around each point, in points (0–5). Only used when Point edges is on."),
    F(key="outline", label="Outline around all cells", type="bool", default=True, group="Points", help="Thin black line that traces the shape of the whole cloud of points."),
    F(key="outline_color", label="Outline color", type="color", default="#000000", group="Points"),
    F(key="palette", label="Palette", type="choice", default="scanpy",
      choices=ch(("scanpy", "Scanpy default"), ("tab20", "tab20"), ("okabe", "Okabe-Ito (colorblind-safe)"), ("set1", "Set1"), ("set2", "Set2"),
                 ("dark2", "Dark2"), ("paired", "Paired"), ("glasbey", "Glasbey (many clusters)"), ("ursus", "ursus (warm)")), group="Colors"),
    F(key="colors", label="Colors per group", type="colormap", default={}, group="Colors", help="Click a group to give it its own color."),
    F(key="cmap", label="Expression color map", type="choice", default="reds",
      choices=ch(("reds", "Grey → red"), ("viridis", "viridis"), ("magma", "magma"), ("plasma", "plasma"), ("Blues", "Blues"), ("RdBu_r", "Blue-white-red"),
                 ("YlOrRd", "Yellow-orange-red"), ("Spectral_r", "Spectral")), group="Colors"),
    F(key="vmax", label="Color max (quantile, e.g. p99)", type="text", default="p99", group="Colors", help="A number, or pNN for a percentile. Empty = max."),
    F(key="vmin", label="Color min", type="text", default="", placeholder="automatic: the lowest value", group="Colors", help="A number, or pNN for a percentile (e.g. p1). Empty = min."),
    F(key="na_color", label="Missing / background color", type="color", default="#d9d9d9", group="Colors"),
    F(key="axes", label="Axes", type="choice", default="arrows",
      choices=ch(("arrows", "Small corner arrows (UMAP1 → / UMAP2 ↑)"), ("full", "Full axes with ticks"), ("frame", "Frame only"), ("none", "None")), group="Axes"),
    F(key="arrow_len", label="Arrow length (fraction of plot)", type="float", default=0.12, min=0.05, max=0.5, step=0.01, group="Axes", help="0.05–0.5 of the plot width: 0.18 = arrows 18% as long as the plot."),
    F(key="show_title", label="Show title", type="bool", default=True, group="Axes"),
    F(key="title", label="Title text", type="text", default="", placeholder="automatic, from the plot", group="Axes", help="Empty = automatic."),
    F(key="show_xlabel", label="Show X-axis label", type="bool", default=True, group="Axes"),
    F(key="xlabel", label="X-axis label text", type="text", default="", placeholder="automatic, from the plot", group="Axes", help="Empty = automatic."),
    F(key="show_ylabel", label="Show Y-axis label", type="bool", default=True, group="Axes"),
    F(key="ylabel", label="Y-axis label text", type="text", default="", placeholder="automatic, from the plot", group="Axes", help="Empty = automatic."),
    F(key="show_xticks", label="Show X tick labels", type="bool", default=True, group="Axes"),
    F(key="show_yticks", label="Show Y tick labels", type="bool", default=True, group="Axes"),
    F(key="legend", label="Legend", type="choice", default="right", choices=ch(("right", "Right"), ("on data", "On the clusters"), ("both", "Both"), ("none", "None")), group="Labels"),
    F(key="legend_size", label="Legend / label font size", type="float", default=9, min=4, max=40, step=1, group="Labels", help="Points, 4–40."),
    F(key="label_outline", label="White outline on labels", type="bool", default=True, group="Labels"),
    F(key="legend_cols", label="Legend columns", type="int", default=0, min=0, max=10, group="Labels", help="0–10. 0 = automatic (more columns for many groups)."),
    F(key="show_counts", label="Show cell counts in legend", type="bool", default=False, group="Labels"),
    F(key="repel", label="Move labels apart (with leader lines)", type="bool", default=True, group="Labels",
      help="Labels on the clusters are pushed off each other and off dense cells; a gray line points back to the group."),
    F(key="label_bold", label="Bold labels", type="bool", default=False, group="Labels", help="Labels on the clusters in bold type; off = normal weight."),
    F(key="label_min_cells", label="Label groups with at least n cells", type="int", default=10, min=0, max=100000, group="Labels",
      help="Smaller groups get no label on the plot (they stay in the legend)."),
    F(key="show_total", label="Show total cell count", type="bool", default=True, group="Labels",
      help="Writes e.g. '2,424 cells' at the bottom right of the plot."),
    F(key="show_params", label="Show the settings on the figure", type="bool", default=False, group="Settings on figure",
      help="Writes the settings that made this picture on it, e.g. 'Leiden r=0.6 · 10 clusters · 12 PCs · 15 neighbors · min_dist 0.3 · spread 1 · Harmony', "
           "taken from the actual run."),
    F(key="params_items", label="Which settings", type="choice_multi", group="Settings on figure", when={"show_params": [True]},
      default=["clusters", "pcs", "neighbors", "min_dist", "spread", "basis"],
      choices=ch(("clusters", "Clustering (method, resolution, clusters)"), ("pcs", "PCs used"), ("neighbors", "Neighbors (n_neighbors)"),
                 ("min_dist", "UMAP min_dist"), ("spread", "UMAP spread"), ("basis", "Basis (PCA / Harmony / scVI …)"),
                 ("embedding", "2-D method (UMAP / PaCMAP / TriMAP)"), ("cells", "Number of cells")),
      help="Tick what to write; each value comes from the run that made the data, not from the form."),
    F(key="params_loc", label="Where", type="choice", default="below", group="Settings on figure", when={"show_params": [True]},
      choices=ch(("below", "Under the plot"), ("upper left", "Top left"), ("upper right", "Top right"), ("lower left", "Bottom left"),
                 ("lower right", "Bottom right")),
      help="Under the plot keeps the data clear; a corner puts the text in a small white box on the plot."),
    F(key="params_size", label="Font size", type="float", default=8, min=4, max=30, step=1, group="Settings on figure", when={"show_params": [True]},
      help="Points, 4–30."),
]
STYLE_DEFAULTS = {f["key"]: copy.deepcopy(f["default"]) for f in STYLE_FIELDS}

# "About this step" card: a small input -> action -> output scheme, then Why / What it does / What to check.
ABOUT = {
    "data": dict(inp="Your file", inp2=".h5ad or Seurat .rds", act="📂  Read and check", out="Cells × genes",
                 why="Everything starts from your count matrix.",
                 does="Reads the file, finds the sample column and keeps the raw counts safe for later steps.",
                 check="The cell and gene numbers look right, and the sample column is the right one."),
    "qc": dict(inp="All cells", act="🧹  Remove low-quality cells", out="Good cells",
               why="Dying cells and empty droplets look like fake cell types.",
               does="Measures genes, counts and % mitochondrial reads per cell, and removes the outliers.",
               check="In the violins, removed cells sit at the tails, not in the middle of the bulk."),
    "doublets": dict(inp="Good cells", act="👯  Remove doublets and background RNA", out="Single cells",
                     why="Two cells in one droplet look like a mixed, fake cell type.",
                     does="Scores every cell for being a doublet and removes the likely ones; can also clean background RNA.",
                     check="The doublet histogram has a small tail on the right; usually a few % of cells are removed."),
    "normalize": dict(inp="Raw counts", act="⚖️  Normalize, pick variable genes", out="Comparable values",
                      why="Cells are sequenced to different depths, so raw numbers can't be compared.",
                      does="Scales every cell to the same total, log-transforms, and picks the genes that vary most.",
                      check="In the variable-genes plot, the red genes stand clearly above the grey cloud."),
    "reduce": dict(inp="Variable genes", act="🗺️  PCA and UMAP", out="2-D map",
                   why="Thousands of genes are squeezed into a few signals you can cluster and draw.",
                   does="Runs PCA, builds the neighbor graph and draws the UMAP.",
                   check="The elbow plot flattens out, and the UMAP shows separate groups of cells."),
    "cellcycle": dict(inp="Cells", act="🔄  Score the cell cycle", out="Phase per cell",
                      why="Dividing cells can group by phase instead of by cell type.",
                      does="Scores S and G2/M genes for every cell; can remove that effect if you choose.",
                      check="On the UMAP, the phases mix inside clusters instead of forming their own clusters."),
    "integrate": dict(inp="Several samples", act="🧩  Remove batch effects", out="Samples mixed",
                      why="The same cell type from different samples should land in the same place.",
                      does="Runs Harmony and/or scVI, scores them (scIB) and uses the best one.",
                      check="In the before/after UMAPs, samples mix while cell types stay apart."),
    "cluster": dict(inp="Neighbor graph", act="🔷  Clustering", out="Clusters",
                    why="Groups of similar cells are your candidate cell types.",
                    does="Leiden (default) or Louvain try several resolutions so you can pick one; k-means, hierarchical and HDBSCAN are other options.",
                    check="Choose the lowest resolution that still separates the cell types you expect."),
    "markers": dict(inp="Clusters", act="🧬  Find marker genes", out="Genes per cluster",
                    why="Marker genes tell you which cell type each cluster is.",
                    does="Tests each cluster against all other cells and exports the tables.",
                    check="The top genes make biological sense, for example CD3E in T cells."),
}


# Short notes for settings whose definition above has none: what it does, and a typical value.
_NOTES = {
    ("data", "name"): "Used for the output folder and file names. Letters, numbers and _ work best.",
    ("qc", "mode"): "Automatic removes outliers measured against each sample's own median, so it adapts to the data. Fixed uses the numbers you type.",
    ("qc", "nmads_mt"): "Cells above median + n × MAD in % mitochondrial reads are removed (never above Max %). 3 is typical.",
    ("qc", "min_genes"): "Cells with fewer detected genes are removed in both modes (empty droplets, debris). 200 is the usual choice.",
    ("qc", "min_counts"): "Cells with fewer total counts are removed. 0 = off; 500 is a common value.",
    ("qc", "min_cells"): "Genes seen in fewer cells are dropped; they carry almost no information. 3 is typical.",
    ("qc", "per_sample"): "Recommended: each sample gets its own thresholds, so a deeper-sequenced sample is not over-filtered.",
    ("doublets", "ambient"): "Removes background RNA that leaked into every droplet. None is fine for most data. Speed: SoupX and decontX take about a minute; CellBender takes 30 min to hours without a GPU.",
    ("doublets", "doublet_method"): "Finds droplets that held two cells. Speed: Scrublet is fast (seconds to a minute); scDblFinder (R) takes a few minutes and is often a bit more accurate.",
    ("normalize", "method"): "Total-count + log1p: the standard, fast. Pearson residuals: can separate rare cell types better; slower, more memory. "
                               "scran pooling (R): size factors from groups of similar cells, best when cell types differ a lot in RNA content; a minute or two. "
                               "SCTransform v2 (Seurat, R): models each gene's noise and picks its own variable genes; the Seurat standard, "
                               "several minutes and more memory on large data (faster with glmGamPoi installed).",
    ("normalize", "hvg_flavor"): "How the variable genes are picked. seurat_v3 on raw counts is the usual choice (seconds). "
                                   "Deviance ranks genes by how badly a 'no difference between cells' model fits their counts; a top scorer in benchmarks, seconds. "
                                   "scran modelGeneVar (R) keeps the biological part of each gene's variance; pairs well with scran normalization, under a minute.",
    ("normalize", "n_top_genes"): "Genes used for PCA, UMAP and clustering. 2000 is standard; 3000–5000 for very diverse tissues.",
    ("normalize", "exclude"): "These genes are left out of the variable genes, so they cannot drive the clusters. They stay in the data for plots.",
    ("reduce", "n_pcs_compute"): "How many components to calculate; the elbow plot then suggests how many to use. 50 is plenty.",
    ("reduce", "spread"): "Together with min distance: how spread out the UMAP clusters are. 1.0 is the default.",
    ("reduce", "seed"): "Same seed = the same UMAP every run. Change it only to check that the picture is stable.",
    ("reduce", "engine"): "Scanpy runs here in Python and is the faster choice; Seurat runs the same steps in R (needs R with Seurat), which adds time to move the data to R and back.",
    ("cellcycle", "score"): "Gives every cell S and G2M scores and a phase (G1, S, G2M) from known cell-cycle genes.",
    ("cellcycle", "regress"): "Removes these effects before PCA. Leave empty unless cycling cells split clusters that should be one.",
    ("integrate", "methods"): "Removes sample (batch) differences so the same cell type from different samples clusters together. Speed: Harmony takes about a minute; scVI takes 10–30+ min (faster on a GPU or Apple Silicon); Harmony in Seurat adds R time.",
    ("integrate", "scvi_latent"): "Size of scVI's learned space. 10–30 is typical; 30 is the default.",
    ("integrate", "benchmark"): "Scores each method on mixing samples and keeping cell types apart (scIB), so you can pick the best. Speed: slow, often 5–20 min or more for large data; turn off to save time.",
    ("integrate", "use"): "Which result the next steps build on. 'Best' takes the method with the highest scIB score.",
    ("cluster", "res_min"): "Lowest resolution to try (Leiden / Louvain). Low values give few, large clusters.",
    ("cluster", "res_max"): "Highest resolution to try. High values give many small clusters.",
    ("cluster", "res_step"): "Distance between the resolutions tried. 0.1 gives a fine sweep; 0.2 is faster.",
    ("cluster", "seed"): "Same seed = the same clusters every run.",
    ("cluster", "engine"): "Scanpy runs here and is the faster choice; Seurat FindClusters (Louvain) runs in R. The sweep runs once per resolution, so a fine sweep takes longer.",
    ("markers", "groupby"): "Find marker genes for each group of this column, usually the clusters (leiden).",
    ("markers", "method"): "Wilcoxon is the standard and robust choice. Speed: t-tests are fastest, Wilcoxon takes a minute or two, logistic regression and Seurat (R) are slower.",
    ("markers", "min_logfc"): "How much higher a gene must be in the cluster than in the rest. 0.25 is the Seurat default; 1 = 2-fold.",
    ("markers", "min_pct"): "Fraction of the cluster's cells that must express the gene. 0.1 = 10%.",
    ("markers", "max_padj"): "Keep genes with an adjusted p-value below this. 0.05 is usual.",
    ("markers", "only_pos"): "Keep only genes higher in the cluster (usual for naming cell types).",
    ("markers", "top_n"): "How many marker genes per cluster go into the tables, plots and report.",
    ("style", "fmt"): "PNG for slides and the web; PDF or SVG for journals and Illustrator (text stays editable).",
    ("style", "transparent"): "No white background, for putting the figure on a colored slide.",
    ("style", "order"): "Which points are drawn last (on top). Random keeps any one group from hiding another.",
    ("style", "edge"): "A thin line around each point; helps on dense plots.",
    ("style", "edge_color"): "Color of the line around each point.",
    ("style", "outline_color"): "Color of the outer ring around the cloud of cells.",
    ("style", "palette"): "Colors for groups such as clusters or samples. Okabe-Ito is colorblind-safe.",
    ("style", "cmap"): "Colors for numbers such as gene expression, from low to high.",
    ("style", "na_color"): "Color for cells with no value, and for cells outside the highlighted groups.",
    ("style", "axes"): "For UMAP/PCA plots: small corner arrows (common in papers), full axes with numbers, a frame, or nothing.",
    ("style", "show_title"): "Show the title above the plot.",
    ("style", "show_xlabel"): "Show the name of the horizontal axis.",
    ("style", "show_ylabel"): "Show the name of the vertical axis.",
    ("style", "show_xticks"): "Show the numbers or names along the horizontal axis.",
    ("style", "show_yticks"): "Show the numbers or names along the vertical axis.",
    ("style", "legend"): "Where group names go: a list on the right, written on the clusters, both, or none.",
    ("style", "label_outline"): "A white edge around names written on the plot, so they stay readable over points.",
    ("style", "show_counts"): "Adds the number of cells after each name in the legend, e.g. 'B cells (342)'.",
}

PLOT_KINDS = [
    # key, label, needs (obs/genes/...), step after which it is available
    dict(key="embedding", label="UMAP / PCA / embedding", needs=["basis", "color"], after="reduce"),
    dict(key="feature", label="Feature plot (genes)", needs=["basis", "genes", "split"], after="reduce"),
    dict(key="qc_violin", label="QC violins", needs=["groupby", "stage"], after="data"),
    dict(key="qc_scatter", label="QC scatter (counts vs genes)", needs=["stage"], after="data"),
    dict(key="doublet_hist", label="Doublet score histogram", needs=[], after="doublets"),
    dict(key="top_genes", label="Highest expressed genes", needs=["top_n"], after="data"),
    dict(key="hvg", label="Variable genes", needs=["top_n"], after="normalize"),
    dict(key="elbow", label="PCA elbow plot", needs=[], after="reduce"),
    dict(key="pca_loadings", label="PCA loadings", needs=["top_n"], after="reduce"),
    dict(key="cellcycle", label="Cell-cycle scores", needs=["basis"], after="cellcycle"),
    dict(key="integration", label="Integration before / after", needs=["color"], after="integrate"),
    dict(key="scib", label="scIB benchmark table", needs=[], after="integrate"),
    dict(key="sweep", label="Resolution sweep", needs=[], after="cluster"),
    dict(key="clustree", label="Cluster tree", needs=[], after="cluster"),
    dict(key="umap_grid", label="UMAP per resolution", needs=[], after="cluster"),
    dict(key="dotplot", label="Marker dot plot", needs=["groupby", "genes_or_top"], after="markers"),
    dict(key="heatmap", label="Marker heatmap", needs=["groupby", "genes_or_top"], after="markers"),
    dict(key="violin", label="Gene violins", needs=["groupby", "genes"], after="normalize"),
    dict(key="matrixplot", label="Marker matrix plot", needs=["groupby", "genes_or_top"], after="markers"),
    dict(key="marker_table", label="Marker table (image)", needs=["groupby"], after="markers"),
    dict(key="composition", label="Composition per sample", needs=["groupby", "split"], after="cluster"),
]
PLOT = {p["key"]: p for p in PLOT_KINDS}
for _st in STEPS:   # fill in the notes above
    for _f in _st["fields"]:
        _f["help"] = _f.get("help") or _NOTES.get((_st["key"], _f["key"]))
for _f in STYLE_FIELDS:
    _f["help"] = _f.get("help") or _NOTES.get(("style", _f["key"]))

# "top_n" option per figure: (label, default)
TOP_N = {"top_genes": ("Number of genes", 20), "hvg": ("Genes to name on the plot", 15), "pca_loadings": ("Genes per side", 10)}

# Which Plot-studio style options each figure uses; the studio shows only these (every one changes the figure).
_OUT = {"fmt", "dpi", "width", "height", "transparent", "font_size", "font", "title", "show_title"}
_XY = {"show_xlabel", "show_ylabel", "xlabel", "ylabel"}
_TK = {"show_xticks", "show_yticks"}
_PTS = {"point_size", "alpha", "order", "edge", "edge_color", "edge_width", "outline", "outline_color", "rasterize"}
_CAT = {"palette", "colors", "na_color"}
_NUM = {"cmap", "vmax", "vmin"}
_EMB_AXES = {"axes", "arrow_len"} | _XY | _TK
_PARAMS = {"show_params", "params_items", "params_loc", "params_size"}   # settings written on the figure
_LEG = {"legend", "legend_size", "legend_cols", "show_counts", "label_outline", "repel", "label_bold", "label_min_cells"}
STYLE_FOR = {
    "embedding": _OUT | _PTS | _CAT | _NUM | _EMB_AXES | _LEG | {"show_total"} | _PARAMS,
    "feature": _OUT | _PTS | _NUM | _EMB_AXES | {"legend", "legend_size", "show_total"} | _PARAMS,
    "cellcycle": _OUT | _PTS | _EMB_AXES | {"legend", "legend_size"} | _PARAMS,
    "integration": _OUT | _PTS | {"palette", "colors"} | _EMB_AXES | _LEG | _PARAMS,
    "umap_grid": _OUT | _PTS | {"palette", "colors"} | _EMB_AXES | {"legend_size", "label_outline"} | _PARAMS,
    "qc_violin": _OUT | {"palette", "colors", "point_size", "alpha", "rasterize"} | _XY | _TK,
    "qc_scatter": _OUT | {"point_size", "alpha", "rasterize", "cmap", "vmax", "vmin", "legend", "legend_size"} | _XY | _TK,
    "doublet_hist": _OUT | {"palette"} | _XY | _TK,
    "top_genes": _OUT | {"palette"} | _XY | _TK,
    "hvg": _OUT | {"point_size", "alpha", "rasterize", "legend", "legend_size"} | _XY | _TK,
    "elbow": _OUT | {"legend", "legend_size"} | _XY | _TK,
    "pca_loadings": _OUT | _XY | _TK,
    "scib": _OUT | {"show_yticks"},
    "sweep": _OUT | _XY | _TK,
    "clustree": _OUT | {"cmap", "show_ylabel", "ylabel", "xlabel", "show_yticks"},
    "dotplot": (_OUT - {"show_title"}) | {"cmap"} | _TK, "matrixplot": (_OUT - {"show_title"}) | {"cmap"} | _TK,
    "heatmap": (_OUT - {"show_title"}) | _TK, "violin": (_OUT - {"show_title"}) | {"cmap"} | _TK,
    "marker_table": _OUT | {"palette", "colors"},
    "composition": _OUT | {"palette", "colors", "legend", "legend_size", "legend_cols", "show_counts"} | _XY | _TK,
}


def defaults(step: str) -> dict:
    return {f["key"]: copy.deepcopy(f["default"]) for f in STEP[step]["fields"]}


def all_defaults() -> dict:
    return {s: defaults(s) for s in STEP_KEYS}


def coerce(step: str, params: dict) -> dict:
    """Defaults + given values, converted to each field's type (UIs send strings)."""
    out = defaults(step)
    types = {f["key"]: f["type"] for f in STEP[step]["fields"]}
    for k, v in (params or {}).items():
        t = types.get(k)
        if t is None:
            out[k] = v; continue
        out[k] = _coerce(t, v, out.get(k))
    return out


def coerce_style(style: dict) -> dict:
    out = copy.deepcopy(STYLE_DEFAULTS)
    style = dict(style or {})
    if style.get("axis_labels") is False:   # older projects: one "Axis labels" switch
        style.setdefault("show_xlabel", False); style.setdefault("show_ylabel", False)
    style.pop("axis_labels", None)
    if style.get("title") == " ":            # older projects: a single space hid the title
        style.setdefault("show_title", False); style["title"] = ""
    types = {f["key"]: f["type"] for f in STYLE_FIELDS}
    for k, v in (style or {}).items():
        out[k] = _coerce(types[k], v, out.get(k)) if k in types else v
    return out


def _coerce(t, v, default):
    try:
        if t == "int":
            return int(float(v)) if v not in ("", None) else default
        if t == "float":
            return float(v) if v not in ("", None) else default
        if t == "bool":
            return v if isinstance(v, bool) else str(v).lower() in ("1", "true", "yes", "on")
        if t == "choice_multi":
            if isinstance(v, str):
                return [x for x in v.split(",") if x]
            return list(v or [])
        if t == "colormap":
            return dict(v or {})
        return "" if v is None else v
    except (TypeError, ValueError):
        return default


# One-line "what is this for" note under each section heading (desktop and web show the same text).
SECTION_HELP = {
    "metadata": "The per-cell columns (sample, condition, batch ...). Rename or delete a column, change its values, or make a new one: "
                "from part of the cell barcode (e.g. 'AAAC...-1' gives '1'), by mapping the values of a column (sample to condition), "
                "or from a CSV/TSV keyed by cell barcode or by a column such as sample. Edits are saved and re-applied when the data is read again.",
    "settings": "Options for this step. The defaults suit most datasets, and the note under each option says what it changes. "
                "Press Run when you are ready; you can change them and run the step again at any time.",
    "result": "What this step found, with numbers and preview plots. Check them before going on; if something looks wrong, "
              "change the settings above and run the step again.",
    "figure": "Choose a plot and what to color it by. The preview updates as you change anything; Save adds it to the figures folder and the report.",
    "Output": "File format, size and resolution of the saved figure. Journals usually want PDF or 300+ DPI.",
    "Points": "How each cell is drawn. Smaller, more transparent points help when there are many cells.",
    "Colors": "Colors for groups and for gene expression. Set a color per group to keep it the same in every figure.",
    "Axes": "Title, axis labels and tick labels: tick to show or hide each one, and type your own text (empty = automatic).",
    "Labels": "Legend and the labels drawn on the plot.",
    "Settings on figure": "Writes the settings that made the picture (resolution, PCs, neighbors, min_dist, spread, basis) on it, from the actual run.",
    "report_options": "Text and extra slides of the PowerPoint. Leave the title empty to use the project name.",
    "new_branch": "Pick the groups of cells to keep (for example every T-cell cluster). The subset gets its own folder inside this "
                  "project and is analysed again from normalization, so its clusters are finer.",
}
