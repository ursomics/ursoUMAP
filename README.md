# ursoUMAP

**From a Scanpy `.h5ad` or Seurat `.rds` to QC'd, integrated and clustered single-cell data, with cluster markers for annotation, publication figures and a PPTX report.**
A desktop app, a web UI and a command line, laid out like [ursoDATA](https://github.com/ursomics/ursoDATA). MIT licence.

```
.h5ad / .rds ─► QC ─► ambient RNA & doublets ─► normalize + HVG ─► PCA & UMAP ─► cell cycle ─► Harmony / scVI (+ scIB) ─► Leiden sweep ─► markers
                                                                                                                                          │
         cluster labels (typed by hand, or a cluster,cell_type CSV/TSV from ursoTYPE) ◄── markers_*.csv/tsv + annotation_template_*.csv ◄──┘
                                                                                                                                          │
                              Plot studio (PNG / PDF / SVG) ─► PPTX report        subset & recluster (branches)        final .h5ad (+ .rds)
```

<p align="center">
<img src="docs/images/desktop-clustering.png" alt="ursoUMAP desktop app" width="49%"> <img src="docs/images/web-plot-studio.png" alt="ursoUMAP web UI, plot studio" width="49%">
</p>

**📖 [User manual](docs/MANUAL.md)** ([PDF](docs/MANUAL.pdf)): install, every step and setting with its default, the tools, method guidance, troubleshooting, FAQ and citations. In the app: *Help → User manual*, the sidebar's **User manual** button (web), or `um manual`.

## What it does

| Step | Details |
|---|---|
| **1 Data** | `.h5ad` (Scanpy, e.g. from ursoDATA), `.rds` (Seurat v5 or v4, read through R), 10x `.h5`, `.loom`. Finds the raw counts (`layers['counts']`, `.raw`, or `X`) and the sample column. **Already-analysed files** (with a UMAP and a cluster column, e.g. a finished Seurat object) are used as they are: steps 2-8 are marked done from the file's UMAP, PCA, integration, clusters and cell types, nothing is recalculated (untick “Use results already in the file” to start again from the counts). Raw counts are kept in `layers['counts']` through every step. |
| **2 Quality control** | Scanpy or Seurat engine. Counts, genes, % mitochondrial / ribosomal / hemoglobin. Automatic thresholds (median ± n×MAD, per sample) or fixed numbers. Before/after violins and scatter, `qc_summary.csv`, per-cell reasons in `qc_all_cells.csv`. |
| **3 Ambient RNA & doublets** | Scrublet (Python), scDblFinder, SoupX, decontX (R), CellBender output. Remove doublets or only flag them. |
| **4 Normalize & HVG** | Total-count + log1p, Pearson residuals, scran pooling (R) or SCTransform v2 (Seurat). HVGs by seurat_v3, seurat, cell_ranger, Pearson residuals, deviance or scran modelGeneVar (R), per sample then combined, leave out MT / ribo / Hb / cell-cycle genes. |
| **5 PCA & UMAP** | Elbow plot with a suggested number of PCs (where an extra PC adds < 0.1 % variance, capped at 90 % cumulative) and a plain-language note on what UMAP is (and isn't) for. Scanpy or Seurat engine. **Basis:** PCA (default) or the scVI latent space (optionally batch-corrected). **2-D embedding:** UMAP (default), PaCMAP or TriMAP; every later figure uses the one you pick. |
| **6 Cell cycle** | S / G2M scores and phase (Tirosh genes, human or mouse); optional regression of scores, counts or % MT. |
| **7 Integration** | Harmony (default), scVI (complex batches), scANVI (only with a label column you give), Scanorama, FastMNN, Seurat RPCA / CCA, BBKNN (graph only; partial scIB scores), Harmony in R; the unintegrated PCA is kept as baseline. **scIB benchmark** (bio conservation + batch correction) picks the best integrated method, or you choose. |
| **8 Clustering** | Leiden (or Seurat Louvain) **resolution sweep** with silhouette, stability (ARI between neighbouring resolutions), tiny-cluster count and a clustree plot. A suggested resolution, which you can override. Other methods: Louvain (same sweep), k-means or MiniBatch k-means and hierarchical (Ward) with a number of clusters, HDBSCAN (min cluster size; noise cells are "unassigned"). The result column is named after the method (`leiden`, `louvain`, `kmeans`, `hclust`, `hdbscan`) and markers follow it. |
| **9 Markers & cluster labels** | Wilcoxon / t-test / logistic regression. Exports `markers_<group>.csv` and `.tsv`, a top-N table and `annotation_template_<group>.csv` (cluster, n_cells, top_markers, empty `cell_type`). Type labels by hand, paste from Excel, or import a `cluster,cell_type` CSV/TSV (e.g. from **ursoTYPE**). ursoUMAP does not annotate by itself. |
| **Every step 1–9** | Optional **Save after this step** checkbox with `.h5ad` or `.rds` (Seurat, via R): writes `<name>_latest.<ext>` in the output folder when the step finishes, overwriting the earlier copy. |
| **10 Subset & recluster** | Pick clusters / cell types, write a rule, or lasso cells on the UMAP (web). A branch re-runs normalize → markers on those cells with its own figures and report; copy its labels back to the main project. |
| **11 Plot studio** | 21 plot types (UMAP/embedding, feature, violin, dotplot, matrixplot, heatmap, QC, elbow, loadings, cell cycle, integration, scIB, sweep, clustree, composition, marker table …). DPI, size, font, point size, opacity, edges, outline, palette and per-cluster colours, colour map and limits, axes (arrows / full / frame / none), legend on the side or on the data, title, cell counts. PNG, PDF or SVG. |
| **12 Report & export** | **Save all figures** (every step's figures, with Plot studio edits) in one click. **Multi-panel figures** (Figure 1 with panels A, B, C …) with an automatic title and legend “(A) … (B) …” from the real settings and numbers, as PNG / PDF and a Figures.pdf with one figure per page. Use your own **PowerPoint template** (.pptx / .potx). The same report as a **Word document** (.docx). Multi-panel figures are laid out for a journal (one final width of 89, 120 or 180 mm; panels in a row the same height; margins trimmed; each panel redrawn so its text prints at the chosen size; panel letters A/a with your font, size, weight, colour and position), each with an automatic, editable **Summary, Key findings and Results** paragraph that goes into the PowerPoint speaker notes and under the legend in Word; **All figures as one Word file** puts each figure on its own page. Reports use black Arial text. Pick and order saved figures; the PPTX has a title slide, data summary, settings, one slide per figure with its caption, and marker-table slides. Export `.h5ad` (and Seurat `.rds`). **Methods** (.docx in black Arial, or .pptx): a manuscript Methods section written from the steps you ran, with each package's version, the statistical tests and multiple-testing correction, and the references. **Package report** (.docx or .pdf, sessionInfo style): OS, Python and R versions, the packages this analysis actually used with their versions (or every package, installed or not), and the methods and settings of each step (also from the sidebar's Packages panel). |

Each step saves a checkpoint, so you can go back, change a setting and re-run from there; later steps are marked out of date.

## Download

**Version 0.1.2**, direct downloads (all versions are on the [Releases](https://github.com/ursomics/ursoUMAP/releases) page, under **Assets**):

| System | Download | Notes |
|---|---|---|
| macOS, Apple Silicon (M1 and later) | [ursoUMAP-0.1.2-mac-arm64.dmg](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-mac-arm64.dmg) | Open the dmg and drag ursoUMAP to Applications. Signed and notarized by Apple. |
| macOS, Intel | [ursoUMAP-0.1.2-mac-intel.dmg](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-mac-intel.dmg) | As above. |
| Windows 10/11 | [ursoUMAP-0.1.2-windows-setup.exe](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-windows-setup.exe) | Installer. If SmartScreen appears: **More info → Run anyway**. |
| Linux (x86_64), Debian / Ubuntu | [ursoUMAP-0.1.2-linux-amd64.deb](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-linux-amd64.deb) | `sudo apt install ./ursoUMAP-0.1.2-linux-amd64.deb`, then open **ursoUMAP** from the applications menu (or type `ursoUMAP`). |
| Linux (x86_64), any distribution | [ursoUMAP-0.1.2-linux-x86_64.AppImage](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-linux-x86_64.AppImage) | `chmod +x ursoUMAP-0.1.2-linux-x86_64.AppImage`, then double-click it. |
| Linux (x86_64), no root | [ursoUMAP-0.1.2-linux-x86_64.tar.gz](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-linux-x86_64.tar.gz) | `tar -xzf ursoUMAP-0.1.2-linux-x86_64.tar.gz`, then run `ursoUMAP-0.1.2/ursoUMAP`. `ursoUMAP-0.1.2/install.sh` adds it to your applications menu. |

The apps contain everything for the Scanpy path, with no Python or conda needed. R/Seurat and scVI/scANVI are installed separately: use the [conda install](#install-from-source-conda-or-pip) for scVI, and see the [manual, section 2.5](docs/MANUAL.md#25-r-and-seurat) for R.

**Good to know before you download:**

* **The full desktop app, Scanpy path complete.** QC, Scrublet doublets, normalization, PCA / UMAP / PaCMAP / TriMAP, cell cycle, Harmony, Scanorama, BBKNN, the scIB benchmark, every clustering method, markers, labels, Subset & recluster, Plot studio and every report (PowerPoint, Word, PDF, multi-panel figures, Methods, package report) work out of the box. *Help → Open web UI* starts the web UI from the app.
* **Large download** (250 to 400 MB depending on the system; about 800 MB once installed), because Python, Qt and the analysis libraries are inside.
* **R is not included.** The Seurat engine, reading and writing `.rds`, scDblFinder, SoupX, decontX, scran, FastMNN, Seurat RPCA / CCA and Harmony (R) need [R](https://cran.r-project.org) with Seurat and those packages installed separately (see the [manual, section 2.5](docs/MANUAL.md#25-r-and-seurat)). The app finds `Rscript` on your PATH or in the usual install folders; set `URSO_RSCRIPT` to point it elsewhere. Until R is found, those options say that R is missing.
* **scVI / scANVI are not included** (PyTorch alone is over 1 GB). Use the conda install below for them.
* **Windows SmartScreen:** the installer is not signed yet, so Windows may say *"Windows protected your PC"*. Click **More info → Run anyway**.
* **Linux:** all three Linux files contain the same app, built on Ubuntu 22.04, so they run on that and newer distributions (glibc 2.35 or later) with a desktop session. The `.deb` installs to `/opt/ursoUMAP` and pulls in the Qt system libraries it needs; remove it with `sudo apt remove ursoumap`. The AppImage needs FUSE 2 (`sudo apt install libfuse2` on Ubuntu 22.04; on 24.04 the package is `libfuse2t64`). The `.tar.gz` needs neither root nor FUSE.

## Install from source (conda or pip)

You need [Miniforge](https://github.com/conda-forge/miniforge) (conda/mamba) and [git](https://git-scm.com/downloads).

**Recommended (conda environment, Mac / Windows / Linux):**

```bash
git clone https://github.com/ursomics/ursoUMAP.git
cd ursoUMAP
conda env create -f environment.yml      # or environment-full.yml for scVI + R/Seurat
conda activate ursoumap
um tools                                 # shows which optional tools (scVI, R, Seurat, scDblFinder …) were found
```

**With pip only** (into an existing Python 3.10–3.12 environment):

```bash
pip install "ursoumap[desktop] @ git+https://github.com/ursomics/ursoUMAP.git"     # add ,scvi for scVI / scANVI
```

To update later: `git pull` then `pip install -e .` in the clone, or run the same `pip install` again with `--upgrade`.

| Environment file | What you get | Best for |
|---|---|---|
| `environment.yml` | Python 3.12, Scanpy, Harmony, scIB metrics, plots, PPTX, web UI, desktop app (PySide6). | Laptops |
| `environment-full.yml` | All of the above plus scVI and R with Seurat 5, scDblFinder, SoupX, decontX and harmony. | Workstations / servers, or for the Seurat path |

Missing tools can also be installed from the app (**Packages in this machine** list in the sidebar). On Apple Silicon Macs, decontX has no ready-made package, so Install builds it from source with a small fix for newer R libraries (a few minutes). The R path uses the `Rscript` on your PATH, or the one in `URSO_RSCRIPT`.

## Use it

```bash
um desktop    # desktop app (Qt); on macOS it opens through ~/Applications/ursoUMAP.app (built the first time), so the Dock shows one ursoUMAP icon
um make-launcher   # macOS: rebuild ursoUMAP.app by hand (um desktop --here runs without it)
um web        # web UI at http://127.0.0.1:8766  (ursoDATA uses 8765, so both can run)
um demo       # synthetic PBMC-like data → full run → figures → PPTX, in ~1 minute
um manual     # open the user manual (PDF)
```

**Command line:**

```bash
um run data.h5ad -o results --report                       # every step with defaults, standard figures and the PPTX
um run data.rds -o results --set qc.engine=seurat --set integrate.methods='["harmony","scvi"]'
um options qc                                              # every setting of a step
um run results --steps cluster,markers --set cluster.resolution=0.6
um labels results ursotype_labels.tsv --column cell_type   # cluster,cell_type table from ursoTYPE
um subset results --name T_cells --groupby cell_type --groups "CD4 T,CD8 T" --run
um figure results embedding --args '{"color":"cell_type"}'
um report results
um export results --rds
```

**Python:**

```python
from ursoumap.project import Project
p = Project("results", name="study1")
p.params["data"]["path"] = "data.h5ad"
p.run_all()
p.adata            # AnnData with QC, doublets, phases, embeddings, leiden, markers
```

## Output folder

```
results/
  project.json                 settings and status (re-open in the app, or `um run results`)
  checkpoints/                 one .h5ad per step
  tables/                      qc_*, scib_benchmark, cluster_sweep, markers_<group>.csv/.tsv, annotation_template_<group>.csv/.tsv, labels_<col>.csv
  figures/                     saved figures (PNG / PDF / SVG)
  report/<name>_report.pptx    PPTX report
  report/<name>_methods.docx   Methods section (or .pptx)
  report/<name>_packages.docx  package report (or .pdf)
  <name>_latest.h5ad / .rds    "Save after this step" copy (one file, overwritten each time)
  branches/<name>/             subset & recluster projects (same layout)
  <name>_final.h5ad / .rds     from Export
```

## Status and limits (v0.1)

* Tested with synthetic data and PBMC 3k: pytest (82 tests: every step, figures, labels import, report, branches, web API, desktop pages), the Seurat path with Seurat 5 / scDblFinder / decontX / harmony, the web UI in a headless browser and the desktop app offscreen. Not yet run on a large real dataset.
* scVI is slow without a GPU or Apple Silicon (MPS). The scIB benchmark subsamples to 60,000 cells.
* Downloadable apps leave out R and scVI (see *Download the app*).

## Development

```bash
conda activate ursoumap
pip install -e ".[dev]" && pytest -q
```

Building the desktop apps (signed macOS dmg, Windows installer, Linux AppImage / .deb / .tar.gz) and releases: [docs/BUILDING.md](docs/BUILDING.md).

Project layout: `src/ursoumap/` (`schema.py` = every step's settings, `steps/` analysis, `plots/`, `report/`, `qt/` desktop app, `web/` web UI, `R/urso.R` Seurat bridge), `tests/`, `docs/`.

© 2026 J. Ursus (@ursomics) · MIT licence
