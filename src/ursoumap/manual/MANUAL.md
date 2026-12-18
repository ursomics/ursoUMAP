# ursoUMAP user manual

**From a Scanpy `.h5ad` or Seurat `.rds` to quality-controlled, integrated and clustered single-cell data, with marker genes, publication figures and reports.**

Version 0.1 · © 2026 J. Ursus (@ursomics) · MIT licence

This manual explains every part of ursoUMAP: how to install it, how to open your data, what each of the nine analysis steps does and what every setting means (with its default), and how to make figures, multi-panel figures and reports. It also gives advice on choosing an integration method and a clustering resolution, a troubleshooting section, a FAQ and the papers to cite.

You do not need to know Python or R to use the desktop app or the web UI. The command line (`um`) is there for scripts, servers and batch runs.

[TOC]

---

## 1. What ursoUMAP does

ursoUMAP takes a single-cell RNA-seq count matrix and walks it through the standard analysis, one step at a time:

```
.h5ad / .rds ─► 1 Data ─► 2 QC ─► 3 Ambient RNA & doublets ─► 4 Normalize + HVG ─► 5 PCA & UMAP
            ─► 6 Cell cycle ─► 7 Integration (+ scIB) ─► 8 Clustering (resolution sweep) ─► 9 Markers & labels
                                                                                              │
           Tools:  Subset & recluster  ·  Plot studio  ·  Report & export (PPTX, DOCX, PDF, multi-panel figures)
```

Each step:

* has an **About this step** box (why, what it does, what to check),
* shows its **settings** with a short note under each one,
* shows its **results**: numbers, tables and figures,
* saves a **checkpoint**, so you can go back, change one setting and re-run from there. Later steps are then marked *out of date*.

**What ursoUMAP does not do:** it never names your clusters by itself. It finds marker genes and writes an annotation template; you (or a separate tool such as ursoTYPE) decide the cell types, and ursoUMAP imports those labels.

There are three ways to use the same engine:

| Interface | Start it with | Best for |
|---|---|---|
| Desktop app | `um desktop` | Everyday work on your own computer |
| Web UI | `um web` | A browser, or a remote server through an SSH tunnel |
| Command line | `um run …` | Scripts, batch runs, clusters without a screen |

The desktop app and the web UI have the same pages and the same features, so everything in this manual applies to both. The pictures show the desktop app.

---

## 2. Installing

### 2.0 Download the app (no Python needed)

The quickest way to start is the ready-made app. Version 0.1.2 downloads are linked below; all versions are on the [Releases page](https://github.com/ursomics/ursoUMAP/releases). It is the complete desktop app with Python and every Scanpy-path tool inside, so you do not need conda.

| System | File | How to install |
|---|---|---|
| macOS, Apple Silicon (M1 and later) | [ursoUMAP-0.1.2-mac-arm64.dmg](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-mac-arm64.dmg) | Open the dmg and drag **ursoUMAP** onto **Applications**. The app is signed and notarized by Apple, so it opens without warnings. |
| macOS, Intel | [ursoUMAP-0.1.2-mac-intel.dmg](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-mac-intel.dmg) | As above. |
| Windows 10/11 (64-bit) | [ursoUMAP-0.1.2-windows-setup.exe](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-windows-setup.exe) | Run the installer. It is not code-signed yet, so Windows SmartScreen may say *"Windows protected your PC"*: click **More info**, then **Run anyway**. |
| Linux (x86_64), Debian / Ubuntu | [ursoUMAP-0.1.2-linux-amd64.deb](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-linux-amd64.deb) | In a terminal, in the download folder: `sudo apt install ./ursoUMAP-0.1.2-linux-amd64.deb`. Then open **ursoUMAP** from the applications menu, or type `ursoUMAP`. It installs to `/opt/ursoUMAP`; remove it with `sudo apt remove ursoumap`. |
| Linux (x86_64), any distribution | [ursoUMAP-0.1.2-linux-x86_64.AppImage](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-linux-x86_64.AppImage) | Make it executable (`chmod +x ursoUMAP-*.AppImage`) and run it. Needs FUSE 2 (`sudo apt install libfuse2`; `libfuse2t64` on Ubuntu 24.04). |
| Linux (x86_64), no root | [ursoUMAP-0.1.2-linux-x86_64.tar.gz](https://github.com/ursomics/ursoUMAP/releases/download/v0.1.2/ursoUMAP-0.1.2-linux-x86_64.tar.gz) | Unpack it (`tar -xzf ursoUMAP-0.1.2-linux-x86_64.tar.gz`) and run `ursoUMAP-0.1.2/ursoUMAP`. Run `ursoUMAP-0.1.2/install.sh` once to add it to your applications menu (`install.sh --uninstall` removes the entry). Needs no root and no FUSE. |

The three Linux files contain the same app. They are built on Ubuntu 22.04, so they run there and on newer systems (glibc 2.35 or later).

What is and is not inside:

* **Included and working out of the box:** every step on the Scanpy path (QC, Scrublet, normalization and HVGs, PCA / UMAP / PaCMAP / TriMAP, cell cycle, Harmony, Scanorama, BBKNN, the scIB benchmark, Leiden / Louvain / k-means / hierarchical / HDBSCAN, markers and labels), Subset & recluster, Plot studio, every report and export to `.h5ad`. *Help → Open web UI in browser* starts the web UI from the app.
* **Size:** the download is 250 to 400 MB depending on the system; about 800 MB once installed, because Python, Qt and the analysis libraries are inside.
* **R is not included.** The Seurat engine, `.rds` files, scDblFinder, SoupX, decontX, scran, FastMNN, Seurat RPCA / CCA and Harmony (R) need R installed separately (section 2.5). The app looks for `Rscript` on your PATH and in the usual folders; set `URSO_RSCRIPT` if R is somewhere else. Until R is found, those options say so.
* **scVI and scANVI are not included** (PyTorch is too large to bundle). Install from source (section 2.3) for those.
* **Install buttons** in *Packages in this machine* are for the conda installation; in the app, install R packages from R itself.

### 2.1 What you need (installing from source)

* macOS (Apple Silicon or Intel), Windows 10/11 or Linux.
* About 5 GB of free disk space for the environment, more for your data.
* 16 GB of memory is comfortable for up to ~100,000 cells. scVI and large datasets like more.
* [Miniforge](https://github.com/conda-forge/miniforge) (a free, small installer for `conda` / `mamba`).

### 2.2 Install Miniforge

Download the installer for your system from the Miniforge page and run it. On macOS / Linux:

```bash
bash Miniforge3-$(uname)-$(uname -m).sh
```

Close and reopen the terminal afterwards, so that `conda` is found.

### 2.3 Create the ursoUMAP environment

Download ursoUMAP from GitHub and create the environment:

```bash
git clone https://github.com/ursomics/ursoUMAP.git
cd ursoUMAP
conda env create -f environment.yml
conda activate ursoumap
um tools
```

If you prefer pip, install into an existing Python 3.10–3.12 environment instead:

```bash
pip install "ursoumap[desktop] @ git+https://github.com/ursomics/ursoUMAP.git"
```

`um tools` lists the optional packages and whether each one was found.

There are two environment files:

| File | What you get | Best for |
|---|---|---|
| `environment.yml` | Python 3.12, Scanpy, Harmony, Scanorama, BBKNN, PaCMAP, TriMAP, scIB metrics, plots, PowerPoint and Word output, web UI and desktop app (PySide6). | Laptops |
| `environment-full.yml` | Everything above, plus scVI / scANVI and R with Seurat 5, scDblFinder, SoupX, decontX, batchelor (FastMNN) and Harmony for R. | Workstations, servers, the Seurat path |

To use the full file instead:

```bash
conda env create -f environment-full.yml
```

### 2.4 Adding tools later

You do not have to reinstall to add a tool. The sidebar has a list called **Packages in this machine**:

* **green** = installed and ready,
* **red** = not installed. You only need it for the option it belongs to (hover the name to see which step uses it).

Click a red name to install it. On Apple Silicon Macs, decontX has no ready-made package, so it is built from source (a few minutes).

### 2.5 R and Seurat

The R-based options (Seurat engine, `.rds` files, scDblFinder, SoupX, decontX, scran, FastMNN, Seurat RPCA/CCA, Harmony in R) run through `Rscript`. ursoUMAP uses the `Rscript` on your `PATH`, or the one named in the environment variable `URSO_RSCRIPT`:

```bash
export URSO_RSCRIPT=/Library/Frameworks/R.framework/Resources/bin/Rscript
```

**With the downloadable app**, install R from [CRAN](https://cran.r-project.org), then in R:

```r
install.packages(c("Seurat", "SeuratObject", "jsonlite", "SoupX", "harmony"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("SingleCellExperiment", "scDblFinder", "scran", "batchelor", "celda", "glmGamPoi"))
```

Restart ursoUMAP afterwards: the R options are found automatically.

### 2.6 Updating

```bash
cd ursoUMAP
git pull
conda activate ursoumap
pip install -e .
```

---

## 3. Starting ursoUMAP

Always activate the environment first:

```bash
conda activate ursoumap
```

### 3.1 Desktop app

```bash
um desktop
```

On macOS the first start builds `~/Applications/ursoUMAP.app`, so the Dock shows one ursoUMAP icon with its own name. You can also start it from Launchpad or Spotlight afterwards. To rebuild the launcher (for example after moving the environment):

```bash
um make-launcher
```

`um desktop --here` runs the app in the current terminal without the launcher (useful to see error messages).

### 3.2 Web UI

```bash
um web
```

This opens `http://127.0.0.1:8766` in your browser. Options:

| Option | Meaning |
|---|---|
| `--port 8767` | Use another port (ursoDATA uses 8765, so both can run at once). |
| `--no-browser` | Do not open a browser tab. |
| `--host 0.0.0.0` | Listen on every network interface. Only do this on a trusted network. |

On a remote server (for example AWS EC2), keep the port closed and use an SSH tunnel from your own computer instead:

```bash
ssh -L 8766:localhost:8766 user@server
```

Then open `http://127.0.0.1:8766` on your own computer.

### 3.3 Try it with demo data

```bash
um demo
```

This makes a small synthetic PBMC-like dataset, runs every step, saves the standard figures and builds a PowerPoint report in `ursoumap_demo/`, in about a minute. Open that folder in the app to explore a finished project.

### 3.4 The window

![The Data step in the desktop app](images/manual-data.png)

* **Left sidebar:** the nine **Steps** (a green circle = done, red = out of date or not run), **Run remaining steps**, the **Tools** (Subset & recluster, Plot studio, Report & export), text size, Light / Auto / Dark theme, and **Packages in this machine** with the **Package report** button.
* **Main area:** the page of the selected step: About this step, Settings, Run, results and figures.
* **Output panel** (bottom): the log of what is running, with timings. **Clear** empties it.
* **Menus** (desktop): *File* (open / new project, open data), *Run* (this step, remaining steps), *View*, *Help* (user manual, web UI, About).

You can drag the edge of the sidebar to make it wider; double-click the edge to reset it.

---

## 4. Projects and output folders

A **project** is a folder. Everything ursoUMAP makes goes into it:

```
results/
  project.json                 settings and status (open it again in the app, or `um run results`)
  checkpoints/                 one .h5ad per finished step
  tables/                      qc_*, scib_benchmark, resolution_sweep, markers_<group>.csv/.tsv,
                               annotation_template_<group>.csv/.tsv, labels_<col>.csv
  figures/                     saved figures (PNG / PDF / SVG), multi-panel figures, Figures.pdf/.docx/.pptx
  report/<name>_report.pptx    PowerPoint report (and .docx)
  report/<name>_methods.docx   Methods section (or .pptx)
  report/<name>_packages.docx  package report (or .pdf)
  <name>_latest.h5ad / .rds    "Save after this step" copy (one file, overwritten each time)
  branches/<name>/             Subset & recluster projects (same layout)
  <name>_final.h5ad / .rds     from Export
```

* **Open a project again:** *File → Open project* (desktop) or the folder picker on the Data page (web), and choose the folder or its `project.json`.
* **Checkpoints** let ursoUMAP load the data as it was after any step. If disk space is tight, turn off *Save a checkpoint after every step* on the Data page; you then lose the ability to re-run from the middle without starting over.
* Office lock files (`~$…`) and hidden files are never shown in the file lists.

---

## 5. Loading data (Step 1 · Data)

![Data step](images/manual-data.png)

### 5.1 File types

| Type | Notes |
|---|---|
| `.h5ad` | Scanpy / AnnData, for example the files ursoDATA writes. |
| `.rds` | A Seurat v4 or v5 object, read through R (needs R with Seurat). |
| 10x `.h5` | Cell Ranger `filtered_feature_bc_matrix.h5`. |
| `.loom` | Loom files. |

ursoUMAP needs the **raw counts** (whole numbers). It finds them in `layers['counts']`, then `.raw`, then `X` if `X` holds whole numbers. The raw counts are copied to `layers['counts']` and kept unchanged through every step, so you can always go back to them.

### 5.2 Settings

| Setting | Default | What it does |
|---|---|---|
| Input file | (empty) | The `.h5ad`, `.rds`, `.h5` or `.loom` file. **Browse** opens a file picker. |
| Raw counts are in | Find them automatically | Automatic looks for a `counts` layer, then `.raw`, then `X`. Pick one if your file is unusual. |
| Sample column | (none) | The cell metadata column that names the sample. Used for per-sample QC thresholds, per-sample variable genes, integration and composition plots. Leave empty if there is only one sample. |
| Species | auto | Used to find mitochondrial (`MT-` / `mt-`), ribosomal and hemoglobin genes and the cell-cycle genes. Automatic guesses from the gene names. Human, mouse, rhesus, cynomolgus, marmoset, pig, cow, sheep, dog, rat, rabbit, chicken, zebrafish, fly, or other. |
| Species name | (empty) | Only for *other*: a free name, for example `Danio rerio`. Saved with the results. |
| Project name | project | Used for the output folder and file names. Letters, numbers and `_` work best. |
| Output folder | ursoumap_out | Where everything is saved. |
| Use results already in the file | on | See 5.3. |
| Save a checkpoint after every step | on | One `.h5ad` per step in `checkpoints/`. |

Click **Read and check** (web: 📂 *Read and check*). The page then shows the number of cells and genes, the samples and the metadata columns, so you can confirm the sample column is the right one.

![Data step after reading a file](images/manual-data-result.png)

### 5.3 Files that are already analysed

If the file already has a UMAP and a cluster column (for example a finished Seurat object or an `.h5ad` from a collaborator), ursoUMAP does not recalculate anything. With **Use results already in the file** on:

* steps 2–8 are marked done and filled in from the file: its UMAP, PCA, integration embedding, clusters and any cell-type columns,
* you can go straight to Markers, Plot studio and Report & export.

Untick it to start again from the raw counts.

---

## 6. Running steps

### 6.1 One step at a time

Each step page has a **Run** button (also *Run → Run this step*). The Output panel shows what is happening. When the step finishes, its circle in the sidebar turns green and the page shows the results.

If you change a setting of a step that already ran, that step and all later ones are marked *out of date* (red). Run the step again to update it.

### 6.2 Run remaining steps

**Run remaining steps** (under the steps in the sidebar) runs every step that is not done or is out of date, in order, with the current settings. It is the quickest way to get from a new file to markers. You can stop and look at any step afterwards, change settings and re-run from there.

### 6.3 Save after this step

Every step page has a **Save after this step** checkbox with a choice of `.h5ad` or `.rds` (Seurat, via R). When the step finishes, ursoUMAP writes `<name>_latest.h5ad` (or `.rds`) in the output folder. It is one file, overwritten each time, so you always have the newest data in a form other tools can read.

For a final, named copy use **Export** on the Report & export page (section 15.8).

---

## 7. Step 2 · Quality control

![Quality control](images/manual-qc.png)

**Why:** empty droplets, dying cells and broken cells give misleading clusters. QC removes them before anything else.

**What it does:** computes per-cell total counts, detected genes and the percentage of mitochondrial, ribosomal and hemoglobin reads, then removes outlier cells and rarely seen genes.

| Setting | Default | What it does |
|---|---|---|
| Engine | scanpy | Same metrics and filters either way; `seurat` runs PercentageFeatureSet and subset in R. |
| Thresholds | mad (automatic) | *Automatic* removes outliers measured against each sample's own median, using the median absolute deviation (MAD). *Fixed* uses only the numbers below. |
| MADs for counts and genes | 5 | 5 is lenient (the scverse best-practice default); 3 is strict. |
| MADs for % mitochondrial | 3 | Cells above median + n × MAD in % mitochondrial reads are removed. |
| Min genes per cell | 200 | Cells with fewer detected genes are removed in both modes (empty droplets). |
| Max genes per cell | 0 | 0 = no limit. A limit removes some doublets. |
| Min counts per cell | 0 | 0 = off; 500 is a common value. |
| Max counts per cell | 0 | 0 = no limit. |
| Max % mitochondrial | 20 | Hard upper limit in both modes. Use 100 to switch off. Typical: 10–20 for fresh tissue, higher for some tissues (heart, kidney). |
| Max % hemoglobin | 100 | Removes red-blood-cell contamination. 100 = off. |
| Keep genes found in at least n cells | 3 | Genes seen in fewer cells are dropped. |
| Compute thresholds per sample | on | Each sample gets its own thresholds, so a deeper-sequenced sample is not over-filtered. |

**What to check:** the violins before and after filtering. The removed cells should be the tails (very low genes, very high % MT), not a whole population. If a whole sample disappears, loosen the thresholds.

**Results:** QC violins before/after, counts-vs-genes scatter before/after, highest-expressed genes, `tables/qc_summary.csv` (cells kept and removed per sample and reason) and `tables/qc_all_cells.csv` (one row per cell with the reason it was removed).

![QC results](images/manual-qc-result.png)

---

## 8. Step 3 · Ambient RNA & doublets

![Ambient RNA and doublets](images/manual-doublets.png)

**Why:** two kinds of artefacts survive QC. *Ambient RNA* is free RNA from broken cells that ends up in every droplet (for example hemoglobin or immunoglobulin genes showing up everywhere). *Doublets* are droplets that captured two cells; they form false "intermediate" clusters.

| Setting | Default | What it does |
|---|---|---|
| Ambient RNA removal | none | `decontx` (R, uses only the filtered matrix), `soupx` (R, needs the raw matrix), `cellbender` (reads a CellBender output file). *None* is fine for most clean datasets. |
| Raw (unfiltered) matrix | (empty) | For SoupX and CellBender: Cell Ranger `raw_feature_bc_matrix.h5` (or folder). For several samples, a folder with one per sample. |
| Doublet detection | scrublet | `scrublet` (Python, seconds), `scdblfinder` (R, often more accurate), `none`. Run per sample. |
| Expected doublet rate | 0.06 | 10x: about 0.8% per 1,000 cells recovered. 0.06 suits ~7,500 cells per sample. |
| Remove predicted doublets | on | Off = keep them and only add `doublet_score` and `predicted_doublet` columns, so you can look first. |

**What to check:** the doublet score histogram should have a large peak near zero and a small tail. If many cells are called doublets, the expected rate is too high.

![Doublet results](images/manual-doublets-result.png)

---

## 9. Step 4 · Normalize & variable genes

![Normalize](images/manual-normalize.png)

**Why:** cells were sequenced to different depths. Normalization makes them comparable. Highly variable genes (HVGs) are the genes that carry the biology; later steps use only these.

| Setting | Default | What it does |
|---|---|---|
| Normalization | log1p | `log1p`: total-count scaling + log(1+x), the standard. `pearson`: Pearson residuals, can separate rare cell types better. `scran`: pooling size factors (R), good for very different cell sizes. `sct`: Seurat SCTransform v2 (R). |
| Counts per cell after scaling | 10000 | 10,000 matches Seurat's NormalizeData. 0 = median of all cells. |
| HVG method | seurat_v3 | `seurat_v3` on raw counts is the usual choice. Also `seurat`, `cell_ranger`, `pearson_residuals`, `deviance`, `scran` (modelGeneVar, R). |
| Number of variable genes | 2000 | 2000 is standard; 3000–5000 for very diverse tissues. |
| Pick HVGs per sample, then combine | on | Avoids picking genes that only differ between samples. |
| Leave out of HVGs | mt, ribo | Mitochondrial, ribosomal, hemoglobin (`hb`) and cell-cycle (`cc`) genes can be left out, so they cannot drive the clustering. |

The normalized values go to `X`; raw counts stay in `layers['counts']`.

![Variable genes](images/manual-normalize-result.png)

---

## 10. Step 5 · PCA & UMAP

![PCA and UMAP](images/manual-reduce.png)

**Why:** thousands of genes are reduced to a few dozen principal components (PCs). The neighbour graph built on these PCs is what clustering uses. UMAP is a 2-D *picture* of that graph.

> **About UMAP:** UMAP is good for showing which cells are close to each other. Distances between clusters, cluster sizes and empty space on a UMAP mean little. Do not draw conclusions from the UMAP alone; use clusters, markers and numbers.

| Setting | Default | What it does |
|---|---|---|
| Scale genes | on | Unit variance, clipped at 10 (like Seurat ScaleData). Done on a copy; the data in `X` is not changed. |
| PCs to compute | 50 | How many components to calculate. |
| PCs to use | 0 | 0 = the suggested number (see below). |
| Basis for neighbours and the 2-D embedding | pca | `pca` is standard. `scvi` learns a latent space from the raw counts with scVI (slower; can also correct batches). |
| scVI batch column | (empty) | Only for the scVI basis. Empty = no batch correction. |
| scVI latent dimensions | 30 | Only for the scVI basis. |
| scVI max epochs | 0 | 0 = scvi-tools picks (about 400 for 10,000 cells, fewer for more). |
| Neighbors | 15 | More neighbours = more global structure, smoother UMAP. 10–30 is usual. |
| 2-D embedding | umap | `umap` (standard), `pacmap` (better global layout), `trimap` (global structure). Every later figure uses the one you pick. |
| UMAP min_dist | 0.3 | Smaller = tighter clumps. |
| UMAP spread | 1.0 | With min_dist: how spread out the clusters are. |
| Random seed | 0 | Same seed = the same UMAP every run. |
| Engine | scanpy | `seurat` runs RunPCA / FindNeighbors / RunUMAP in R. |

**Suggested number of PCs:** the elbow plot marks the first PC after which an extra PC adds less than 0.1 % of the variance, capped where the PCs together explain 90 %. You can override it with *PCs to use*.

**What to check:** the elbow plot, and the PCA loadings (genes that drive each PC). If PC1 is driven by mitochondrial or ribosomal genes, revisit QC or the HVG exclusions.

![PCA and UMAP results](images/manual-reduce-result.png)

---

## 11. Step 6 · Cell cycle & technical effects

![Cell cycle](images/manual-cellcycle.png)

| Setting | Default | What it does |
|---|---|---|
| Score cell cycle | on | Gives every cell an S score, a G2M score and a phase (G1, S, G2M), from the Tirosh et al. gene lists (human or mouse orthologues). |
| Regress out | (nothing) | Removes these effects before PCA: `cc` (both scores), `cc_diff` (S − G2M: keeps the difference between cycling and non-cycling cells), `total_counts`, `pct_counts_mt`. |

**Advice:** leave *Regress out* empty unless cycling cells split a cell type into two clusters that you do not want separated. Regression can remove real biology. `cc_diff` is the gentler choice.

![Cell-cycle results](images/manual-cellcycle-result.png)

---

## 12. Step 7 · Integration

![Integration](images/manual-integrate.png)

**Why:** when several samples, donors or runs are combined, cells often group by sample instead of by cell type (a *batch effect*). Integration removes this while keeping cell types apart.

| Setting | Default | What it does |
|---|---|---|
| Batch column | (empty) | Usually sample, donor or sequencing run. Empty = the sample column. |
| Methods | harmony | Tick one or more. They all run, and the scIB benchmark compares them. |
| Cell labels for scANVI | (empty) | Only for scANVI: a column of labels you made or imported. scANVI is skipped without it. |
| scANVI epochs | 20 | Extra training on top of scVI. |
| scVI latent dimensions | 30 | 10–30 is typical. |
| scVI max epochs | 0 | 0 = automatic. |
| Run scIB benchmark | on | Scores each method on mixing samples and keeping cell types apart. |
| Cell labels for the benchmark | (empty) | A cell-type column. Empty = a quick Leiden clustering of the unintegrated data is used as the labels. |
| Use for clustering | best | `best` = the method with the highest scIB total. Or pick one: `X_pca` (no integration), `X_harmony`, `X_scVI`, … |

The unintegrated PCA is always kept as the baseline.

### 12.1 Which method?

| Method | Runs in | Speed | Use it when |
|---|---|---|---|
| **Harmony** (default) | Python | Fast | Most datasets. A good first choice. |
| **scVI** | Python (GPU / Apple Silicon helps) | Slow on CPU | Many batches, complex designs, very large data. |
| **scANVI** | Python | Slow | You already have labels for some cells and want them to guide integration. |
| **Scanorama** | Python | Fast | Datasets that share only some cell types. |
| **FastMNN** | R (batchelor) | Medium | A well-tested alternative, popular in Bioconductor. |
| **Seurat RPCA** | R | Medium | Large datasets, conservative correction. |
| **Seurat CCA** | R | Slow | Strong batch effects across technologies; can over-correct. |
| **BBKNN** | Python | Very fast | Changes only the neighbour graph (no new embedding), so its scIB scores are partial and *best* never picks it on its own. |
| **Harmony (R)** | R | Fast | To match an R / Seurat workflow exactly. |

**Rule of thumb:** start with Harmony. Add scVI and one or two others if the batches are hard to mix, and let the benchmark compare them. Do not integrate if you have one sample, or if "batches" are the biology you want to compare (for example healthy vs disease, analysed as separate projects).

### 12.2 Reading the scIB benchmark

![Integration results](images/manual-integrate-result.png)

The scIB table scores every method from 0 to 1 on two groups of metrics (Luecken et al. 2022):

* **Bio conservation:** are cell types (the label column) still separate? Includes NMI and ARI of clusters vs labels, silhouette of labels, isolated labels, cLISI.
* **Batch correction:** are samples mixed within each cell type? Includes batch silhouette, iLISI, kBET, graph connectivity, PCR comparison.
* **Total** = 0.4 × batch correction + 0.6 × bio conservation.

How to read it:

* The **unintegrated** row is the baseline. A method should beat it on batch correction without losing much bio conservation.
* A method with high batch correction but low bio conservation has **over-corrected**: it mixed cell types that should stay apart.
* If no label column was given, bio conservation is measured against a quick clustering of the unintegrated data, so treat it as a rough guide.
* Always look at the before/after UMAPs coloured by sample and by cluster too. Numbers and pictures should agree.

The benchmark subsamples to 60,000 cells to keep it fast. The table is saved as `tables/scib_benchmark.csv`.

---

## 13. Step 8 · Clustering

![Clustering](images/manual-cluster.png)

**Why:** clustering groups cells with similar expression. These groups are what you later name as cell types or states.

| Setting | Default | What it does |
|---|---|---|
| Method | leiden | `leiden` and `louvain`: graph-based with a resolution sweep. `kmeans`, `hclust` (Ward), `hdbscan`: on the embedding. |
| Sweep from | 0.1 | Lowest resolution tried (Leiden / Louvain). |
| Sweep to | 2.0 | Highest resolution tried. |
| Step | 0.1 | Distance between resolutions; 0.2 is faster. |
| Resolution to use | 0 | 0 = the suggested resolution (see below). |
| Number of clusters (k) | 10 | k-means and hierarchical. |
| MiniBatch k-means | auto | Faster on large data, slightly less exact. *auto* uses it above 50,000 cells. |
| Distance cut (0 = use k) | 0 | Hierarchical: cut the tree at this height instead of asking for k clusters. |
| Min cluster size | 30 | HDBSCAN: smallest group reported. |
| Min samples | 0 | HDBSCAN: higher = more cells called noise (*unassigned*). 0 = same as min cluster size. |
| Random seed | 0 | Same seed = same clusters. |
| Engine | scanpy | `seurat` = Seurat FindClusters (Louvain) in R. |

The result column is named after the method: `leiden`, `louvain`, `kmeans`, `hclust` or `hdbscan`. Step 9 uses it automatically.

### 13.1 Choosing a resolution

![Resolution sweep and cluster tree](images/manual-cluster-result.png)

For Leiden and Louvain, ursoUMAP clusters at every resolution of the sweep and measures:

| Measure | Meaning | Good |
|---|---|---|
| clusters | Number of clusters | Matches the biology you expect |
| silhouette | How well separated the clusters are in the embedding (−1 to 1) | Higher |
| ari_vs_previous / stability | Adjusted Rand index with the neighbouring resolutions: do the clusters stay the same when the resolution moves a little? | Close to 1 |
| tiny_clusters | Clusters with fewer than 10 cells | 0 |

**The suggestion** is the most stable resolution (highest mean ARI with its neighbours) among those with at least 3 clusters and no tiny clusters; near-ties go to the higher silhouette. The dashed line on the sweep plot marks it, and the log explains why.

**How to decide yourself:**

1. Look at the **cluster tree** (clustree). Each row is a resolution; arrows show where cells go as the resolution rises. Stable resolutions have straight arrows. Many crossing arrows mean clusters are being split arbitrarily.
2. Look at the **UMAP per resolution** grid.
3. Pick the lowest resolution that separates the cell types you care about. Over-clustering is safer than under-clustering: you can always give two clusters the same label in step 9, but you cannot split a merged cluster without re-clustering.
4. For a closer look at one population, use **Subset & recluster** (section 16) rather than a very high resolution for everything.

**Changing the resolution later:** the Clustering page has a resolution picker that switches to another resolution of the sweep without running it again. Plot studio has the same picker (section 17).

---

## 14. Step 9 · Markers & cluster labels

![Markers](images/manual-markers.png)

**Why:** marker genes are what you use to name clusters.

| Setting | Default | What it does |
|---|---|---|
| Group by | leiden | The cluster column (set automatically when you re-cluster), or any other column. |
| Test | wilcoxon | `wilcoxon` (standard, robust), `t-test_overestim_var`, `t-test` (fastest), `logreg`, `seurat` (FindAllMarkers in R). |
| Min log2 fold change | 0.25 | How much higher a gene must be in the cluster than in the rest. |
| Min fraction expressing | 0.1 | Fraction of the cluster's cells that express the gene. |
| Max adjusted p-value | 0.05 | Benjamini–Hochberg adjusted. |
| Only up-regulated genes | on | Keep only genes higher in the cluster. |
| Top genes per cluster | 10 | How many go into tables, plots and the report. |

**Outputs (in `tables/`):**

* `markers_<group>.csv` and `.tsv`: every marker that passed the filters, with scores, log fold changes, adjusted p-values and percentages.
* a top-N table,
* `annotation_template_<group>.csv`: one row per cluster with `n_cells`, `top_markers` and an empty `cell_type` column for you to fill in.

![Markers and labels](images/manual-markers-result.png)

### 14.1 Labelling clusters

ursoUMAP does not annotate cells by itself. You can:

* **type labels** in the table on the page (one box per cluster; the greyed text is the cluster name),
* **paste** a column from Excel,
* **import** a `cluster,cell_type` CSV or TSV (for example the filled-in annotation template, or the output of ursoTYPE),
* **rename or merge values** of any metadata column.

Labels are saved as a new column (default `cell_type`) and as `tables/labels_<col>.csv`. All figures and reports can use them.

From the command line:

```bash
um labels results ursotype_labels.tsv --column cell_type
```

---

## 15. Report & export

![Report & export](images/manual-report.png)

The Report & export page is laid out in the order you usually work:

1. **Figures for the report**
2. **Report options**
3. **Multi-panel figures** (Figure 1, 2, …)
4. **Multi-panel report** (Word, PowerPoint, PDF)
5. **Methods**
6. **Package report**
7. **Export**
8. **Tables**

### 15.1 Figures for the report

Every figure you save (from a step page with *Save figure*, or from Plot studio) appears here as a thumbnail.

* **Save all figures** saves every step's standard figures in one click, with any Plot studio edits.
* Tick the figures you want in the report and drag them (or use the arrows) to change their order.

### 15.2 Report options

| Option | Default | Meaning |
|---|---|---|
| PowerPoint template | ursoUMAP style | Or **Add a template…**: your own `.pptx` or `.potx`. Slides then use its layouts, fonts, colours and logo. |
| Title | greyed: *&lt;project&gt;: single-cell analysis* | Leave empty to use the greyed text. |
| Subtitle | greyed: *cells · genes · clusters* | The real numbers of this project. |
| Author | greyed: *optional* | Left out when empty. Remembered for next time. |
| File name | greyed: *&lt;project&gt;_report* | Without extension. |
| Title slide | on | |
| Data summary | on | One slide with cells, genes, samples, steps. |
| Settings slide | on | The settings of every step. |
| Captions under figures | on | |
| Marker table slides | on | At the end. |
| Markers of | cluster column | Which grouping the marker slides use. |
| Genes per cluster | 10 | |
| Clusters per slide | 8 | |
| Show labels from | (none) | A label column to show next to the cluster numbers. |

**Greyed text in an empty box is what will be used.** Type over it to change it.

Then click **Build PPTX report** or **Build Word report (.docx)**. The files go to `report/` and are listed under the buttons with links to open them. Reports use black Arial text throughout.

### 15.3 Multi-panel figures

![Multi-panel figures](images/manual-report-panels.png)

A multi-panel figure combines several saved figures into one journal figure, *Figure N* with panels *A, B, C …*

1. Tick the panels (in the order you want them).
2. Set the **figure number**, **panels per row** (automatic or a number) and, if you like, a title and legend. Leave them empty for the automatic text: the title comes from what the panels show, and the legend reads "(A) … (B) …" from each panel's real settings and results.
3. Set the **layout and panel letters** (below), then **Make figure**.

| Layout setting | Default | Meaning |
|---|---|---|
| Final width | 180 mm (two columns) | 89 mm (one column), 120 mm (1.5 columns) or 180 mm. |
| Rows (optional) | automatic | For example `AB/CDE` puts A and B in row 1 and C, D, E in row 2. |
| Text in panels (pt) | 7 | The size the text should print at. |
| Space between panels (mm) | 3 | |
| Draw panels again at the final size | on | Each panel is redrawn so its text prints at the size above (a busy plot is never squeezed until its labels overlap). |
| Exactly the same text size in every panel | off | Forces one size even if a panel gets crowded. |
| Letters | A, B, C | Or a, b, c. |
| Letter font, size, weight, colour | Arial, 10 pt, bold, black | |
| Letter position | above the panel | Or on the panel. Offsets move it in mm. |

Panels in a row get the same height, white margins are trimmed and the whole figure is made at the final width. **Journal defaults** resets all of these. Each figure is saved as PNG and PDF in `figures/`, listed with its size in mm.

### 15.4 Multi-panel report (Word, PowerPoint, PDF)

![Multi-panel report](images/manual-report-panels-report.png)

This card builds a manuscript-style document from all multi-panel figures:

* **Word file (.docx):** each figure on its own page, with its title and legend, then **Summary**, **Key findings** and **Results** paragraphs under the legend.
* **PowerPoint (.pptx):** one slide per figure, the write-up in the speaker notes.
* **PDF (one per page):** the figure, title, legend and write-up; long text continues on the next page.

The Summary, Key findings and Results are written automatically from this project's numbers and settings (results only; no cell-type calls). Click **Edit legend, summary, key findings and results…** under any figure to change them before building. Your edits are kept.

### 15.5 Methods

This card writes the **Methods section of a manuscript** from the steps your project actually ran, so you do not have to type it yourself. For each step it says what was done, with which package and which settings, in the past tense used in papers:

* data input (number of cells, genes and samples), quality control (MAD or fixed thresholds), ambient RNA and doublets, normalization and highly variable genes, PCA, neighbor graph and 2-D embedding, cell-cycle scoring, batch integration and the scIB benchmark, clustering (with the resolution sweep and how the resolution was chosen), and marker genes;
* the **statistical tests** and their **multiple-testing correction** (for example a two-sided Wilcoxon rank-sum test with Benjamini–Hochberg adjusted p-values, or Bonferroni for Seurat), the marker thresholds and the random seeds;
* **subsets**: in a subset, a paragraph says which cells were taken and which steps were run again; in the main project, a paragraph lists the subsets;
* the **version of every Python and R package** that was used, taken from this machine (the same versions as the Package report, section 15.6), and a numbered **reference list** of the papers cited. Only the methods your analysis used are cited, so the references change with your choices (for example Harmony and UMAP in one project, Scanorama and PaCMAP in another).

It describes methods only: no results beyond cell and gene counts, and no cell-type calls.

![Methods](images/manual-report-methods.png)

| Button | What you get |
|---|---|
| **Methods (.docx)** | A Word file, `report/<name>_methods.docx`: Arial, all text black, no shading. Every citation is an **EndNote citation** and the reference list is an EndNote bibliography: in Word, click **EndNote → Update Citations and Bibliography** to format them in your journal's style (*Export Traveling Library* adds the references to your EndNote library). The same references are saved as `report/<name>_methods_references.ris` for EndNote, Zotero or Mendeley (*File → Import*). |
| **Methods (.pptx)** | A PowerPoint file, `report/<name>_methods.pptx`: a title slide, one slide per section (long sections continue on the next slide) and the references, in black Arial. |
| **Preview text** | Shows the text on the page first, so you can check it before saving. |

Re-run a step with different settings and build the Methods again: the text always follows the last run of each step. Read it through and adjust the wording for your journal before you submit.

### 15.6 Package report

A Word or PDF file in R `sessionInfo()` style: operating system, Python and R versions, the packages this analysis actually used with their versions (or every package, installed or not), and the methods and settings of each step. Use it for the Methods section of a paper. It is also available from the sidebar (**Package report**).

### 15.7 PowerPoint templates

Add your lab or company template with **Add a template…** (`.pptx` or `.potx`). ursoUMAP uses its title layout for the title slide and its content layout for figure slides, so fonts, colours and logos come from your template. Templates are stored in the project and listed in the template menu.

### 15.8 Export

Writes `<name>_final.h5ad` and, if ticked, `<name>_final.rds` (a Seurat object, via R) with every result: QC metrics, doublet scores, phases, embeddings, clusters, labels and raw counts in `layers['counts']`.

```bash
um export results --rds
```

### 15.9 Tables

![Tables](images/manual-report-tables.png)

Lists every table in `tables/`. **Click a file name** to preview its first 200 rows with the column headers and the total number of rows; the preview has an *Open file* link. Double-click (desktop) opens it in your spreadsheet program.

---

## 16. Subset & recluster

![Subset and recluster](images/manual-subset.png)

### 16.1 Making a subset

To look more closely at one population (for example all T cells), use the **New subset** card:

1. Give the subset a **Subset name** (required, for example `T_cells`).
2. Choose **which cells**: under *Pick groups from*, choose a column (clusters or cell types) and tick its groups, or type a rule such as `cell_type == 'T cells' and pct_counts_mt < 10` (a rule is used instead of the ticked groups). In the web UI you can also lasso cells on the UMAP.
3. Leave **Recluster now** ticked to run normalize, variable genes, PCA & UMAP, integration, clustering and markers on those cells in one click, with the main project's settings. Untick it to change the subset's settings first and run the steps yourself.
4. Click **Create and recluster** (or **Create subset** when Recluster now is off).

The subset becomes a **branch**: its own project in `branches/<name>/` inside the main project, with its own checkpoints, figures, tables and report. Variable genes, PCs and clusters are recalculated on those cells only, so the clusters are finer.

**Switching:** the top card lists *main project (all cells)* and every subset. Click a name to switch to it; the subset you are in is highlighted, and the card title says *You are in subset &lt;name&gt;*. Every step page, Plot studio and Report & export then work on that subset.

### 16.2 Save this subset as a new object

![Inside a subset: Save this subset as, and Write back to main project](images/manual-subset-branch.png)

When you are in a subset, the top card has **Save this subset as**. It writes the subset's cells, with everything calculated for them, to a **new standalone file** that you can open in any other tool or send to a collaborator:

1. Type a **file name** (it starts as the subset's name; spaces and odd characters become `_`).
2. Choose the format: **.h5ad (Scanpy)** or **.rds (Seurat)**.
3. Click **Save file**.

| Item | Details |
|---|---|
| What is saved | Only the subset's cells, with their QC metrics, doublet scores, cell-cycle phases, embeddings (PCA, integration, UMAP), clusters, labels and marker results. Raw counts stay in `layers['counts']`. |
| Where | The subset's folder: `<main project>/branches/<subset>/<file name>.h5ad` (or `.rds`). The status bar shows the full path when it is done. |
| `.rds` | A Seurat object made through R, so it needs R with Seurat installed (see section 2.5). `.h5ad` needs nothing extra. |
| Saving again | Using the same name overwrites that file; use a new name to keep both. |

This is different from **Save after this step** (section 6.3), which always writes `<name>_latest` after a step, and from **Export** (section 15.8), which writes `<name>_final` for the project you are in. *Save this subset as* lets you choose the name and save at any time.

From Python (this works for the main project too):

```python
from ursoumap.project import Project
b = Project.load("results/branches/T_cells")
b.save_as("T_cells_subset", "h5ad")      # or "rds"
```

### 16.3 Write labels back to the main project

Labels you give in a subset (for example finer T-cell types) can be copied into the main project:

1. In the subset, choose the **Labels** column to copy (for example `cell_type`, or the subset's `leiden`).
2. Type the name of a **new column in the main project**, for example `cell_type_fine` (the greyed text is an example).
3. Click **Write back to main project**.

The new column keeps the main project's label for every cell and, for the subset's cells, adds the subset label after it: for example `T cells: CD8 effector`. Empty = `<column>_sub`. The main project's other columns are not changed.

### 16.4 From the command line

```bash
um subset results --name T_cells --groupby cell_type --groups "CD4 T,CD8 T" --run
```

---

## 17. Plot studio

![Plot studio](images/manual-plot-studio.png)

Plot studio makes publication figures from any result, with full control over the look.

### 17.1 Plot types

| Plot | Shows |
|---|---|
| UMAP / PCA / embedding | Cells coloured by any column or gene |
| Feature plot | Expression of one or more genes on the embedding |
| QC violins, QC scatter | QC metrics before / after filtering |
| Doublet score histogram | |
| Highest expressed genes | |
| Variable genes | |
| PCA elbow plot, PCA loadings | |
| Cell-cycle scores | |
| Integration before / after | |
| scIB benchmark table | |
| Resolution sweep, Cluster tree, UMAP per resolution | |
| Marker dot plot, heatmap, matrix plot, gene violins, marker table | |
| Composition per sample | Fraction of each cluster per sample |

Above the plot, choose what to show (column, genes, grouping) and, for clustered plots, the **clustering resolution** (any resolution of the sweep, without re-running).

### 17.2 Style options

| Group | Options (defaults) |
|---|---|
| **Output** | Format (PNG; also PDF, SVG), resolution (300 dpi), width (5.5 in), height (4.5 in), transparent background, rasterize points in PDF/SVG (on), font size (10), font (Arial) |
| **Points** | Point size (0 = automatic), opacity (1.0), draw order (random), point edges, edge colour and width, outline around all cells (on), outline colour |
| **Colors** | Palette (scanpy), colours per group (click a group to pick its colour), expression colour map (reds), colour max (p99), colour min (automatic), missing / background colour |
| **Axes** | Axes style (arrows; also full, frame, none), arrow length, show / type the title and axis labels (empty = automatic), tick labels |
| **Labels** | Legend (right, on the data, or none), legend font size (9), white outline on labels, legend columns, cell counts in legend, move labels apart with leader lines, bold labels, label groups with at least n cells (10), total cell count |
| **Settings on figure** | Write the settings on the figure (off): clusters, PCs, neighbours, min_dist, spread, basis; where (below) and font size (8) |

The **Settings on figure** option writes, for example, "Leiden r = 0.6 · 10 clusters · 12 PCs · 15 neighbours · min_dist 0.3 · spread 1.0" under a UMAP, so the figure documents itself.

Empty text boxes show the automatic value in grey.

### 17.3 Saving

Type a **file name** and a **slide title** (or leave them for the automatic ones) and click **Save figure**. The figure is written to `figures/` in every chosen format and appears in Report & export.

From the command line:

```bash
um figure results embedding --args '{"color":"cell_type"}' --style '{"dpi":600,"fmt":["pdf"],"axes":"arrows"}'
```

---

## 18. Command line reference

All commands start with `um` (or `ursoumap`). `um <command> --help` shows every option.

| Command | What it does |
|---|---|
| `um run INPUT [-o OUTDIR] [--name N] [--sample-key COL] [--steps a,b] [--set STEP.OPTION=VALUE] [--figures] [--report] [--rds]` | Run the pipeline on a file, or re-run a project folder. |
| `um options [STEP]` | List every setting of every step (or one step) with defaults. |
| `um labels PROJECT FILE [--column cell_type] [--groupby leiden]` | Import a `cluster,cell_type` table. |
| `um subset PROJECT --name N [--groupby COL --groups a,b] [--query RULE] [--run]` | Make a branch. |
| `um figure PROJECT KIND [--args JSON] [--style JSON] [--name N]` | Save one figure. |
| `um report PROJECT [--figures id1,id2] [--title T] [--author A]` | Build the PowerPoint from saved figures. |
| `um export PROJECT [--rds]` | Write the final `.h5ad` (and `.rds`). |
| `um tools` | Show which optional packages are installed. |
| `um demo [-o DIR]` | Synthetic data → full run → figures → report. |
| `um web [--host H] [--port P] [--no-browser]` | Start the web UI. |
| `um desktop [--here]` | Start the desktop app. |
| `um make-launcher` | macOS: build `~/Applications/ursoUMAP.app`. |
| `um manual` | Open this manual (PDF). |

Examples:

```bash
um run data.h5ad -o results --report
um run data.rds -o results --set qc.engine=seurat --set integrate.methods='["harmony","scvi"]'
um run results --steps cluster,markers --set cluster.resolution=0.6
```

From Python:

```python
from ursoumap.project import Project
p = Project("results", name="study1")
p.params["data"]["path"] = "data.h5ad"
p.run_all()
p.adata      # AnnData with QC, doublets, phases, embeddings, clusters, markers
```

---

## 19. Troubleshooting

**`um: command not found`**
Activate the environment: `conda activate ursoumap`. If it still fails, reinstall the package with `pip install -e .` in the ursoUMAP folder.

**R, Seurat or an R package is "not installed" (red)**
* Check that R is found: `Rscript --version`. If R is installed somewhere else, set `URSO_RSCRIPT` (section 2.5).
* Click the red name in *Packages in this machine* to install it, or use `environment-full.yml`.
* Seurat `.rds` files need Seurat (and SeuratObject) of the version that wrote them, or newer.
* On Apple Silicon, decontX is built from source on install; this needs the Xcode command line tools (`xcode-select --install`).

**The web UI says the port is in use**
Another program (often an earlier `um web`) already uses port 8766. Either open `http://127.0.0.1:8766` (it may be ursoUMAP already), stop the old one, or start on another port:

```bash
um web --port 8767
```

To find what uses a port on macOS / Linux: `lsof -i :8766`.

**The web UI shows old behaviour after an update**
A running `um web` keeps the code it was started with. Stop it (Ctrl+C in its terminal) and start it again, then reload the browser page.

**The Dock shows "Python" or two icons (macOS)**
Rebuild the launcher with `um make-launcher`, quit ursoUMAP, and start it again with `um desktop` or from `~/Applications/ursoUMAP.app`. If you moved or recreated the conda environment, the launcher must be rebuilt.

**macOS says the app cannot be opened**
The launcher is built on your Mac, so it is not signed. Right-click `ursoUMAP.app` → *Open* once, or start it with `um desktop`.

**scVI is very slow**
scVI trains a neural network. Without an NVIDIA GPU or Apple Silicon (MPS) it is slow. Lower *scVI max epochs* (for example 100), or use Harmony.

**Out of memory**
Turn off checkpoints for very large data, use fewer PCs to compute, use Harmony instead of scVI, or run on a machine with more memory. The scIB benchmark already subsamples to 60,000 cells.

**A step is red ("out of date") although I did not change anything**
An earlier step was re-run or a setting changed. Click *Run remaining steps*.

**A PDF or report looks different from what the app shows**
Reports are rebuilt from the saved figures. Save the figure again after editing it in Plot studio, then rebuild the report.

**Word says the report is locked**
Close it in Word first; ursoUMAP cannot overwrite an open file. The `~$…` lock file Word makes is hidden from ursoUMAP's lists.

---

## 20. FAQ

**Does ursoUMAP annotate cell types?**
No, by design. It gives you markers and an annotation template; you decide the labels (by hand or with a tool such as ursoTYPE) and import them.

**Scanpy or Seurat engine?**
They give very similar results. Scanpy runs in Python and is faster. Choose Seurat to match an existing Seurat workflow or a collaborator's methods. You can mix them step by step.

**How many cells can it handle?**
Hundreds of thousands on a workstation. The limit is memory. scVI and the R path need the most.

**Can I re-run one step with different settings?**
Yes. Change the setting and click Run on that step; later steps are marked out of date. Checkpoints make this fast.

**Can I start from a finished Seurat object?**
Yes. Open the `.rds`; with *Use results already in the file* on, its UMAP, clusters and cell types are used as they are.

**Where are my figures?**
In `figures/` of the project folder. Multi-panel figures, `Figures.pdf`, `Figures.docx` and `Figures.pptx` are there too.

**What should I write in the Methods?**
Build the **Methods** (section 15.5): it writes the Methods section with the package versions, tests and references. The **Package report** lists the versions and the settings of every step. Cite the methods you used (section 21).

**Is my data sent anywhere?**
No. Everything runs on your computer. The web UI listens only on `127.0.0.1` unless you change `--host`.

**Why does the UMAP look different from my colleague's?**
UMAP depends on the PCs, neighbours, min_dist, spread and the random seed. Use the same settings and seed. Better still, compare clusters and markers, not pictures.

---

## 21. Citations

Please cite the methods you used. The Package report lists which ones were used in your analysis.

| Method | Reference |
|---|---|
| Scanpy | Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology* 19, 15 (2018). |
| AnnData | Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA. anndata: Access and store annotated data matrices. *JOSS* 9, 4371 (2024). |
| Seurat v5 | Hao Y et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology* 42, 293–304 (2024). |
| QC best practices | Heumos L et al. Best practices for single-cell analysis across modalities. *Nature Reviews Genetics* 24, 550–572 (2023). |
| Scrublet | Wolock SL, Lopez R, Klein AM. Scrublet: computational identification of cell doublets in single-cell transcriptomic data. *Cell Systems* 8, 281–291 (2019). |
| scDblFinder | Germain PL, Lun A, Garcia Meixide C, Macnair W, Robinson MD. Doublet identification in single-cell sequencing data using scDblFinder. *F1000Research* 10, 979 (2021). |
| SoupX | Young MD, Behjati S. SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. *GigaScience* 9, giaa151 (2020). |
| decontX | Yang S et al. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. *Genome Biology* 21, 57 (2020). |
| CellBender | Fleming SJ et al. Unsupervised removal of systematic background noise from droplet-based single-cell experiments using CellBender. *Nature Methods* 20, 1323–1335 (2023). |
| Pearson residuals | Lause J, Berens P, Kobak D. Analytic Pearson residuals for normalization of single-cell RNA-seq UMI data. *Genome Biology* 22, 258 (2021). |
| scran | Lun ATL, Bach K, Marioni JC. Pooling across cells to normalize single-cell RNA sequencing data with many zero counts. *Genome Biology* 17, 75 (2016). |
| SCTransform v2 | Choudhary S, Satija R. Comparison and evaluation of statistical error models for scRNA-seq. *Genome Biology* 23, 27 (2022). |
| Deviance HVGs | Townes FW, Hicks SC, Aryee MJ, Irizarry RA. Feature selection and dimension reduction for single-cell RNA-Seq based on a multinomial model. *Genome Biology* 20, 295 (2019). |
| UMAP | McInnes L, Healy J, Melville J. UMAP: Uniform Manifold Approximation and Projection for dimension reduction. arXiv:1802.03426 (2018). |
| PaCMAP | Wang Y, Huang H, Rudin C, Shaposhnik Y. Understanding how dimension reduction tools work. *JMLR* 22, 1–73 (2021). |
| TriMAP | Amid E, Warmuth MK. TriMap: large-scale dimensionality reduction using triplets. arXiv:1910.00204 (2019). |
| Cell-cycle genes | Tirosh I et al. Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq. *Science* 352, 189–196 (2016). |
| Harmony | Korsunsky I et al. Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods* 16, 1289–1296 (2019). |
| scVI | Lopez R, Regier J, Cole MB, Jordan MI, Yosef N. Deep generative modeling for single-cell transcriptomics. *Nature Methods* 15, 1053–1058 (2018). |
| scANVI | Xu C et al. Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative models. *Molecular Systems Biology* 17, e9620 (2021). |
| scvi-tools | Gayoso A et al. A Python library for probabilistic analysis of single-cell omics data. *Nature Biotechnology* 40, 163–166 (2022). |
| Scanorama | Hie B, Bryson B, Berger B. Efficient integration of heterogeneous single-cell transcriptomes using Scanorama. *Nature Biotechnology* 37, 685–691 (2019). |
| FastMNN | Haghverdi L, Lun ATL, Morgan MD, Marioni JC. Batch effects in single-cell RNA-sequencing data are corrected by matching mutual nearest neighbors. *Nature Biotechnology* 36, 421–427 (2018). |
| Seurat CCA / RPCA | Stuart T et al. Comprehensive integration of single-cell data. *Cell* 177, 1888–1902 (2019). |
| BBKNN | Polański K et al. BBKNN: fast batch alignment of single cell transcriptomes. *Bioinformatics* 36, 964–965 (2020). |
| scIB | Luecken MD et al. Benchmarking atlas-level data integration in single-cell genomics. *Nature Methods* 19, 41–50 (2022). |
| Leiden | Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 9, 5233 (2019). |
| Louvain | Blondel VD, Guillaume JL, Lambiotte R, Lefebvre E. Fast unfolding of communities in large networks. *J. Stat. Mech.* P10008 (2008). |
| HDBSCAN | Campello RJGB, Moulavi D, Sander J. Density-based clustering based on hierarchical density estimates. *PAKDD* 2013, 160–172. |
| clustree | Zappia L, Oshlack A. Clustering trees: a visualization for evaluating clusterings at multiple resolutions. *GigaScience* 7, giy083 (2018). |
| scikit-learn (k-means, hierarchical, silhouette, ARI) | Pedregosa F et al. Scikit-learn: machine learning in Python. *JMLR* 12, 2825–2830 (2011). |

---

© 2026 J. Ursus (@ursomics) · ursoUMAP is released under the MIT licence.
