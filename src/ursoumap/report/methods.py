"""Methods section for a manuscript, written from this project's steps and settings, as Word (.docx) or PowerPoint (.pptx).

Every step that was run becomes one paragraph in past tense: what was done, with which package (and its version, taken from the
Package report's version collection) and with which parameters, followed by the statistical tests and the multiple-testing
correction, and a numbered reference list. It describes methods only: no cell-type calls and no results beyond cell and gene counts.
Both files use Arial in black only, with no shading.
"""
from __future__ import annotations
import importlib.util
import re
import time
from pathlib import Path

from .. import schema as S, __version__
from . import session as SR

# key: (in-text citation, full reference)
REFS = {
    "scanpy": ("Wolf et al., 2018", "Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biology 19, 15 (2018)."),
    "anndata": ("Virshup et al., 2024", "Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA. anndata: Access and store annotated data matrices. Journal of Open Source Software 9, 4371 (2024)."),
    "seurat5": ("Hao et al., 2024", "Hao Y et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nature Biotechnology 42, 293–304 (2024)."),
    "seurat3": ("Stuart et al., 2019", "Stuart T et al. Comprehensive integration of single-cell data. Cell 177, 1888–1902 (2019)."),
    "seurat1": ("Satija et al., 2015", "Satija R, Farrell JA, Gennert D, Schier AF, Regev A. Spatial reconstruction of single-cell gene expression data. Nature Biotechnology 33, 495–502 (2015)."),
    "cellranger": ("Zheng et al., 2017", "Zheng GXY et al. Massively parallel digital transcriptional profiling of single cells. Nature Communications 8, 14049 (2017)."),
    "heumos": ("Heumos et al., 2023", "Heumos L et al. Best practices for single-cell analysis across modalities. Nature Reviews Genetics 24, 550–572 (2023)."),
    "scrublet": ("Wolock et al., 2019", "Wolock SL, Lopez R, Klein AM. Scrublet: computational identification of cell doublets in single-cell transcriptomic data. Cell Systems 8, 281–291 (2019)."),
    "scdblfinder": ("Germain et al., 2021", "Germain PL, Lun A, Garcia Meixide C, Macnair W, Robinson MD. Doublet identification in single-cell sequencing data using scDblFinder. F1000Research 10, 979 (2021)."),
    "soupx": ("Young and Behjati, 2020", "Young MD, Behjati S. SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. GigaScience 9, giaa151 (2020)."),
    "decontx": ("Yang et al., 2020", "Yang S et al. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biology 21, 57 (2020)."),
    "cellbender": ("Fleming et al., 2023", "Fleming SJ et al. Unsupervised removal of systematic background noise from droplet-based single-cell experiments using CellBender. Nature Methods 20, 1323–1335 (2023)."),
    "pearson": ("Lause et al., 2021", "Lause J, Berens P, Kobak D. Analytic Pearson residuals for normalization of single-cell RNA-seq UMI data. Genome Biology 22, 258 (2021)."),
    "scran": ("Lun et al., 2016", "Lun ATL, Bach K, Marioni JC. Pooling across cells to normalize single-cell RNA sequencing data with many zero counts. Genome Biology 17, 75 (2016)."),
    "sct": ("Choudhary and Satija, 2022", "Choudhary S, Satija R. Comparison and evaluation of statistical error models for scRNA-seq. Genome Biology 23, 27 (2022)."),
    "glmgampoi": ("Ahlmann-Eltze and Huber, 2021", "Ahlmann-Eltze C, Huber W. glmGamPoi: fitting Gamma-Poisson generalized linear models on single cell count data. Bioinformatics 36, 5701–5702 (2021)."),
    "deviance": ("Townes et al., 2019", "Townes FW, Hicks SC, Aryee MJ, Irizarry RA. Feature selection and dimension reduction for single-cell RNA-Seq based on a multinomial model. Genome Biology 20, 295 (2019)."),
    "umap": ("McInnes et al., 2018", "McInnes L, Healy J, Melville J. UMAP: Uniform Manifold Approximation and Projection for dimension reduction. arXiv:1802.03426 (2018)."),
    "pacmap": ("Wang et al., 2021", "Wang Y, Huang H, Rudin C, Shaposhnik Y. Understanding how dimension reduction tools work. Journal of Machine Learning Research 22, 1–73 (2021)."),
    "trimap": ("Amid and Warmuth, 2019", "Amid E, Warmuth MK. TriMap: large-scale dimensionality reduction using triplets. arXiv:1910.00204 (2019)."),
    "tirosh": ("Tirosh et al., 2016", "Tirosh I et al. Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq. Science 352, 189–196 (2016)."),
    "harmony": ("Korsunsky et al., 2019", "Korsunsky I et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nature Methods 16, 1289–1296 (2019)."),
    "scvi": ("Lopez et al., 2018", "Lopez R, Regier J, Cole MB, Jordan MI, Yosef N. Deep generative modeling for single-cell transcriptomics. Nature Methods 15, 1053–1058 (2018)."),
    "scanvi": ("Xu et al., 2021", "Xu C et al. Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative models. Molecular Systems Biology 17, e9620 (2021)."),
    "scvitools": ("Gayoso et al., 2022", "Gayoso A et al. A Python library for probabilistic analysis of single-cell omics data. Nature Biotechnology 40, 163–166 (2022)."),
    "scanorama": ("Hie et al., 2019", "Hie B, Bryson B, Berger B. Efficient integration of heterogeneous single-cell transcriptomes using Scanorama. Nature Biotechnology 37, 685–691 (2019)."),
    "fastmnn": ("Haghverdi et al., 2018", "Haghverdi L, Lun ATL, Morgan MD, Marioni JC. Batch effects in single-cell RNA-sequencing data are corrected by matching mutual nearest neighbors. Nature Biotechnology 36, 421–427 (2018)."),
    "bbknn": ("Polański et al., 2020", "Polański K et al. BBKNN: fast batch alignment of single cell transcriptomes. Bioinformatics 36, 964–965 (2020)."),
    "scib": ("Luecken et al., 2022", "Luecken MD et al. Benchmarking atlas-level data integration in single-cell genomics. Nature Methods 19, 41–50 (2022)."),
    "leiden": ("Traag et al., 2019", "Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. Scientific Reports 9, 5233 (2019)."),
    "louvain": ("Blondel et al., 2008", "Blondel VD, Guillaume JL, Lambiotte R, Lefebvre E. Fast unfolding of communities in large networks. Journal of Statistical Mechanics P10008 (2008)."),
    "hdbscan": ("Campello et al., 2013", "Campello RJGB, Moulavi D, Sander J. Density-based clustering based on hierarchical density estimates. PAKDD 2013, 160–172 (2013)."),
    "sklearn": ("Pedregosa et al., 2011", "Pedregosa F et al. Scikit-learn: machine learning in Python. Journal of Machine Learning Research 12, 2825–2830 (2011)."),
    "silhouette": ("Rousseeuw, 1987", "Rousseeuw PJ. Silhouettes: a graphical aid to the interpretation and validation of cluster analysis. Journal of Computational and Applied Mathematics 20, 53–65 (1987)."),
    "ari": ("Hubert and Arabie, 1985", "Hubert L, Arabie P. Comparing partitions. Journal of Classification 2, 193–218 (1985)."),
    "bh": ("Benjamini and Hochberg, 1995", "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society B 57, 289–300 (1995)."),
    "logreg": ("Ntranos et al., 2019", "Ntranos V, Yi L, Melsted P, Pachter L. A discriminative learning approach to differential expression analysis for single-cell RNA-seq. Nature Methods 16, 163–166 (2019)."),
}

TEST_NAMES = {"wilcoxon": "a two-sided Wilcoxon rank-sum test (with tie correction)", "t-test": "Welch's t-test",
              "t-test_overestim_var": "Welch's t-test with the variance of the tested group overestimated (Scanpy t-test_overestim_var)",
              "logreg": "logistic regression"}   # each with its article


CITE_RE = re.compile("\u27e6cite:([^\u27e7]+)\u27e7")


class _Cite:
    """Collects references in order of first use. Each call puts a marker in the text; plain() turns it into "(Wolf et al., 2018)"
    and the Word writer into an EndNote citation field."""

    def __init__(self):
        self.order = []

    def __call__(self, *keys):
        for k in keys:
            if k not in self.order:
                self.order.append(k)
        return "\u27e6cite:" + ",".join(keys) + "\u27e7"

    def references(self):
        return [REFS[k][1] for k in self.order]


def cite_text(keys):
    return "(" + "; ".join(REFS[k][0] for k in keys) + ")"


def plain(t):
    """Text with citation markers written out as (Author et al., year)."""
    return CITE_RE.sub(lambda m: cite_text(m.group(1).split(",")), t)


def parse_ref(key):
    """Fields of a reference ("Authors. Title. Journal volume, pages (year).") for EndNote and RIS."""
    full = REFS[key][1]
    m = re.match(r"^(?P<au>.+?)\. (?P<ti>.+?)\. (?P<src>.+) \((?P<yr>\d{4})\)\.$", full)
    if not m:
        return dict(authors=[], title=full, journal="", volume="", pages="", year="", type="JOUR")
    au = [a.strip() for a in m["au"].split(",")]
    etal = bool(au) and au[-1].endswith(" et al")
    if etal:
        au[-1] = au[-1][:-len(" et al")]

    def name(a):   # "Wolf FA" -> "Wolf, F. A."
        parts = a.split(" ")
        if len(parts) > 1 and parts[-1].isupper() and len(parts[-1]) <= 4:
            return " ".join(parts[:-1]) + ", " + " ".join(c + "." for c in parts[-1])
        return a
    src = m["src"]; vol = pages = ""
    ms = re.match(r"^(?P<j>.*?) (?P<v>[A-Za-z]?\d+), (?P<p>\S+)$", src)
    if ms:
        journal, vol, pages = ms["j"], ms["v"], ms["p"]
    else:
        mp = re.match(r"^(?P<j>.*?),? (?P<p>(?:P|arXiv:)?[\d.–-]+)$", src)
        journal, pages = (mp["j"], mp["p"]) if mp else (src, "")
    if journal.startswith("arXiv:"):   # preprint: journal "arXiv", the id as the article number
        journal, pages = "arXiv", journal[len("arXiv:"):]
    kind = "CONF" if journal.startswith("PAKDD") else "JOUR"
    r = dict(authors=[name(a) for a in au], etal=etal, title=m["ti"], journal=journal, volume=vol, pages=pages, year=m["yr"], type=kind,
             issue="", doi="", pmid="")
    from .refdata import PUBMED
    if key in PUBMED:   # full author list, issue, DOI and PubMed ID
        r.update(PUBMED[key]); r["etal"] = False
    return r


def ris(keys):
    """The references as an RIS file (File > Import in EndNote, Zotero, Mendeley)."""
    out = []
    for k in keys:
        r = parse_ref(k)
        out.append(f"TY  - {r['type']}")
        out += [f"AU  - {a}" for a in r["authors"]]
        out.append(f"TI  - {r['title']}")
        if r["journal"]:
            out.append(f"{'T2' if r['type'] == 'CONF' else 'JO'}  - {r['journal']}")
        if r["volume"]:
            out.append(f"VL  - {r['volume']}")
        if r.get("issue"):
            out.append(f"IS  - {r['issue']}")
        if r["pages"]:
            pg = r["pages"].replace("–", "-")
            if "-" in pg and not pg.startswith("arXiv"):
                sp, ep = pg.split("-", 1); out += [f"SP  - {sp}", f"EP  - {ep}"]
            else:
                out.append(f"SP  - {pg}")
        out.append(f"PY  - {r['year']}")
        if r.get("doi"):
            out += [f"DO  - {r['doi']}", f"UR  - https://doi.org/{r['doi']}"]
        if r.get("pmid"):
            out.append(f"AN  - {r['pmid']}")
        out += [f"N1  - ursoUMAP reference key: {k}", "ER  - ", ""]
    return "\n".join(out)


def _endnote_xml(keys, rec):
    """EndNote's own citation XML (the "ADDIN EN.CITE" field code), with each full record inside, so EndNote can format the citation
    and add the reference to your library (Tools > Export Traveling Library) without importing anything first."""
    from xml.sax.saxutils import escape as e
    TYPES = {"JOUR": ("Journal Article", 17), "CONF": ("Conference Proceedings", 10), "UNPB": ("Unpublished Work", 34)}
    cites = []
    for k in keys:
        r = parse_ref(k); n = rec[k]; tn, tv = TYPES[r["type"]]
        first = r["authors"][0].split(",")[0] if r["authors"] else ""
        auth = "".join(f"<author>{e(a)}</author>" for a in r["authors"])
        rr = (f"<record><rec-number>{n}</rec-number><foreign-keys><key app=\"EN\">{n}</key></foreign-keys><ref-type name=\"{tn}\">{tv}</ref-type>"
              f"<contributors><authors>{auth}</authors></contributors><titles><title>{e(r['title'])}</title>"
              f"<secondary-title>{e(r['journal'])}</secondary-title></titles><periodical><full-title>{e(r['journal'])}</full-title></periodical>"
              f"<pages>{e(r['pages'])}</pages><volume>{e(r['volume'])}</volume><number>{e(r.get('issue', ''))}</number><dates><year>{r['year']}</year></dates>"
              + (f"<accession-num>{r['pmid']}</accession-num>" if r.get("pmid") else "")
              + (f"<electronic-resource-num>{e(r['doi'])}</electronic-resource-num><urls><related-urls><url>https://doi.org/{e(r['doi'])}</url></related-urls></urls>" if r.get("doi") else "")
              + f"<notes>ursoUMAP reference key: {k}</notes></record>")
        cites.append(f"<Cite><Author>{e(first)}</Author><Year>{r['year']}</Year><RecNum>{n}</RecNum>"
                     + (f"<DisplayText>{e(cite_text(keys))}</DisplayText>" if not cites else "") + rr + "</Cite>")
    return "<EndNote>" + "".join(cites) + "</EndNote>"


def _n(x):
    try:
        return f"{int(x):,}"
    except Exception:
        return str(x)


def _g(x):
    try:
        return f"{float(x):g}"
    except Exception:
        return str(x)


def _join(items):
    items = [x for x in items if x]
    if len(items) < 2:
        return "".join(items)
    return ", ".join(items[:-1]) + (", and " if len(items) > 2 else " and ") + items[-1]


# ---------------------------------------------------------------------------------------------------- writing
def write(p, info=None, log=None):
    """{title, sections: [(heading, text)], references: [str], software: str, generated} for project `p`."""
    info = info or SR.collect(p, log, only_used=True)
    V = {x["name"]: x["version"] for x in info["python"] + info["r_packages"] if x.get("installed")}
    m, r = info["machine"], info["r"]
    cite = _Cite()

    def pkg(name, label=None):
        """'Scanpy v1.10.4' (version from this machine), or just the label when the version is not known."""
        v = V.get(name, "")
        v = v if v and v[0].isdigit() else ""
        return f"{label or name} v{v}" if v else (label or name)

    sections = []
    if p is None or not p.done:
        return dict(title="Methods", sections=[("Single-cell RNA-seq analysis", "No analysis step has been run in this project yet.")],
                    references=[], generated=time.strftime("%Y-%m-%d %H:%M"))
    done = {k: v for k, v in p.done.items() if not v.get("skipped")}
    prm = {k: {**p.params[k], **(p.done.get(k, {}).get("params") or {})} for k in S.STEP_KEYS}
    used_py, used_r = {x["name"] for x in info["python"]}, {x["name"] for x in info["r_packages"]}

    # --- overview and software
    s = (f"Single-cell RNA-seq data were analysed with ursoUMAP v{__version__} (https://github.com/ursomics/ursoUMAP) in Python {m['python']}, "
         f"using {pkg('scanpy', 'Scanpy')} {cite('scanpy')} and {pkg('anndata')} {cite('anndata')}, with "
         f"{_join([pkg('numpy', 'NumPy'), pkg('scipy', 'SciPy'), pkg('pandas')])}")
    if "scikit-learn" in used_py:
        s += f" and {pkg('scikit-learn')} {cite('sklearn')}"
    s += "."
    if used_r and r.get("version"):
        rv = r["version"].replace("R version ", "")
        rp = [pkg(n) for n in ("Seurat", "SeuratObject", "SingleCellExperiment", "scDblFinder", "SoupX", "celda", "scran", "batchelor", "harmony", "glmGamPoi")
              if n in used_r]
        s += f" Steps run in R used R {rv} with {_join(rp)}" + (f" {cite('seurat5')}" if "Seurat" in used_r else "") + "."
    s += (" Raw UMI counts were kept unchanged in a separate layer throughout, so every count-based method received raw counts. "
          "The settings below are those of the final run of each step.")
    sections.append(("Software", s))

    # --- subset
    a = p.adata
    u = dict(a.uns.get("urso", {})) if a is not None else {}
    if p.branch:
        n0 = (done.get("data") or {}).get("n_cells")
        sections.append(("Subset analysis",
                         f"This analysis is a subset of a larger dataset: {_n(n0) + ' ' if n0 else ''}cells were selected ({u.get('subset') or p.branch}) "
                         "from the parent analysis, with their raw counts and cell metadata. Data loading, quality control and doublet removal were "
                         "inherited from the parent analysis (described below with the parent's settings); normalization, variable genes, "
                         "dimensionality reduction, integration, clustering and marker detection were then run again on the subset alone."))

    # --- data
    if "data" in done:
        d, g = done["data"], prm["data"]
        path = str(g.get("path") or "")
        rds = path.lower().endswith(".rds")
        how = (f"read in R with {pkg('SeuratObject')} and converted to an AnnData object" if rds else f"loaded as an AnnData object")
        sp = str(u.get("species") or g.get("species") or "")
        sp = g.get("species_name") if sp == "other" and g.get("species_name") else sp
        txt = f"The count matrix was {how}."
        if d.get("n_cells") and not p.branch:
            txt += f" The input contained {_n(d['n_cells'])} cells and {_n(d.get('n_genes', 0))} genes."
        sk = g.get("sample_key")
        if sk and a is not None and sk in a.obs:
            ns = a.obs[sk].nunique()
            txt += f" Cells were assigned to {ns} sample{'s' if ns != 1 else ''} by the '{sk}' column."
        if sp and sp not in ("auto", ""):
            txt += f" Gene annotation (mitochondrial, ribosomal and hemoglobin genes) followed {sp} gene symbols."
        sections.append(("Data input", txt))

    # --- QC
    if "qc" in done:
        d, g = done["qc"], prm["qc"]
        eng = (f"with Seurat PercentageFeatureSet in R" if g["engine"] == "seurat" else "with scanpy.pp.calculate_qc_metrics")
        txt = (f"For each cell, the number of detected genes, total counts and the percentages of counts from mitochondrial, ribosomal and "
               f"hemoglobin genes were computed {eng}.")
        if g["mode"] == "mad":
            txt += (f" Outlier cells were removed using median absolute deviations (MADs) {cite('heumos')}: cells more than {_g(g['nmads'])} MADs "
                    "from the median of log-transformed total counts or detected genes, and cells more than "
                    f"{_g(g['nmads_mt'])} MADs above the median mitochondrial percentage (capped at {_g(g['max_pct_mt'])}%), were removed"
                    + (", with thresholds computed separately for each sample" if g.get("per_sample") and prm["data"].get("sample_key") else "") + ".")
        else:
            lim = [f"fewer than {_n(g['min_genes'])} detected genes" if g.get("min_genes") else "",
                   f"more than {_n(g['max_genes'])} detected genes" if g.get("max_genes") else "",
                   f"fewer than {_n(g['min_counts'])} total counts" if g.get("min_counts") else "",
                   f"more than {_n(g['max_counts'])} total counts" if g.get("max_counts") else "",
                   f"more than {_g(g['max_pct_mt'])}% mitochondrial counts"]
            txt += f" Cells with {_join(lim)} were removed."
        if g["mode"] == "mad" and g.get("min_genes"):
            txt += f" Cells with fewer than {_n(g['min_genes'])} detected genes were also removed."
        if float(g.get("max_pct_hb", 100)) < 100:
            txt += f" Cells with more than {_g(g['max_pct_hb'])}% hemoglobin counts were removed."
        if g.get("min_cells"):
            txt += f" Genes detected in fewer than {_n(g['min_cells'])} cells were excluded."
        if d.get("n_cells") and not d.get("inherited"):
            txt += f" After quality control, {_n(d['n_cells'])} cells and {_n(d.get('n_genes', 0))} genes remained."
        sections.append(("Quality control", txt))

    # --- ambient RNA and doublets
    if "doublets" in done:
        d, g = done["doublets"], prm["doublets"]
        parts = []
        amb = g.get("ambient")
        if amb == "soupx":
            parts.append(f"Ambient RNA contamination was estimated and removed with {pkg('SoupX')} {cite('soupx')}, using the unfiltered (raw) droplet matrix.")
        elif amb == "decontx":
            parts.append(f"Ambient RNA contamination was removed with decontX from the {pkg('celda')} R package {cite('decontx')}.")
        elif amb == "cellbender":
            parts.append(f"Ambient RNA and background noise were removed with CellBender remove-background {cite('cellbender')}, using the unfiltered droplet matrix.")
        dm = g.get("doublet_method")
        if dm in ("scrublet", "scdblfinder"):
            tool = (f"Scrublet {cite('scrublet')} as implemented in Scanpy (scanpy.pp.scrublet)" if dm == "scrublet"
                    else f"{pkg('scDblFinder')} {cite('scdblfinder')}")
            per = " separately for each sample" if prm["data"].get("sample_key") else ""
            parts.append(f"Doublets were predicted{per} with {tool}, with an expected doublet rate of {_g(g['expected_rate'])}; predicted doublets were "
                         + ("removed" + (f" ({_n(d['doublets'])} cells)" if isinstance(d.get("doublets"), (int, float)) and not d.get("inherited") else "") + "."
                            if g.get("remove") else "flagged in the cell metadata but kept."))
        if parts:
            sections.append(("Ambient RNA and doublet removal", " ".join(parts)))

    # --- normalization and HVGs
    if "normalize" in done:
        g = prm["normalize"]; meth = g["method"]
        excl = {"mt": "mitochondrial", "ribo": "ribosomal", "hb": "hemoglobin", "cc": "cell-cycle"}
        ex = [excl[x] for x in (g.get("exclude") or []) if x in excl]
        if meth == "sct":
            txt = (f"Counts were normalized and variance-stabilized with SCTransform v2 {cite('sct')} in {pkg('Seurat')}"
                   + (f" using {pkg('glmGamPoi')} {cite('glmgampoi')}" if "glmGamPoi" in used_r else "")
                   + f", which also selected the {_n(g['n_top_genes'])} most variable genes.")
        else:
            if meth == "log1p":
                ts = g.get("target_sum") or 0
                txt = (f"Counts were normalized to {_n(ts)} counts per cell" if ts else "Counts were normalized to the median total counts per cell")
                txt += " (scanpy.pp.normalize_total) and log-transformed as ln(x + 1) (scanpy.pp.log1p)."
            elif meth == "pearson":
                txt = f"Counts were normalized with analytic Pearson residuals {cite('pearson')} (scanpy.experimental.pp.normalize_pearson_residuals)."
            else:
                txt = f"Cell size factors were estimated with the pooling method of {pkg('scran')} {cite('scran')}; counts were divided by the size factors and log-transformed as ln(x + 1)."
            hv = "pearson_residuals" if meth == "pearson" else g.get("hvg_flavor")
            hvt = {"seurat_v3": lambda: f"the seurat_v3 method on raw counts {cite('seurat3')} (scanpy.pp.highly_variable_genes, flavor 'seurat_v3')",
                   "seurat": lambda: f"the dispersion-based method of Seurat {cite('seurat1')} (scanpy.pp.highly_variable_genes, flavor 'seurat') on log-normalized data",
                   "cell_ranger": lambda: f"the Cell Ranger dispersion method {cite('cellranger')} (scanpy.pp.highly_variable_genes, flavor 'cell_ranger')",
                   "pearson_residuals": lambda: f"analytic Pearson residual variance {cite('pearson')}",
                   "deviance": lambda: f"binomial deviance on raw counts {cite('deviance')}",
                   "scran": lambda: f"the variance decomposition of scran modelGeneVar {cite('scran')}"}.get(hv, lambda: str(hv))()
            txt += (f" The {_n(g['n_top_genes'])} most highly variable genes were selected with {hvt}"
                    + (", computed within each sample and combined across samples (batch_key)" if g.get("batch_aware") and prm["data"].get("sample_key") else "") + ".")
        if ex:
            txt += f" {_join(ex).capitalize()} genes were excluded from the variable genes."
        sections.append(("Normalization and feature selection", txt))

    # --- cell cycle (runs before PCA is used downstream when regressing)
    cc_txt = ""
    if "cellcycle" in done:
        g = prm["cellcycle"]
        if g.get("score"):
            cc_txt = (f"S-phase and G2/M scores were computed with scanpy.tl.score_genes_cell_cycle using published S and G2/M gene lists {cite('tirosh')}, "
                      "and each cell was assigned a phase (G1, S or G2/M).")
        reg = g.get("regress") or []
        if reg:
            names = {"cc": "the S and G2/M scores", "cc_diff": "the difference between the S and G2/M scores", "total_counts": "total counts",
                     "pct_counts_mt": "the mitochondrial percentage"}
            cc_txt += (f" {_join([names.get(x, x) for x in reg]).capitalize()} {'was' if len(reg) == 1 else 'were'} regressed out of the scaled variable "
                       "genes by linear regression (scanpy.pp.regress_out) before principal component analysis, neighbor graph and embedding were recomputed.")

    # --- PCA, neighbors, embedding
    if "reduce" in done:
        d, g = done["reduce"], prm["reduce"]
        npcs = d.get("n_pcs") or g.get("n_pcs")
        emb = g.get("embedding") or "umap"
        seed = g.get("seed")
        if g["engine"] == "seurat":
            txt = (f"Variable genes were scaled (Seurat ScaleData) and principal component analysis (PCA) was run with Seurat RunPCA "
                   f"({g['n_pcs_compute']} components computed); the first {npcs} components were used.")
        else:
            txt = ((f"Variable genes were scaled to zero mean and unit variance and clipped at a value of 10 (scanpy.pp.scale). " if g.get("scale") else "")
                   + f"PCA was computed on the variable genes (scanpy.pp.pca, {g['n_pcs_compute']} components), and the first {npcs} components were used")
            txt += (", the number chosen from the explained variance (the first component adding less than 0.1% variance, or 90% of the cumulative variance of the top 50)."
                    if not g.get("n_pcs") else ".")
        if g.get("basis") == "scvi":
            txt += (f" A latent space learned by scVI {cite('scvi', 'scvitools')} ({pkg('scvi-tools')}, {g['basis_latent']} latent dimensions, trained on raw counts of the "
                    "variable genes" + (f", with '{g['basis_batch']}' as the batch covariate" if g.get("basis_batch") else "") + ") was used instead of the PCA "
                    "for the neighbor graph and the two-dimensional embedding.")
        basis = "scVI latent space" if g.get("basis") == "scvi" else "principal components"
        txt += (f" A k-nearest-neighbor graph (k = {g['n_neighbors']}) was built on the {basis} with scanpy.pp.neighbors (UMAP connectivities, {pkg('pynndescent')})."
                if g["engine"] != "seurat" else f" A nearest-neighbor graph (k = {g['n_neighbors']}) was built on the {basis}.")
        if emb == "umap":
            txt += (f" Cells were embedded in two dimensions with UMAP {cite('umap')} ({pkg('umap-learn')}; scanpy.tl.umap, min_dist {_g(g['min_dist'])}, "
                    f"spread {_g(g['spread'])}, random seed {seed})." if g["engine"] != "seurat" else f" Cells were embedded in two dimensions with UMAP {cite('umap')} (Seurat RunUMAP).")
        elif emb == "pacmap":
            txt += f" Cells were embedded in two dimensions with PaCMAP {cite('pacmap')} ({pkg('pacmap')}; 10 neighbors, mid-near ratio 0.5, far-pair ratio 2, random seed {seed})."
        else:
            txt += f" Cells were embedded in two dimensions with TriMAP {cite('trimap')} ({pkg('trimap')}; 12 inliers, 4 outliers, 3 random triplets, random seed {seed})."
        txt += " The two-dimensional embedding was used for visualization only."
        sections.append(("Dimensionality reduction", txt))
    if cc_txt:
        sections.append(("Cell-cycle scoring", cc_txt))

    # --- integration
    if "integrate" in done:
        d, g = done["integrate"], prm["integrate"]
        ms = [x for x in (g.get("methods") or []) if x != "scanvi" or g.get("scanvi_labels")]
        bk = g.get("batch_key") or prm["data"].get("sample_key") or "sample"
        desc = {"harmony": lambda: f"Harmony {cite('harmony')} ({pkg('harmonypy')}) on the principal components",
                "harmony_r": lambda: f"Harmony {cite('harmony')} in Seurat ({pkg('harmony', 'harmony R package')})",
                "scvi": lambda: f"scVI {cite('scvi', 'scvitools')} ({pkg('scvi-tools')}; {g.get('scvi_latent', 30)} latent dimensions, raw counts of the variable genes"
                        + (f", at most {g['scvi_epochs']} epochs" if g.get("scvi_epochs") else "") + ")",
                "scanvi": lambda: f"scANVI {cite('scanvi')} (initialized from the scVI model, {g.get('scanvi_epochs', 20)} epochs, with cell labels from '{g.get('scanvi_labels')}')",
                "scanorama": lambda: f"Scanorama {cite('scanorama')} ({pkg('scanorama')})",
                "fastmnn": lambda: f"FastMNN {cite('fastmnn')} ({pkg('batchelor')})",
                "seurat_rpca": lambda: f"reciprocal PCA (RPCA) integration in Seurat {cite('seurat3', 'seurat5')} (IntegrateLayers)",
                "seurat_cca": lambda: f"canonical correlation analysis (CCA) integration in Seurat {cite('seurat3', 'seurat5')} (IntegrateLayers)",
                "bbknn": lambda: f"BBKNN {cite('bbknn')} ({pkg('bbknn')}), which builds a batch-balanced neighbor graph"}
        if ms:
            txt = f"To correct differences between batches ('{bk}' column), the data were integrated with {_join([desc[x]() if x in desc else x for x in ms])}."
            if g.get("benchmark"):
                txt += (f" Integration results were compared with the unintegrated PCA using the scIB metrics {cite('scib')} ({pkg('scib-metrics')}), which score "
                        "batch-effect removal and conservation of biological variation"
                        + (f" (biological labels from the '{g['label_key']}' column)" if g.get("label_key") else " (with a Leiden clustering of the unintegrated data as reference labels)") + ".")
            used = d.get("used") or g.get("use")
            lab = dict((str(a_), b_) for a_, b_ in next(f for f in S.STEP["integrate"]["fields"] if f["key"] == "use")["choices"])
            if used and used != "best":
                txt += f" The {lab.get(used, used)} {'graph' if used == 'X_bbknn' else 'embedding'} was used for clustering" + (" (the highest scIB total score)." if g.get("use") == "best" else ".")
            sections.append(("Batch integration", txt))

    # --- clustering
    if "cluster" in done:
        d, g = done["cluster"], prm["cluster"]
        cm = g.get("method") or "leiden"
        integ = done.get("integrate", {}).get("used")
        on = "the integrated embedding" if integ and integ not in ("X_pca", "best") else "the neighbor graph"
        if cm in ("leiden", "louvain"):
            if g["engine"] == "seurat":
                algo = f"the Louvain algorithm {cite('louvain')} in Seurat FindClusters"
            elif cm == "leiden":
                algo = f"the Leiden algorithm {cite('leiden')} (scanpy.tl.leiden, igraph implementation, {pkg('python-igraph')}, 2 iterations)"
            else:
                algo = f"the Louvain algorithm {cite('louvain')} (igraph community_multilevel, {pkg('python-igraph')})"
            txt = (f"Cells were clustered on {'the neighbor graph' if on == 'the neighbor graph' else 'the neighbor graph of the integrated embedding'} with {algo}, "
                   f"over resolutions {_g(g['res_min'])} to {_g(g['res_max'])} in steps of {_g(g['res_step'])} (random seed {g.get('seed', 0)}). "
                   f"For each resolution, the silhouette width {cite('silhouette')} was computed on a random sample of up to 6,000 cells, and the adjusted "
                   f"Rand index (ARI) {cite('ari')} between consecutive resolutions measured cluster stability ({pkg('scikit-learn')}). ")
            if g.get("resolution"):
                txt += f"A resolution of {_g(d.get('resolution', g['resolution']))} was used"
            else:
                txt += (f"The resolution was chosen as the most stable one (highest mean ARI with the neighbouring resolutions, among resolutions giving at least "
                        f"three clusters and no cluster under 10 cells; near-ties broken by the higher silhouette): {_g(d.get('resolution'))}")
            txt += f", giving {d.get('n_clusters')} clusters." if d.get("n_clusters") else "."
        elif cm == "kmeans":
            mini = {"yes": True, "no": False}.get(g.get("kmeans_mini"), str(d.get("settings") or "").startswith("MiniBatch"))
            txt = (f"Cells were clustered by {'MiniBatch k-means' if mini else 'k-means (10 initializations)'} {cite('sklearn')} ({pkg('scikit-learn')}) "
                   f"with k = {g['k']} on {'the integrated embedding' if on != 'the neighbor graph' else 'the principal components'} (random seed {g.get('seed', 0)}).")
        elif cm == "hclust":
            cut = float(g.get("hclust_cut") or 0)
            txt = (f"Cells were clustered by agglomerative hierarchical clustering with Ward linkage {cite('sklearn')} ({pkg('scikit-learn')}), "
                   + (f"cutting the tree at a distance of {cut:g}" if cut > 0 else f"into k = {g['k']} clusters") + ".")
        else:
            txt = (f"Cells were clustered with HDBSCAN {cite('hdbscan')} ({pkg('scikit-learn')}; minimum cluster size {g['min_cluster_size']}"
                   + (f", minimum samples {g['min_samples']}" if g.get("min_samples") else "") + "); cells assigned to no cluster were labelled 'unassigned'.")
        if cm in ("kmeans", "hclust", "hdbscan"):
            if d.get("silhouette") is not None:
                txt += f" Cluster separation was summarized by the silhouette width {cite('silhouette')}."
            if d.get("n_clusters"):
                txt += f" This gave {d['n_clusters']} clusters."
        sections.append(("Clustering", txt))

    # --- markers / differential expression
    stat = []
    if "markers" in done:
        g = prm["markers"]
        gb = g.get("groupby") or "cluster"
        if g["method"] == "seurat":
            txt = (f"Marker genes of each group in the '{gb}' column were found by comparing the cells of the group with all other cells using Seurat "
                   "FindAllMarkers (two-sided Wilcoxon rank-sum test on log-normalized expression); p-values were adjusted for multiple testing with the "
                   "Bonferroni correction over all genes.")
            stat.append("Marker genes were tested with two-sided Wilcoxon rank-sum tests (Seurat FindAllMarkers), with Bonferroni-adjusted p-values")
        else:
            tn = TEST_NAMES.get(g["method"], g["method"])
            txt = (f"Marker genes of each group in the '{gb}' column were found by comparing the cells of the group with all other cells using "
                   f"scanpy.tl.rank_genes_groups with {tn}" + (f" {cite('logreg')}" if g["method"] == "logreg" else "") + " on log-normalized expression")
            if g["method"] != "logreg":
                txt += f"; p-values were adjusted for multiple testing with the Benjamini–Hochberg false discovery rate procedure {cite('bh')}."
                stat.append(f"Marker genes were tested with {tn} (one group against all other cells), with Benjamini–Hochberg adjusted p-values {cite('bh')}")
            else:
                txt += "; genes were ranked by their regression coefficients (this test gives no p-values)."
                stat.append("Marker genes were ranked by logistic-regression coefficients (no p-values)")
        filt = [f"a log2 fold change of at least {_g(g['min_logfc'])}", f"expression in at least {_g(100 * float(g['min_pct']))}% of the cells of the group"]
        if g["method"] != "logreg":
            filt.append(f"an adjusted p-value of at most {_g(g['max_padj'])}")
        txt += (f" Genes were kept as markers with {_join(filt)}" + ("; only up-regulated genes were reported." if g.get("only_pos") else "; up- and down-regulated genes were reported.")
                + " Groups with fewer than three cells were not tested. Marker genes are reported per cluster; no cell types were assigned by the software.")
        sections.append(("Marker genes and differential expression", txt))

    if p.branches and not p.branch:
        sections.append(("Subclustering", f"Selected groups of cells were analysed again as separate subsets ({', '.join(p.branches)}): starting from their raw counts, "
                                          "normalization, variable genes, dimensionality reduction, integration and clustering were repeated on each subset alone. "
                                          "Their methods are written in the Methods file of each subset."))

    # --- statistics
    st = []
    if "cluster" in done and prm["cluster"].get("method", "leiden") in ("leiden", "louvain"):
        st.append(f"Clustering resolutions were compared with silhouette widths {cite('silhouette')} and adjusted Rand indices {cite('ari')}")
    st += stat
    if "integrate" in done and prm["integrate"].get("benchmark"):
        st.append(f"Integration methods were scored with the scIB metrics {cite('scib')}")
    seeds = sorted({str(prm[k].get("seed")) for k in ("reduce", "cluster") if k in done and prm[k].get("seed") is not None})
    txt = (". ".join(st) + "." if st else "")
    if seeds:
        txt += f" Random seeds were fixed ({', '.join(seeds)}) for the embedding and clustering so that results can be reproduced."
    txt += " Exact package versions are listed above and in the Package report."
    sections.append(("Statistical analysis", txt.strip()))

    return dict(title="Methods", sections=sections, references=cite.references(), ref_keys=list(cite.order), generated=time.strftime("%Y-%m-%d %H:%M"),
                project=p.name, version=__version__)


def text(p, log=None):
    """The Methods as plain text (headings, paragraphs and references), for a preview."""
    w = write(p, log=log)
    out = [w["title"], ""]
    for h, t in w["sections"]:
        out += [h, plain(t), ""]
    if w["references"]:
        out.append("References")
        out += [f"{i}. {r}" for i, r in enumerate(w["references"], 1)]
    return "\n".join(out)


# ---------------------------------------------------------------------------------------------------- files
def build(p, fmt="docx", out=None, log=None):
    fmt = fmt.lower().lstrip(".")
    if fmt not in ("docx", "pptx"):
        raise ValueError("Format must be docx or pptx")
    mod = "docx" if fmt == "docx" else "pptx"
    if importlib.util.find_spec(mod) is None:
        raise RuntimeError(f"python-{mod} is not installed. Install it from the 'Packages in this machine' list.")
    log = log or (p.log if p is not None else print)
    log("Methods: collecting package versions and settings")
    w = write(p, log=log)
    from ..project import slug
    name = slug(p.name) if p is not None else "ursoumap"
    if out is None:
        base = (p.outdir if p is not None else Path.home() / "ursoumap_out") / "report"
        base.mkdir(parents=True, exist_ok=True)
        out = base / f"{name}_methods.{fmt}"
    out = Path(out); out.parent.mkdir(parents=True, exist_ok=True)
    (_docx if fmt == "docx" else _pptx)(w, out)
    if fmt == "docx" and w.get("ref_keys"):   # the same references as a library file for EndNote / Zotero / Mendeley
        out.with_name(out.stem + "_references.ris").write_text(ris(w["ref_keys"]), encoding="utf-8")
    log(f"Methods → {out}")
    return str(out)


def _docx(w, out):
    from docx import Document
    from docx.oxml.ns import qn
    from docx.shared import Pt, RGBColor, Cm

    BLACK = RGBColor(0, 0, 0)
    doc = Document()
    sec = doc.sections[0]
    sec.left_margin = sec.right_margin = Cm(2.2); sec.top_margin = sec.bottom_margin = Cm(2.0)
    for sn in ("Normal", "Heading 1", "Heading 2", "Title"):   # every style in Arial, black (Word's own heading styles are blue)
        try:
            st = doc.styles[sn]
        except KeyError:
            continue
        st.font.name = "Arial"; st.font.color.rgb = BLACK
        rpr = st.element.get_or_add_rPr(); rpr.get_or_add_rFonts().set(qn("w:eastAsia"), "Arial"); rpr.get_or_add_rFonts().set(qn("w:ascii"), "Arial")
        rpr.get_or_add_rFonts().set(qn("w:hAnsi"), "Arial")
    doc.styles["Normal"].font.size = Pt(11)

    def run(par, txt, bold=False, size=None):
        r = par.add_run(txt); r.bold = bold; r.font.name = "Arial"; r.font.color.rgb = BLACK
        r._element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), "Arial")
        if size:
            r.font.size = Pt(size)
        return r

    from docx.oxml import OxmlElement
    rec = {k: i for i, k in enumerate(w.get("ref_keys") or [], 1)}

    def fld(par, kind):
        r = par.add_run(); c = OxmlElement("w:fldChar"); c.set(qn("w:fldCharType"), kind); r._element.append(c)

    def instr(par, code):
        for i in range(0, len(code), 240):   # long field codes in several pieces, as EndNote writes them
            r = par.add_run(); t = OxmlElement("w:instrText"); t.set(qn("xml:space"), "preserve"); t.text = code[i:i + 240]; r._element.append(t)

    def field(par, code, shown):
        fld(par, "begin"); instr(par, code); fld(par, "separate")
        for t in shown:
            run(par, t)
        fld(par, "end")

    h = doc.add_paragraph(); run(h, w["title"], True, 14); h.paragraph_format.space_after = Pt(8)
    for head, body in w["sections"]:
        q = doc.add_paragraph(); q.paragraph_format.space_after = Pt(4); q.paragraph_format.keep_with_next = True
        run(q, head, True, 11)
        b = doc.add_paragraph(); b.paragraph_format.space_after = Pt(10); b.paragraph_format.line_spacing = 1.15
        pos = 0
        for m in CITE_RE.finditer(body):   # text, then each citation as an EndNote field (shows the formatted citation until EndNote updates it)
            run(b, body[pos:m.start()])
            keys = m.group(1).split(",")
            field(b, " ADDIN EN.CITE " + _endnote_xml(keys, rec) + " ", [cite_text(keys)])
            pos = m.end()
        run(b, body[pos:])
    if w["references"]:
        q = doc.add_paragraph(); q.paragraph_format.space_before = Pt(8); q.paragraph_format.space_after = Pt(4); run(q, "References", True, 12)
        paras = []
        for i, r in enumerate(w["references"], 1):
            b = doc.add_paragraph(); b.paragraph_format.space_after = Pt(3)
            b.paragraph_format.left_indent = Cm(0.7); b.paragraph_format.first_line_indent = Cm(-0.7)
            paras.append((b, f"{i}.\t{r}"))
        # the whole list is EndNote's bibliography field: "Update Citations and Bibliography" rewrites it in the journal's style
        first, last = paras[0][0], paras[-1][0]
        fld(first, "begin"); instr(first, " ADDIN EN.REFLIST "); fld(first, "separate")
        for b, t in paras:
            run(b, t, size=9.5)
        fld(last, "end")
    doc.core_properties.title = "Methods" + (f": {w.get('project')}" if w.get("project") else "")
    doc.core_properties.author = f"ursoUMAP {__version__}"
    doc.save(str(out))


def _chunks(text_, limit):
    """Split a paragraph at sentence ends into pieces of at most about `limit` characters."""
    import re
    sents = re.split(r"(?<=[.;])\s+(?=[A-Z(])", text_)
    out, cur = [], ""
    for s in sents:
        if cur and len(cur) + len(s) + 1 > limit:
            out.append(cur); cur = s
        else:
            cur = f"{cur} {s}".strip()
    if cur:
        out.append(cur)
    return out


def _pptx(w, out):
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.util import Inches, Pt

    BLACK = RGBColor(0, 0, 0)
    prs = Presentation(); prs.slide_width = Inches(13.333); prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]
    L, T, W, H = Inches(0.7), Inches(0.5), Inches(11.9), Inches(6.5)

    def slide(title, paras, size=16, gap=8):
        s = prs.slides.add_slide(blank)
        tb = s.shapes.add_textbox(L, T, W, Inches(0.8)); tf = tb.text_frame; tf.word_wrap = True
        r = tf.paragraphs[0].add_run(); r.text = title; r.font.size = Pt(28); r.font.bold = True; r.font.name = "Arial"; r.font.color.rgb = BLACK
        tb = s.shapes.add_textbox(L, T + Inches(1.0), W, H - Inches(1.0)); tf = tb.text_frame; tf.word_wrap = True
        for i, (txt, bold) in enumerate(paras):
            para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            para.space_after = Pt(gap)
            r = para.add_run(); r.text = txt; r.font.size = Pt(size); r.font.bold = bold; r.font.name = "Arial"; r.font.color.rgb = BLACK
        return s

    s = prs.slides.add_slide(blank)   # title slide
    tb = s.shapes.add_textbox(L, Inches(2.6), W, Inches(2.0)); tf = tb.text_frame; tf.word_wrap = True
    for i, (txt, size, bold) in enumerate([(w["title"], 40, True), (w.get("project") or "", 20, False),
                                            (f"Written by ursoUMAP {w.get('version', __version__)} · {w['generated']}", 14, False)]):
        para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        r = para.add_run(); r.text = txt; r.font.size = Pt(size); r.font.bold = bold; r.font.name = "Arial"; r.font.color.rgb = BLACK
    # one slide per section; a long section continues on the next slide
    for head, body in w["sections"]:
        parts = _chunks(plain(body), 900)
        for i, part in enumerate(parts):
            slide(head + (" (continued)" if i else ""), [(part, False)], 18)
    refs = w["references"]
    for i in range(0, len(refs), 9):
        slide("References" + (" (continued)" if i else ""), [(f"{j}. {r}", False) for j, r in enumerate(refs[i:i + 9], i + 1)], 12, 4)
    prs.core_properties.title = "Methods" + (f": {w.get('project')}" if w.get("project") else "")
    prs.save(str(out))
