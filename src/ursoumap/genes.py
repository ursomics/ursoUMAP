"""Gene sets: mitochondrial / ribosomal / hemoglobin flags, cell-cycle genes (Tirosh et al. 2016, with Seurat's 2019 renames)."""
from __future__ import annotations
import re
import numpy as np

S_GENES = ["MCM5", "PCNA", "TYMS", "FEN1", "MCM2", "MCM4", "RRM1", "UNG", "GINS2", "MCM6", "CDCA7", "DTL", "PRIM1", "UHRF1", "MLF1IP",
           "CENPU", "HELLS", "RFC2", "RPA2", "NASP", "RAD51AP1", "GMNN", "WDR76", "SLBP", "CCNE2", "UBR7", "POLD3", "MSH2", "ATAD2",
           "RAD51", "RRM2", "CDC45", "CDC6", "EXO1", "TIPIN", "DSCC1", "BLM", "CASP8AP2", "USP1", "CLSPN", "POLA1", "CHAF1B", "BRIP1", "E2F8"]
G2M_GENES = ["HMGB2", "CDK1", "NUSAP1", "UBE2C", "BIRC5", "TPX2", "TOP2A", "NDC80", "CKS2", "NUF2", "CKS1B", "MKI67", "TMPO", "CENPF",
             "TACC3", "FAM64A", "PIMREG", "SMC4", "CCNB2", "CKAP2L", "CKAP2", "AURKB", "BUB1", "KIF11", "ANP32E", "TUBB4B", "GTSE1",
             "KIF20B", "HJURP", "CDCA3", "HN1", "JPT1", "CDC20", "TTK", "CDC25C", "KIF2C", "RANGAP1", "NCAPD2", "DLGAP5", "CDCA2",
             "CDCA8", "ECT2", "KIF23", "HMMR", "AURKA", "PSRC1", "ANLN", "LBR", "CKAP5", "CENPE", "CTCF", "NEK2", "G2E3", "GAS2L3",
             "CBX5", "CENPA"]


def guess_species(names) -> str:
    names = [str(n) for n in list(names)[:5000]]
    if not names:
        return "other"
    upper = sum(1 for n in names if n.isupper() and any(c.isalpha() for c in n))
    title = sum(1 for n in names if len(n) > 1 and n[0].isupper() and n[1:].islower())
    if sum(n.startswith("ENSMUSG") for n in names) > len(names) / 3:
        return "mouse"
    if sum(n.startswith("ENSG") for n in names) > len(names) / 3:
        return "human"
    return "human" if upper >= title else "mouse"


# the 13 protein-coding mitochondrial genes under the names used when there is no "MT-" prefix (pig, cow, macaque, chicken
# and other Ensembl/NCBI annotations)
MITO_BARE = {"ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6", "NAD1", "NAD2", "NAD3", "NAD4", "NAD4L", "NAD5", "NAD6",
             "COX1", "COX2", "COX3", "CO1", "CO2", "CO3", "COI", "COII", "COIII", "ATP6", "ATP8", "CYTB", "COB"}


def flags(var_names, species="human", symbols=None):
    """Boolean arrays (mt, ribo, hb) for the genes. `symbols` can be another column (e.g. gene_symbols) to test instead."""
    names = np.asarray([str(x) for x in (symbols if symbols is not None else var_names)])
    up = np.char.upper(names)
    # mixed-species references (human+pig, GRCh38_ etc.) prefix gene names; strip "<species>_" / "<species>-" prefixes
    core = np.array([re.sub(r"^(GRCH38|GRCM39|MM10|HG19|SSCROFA[\d.]*|MMUL_?\d*)[_-]+", "", g) for g in up])
    mt = np.char.startswith(core, "MT-") | np.char.startswith(core, "MT_") | np.char.startswith(core, "MT:")   # MT: = Drosophila
    if not mt.any():   # no prefixed names: find the mitochondrial genes by name
        mt = np.isin(core, list(MITO_BARE))
    ribo = np.array([bool(re.match(r"^RP[SL]\d", g)) for g in core])
    # HBB, HBA1, zebrafish HBAA1 / HBBA2, and mouse names with a dash
    hb = np.array([bool(re.match(r"^HB(?!P|EGF|S1L)[A-Z]{1,2}\d{0,2}$", g)) or g in ("HBA1", "HBA2", "HBB", "HBD", "HBG1", "HBG2", "HBM", "HBQ1", "HBZ", "HBE1",
                                                                       "HBB-BS", "HBB-BT", "HBA-A1", "HBA-A2")
                   for g in core])
    return mt, ribo, hb


def cell_cycle_genes(var_names, species="human"):
    """S and G2M genes present in the data, matched by symbol case-insensitively (works for orthologs with the same symbol:
    mouse, rat, macaques, pig, cow, dog, zebrafish lower-case …)."""
    lut = {}
    for g in var_names:
        lut.setdefault(str(g).upper(), str(g))
    s = [lut[g] for g in S_GENES if g in lut]
    g2m = [lut[g] for g in G2M_GENES if g in lut]
    return s, g2m
