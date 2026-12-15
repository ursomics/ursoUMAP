"""Unit tests that need no pipeline run."""
import numpy as np
import pandas as pd
import pytest

from ursoumap import schema as S
from ursoumap.genes import cell_cycle_genes, flags, guess_species
from ursoumap.steps.cluster import suggest_resolution
from ursoumap.steps.core import suggest_pcs


def test_schema_defaults_and_coerce():
    d = S.all_defaults()
    assert set(S.STEP_KEYS) <= set(d)
    assert len(S.STEP_KEYS) == 9
    v = S.coerce("qc", {"max_pct_mt": "15"})
    assert v["max_pct_mt"] == 15.0
    st = S.coerce_style({"dpi": "150", "point_size": "3"})
    assert st["dpi"] == 150


def test_species_and_flags():
    human = ["MT-CO1", "RPL3", "HBB", "CD3E", "MKI67"]
    assert guess_species(human) == "human"
    assert guess_species(["mt-Co1", "Rpl3", "Cd3e", "Mki67"]) == "mouse"
    f = flags(pd.Index(human), "human")
    mt, ribo, hb = f
    assert mt[0] and ribo[1] and hb[2] and not mt[3]


def test_flags_without_mt_prefix():
    pig = ["COX1", "ND4L", "CYTB", "RPL3", "HBB", "CD3E"]        # mito genes without "MT-" (pig / cow / macaque annotations)
    mt, ribo, hb = flags(pd.Index(pig), "pig")
    assert mt[:3].all() and not mt[3:].any() and ribo[3] and hb[4]
    fish = ["mt-co1", "rpl3", "hbaa1", "hbba2", "cd4-1"]
    mt, ribo, hb = flags(pd.Index(fish), "zebrafish")
    assert mt[0] and ribo[1] and hb[2] and hb[3] and not hb[4]
    assert flags(pd.Index(["mt:CoI", "RpL32"]), "fly")[0][0]


def test_cell_cycle_genes_found():
    s, g2m = cell_cycle_genes(pd.Index(["PCNA", "MCM5", "TOP2A", "MKI67", "CD3E"]), "human")
    assert "PCNA" in s and "TOP2A" in g2m


def test_suggest_pcs_elbow():
    vr = np.r_[np.linspace(0.2, 0.01, 12), np.full(38, 0.0005)]
    k = suggest_pcs(vr / vr.sum())
    assert 10 <= k <= 15


def test_suggest_resolution_prefers_stable():
    df = pd.DataFrame(dict(resolution=[0.2, 0.4, 0.6, 0.8], n_clusters=[2, 5, 5, 9], tiny_clusters=[0, 0, 0, 2],
                           silhouette=[0.9, 0.6, 0.62, 0.7], ari_prev=[np.nan, 0.5, 0.95, 0.6], ari_next=[0.5, 0.95, 0.6, np.nan]))
    assert suggest_resolution(df) in (0.4, 0.6)


def test_demo_data_shape():
    from ursoumap.demo_data import make
    a = make(n_cells=300, n_other=200)
    assert a.n_obs == 300 and "sample" in a.obs and "true_type" in a.obs
    assert np.issubdtype(a.X.dtype, np.integer) or float(a.X.max()) == int(a.X.max())
