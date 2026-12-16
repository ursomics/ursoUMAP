"""New integration methods: Scanorama, BBKNN (graph only, partial scIB) and scANVI (needs a label column)."""
import pytest


def test_scanorama_bbknn_and_scanvi_skip(tmp_path, demo_h5ad):
    pytest.importorskip("scanorama")
    pytest.importorskip("bbknn")
    from ursoumap.project import Project
    p = Project(tmp_path / "p", name="m")
    p.params["data"]["path"] = str(demo_h5ad)
    p.params["integrate"].update(methods=["harmony", "scanorama", "bbknn", "scanvi"], scanvi_labels="", benchmark=True)
    p.run_all(["data", "qc", "doublets", "normalize", "reduce", "cellcycle", "integrate"])
    a = p.adata
    assert "X_scanorama" in a.obsm and "X_harmony" in a.obsm and "X_umap_bbknn" in a.obsm
    assert "X_scANVI" not in a.obsm                      # no label column: skipped, labels are never invented
    assert any("scANVI" in l and "skip" in l.lower() for l in p.log_lines)
    used = p.done["integrate"].get("used")
    assert used != "X_bbknn"                             # graph-only BBKNN is never the automatic choice
