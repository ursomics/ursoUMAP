"""Cell metadata edits: rename, delete, map values, barcode part, import; saved and re-applied on reload."""
import anndata as ad
import numpy as np
import pandas as pd
import pytest

from ursoumap import meta as M


def small():
    a = ad.AnnData(np.zeros((6, 2), dtype=np.float32))
    a.obs_names = [f"AAAC{i}-{1 + i % 2}" for i in range(6)]
    a.obs["sample"] = ["s1", "s2", "s1", "s2", "s3", "s3"]
    return a


def test_apply_ops(tmp_path):
    a = small()
    M.apply(a, dict(kind="barcode", column="lane", sep="-", part="last"))
    assert list(a.obs["lane"].astype(str)) == ["1", "2", "1", "2", "1", "2"]
    M.apply(a, dict(kind="map", source="sample", column="condition", map={"s1": "ctrl", "s2": "ctrl", "s3": "treated"}))
    assert a.obs["condition"].value_counts().to_dict() == {"ctrl": 4, "treated": 2}
    M.apply(a, dict(kind="rename", old="sample", new="donor"))
    M.apply(a, dict(kind="rename", old="sample", new="donor"))   # safe to replay
    assert "donor" in a.obs and "sample" not in a.obs
    f = tmp_path / "m.csv"
    pd.DataFrame(dict(donor=["s1", "s2"], age=["30", "40"])).to_csv(f, index=False)
    M.apply(a, dict(kind="import", table=str(f)))
    assert list(a.obs["age"].astype(str)) == ["30", "40", "30", "40", "NA", "NA"]
    g = tmp_path / "b.tsv"
    pd.DataFrame(dict(barcode=list(a.obs_names[:3]), qc=["ok", "bad", "ok"])).to_csv(g, sep="\t", index=False)
    M.apply(a, dict(kind="import", table=str(g)))
    assert list(a.obs["qc"].astype(str))[:4] == ["ok", "bad", "ok", "NA"]
    M.apply(a, dict(kind="delete", column="qc"))
    assert "qc" not in a.obs
    with pytest.raises(ValueError):
        M.apply(a, dict(kind="rename", old="donor", new="age"))


def test_project_edits_replay(tmp_path, demo_h5ad):
    from ursoumap.project import Project
    p = Project(tmp_path / "out"); p.params["data"]["path"] = str(demo_h5ad)
    p.run_step("data")
    sk = p.params["data"]["sample_key"]; assert sk
    p.meta_edit(dict(kind="rename", old=sk, new="donor"))
    assert p.params["data"]["sample_key"] == "donor"
    vals = [v["name"] for v in p.meta_values("donor")]
    p.meta_edit(dict(kind="map", source="donor", column="condition", map={vals[0]: "ctrl"}))
    q = Project.load(tmp_path / "out")
    assert len(q.meta_ops) == 2 and "condition" in q.adata.obs
    q.run_step("data")   # re-reads the file: edits are applied again
    assert "donor" in q.adata.obs and "condition" in q.adata.obs and sk not in q.adata.obs


def test_inspect_before_run(tmp_path, demo_h5ad):
    from ursoumap.project import Project
    p = Project(tmp_path / "out")
    info = p.inspect(demo_h5ad)
    assert info["n_cells"] > 0 and info["counts"] == "X" and info["sample_key"] == "sample" and p.adata is None
    assert "sample" in [o["name"] for o in p.obs_columns()]
    p.meta_edit(dict(kind="map", source="sample", column="group", map={"S1": "a"}))   # edited before Run
    p.params["data"]["path"] = str(demo_h5ad); p.run_step("data")
    assert "group" in p.adata.obs and p.meta_target() is p.adata
