import os
import pytest

os.environ.setdefault("MPLBACKEND", "Agg")


@pytest.fixture(scope="session")
def demo_h5ad(tmp_path_factory):
    from ursoumap.demo_data import write_demo
    p = tmp_path_factory.mktemp("data") / "demo.h5ad"
    write_demo(p, n_cells=900, n_other=600)
    return p


@pytest.fixture(scope="session")
def project(tmp_path_factory, demo_h5ad):
    """One small project run through every step (Scanpy path, Harmony, no scVI)."""
    from ursoumap.project import Project
    out = tmp_path_factory.mktemp("proj")
    p = Project(out, name="t")
    p.params["data"]["path"] = str(demo_h5ad)
    p.params["integrate"].update(methods=["harmony"], benchmark=False)
    p.params["cluster"].update(res_min=0.2, res_max=1.0, res_step=0.4)
    p.run_all()
    return p
