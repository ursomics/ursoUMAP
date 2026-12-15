import json

import pytest

from ursoumap.cli import main


def test_cli_options(capsys):
    main(["options", "qc"])
    assert "max_pct_mt" in capsys.readouterr().out


def test_web_api(project):
    from ursoumap.web.server import create_app
    app = create_app()
    c = app.test_client()
    assert c.get("/").status_code == 200
    r = c.post("/api/project/open", json={"path": str(project.outdir)})
    assert r.status_code == 200, r.data
    st = c.get("/api/state").get_json()
    assert st
    r = c.post("/api/plot/preview", json={"kind": "embedding", "args": {"color": "leiden"}, "style": {"dpi": 60}})
    assert r.status_code == 200
