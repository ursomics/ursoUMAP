"""Every setting shows a short note under it (both apps read it from schema.py)."""
from ursoumap import schema as S


def test_every_setting_has_a_note():
    missing = [f"{st['key']}.{f['key']}" for st in S.STEPS for f in st["fields"] if not (f.get("help") or "").strip()]
    missing += [f"style.{f['key']}" for f in S.STYLE_FIELDS if not (f.get("help") or "").strip()]
    assert not missing, f"settings without a note: {missing}"


def test_install_each_keeps_going(monkeypatch):
    from ursoumap import tools
    calls = []

    def fake(names, log=None):
        calls.append(names[0])
        if names[0] == "SoupX":
            raise RuntimeError("boom")
    monkeypatch.setattr(tools, "install", fake)
    res = tools.install_each(["SoupX", "decontX"], log=lambda *_: None)
    assert calls == ["SoupX", "decontX"] and res == {"SoupX": "boom", "decontX": "ok"}


def test_every_step_has_an_about_card(project):
    for st in S.STEPS:
        a = S.ABOUT[st["key"]]
        assert all(a.get(k) for k in ("inp", "act", "out", "why", "does", "check")), st["key"]
        assert set(project.about_numbers(st["key"])) == {"inp", "out"}
    assert project.about_numbers("qc")["inp"].endswith("cells")
