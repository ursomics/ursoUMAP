"""Every setting shows a short note under it (both apps read it from schema.py)."""
from ursoumap import schema as S


def test_every_setting_has_a_note():
    missing = [f"{st['key']}.{f['key']}" for st in S.STEPS for f in st["fields"] if not (f.get("help") or "").strip()]
    missing += [f"style.{f['key']}" for f in S.STYLE_FIELDS if not (f.get("help") or "").strip()]
    assert not missing, f"settings without a note: {missing}"
