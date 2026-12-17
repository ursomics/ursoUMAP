"""Desktop app smoke test: every page builds on a finished project (offscreen, skipped without PySide6)."""
import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6.QtWidgets", exc_type=ImportError)


def test_pages_build(project):
    import copy, time
    from PySide6.QtWidgets import QApplication
    from ursoumap.qt import app as A
    qa = QApplication.instance() or QApplication([])
    m = A.Main()
    m.p = m.root = project
    m.style = copy.deepcopy(project.style)
    for pg in A.PAGES:
        m.go(pg["key"])
        t = time.time()
        while time.time() - t < 0.3:
            qa.processEvents()
    assert m.nav.count() + m.nav_tools.count() == len(A.PAGES) == 12 and m.nav.count() == 9


def test_report_page_has_methods_card(project):
    from PySide6.QtWidgets import QApplication, QPushButton
    from ursoumap.qt import app as A
    qa = QApplication.instance() or QApplication([])
    m = A.Main()
    m.p = m.root = project
    m.go("report"); qa.processEvents()
    names = [b.text() for b in m.findChildren(QPushButton)]
    assert "Methods (.docx)" in names and "Methods (.pptx)" in names
    assert names.index("Methods (.docx)") < names.index("Package report (.docx)")
