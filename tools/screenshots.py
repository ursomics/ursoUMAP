"""Screenshots of the desktop app for the README and the manual (docs/images), taken from a demo project.

    python tools/screenshots.py [--project DIR] [--only NAME,NAME]

Builds a demo project (every step, Harmony + scIB, standard figures, one multi-panel figure, one subset) unless --project
points at one, then opens the desktop app off screen in the light theme and saves each page, scrolled to the card the manual
talks about. The web UI image of the README (web-plot-studio.png) is taken separately with tools/screenshot_web.mjs.
"""
from __future__ import annotations
import argparse, os, sys, tempfile, time
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("MPLBACKEND", "Agg")
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "images"

# file name: (page, card to scroll to or None for the top, window size)
MANUAL = (1200, 840)
SHOTS = {
    "manual-data": ("data", None, MANUAL), "manual-data-result": ("data", "Result", MANUAL),
    "manual-qc": ("qc", None, MANUAL), "manual-qc-result": ("qc", "Result", MANUAL),
    "manual-doublets": ("doublets", None, MANUAL), "manual-doublets-result": ("doublets", "Result", MANUAL),
    "manual-normalize": ("normalize", None, MANUAL), "manual-normalize-result": ("normalize", "Result", MANUAL),
    "manual-reduce": ("reduce", None, MANUAL), "manual-reduce-result": ("reduce", "Result", MANUAL),
    "manual-cellcycle": ("cellcycle", None, MANUAL), "manual-cellcycle-result": ("cellcycle", "Result", MANUAL),
    "manual-integrate": ("integrate", None, MANUAL), "manual-integrate-result": ("integrate", "Result", MANUAL),
    "manual-cluster": ("cluster", None, MANUAL), "manual-cluster-result": ("cluster", "Result", MANUAL),
    "manual-markers": ("markers", None, MANUAL), "manual-markers-result": ("markers", "Result", MANUAL),
    "manual-report": ("report", None, MANUAL), "manual-report-panels": ("report", "Multi-panel figures (Figure 1, 2 …)", MANUAL),
    "manual-report-panels-report": ("report", "Multi-panel report (Word, PowerPoint, PDF)", MANUAL),
    "manual-report-methods": ("report", "Methods", MANUAL), "manual-report-tables": ("report", "Tables", MANUAL),
    "manual-subset": ("subset", None, MANUAL), "manual-subset-branch": ("subset@branch", None, MANUAL),
    "manual-plot-studio": ("plots", None, MANUAL),
    "desktop-clustering": ("cluster", "Result", (1400, 900)),
}


def demo_project(where):
    from ursoumap.demo_data import write_demo
    from ursoumap.project import Project, make_branch
    from ursoumap.plots import standard_figures
    from ursoumap.report import panels as PN
    where = Path(where); where.mkdir(parents=True, exist_ok=True)
    write_demo(where / "demo.h5ad")
    p = Project(where / "out", name="demo"); p.log = lambda m: None
    p.params["data"]["path"] = str(where / "demo.h5ad")
    p.params["integrate"].update(methods=["harmony", "scanorama"], benchmark=True)
    p.run_all()
    standard_figures(p)
    ids = [f["id"] for f in p.figures][:4]
    PN.compose(p, ids, number=1)
    from ursoumap.steps.cluster import clusters_key
    ck = clusters_key(p.adata)
    b = make_branch(p, "subset1", groupby=ck, groups=sorted(p.adata.obs[ck].astype(str).unique())[:2])
    b.log = lambda m: None; b.run_all()
    return where / "out"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project"); ap.add_argument("--only", default="")
    a = ap.parse_args()
    # a short, neutral folder: the Tables and Export cards show the project's path
    proj = Path(a.project) if a.project else demo_project("/Users/Shared/ursoUMAP-demo" if sys.platform == "darwin" else tempfile.mkdtemp(prefix="ursoumap-demo-"))
    import copy
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtWidgets import QApplication, QFrame, QLabel, QScrollArea
    from ursoumap.project import Project
    from ursoumap.qt import app as A
    qa = QApplication.instance() or QApplication(sys.argv)
    from PySide6.QtCore import QSettings
    ini = str(Path(tempfile.mkdtemp(prefix="ursoumap-shots-settings-")) / "app.ini")
    A.QSettings = lambda *_a: QSettings(ini, QSettings.IniFormat)   # default settings, and your own app settings stay untouched
    pending = [0]   # figure previews render in background threads: wait for all of them before each shot
    _render, _ready = A.Main.render_image, A.Main._image_ready

    def render(self, *a_, **k):
        pending[0] += 1; return _render(self, *a_, **k)

    def ready(self, label, data):
        pending[0] -= 1; return _ready(self, label, data)
    A.Main.render_image, A.Main._image_ready = render, ready
    m = A.Main()
    m.set_theme("light")
    p = Project.load(proj); m.p = m.root = p; m.style = copy.deepcopy(p.style)

    def settle(t=0.6):
        end = time.time() + t
        while time.time() < end:
            qa.processEvents(); time.sleep(0.02)

    only = {x for x in a.only.split(",") if x}
    for name, (page, target, size) in SHOTS.items():
        if only and name not in only:
            continue
        m.resize(*size); m.show(); m.split.setSizes([270, size[0] - 270])
        if page.endswith("@branch"):
            m.switch_branch(p.branches[0]); page = page.split("@")[0]
        elif m.p.branch:
            m.switch_branch("")
        while m.busy:   # switching loads the project in the background
            settle(0.1)
        m.go(page); settle()
        m.side_scroll.verticalScrollBar().setValue(0)
        area = m.stack.currentWidget()
        area = area if isinstance(area, QScrollArea) else area.findChild(QScrollArea)
        if target and area is not None:
            lab = next((l for l in area.widget().findChildren(QLabel) if l.text() == target), None)
            box = lab.parentWidget() if lab is not None else None
            while box is not None and not (isinstance(box, QFrame) and box.objectName() == "card"):
                box = box.parentWidget()
            if box is None:
                print(f"{name}: no card '{target}'"); continue
            area.verticalScrollBar().setValue(box.mapTo(area.widget(), QPoint(0, 0)).y() - 12)
        settle(0.4)
        end = time.time() + 90
        while pending[0] > 0 and time.time() < end:
            settle(0.2)
        settle(0.3)
        m.grab().save(str(OUT / f"{name}.png"))
        print(f"{name}.png")
    end = time.time() + 60
    while pending[0] > 0 and time.time() < end:
        settle(0.2)
    m.close()


if __name__ == "__main__":
    main()
