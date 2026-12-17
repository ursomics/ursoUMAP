"""ursoUMAP desktop app (PySide6 / Qt) for macOS, Windows and Linux. Same layout as the ursoDATA app.

Run:  um desktop      (needs:  pip install PySide6)
Uses the ursoUMAP engine directly (no web server). Forms are built from schema.py, like the web UI.
"""
from __future__ import annotations
from html import escape as html_escape
import copy, json, sys, threading, time, warnings
from pathlib import Path

warnings.filterwarnings("ignore", category=FutureWarning)
from PySide6.QtCore import Qt, QEvent, QObject, QSettings, QSize, QTimer, Signal
from PySide6.QtGui import QAction, QColor, QPainter, QFontMetrics, QFont, QFontDatabase, QIcon, QKeySequence, QPalette, QPixmap, QGuiApplication, QDesktopServices
from PySide6.QtCore import QPoint, QUrl, QRect, QRectF
from PySide6.QtWidgets import (
    QAbstractItemView, QAbstractScrollArea, QAbstractSpinBox, QApplication, QCheckBox, QColorDialog, QComboBox, QDoubleSpinBox, QFileDialog, QFrame, QGridLayout,
    QHBoxLayout, QHeaderView, QInputDialog, QLabel, QLineEdit, QListWidget, QListWidgetItem, QMainWindow, QMessageBox,
    QPushButton, QScrollArea, QSizePolicy, QSpinBox, QSplitter, QSplitterHandle, QStackedWidget, QStatusBar, QStyleFactory, QTableWidget, QTableWidgetItem,
    QButtonGroup, QProgressBar, QStyle, QStyledItemDelegate, QVBoxLayout, QWidget, QGroupBox, QToolButton, QDialog, QDialogButtonBox, QFormLayout, QTextEdit)

from .. import schema as S, __version__
from ..project import Project, make_branch, write_back, LOCK, preview_key
from ..steps.cluster import clusters_key, composition_key

MAC, WIN = sys.platform == "darwin", sys.platform.startswith("win")
STATIC = Path(__file__).resolve().parents[1] / "web" / "static"
ACCENT = "#E8478B"   # logo magenta (logo palette: #FF9EC0 light, #E8478B, #9C1F55 deep)
PAGES = S.STEPS + S.EXTRA_PAGES
LOG_FILE = Path.home() / ".ursoumap" / "desktop.log"
SWEEP_FIGS = ("sweep", "clustree", "umap_grid")   # only Leiden / Louvain make a resolution sweep
PREVIEWS = {   # every figure a step makes, shown in its Result (each with Save figure / Edit…)
    "data": [("top_genes", {}), ("qc_violin", {"stage": "before", "groupby": "@sample"}), ("qc_scatter", {"stage": "before"})],
    "qc": [("qc_violin", {"stage": "before", "groupby": "@sample"}), ("qc_scatter", {"stage": "before"}),
           ("qc_violin", {"stage": "after", "groupby": "@sample"}), ("qc_scatter", {"stage": "after"})],
    "doublets": [("doublet_hist", {})], "normalize": [("hvg", {})],
    "reduce": [("elbow", {}), ("pca_loadings", {}), ("embedding", {"basis": "X_pca", "color": "@sample"}), ("embedding", {"basis": "X_umap", "color": "@sample"})],
    "cellcycle": [("cellcycle", {})], "integrate": [("scib", {}), ("integration", {})],
    "cluster": [("sweep", {}), ("clustree", {}), ("embedding", {"basis": "X_umap", "color": "@clusters"}), ("composition", {"groupby": "@composition", "split": "@sample"}),
                ("umap_grid", {})],
    "markers": [("dotplot", {"groupby": "@groupby", "n_genes": 3}), ("embedding", {"basis": "X_umap", "color": "@groupby"}),
                ("heatmap", {"groupby": "@groupby", "n_genes": 3}), ("matrixplot", {"groupby": "@groupby", "n_genes": 3})],
}


# --------------------------------------------------------------------------------------------- appearance (as ursoDATA)
def dark_palette():
    p = QPalette(); c = QColor
    for role, col in ((QPalette.Window, "#1c1c1c"), (QPalette.WindowText, "#e6e6e6"), (QPalette.Base, "#262626"), (QPalette.AlternateBase, "#2c2c2c"),
                      (QPalette.ToolTipBase, "#2b2b2b"), (QPalette.ToolTipText, "#e6e6e6"), (QPalette.Text, "#e6e6e6"), (QPalette.Button, "#2d2d2d"),
                      (QPalette.ButtonText, "#e6e6e6"), (QPalette.BrightText, "#ffffff"), (QPalette.Highlight, "#2f5f8f"), (QPalette.HighlightedText, "#ffffff"),
                      (QPalette.Link, "#4fa3f7"), (QPalette.PlaceholderText, "#7d7d7d"), (QPalette.Mid, "#3a3a3a"), (QPalette.Dark, "#141414"), (QPalette.Light, "#3a3a3a")):
        p.setColor(role, c(col))
    for role in (QPalette.WindowText, QPalette.Text, QPalette.ButtonText):
        p.setColor(QPalette.Disabled, role, c("#6b6b6b"))
    return p


def apply_appearance(app, mode):
    hints = app.styleHints()
    if hasattr(hints, "setColorScheme"):
        hints.setColorScheme({"dark": Qt.ColorScheme.Dark, "light": Qt.ColorScheme.Light}.get(mode, Qt.ColorScheme.Unknown))
    if not (MAC or WIN):
        app.setStyle(QStyleFactory.create("Fusion"))
        dark = mode == "dark" or (mode == "system" and hasattr(hints, "colorScheme") and hints.colorScheme() == Qt.ColorScheme.Dark)
        app.setPalette(dark_palette() if dark else app.style().standardPalette())


def _indicator_images(chevron=False):
    import tempfile
    d = Path(tempfile.gettempdir()) / "ursoumap_ui"; d.mkdir(exist_ok=True)
    if chevron:
        cv = d / "chevron.svg"
        if not cv.exists():
            cv.write_text('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 16 16"><path d="M4 6l4 4 4-4" fill="none" stroke="#9a9a9a" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"/></svg>')
        return cv.as_posix()
    chk, dot = d / "check.svg", d / "dot.svg"
    if not chk.exists():
        chk.write_text('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 16 16"><path d="M3.5 8.5l3 3 6-7" fill="none" stroke="#1e1e1e" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"/></svg>')
    if not dot.exists():
        dot.write_text(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 16 16"><circle cx="8" cy="8" r="4.5" fill="{ACCENT}"/></svg>')
    return chk.as_posix(), dot.as_posix()


def _arrow_images():
    """Up / down arrows for number boxes (grey, readable on light and dark)."""
    import tempfile
    d = Path(tempfile.gettempdir()) / "ursoumap_ui"; d.mkdir(exist_ok=True)
    up, dn = d / "spin_up.svg", d / "spin_down.svg"
    for f, path in ((up, "M4 10l4-4 4 4"), (dn, "M4 6l4 4 4-4")):
        if not f.exists():
            f.write_text(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 16 16"><path d="{path}" fill="none" stroke="#9a9a9a" stroke-width="2" '
                         'stroke-linecap="round" stroke-linejoin="round"/></svg>')
    return up.as_posix(), dn.as_posix()


class NoWheel(QObject):
    """The mouse wheel over a number box or drop-down scrolls the page; it never changes the value."""
    def eventFilter(self, obj, e):
        if e.type() == QEvent.Wheel and isinstance(obj, (QAbstractSpinBox, QComboBox)) and not (isinstance(obj, QComboBox) and obj.view().isVisible()):
            p = obj.parentWidget()
            while p is not None and not isinstance(p, QAbstractScrollArea):
                p = p.parentWidget()
            if p is not None:
                QApplication.sendEvent(p.viewport(), e)
            return True
        return False


def scaled(w, k, bold=None):
    w.setProperty("fscale", k)
    if bold is not None:
        w.setProperty("fbold", bold)
    f = QFont(QApplication.font()); f.setPointSizeF(QApplication.font().pointSizeF() * k)
    if bold:
        f.setWeight(QFont.DemiBold)
    w.setFont(f); return w


def h1(t): return scaled(QLabel(t), 1.75, True)
def h2(t): return scaled(QLabel(t), 1.2, True)


def dim(text, wrap=True):
    l = QLabel(text); l.setWordWrap(wrap); l.setTextInteractionFlags(Qt.TextSelectableByMouse)
    l.setObjectName("dim"); return l   # color set in Main._style (theme-aware, readable)


def card(title=None, desc=None):
    box = QFrame(); box.setObjectName("card")
    v = QVBoxLayout(box); v.setContentsMargins(20, 16, 20, 18); v.setSpacing(8)
    if title:
        v.addWidget(h2(title))
    if desc:
        v.addWidget(dim(desc))
    return box, v


RUN_NOTE = ("Run: only this step, with the settings above. Run this and all later steps: this step, then every step after it "
            "(use it after changing a setting here, so the later results match).")


def primary(text):
    b = QPushButton(text); b.setObjectName("primary"); return b


def pixmap_from_png(data: bytes):
    pm = QPixmap(); pm.loadFromData(data, "PNG"); return pm


# --------------------------------------------------------------------------------------------- background work
class Bridge(QObject):
    line = Signal(str)
    done = Signal(str, bool, str, object)          # title, ok, error, result
    image = Signal(object, object)                 # QLabel, bytes or Exception
    tools = Signal(object, object)                 # detect(), describe()


class ImageLabel(QLabel):
    """Shows a PNG, scaled to the width it gets; click for full size."""
    def __init__(self):
        super().__init__(); self._pm = None; self.setAlignment(Qt.AlignCenter); self.setMinimumHeight(120)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Preferred); self.setCursor(Qt.PointingHandCursor)
    def set_png(self, data):
        self._pm = pixmap_from_png(data); self._dpr = min(2.0, max(1.0, self.devicePixelRatioF())); self._fit()
    def resizeEvent(self, e):
        super().resizeEvent(e); self._fit()
        rr = getattr(self, "rerender", None)   # drawn for a different width: draw again at the new size (sharp, never stretched)
        if rr and self._pm and abs(self.width() - getattr(self, "drawn_for", 0)) > 0.15 * max(1, self.width()):
            if not hasattr(self, "_rt"):
                self._rt = QTimer(self, singleShot=True, interval=400); self._rt.timeout.connect(lambda: self.rerender and self.rerender())
            self._rt.start()
    def _fit(self):
        if self._pm and not self._pm.isNull():
            r = getattr(self, "_dpr", 1.0); w = max(200, self.width() - 4)
            pm = self._pm.scaledToWidth(int(min(w, self._pm.width() / r) * r), Qt.SmoothTransformation); pm.setDevicePixelRatio(r)
            self.setPixmap(pm); self.setMinimumHeight(min(int(pm.height() / r), 900))
    def mousePressEvent(self, e):
        if self._pm:
            d = QLabel(); d.setWindowTitle("Figure"); d.setPixmap(self._pm); d.setAlignment(Qt.AlignCenter)
            sc = QScrollArea(); sc.setWidget(d); sc.setWindowTitle("Figure"); sc.resize(min(1400, self._pm.width() + 30), min(950, self._pm.height() + 30)); sc.show()
            self._zoom = sc


# --------------------------------------------------------------------------------------------- schema-driven form
class GripHandle(QSplitterHandle):
    """Menu-width handle: a thin line with a grip in the middle; magenta while hovered or dragged."""
    def __init__(self, o, parent):
        super().__init__(o, parent); self.setMouseTracking(True); self.hot = False; self.setCursor(Qt.SplitHCursor)
        self.setToolTip("Drag to change the menu width")

    def enterEvent(self, e):
        self.hot = True; self.update(); super().enterEvent(e)

    def leaveEvent(self, e):
        self.hot = False; self.update(); super().leaveEvent(e)

    def paintEvent(self, e):
        p = QPainter(self); p.setRenderHint(QPainter.Antialiasing); w, h = self.width(), self.height()
        dark = self.palette().color(QPalette.WindowText).lightness() > 128
        line = QColor(ACCENT) if self.hot else QColor("#4a4a4a" if dark else "#cfc8bd")
        grip = QColor(ACCENT) if self.hot else QColor("#8a8a8a" if dark else "#9a948a")
        p.fillRect(QRectF(w / 2 - 1, 0, 2, h), line)
        p.setPen(Qt.NoPen); p.setBrush(grip); p.drawRoundedRect(QRectF(w / 2 - 3, h / 2 - 22, 6, 44), 3, 3)


class GripSplitter(QSplitter):
    def createHandle(self):
        return GripHandle(self.orientation(), self)


NAV_TITLE, NAV_SUB, NAV_STATE = Qt.UserRole + 1, Qt.UserRole + 2, Qt.UserRole + 3


def _num(pg):
    """'5. ' for a numbered step, '' for a tool."""
    return f"{pg['n']}. " if isinstance(pg["n"], int) else ""


class NavDelegate(QStyledItemDelegate):
    """Sidebar step as in the web UI: numbered circle (magenta when open, green when done, red when out of date),
    bold title, gray subtitle, rounded highlight on the open step."""
    PAD, GAP = 10, 12

    def _colors(self, pal):
        dark = pal.color(QPalette.WindowText).lightness() > 128   # light text = dark theme
        return dict(chip=QColor("#2d2d30" if dark else "#ece6dc"), line=QColor("#4a4a4a" if dark else "#d6d0c6"),
                    bg=QColor("#1e1e1e" if dark else "#f6f4f0"), mute=QColor("#9d9d9d" if dark else "#6b7280"),
                    ink=QColor("#e6e6e6" if dark else "#1f2328"), ok=QColor("#2e9e5b"), err=QColor("#d9534f"))

    def _fonts(self, opt):
        f = QFont(opt.font); tf = QFont(f); tf.setWeight(QFont.DemiBold); sf = QFont(f); sf.setPointSizeF(f.pointSizeF() * 0.86)
        nf = QFont(f); nf.setPointSizeF(f.pointSizeF() * 0.78); nf.setWeight(QFont.Bold)
        return tf, sf, nf

    def _geom(self, opt, width):
        tf, sf, _ = self._fonts(opt); d = int(QFontMetrics(tf).height() * 1.45)
        tw = max(40, width - 2 * self.PAD - d - self.GAP)
        return d, tw

    def sizeHint(self, opt, idx):
        tf, sf, _ = self._fonts(opt); lw = self.parent()
        w = (lw.viewport().width() if lw is not None and lw.viewport().width() > 50 else 0) or opt.rect.width() or 260; d, tw = self._geom(opt, w)
        th = QFontMetrics(tf).boundingRect(QRect(0, 0, tw, 10000), Qt.TextWordWrap, idx.data(NAV_TITLE) or "").height()
        sh = QFontMetrics(sf).boundingRect(QRect(0, 0, tw, 10000), Qt.TextWordWrap, idx.data(NAV_SUB) or "").height()
        return QSize(w, max(d, th + 2 + sh) + 2 * self.PAD)

    def paint(self, p, opt, idx):
        c = self._colors(opt.palette); tf, sf, nf = self._fonts(opt); r = opt.rect.adjusted(0, 1, 0, -1)
        sel = bool(opt.state & QStyle.State_Selected); hov = bool(opt.state & QStyle.State_MouseOver); state = idx.data(NAV_STATE) or ""
        p.save(); p.setRenderHint(QPainter.Antialiasing)
        if sel or hov:
            p.setPen(Qt.NoPen); p.setBrush(c["chip"]); p.drawRoundedRect(QRectF(r), 10, 10)
        d, tw = self._geom(opt, r.width())
        circ = QRectF(r.left() + self.PAD, r.center().y() - d / 2, d, d)
        fill, edge, num = (QColor(ACCENT), QColor(ACCENT), QColor("#ffffff")) if sel else \
                          (c["ok"], c["ok"], QColor("#ffffff")) if state == "done" else \
                          (c["err"], c["err"], QColor("#ffffff")) if state == "stale" else (c["bg"], c["line"], c["mute"])
        pen = p.pen(); pen.setColor(edge); pen.setWidthF(1.5); p.setPen(pen); p.setBrush(fill); p.drawEllipse(circ)
        p.setFont(nf); p.setPen(num); p.drawText(circ, Qt.AlignCenter, str(idx.data(Qt.UserRole + 4) or ""))
        x = int(circ.right()) + self.GAP
        title, sub = idx.data(NAV_TITLE) or "", idx.data(NAV_SUB) or ""
        th = QFontMetrics(tf).boundingRect(QRect(0, 0, tw, 10000), Qt.TextWordWrap, title).height()
        sh = QFontMetrics(sf).boundingRect(QRect(0, 0, tw, 10000), Qt.TextWordWrap, sub).height()
        y = r.center().y() - (th + 2 + sh) // 2
        p.setFont(tf); p.setPen(c["ink"]); p.drawText(QRect(x, y, tw, th), Qt.TextWordWrap, title)
        p.setFont(sf); p.setPen(c["mute"]); p.drawText(QRect(x, y + th + 2, tw, sh), Qt.TextWordWrap, sub)
        p.restore()


class Form(QWidget):
    changed = Signal()

    def __init__(self, fields, values, obs_cols=lambda: [], ncols=None, pick_parent=None):
        """ncols=None: as many columns as fit (like the web UI's grid), re-flowed when the window is resized."""
        super().__init__(); self.fields = fields; self.w = {}; self.rows = {}; self.spans = {}; self.vis = {}; self.fixed_cols = ncols; self._cols = 0; self.helps = []
        g = QGridLayout(self); g.setContentsMargins(0, 0, 0, 0); g.setHorizontalSpacing(18); g.setVerticalSpacing(10); self.grid = g
        for f in fields:
            if f["type"] == "colormap":
                continue
            box = QWidget(self); v = QVBoxLayout(box); v.setContentsMargins(0, 0, 0, 0); v.setSpacing(3)
            val = values.get(f["key"], f["default"])
            t = f["type"]
            if t == "bool":
                w = QCheckBox(f["label"]); w.setChecked(bool(val)); w.toggled.connect(self.changed); v.addWidget(w)
            else:
                lab = QLabel(f"<b>{f['label']}</b>"); v.addWidget(lab)
                if t == "choice":
                    w = QComboBox()
                    for k, txt in f["choices"]:
                        w.addItem(txt, k)
                    i = w.findData(val); w.setCurrentIndex(max(0, i)); w.currentIndexChanged.connect(self.changed)
                elif t == "choice_multi":
                    # several rows (2 per row) so long option lists do not run off the right edge
                    w = QWidget(); gl = QGridLayout(w); gl.setContentsMargins(0, 0, 0, 0); gl.setHorizontalSpacing(24); gl.setVerticalSpacing(6); w.boxes = []
                    per = 2 if len(f["choices"]) > 3 else len(f["choices"])
                    for i, (k, txt) in enumerate(f["choices"]):
                        cb = QCheckBox(txt); cb.setProperty("val", k); cb.setChecked(k in (val or [])); cb.toggled.connect(self.changed)
                        gl.addWidget(cb, i // per, i % per); w.boxes.append(cb)
                    gl.setColumnStretch(per, 1)
                    if len(f["choices"]) > 3:   # Select all / Clear next to the heading
                        v.removeWidget(lab); head = QHBoxLayout(); head.setSpacing(8); head.addWidget(lab)
                        for txt_, on_ in (("Select all", True), ("Clear", False)):
                            b_ = QPushButton(txt_); b_.setProperty("flat_small", True); scaled(b_, 0.85)
                            b_.clicked.connect(lambda _=False, bx=w.boxes, on=on_: [c.setChecked(on) for c in bx])
                            head.addWidget(b_)
                        head.addStretch(1); v.insertLayout(0, head)
                elif t == "obs":
                    w = QComboBox(); w.setEditable(True); w.addItem("")
                    for o in obs_cols():
                        w.addItem(o)
                    w.setCurrentText(str(val or "")); w.currentTextChanged.connect(self.changed)
                elif t == "int":
                    w = QSpinBox(); w.setRange(int(f.get("min", 0)), int(f.get("max", 10 ** 9))); w.setSingleStep(int(f.get("step", 1))); w.setValue(int(val or 0))
                    w.valueChanged.connect(self.changed)
                elif t == "float":
                    st_ = str(f.get("step", 0.1)); dec = min(3, max(1, len(st_.split(".")[1].rstrip("0")) if "." in st_ else 1))
                    w = QDoubleSpinBox(); w.setDecimals(dec); w.setRange(float(f.get("min", 0)), float(f.get("max", 1e9))); w.setSingleStep(float(f.get("step", 0.1)))
                    w.setValue(float(val or 0)); w.valueChanged.connect(self.changed)
                elif t == "color":
                    w = QPushButton(str(val)); w.setProperty("color", str(val)); self._paint(w)
                    w.clicked.connect(lambda _=False, b=w: self._pick_color(b))
                elif t in ("file", "dir"):
                    w = QWidget(); hl = QHBoxLayout(w); hl.setContentsMargins(0, 0, 0, 0)
                    e = QLineEdit(str(val or "")); hl.addWidget(e, 1); bt = QPushButton("Choose…"); hl.addWidget(bt); w.edit = e
                    e.editingFinished.connect(self.changed)
                    def pick(_=False, e=e, t=t):
                        start = e.text() or str(Path.home())
                        p = QFileDialog.getExistingDirectory(pick_parent, "Choose a folder", start) if t == "dir" else \
                            QFileDialog.getOpenFileName(pick_parent, "Choose a file", start, "Single-cell data (*.h5ad *.rds *.h5 *.loom);;All files (*)")[0]
                        if p:
                            e.setText(p); self.changed.emit()
                    bt.clicked.connect(pick)
                else:
                    w = QLineEdit(str(val if val is not None else "")); w.editingFinished.connect(self.changed)
                    if f.get("placeholder"):   # greyed: what is used when the box is left empty
                        w.setPlaceholderText(str(f["placeholder"]))
                v.addWidget(w)
            if f.get("help"):
                hl_ = dim(f["help"]); scaled(hl_, 0.85); v.addWidget(hl_); self.helps.append(hl_)
            v.addStretch(1)
            self.spans[f["key"]] = "full" if t in ("file", "dir", "choice_multi") else 1
            self.w[f["key"]] = w; self.rows[f["key"]] = box
        self.changed.connect(self._when); self._when()

    def _ncols(self):
        if self.fixed_cols:
            return self.fixed_cols
        colw = int(self.fontMetrics().averageCharWidth() * 18)   # ~ the web UI's 230 px minimum column
        return max(1, min(4, (self.width() + 18) // max(1, colw + 18)))

    def _relayout(self, force=False):
        n = self._ncols()
        if n == self._cols and not force:
            return
        g = self.grid
        for box in self.rows.values():
            g.removeWidget(box)
        r = c = 0
        for key, box in self.rows.items():
            if not self.vis.get(key, True):
                continue
            span = n if self.spans[key] == "full" else 1
            if c + span > n:
                r += 1; c = 0
            g.addWidget(box, r, c, 1, span); c += span
            if c >= n:
                r += 1; c = 0
        for i in range(max(n, self._cols)):
            g.setColumnStretch(i, 1 if i < n else 0)
        self._cols = n

    def resizeEvent(self, e):
        super().resizeEvent(e); self._relayout(); QTimer.singleShot(0, self._fit_help)

    def _fit_help(self):
        """A grid does not give wrapped help text the height it needs, so it overlapped the next field: reserve it."""
        try:
            for lb in self.helps:
                if lb.width() > 20:
                    h = lb.heightForWidth(lb.width())
                    if h > 0 and lb.minimumHeight() != h:
                        lb.setMinimumHeight(h)
        except RuntimeError:
            pass

    def _paint(self, b):
        c = b.property("color"); b.setText(c); b.setStyleSheet(f"QPushButton{{background:{c};color:{'#000' if QColor(c).lightness() > 128 else '#fff'};}}")

    def _pick_color(self, b):
        c = QColorDialog.getColor(QColor(b.property("color")), self)
        if c.isValid():
            b.setProperty("color", c.name()); self._paint(b); self.changed.emit()

    def values(self):
        out = {}
        for f in self.fields:
            w = self.w.get(f["key"])
            if w is None:
                continue
            t = f["type"]
            if t == "bool":
                out[f["key"]] = w.isChecked()
            elif t == "choice":
                out[f["key"]] = w.currentData()
            elif t == "choice_multi":
                out[f["key"]] = [b.property("val") for b in w.boxes if b.isChecked()]
            elif t == "obs":
                out[f["key"]] = w.currentText()
            elif t in ("int", "float"):
                out[f["key"]] = w.value()
            elif t == "color":
                out[f["key"]] = w.property("color")
            elif t in ("file", "dir"):
                out[f["key"]] = w.edit.text()
            else:
                out[f["key"]] = w.text()
        return out

    def set_value(self, key, v):
        w = self.w.get(key)
        if isinstance(w, QDoubleSpinBox) or isinstance(w, QSpinBox):
            w.setValue(v)
        elif isinstance(w, QLineEdit):
            w.setText(str(v))
        elif hasattr(w, "edit"):
            w.edit.setText(str(v))

    def _when(self):
        vals = self.values()
        for f in self.fields:
            if f.get("when") and f["key"] in self.rows:
                ok = all((any(x in want for x in vals.get(k)) if isinstance(vals.get(k), list) else vals.get(k) in want) for k, want in f["when"].items())
                self.vis[f["key"]] = ok; self.rows[f["key"]].setVisible(ok)
        self._relayout(force=True)   # hidden fields leave no gap


# --------------------------------------------------------------------------------------------- main window
class Main(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("ursoUMAP"); self.resize(1400, 920); self.setMinimumSize(1080, 720)
        self.settings = QSettings("ursoSOFT", "ursoUMAP")
        self._nowheel = NoWheel(self); QApplication.instance().installEventFilter(self._nowheel)
        self.bridge = Bridge(); self.bridge.line.connect(self.log); self.bridge.done.connect(self._task_done); self.bridge.image.connect(self._image_ready); self.bridge.tools.connect(self._show_tools)
        self.p = Project(Path.home() / "ursoumap_out"); self.root = self.p
        self.p.listeners.append(self.bridge.line.emit)
        self.busy = False; self.forms = {}; self.style = copy.deepcopy(self.p.style); self.report_sel = None
        self._build(); self.go("data")

    # ------------------------------------------------------------ chrome
    def _build(self):
        self._style()
        root = QWidget(); hl = QHBoxLayout(root); hl.setContentsMargins(0, 0, 0, 0); hl.setSpacing(0)
        side = QFrame(); side.setObjectName("sidein"); side.setMinimumWidth(210); self.side = side
        sv = QVBoxLayout(side); sv.setContentsMargins(14, 16, 14, 12); sv.setSpacing(10)
        br = QHBoxLayout(); logo = QLabel(); pm = QPixmap(str(STATIC / "logo.png"))
        if not pm.isNull():
            logo.setPixmap(pm.scaled(34, 34, Qt.KeepAspectRatio, Qt.SmoothTransformation))
        br.addWidget(logo); t = QLabel(f"<b>urso</b><b style='color:{ACCENT}'>UMAP</b><br><span style='color:gray'>.h5ad / .rds → clusters &amp; report</span>"); t.setWordWrap(True)
        scaled(t, 1.15); br.addWidget(t, 1); sv.addLayout(br)
        self.branch_box = QComboBox(); self.branch_box.setToolTip("Main project or one of its subsets (Subset & recluster)")
        self.branch_box.activated.connect(lambda i: self.switch_branch(self.branch_box.itemData(i))); sv.addWidget(self.branch_box); self.branch_box.hide()
        def group(t):
            l_ = QLabel(t); l_.setStyleSheet("color:gray;font-weight:700;letter-spacing:1px"); scaled(l_, 0.8); return l_

        def nav_list(pages):
            lw = QListWidget(); lw.setObjectName("nav"); lw.setFocusPolicy(Qt.NoFocus)
            lw.setItemDelegate(NavDelegate(lw)); lw.setMouseTracking(True); lw.setUniformItemSizes(False)
            for pg in pages:
                it = QListWidgetItem(); it.setData(Qt.UserRole, pg["key"]); it.setData(Qt.UserRole + 4, pg["n"])
                it.setData(NAV_TITLE, pg["title"]); it.setData(NAV_SUB, pg.get("sub", "")); lw.addItem(it)
            lw.currentRowChanged.connect(lambda r, pages=pages: self.go(pages[r]["key"]) if r >= 0 else None)
            lw.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff); lw.setResizeMode(QListWidget.Adjust); lw.installEventFilter(self)
            return lw
        # Steps (numbered: they make the data) with Run remaining steps under them, then Tools (use the data, not numbered)
        sv.addWidget(group("STEPS"))
        self.nav = nav_list(S.STEPS); sv.addWidget(self.nav)
        self.run_side = primary("▶  Run remaining steps"); self.run_side.setMinimumHeight(36); self.run_side.clicked.connect(self.run_remaining); sv.addWidget(self.run_side)
        sv.addSpacing(8); sv.addWidget(group("TOOLS"))
        self.nav_tools = nav_list(S.EXTRA_PAGES); sv.addWidget(self.nav_tools)
        sv.addStretch(1)
        ln = QFrame(); ln.setObjectName("sideline"); ln.setFixedHeight(1); sv.addWidget(ln)
        # text size and theme switches, as in the web UI
        sz = default_font_size()
        self.fs_seg, self.fs_group = self._segment([("A", sz - 3, 0.8), ("A", sz, 1.0), ("A", sz + 3, 1.2)], self.set_font_size, "Text size")
        sv.addWidget(self.fs_seg)
        self.th_seg, self.th_group = self._segment([("☀︎ Light", "light", 1), ("Auto", "system", 1), ("☾ Dark", "dark", 1)], self.set_theme, "Theme")
        sv.addWidget(self.th_seg)
        tl = QLabel("PACKAGES IN THIS MACHINE"); tl.setStyleSheet("color:gray;font-weight:700;letter-spacing:1px"); scaled(tl, 0.8); sv.addWidget(tl)
        tn = QLabel("Add-on software ursoUMAP uses. Green = installed and ready. Red = not installed; you only need it for the option it belongs to. Hover a name to see which step uses it."); tn.setWordWrap(True); tn.setStyleSheet("color:gray"); scaled(tn, 0.78); sv.addWidget(tn)
        self.tool_box = QVBoxLayout(); self.tool_box.setSpacing(0); sv.addLayout(self.tool_box)
        from PySide6.QtWidgets import QMenu
        pr = QPushButton("Package report…"); scaled(pr, 0.9)
        pr.setToolTip("<p style='white-space:normal;max-width:320px'>Word or PDF file in sessionInfo style: OS, Python and R versions, the packages "
                      "this analysis used with their versions, and the methods and settings of this project.</p>")
        pm_ = QMenu(pr)
        for txt, fmt in (("Word document (.docx)", "docx"), ("PDF (.pdf)", "pdf")):
            pm_.addAction(txt, lambda fmt=fmt: self.package_report(fmt))
        pr.setMenu(pm_); sv.addSpacing(6); sv.addWidget(pr)
        cp = QLabel("© 2026 J. Ursus (@ursomics)"); cp.setStyleSheet("color:gray"); scaled(cp, 0.85); sv.addSpacing(4); sv.addWidget(cp)
        ssc = QScrollArea(); ssc.setWidgetResizable(True); ssc.setFrameShape(QFrame.NoFrame); ssc.setObjectName("side")
        ssc.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff); ssc.setWidget(side); self.side_scroll = ssc; ssc.setMinimumWidth(220)
        self.stack = QStackedWidget(); self.stack.installEventFilter(self)
        # drag the line between the left menu and the page to change the menu width (remembered)
        self.split = GripSplitter(Qt.Horizontal); self.split.setObjectName("mainsplit"); self.split.setChildrenCollapsible(False); self.split.setHandleWidth(12)
        self.split.addWidget(ssc); self.split.addWidget(self.stack); self.split.setStretchFactor(0, 0); self.split.setStretchFactor(1, 1)
        sw = int(self.settings.value("side_width", 0) or 0) or max(280, int(self.fontMetrics().averageCharWidth() * 34))
        self.split.setSizes([sw, 1000]); self.split.splitterMoved.connect(lambda *_: self.settings.setValue("side_width", self.split.sizes()[0]))
        hl.addWidget(self.split, 1)
        self.setCentralWidget(root)
        self.status = QStatusBar(); self.setStatusBar(self.status)
        self.progress = QProgressBar(); self.progress.setFixedWidth(260); self.progress.setTextVisible(True); self.progress.hide()
        self.status.addPermanentWidget(self.progress)
        self._menus(); self._sync_segments()
        threading.Thread(target=self._detect_tools, daemon=True).start()

    def _style(self):
        pt = QApplication.font().pointSizeF(); ind = max(18, int(pt * 1.35)); rad = ind // 2 + 1; chk, dot = _indicator_images(); chev = _indicator_images(True); spin_up, spin_dn = _arrow_images()
        ch = int(pt * 2.9); px = max(12, int(pt * 0.9))
        dark = QApplication.palette().color(QPalette.WindowText).lightness() > 128
        muted = "#b8b8b8" if dark else "#4b5563"   # explanation text: softer than body text, still easy to read
        self.setStyleSheet(f"""
            QLabel#dim {{ color: {muted}; }}
            #side, #sidein {{ border: none; }}
            #nav {{ border: none; background: transparent; outline: 0; }}
            #card {{ border: 1px solid palette(mid); border-radius: 10px; }}
            #sideline {{ background: palette(mid); }}
            QFrame#seg {{ background: palette(alternate-base); border-radius: 9px; }}
            QFrame#seg QPushButton {{ border: none; background: transparent; color: gray; border-radius: 7px; min-height: {int(ch * 0.8)}px; padding: 0 4px; }}
            QFrame#seg QPushButton:hover {{ color: palette(text); }}
            QFrame#seg QPushButton:checked {{ background: palette(base); color: palette(text); font-weight: 600; }}
            QPushButton#inst {{ min-height: 0px; padding: 0 {px}px; }}
            QPushButton#primary {{ background: {ACCENT}; color: #ffffff; border: none; border-radius: 7px; padding: 0 {px + 6}px; min-height: {ch}px; font-weight: 600; }}
            QPushButton#primary:hover {{ background: #F0649E; }} QPushButton#primary:disabled {{ background: #6e3a52; color: #c9c9c9; }}
            QCheckBox {{ spacing: 8px; min-height: {ind + 8}px; padding: 2px 0px; }}
            QCheckBox::indicator, QAbstractItemView::indicator {{ width: {ind}px; height: {ind}px; border: 2px solid #8a8a8a; border-radius: 5px; background: palette(base); }}
            QCheckBox::indicator:hover {{ border-color: {ACCENT}; }}
            QCheckBox::indicator:checked, QAbstractItemView::indicator:checked {{ background: {ACCENT}; border-color: {ACCENT}; image: url({chk}); }}
            QPushButton {{ min-height: {ch}px; padding: 0 {px}px; border: 1px solid palette(mid); border-radius: 7px; background: palette(button); }}
            QPushButton:hover {{ border-color: {ACCENT}; }}
            QLineEdit, QSpinBox, QDoubleSpinBox, QComboBox {{ min-height: {ch}px; padding: 0 {px}px; border: 1px solid palette(mid); border-radius: 7px; background: palette(base); }}
            QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus {{ border: 1px solid {ACCENT}; }}
            QSpinBox, QDoubleSpinBox {{ padding-right: {ch}px; }}
            QAbstractSpinBox::up-button, QAbstractSpinBox::down-button {{ subcontrol-origin: border; width: {int(ch * 0.85)}px; border-left: 1px solid palette(mid); background: transparent; }}
            QAbstractSpinBox::up-button {{ subcontrol-position: top right; border-top-right-radius: 7px; }}
            QAbstractSpinBox::down-button {{ subcontrol-position: bottom right; border-bottom-right-radius: 7px; border-top: 1px solid palette(mid); }}
            QAbstractSpinBox::up-button:hover, QAbstractSpinBox::down-button:hover {{ background: palette(midlight); }}
            QAbstractSpinBox::up-arrow {{ image: url({spin_up}); width: {int(ind * 0.7)}px; height: {int(ind * 0.7)}px; }}
            QAbstractSpinBox::down-arrow {{ image: url({spin_dn}); width: {int(ind * 0.7)}px; height: {int(ind * 0.7)}px; }}
            QComboBox::drop-down {{ border: none; width: {ch}px; }} QComboBox::down-arrow {{ image: url({chev}); width: {ind}px; height: {ind}px; }}
            QLabel#help {{ border: 1px solid palette(mid); border-radius: 8px; padding: 10px 12px; }}
            QTableWidget {{ border: 1px solid palette(mid); border-radius: 6px; }}
        """)

    def _menus(self):
        mb = self.menuBar()
        f = mb.addMenu("&File")
        f.addAction("Open data file (.h5ad / .rds)…", self.open_data, QKeySequence.Open)
        f.addAction("Open earlier output folder…", self.open_project)
        f.addAction("Start over (empty analysis)", self.blank_project)
        f.addSeparator(); f.addAction("Show output folder", lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.p.outdir))))
        f.addSeparator(); f.addAction("Quit", self.close, QKeySequence.Quit)
        r = mb.addMenu("&Run")
        a = r.addAction("Run this step", lambda: self.run_step(self.cur) if self.cur in S.STEP else None); a.setShortcut(QKeySequence("Ctrl+Return"))
        r.addAction("Run remaining steps", self.run_remaining)
        r.addAction("Make standard figures", self.standard_figures)
        v = mb.addMenu("&View")
        for pg in PAGES:
            a = v.addAction(pg["title"], lambda k=pg["key"]: self.go(k))
            if isinstance(pg["n"], int) and pg["n"] <= 9:
                a.setShortcut(QKeySequence(f"Ctrl+{pg['n']}"))
        v.addSeparator(); a = v.addAction("Open log file", lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(str(LOG_FILE)))); a.setShortcut(QKeySequence("Ctrl+J"))
        ap = v.addMenu("Appearance")
        for m, lbl in (("system", "Match system"), ("light", "Light"), ("dark", "Dark")):
            ap.addAction(lbl, lambda m=m: self.set_theme(m))
        v.addSeparator()
        v.addAction("Zoom in", lambda: self.zoom(1), QKeySequence.ZoomIn); v.addAction("Zoom out", lambda: self.zoom(-1), QKeySequence.ZoomOut)
        v.addAction("Default size", lambda: self.zoom(0), QKeySequence("Ctrl+0"))
        h = mb.addMenu("&Help"); h.addAction("User manual (PDF)", self.open_manual); h.addAction("Open web UI in browser", self.open_web); h.addAction("About ursoUMAP", self.about)

    def zoom(self, d):
        f = QApplication.instance().font()
        self.set_font_size(default_font_size() if d == 0 else f.pointSizeF() * (1.1 if d > 0 else 1 / 1.1))

    def _segment(self, items, on_pick, tip):
        """Segmented switch like the web UI's (text size, theme). items: (label, value, label scale)."""
        fr = QFrame(); fr.setObjectName("seg"); fr.setToolTip(tip); h = QHBoxLayout(fr); h.setContentsMargins(3, 3, 3, 3); h.setSpacing(3)
        g = QButtonGroup(fr); g.setExclusive(True)
        for lbl, val, k in items:
            b = QPushButton(lbl); b.setCheckable(True); b.setFocusPolicy(Qt.NoFocus); b.setProperty("val", val)
            if k != 1:
                scaled(b, k)
            b.clicked.connect(lambda _=False, v=val: on_pick(v)); g.addButton(b); h.addWidget(b, 1)
        return fr, g

    def _sync_segments(self):
        pt = QApplication.instance().font().pointSizeF(); mode = self.settings.value("appearance", "dark")
        for g, match in ((self.fs_group, lambda v: abs(float(v) - pt) < 0.3), (self.th_group, lambda v: v == mode)):
            g.setExclusive(False)
            for b in g.buttons():
                b.setChecked(bool(match(b.property("val"))))
            g.setExclusive(True)

    def set_theme(self, mode):
        self.settings.setValue("appearance", mode); apply_appearance(QApplication.instance(), mode); self._style()
        self.nav.viewport().update(); self.nav_tools.viewport().update(); self._sync_segments()

    def set_font_size(self, size):
        app = QApplication.instance(); f = QFont(app.font())
        f.setPointSizeF(round(max(10.0, min(40.0, float(size))), 1)); app.setFont(f); self.settings.setValue("font_size", f.pointSizeF())
        base = f.pointSizeF()
        for w in QApplication.allWidgets():
            k = w.property("fscale")
            if k:
                ff = QFont(f); ff.setPointSizeF(base * float(k))
                if w.property("fbold"):
                    ff.setWeight(QFont.DemiBold)
                w.setFont(ff)
        self._style(); self.update_nav(); self._sync_segments()
        if getattr(self, "_tools_shown", None):
            self._show_tools(*self._tools_shown)

    def about(self):
        QMessageBox.about(self, "ursoUMAP", f"<b>ursoUMAP {__version__}</b><br>QC, integration, clustering, markers, figures and PPTX reports "
                                            "from Scanpy .h5ad or Seurat .rds.<br><br>© 2026 J. Ursus (@ursomics). MIT licence.")

    def open_manual(self):
        from ..manual import open_manual
        try:
            open_manual()
        except Exception as e:
            QMessageBox.warning(self, "User manual", str(e))

    def open_web(self):
        if getattr(sys, "frozen", False):   # the downloadable app has no separate python: serve the web UI from this process
            import socket, threading, webbrowser
            if getattr(self, "_web_port", None):
                webbrowser.open(f"http://127.0.0.1:{self._web_port}/"); return
            port = 8766
            for port in range(8766, 8800):
                with socket.socket() as s_:
                    if s_.connect_ex(("127.0.0.1", port)):
                        break
            from ..web.server import serve
            threading.Thread(target=serve, kwargs=dict(port=port, open_browser=True), daemon=True).start()
            self._web_port = port
            return
        import subprocess
        subprocess.Popen([sys.executable, "-m", "ursoumap.cli", "web"])

    # ------------------------------------------------------------ helpers
    def log(self, s):
        # Progress goes to the terminal and LOG_FILE; the latest line shows in the status bar while a task runs.
        # Errors are shown in a dialog by _task_done.
        s = str(s); print(s, flush=True)
        try:
            LOG_FILE.parent.mkdir(exist_ok=True)
            with LOG_FILE.open("a", encoding="utf-8") as fh:
                fh.write(s + "\n")
        except OSError:
            pass
        last = s.strip().splitlines()[-1] if s.strip() else ""
        if self.busy and last:
            self.status.showMessage(last)
            if self.progress.maximum() and (last.startswith("✓ ") or last.startswith("Integration skipped")):
                self.progress.setValue(min(self.progress.value() + 1, self.progress.maximum()))

    def obs_cols(self, cat=True):
        return [c["name"] for c in self.p.obs_columns() if c["categorical"] or not cat]

    def _detect_tools(self):
        from ..tools import detect, describe
        d = detect(); desc = describe()
        self.bridge.tools.emit(d, desc)

    def _show_tools(self, d, desc):
        while self.tool_box.count():
            w = self.tool_box.takeAt(0).widget()
            if w:
                w.hide(); w.setParent(None); w.deleteLater()
        from ..tools import install_info
        info = install_info(); self._tools_shown = (d, desc)
        rh = int(QFontMetrics(QApplication.font()).height() * 1.75)   # same height for every row, with or without a button
        for k, v in d.items():
            row = QWidget(); row.setFixedHeight(rh); h = QHBoxLayout(row); h.setContentsMargins(4, 0, 0, 0); h.setSpacing(8)
            l = QLabel(f"<span style='color:{'#3fb950' if v else '#f0716b'}'>●</span>&nbsp; "
                       + (f"<b>{k}</b>" if v else f"<span style='color:gray'>{k}</span>"))
            na = info.get("unavailable", {}).get(k)
            tip = desc[k] + (f"\n\n{na}" if na and not v else "")
            # rich text so Qt wraps it in a box (plain one-line tooltips ran off the window edge)
            l.setToolTip("<p style='white-space:normal;max-width:320px'>" + html_escape(tip).replace("\n", "<br>") + "</p>")
            scaled(l, 0.9); h.addWidget(l, 1)
            if not v and na:
                n_ = QLabel("n/a"); n_.setToolTip(na); n_.setStyleSheet("color:gray"); scaled(n_, 0.8); h.addWidget(n_)
            elif not v and info["available"]:
                b = QPushButton("Install"); b.setObjectName("inst"); b.setToolTip(f"Install {k} into this conda environment ({', '.join(info['packages'].get(k, []))})")
                scaled(b, 0.85); b.setFixedHeight(rh - 4); b.clicked.connect(lambda _=False, k=k: self.install_tool(k)); h.addWidget(b)
            self.tool_box.addWidget(row)
        missing = [k for k, v in d.items() if not v and k not in info.get("unavailable", {})]
        if missing and info["available"]:
            b = QPushButton(f"Install all missing ({len(missing)})"); b.setObjectName("inst"); scaled(b, 0.9); b.setFixedHeight(int(rh * 1.15))
            b.setToolTip("Installs " + ", ".join(missing) + " one after another")
            b.clicked.connect(lambda _=False, m=missing: self.install_all(m)); self.tool_box.addWidget(b)
        if not info["available"]:
            why = QLabel(info["reason"]); why.setWordWrap(True); why.setStyleSheet("color:gray"); scaled(why, 0.8); self.tool_box.addWidget(why)

    def install_tool(self, name):
        from ..tools import install, detect
        if QMessageBox.question(self, "Install", f"Install {name} into this environment? This can take several minutes.") != QMessageBox.Yes:
            return

        def job():
            install([name], log=self.bridge.line.emit)
            return detect(refresh=True)
        self.task(f"Install {name}", job, lambda d: self._detect_tools_async())

    def install_all(self, names):
        from ..tools import install_each, detect
        if QMessageBox.question(self, "Install all missing", f"Install {', '.join(names)} into this environment?\n\n"
                                "They are installed one after another; this can take 10–30 minutes. A failure is reported and the rest still install.") != QMessageBox.Yes:
            return

        def job():
            res = install_each(names, log=self.bridge.line.emit); detect(refresh=True); return res

        def done(res):
            self._detect_tools_async(); res = res or {}; bad = [n for n, v in res.items() if v != "ok"]; ok = [n for n, v in res.items() if v == "ok"]
            msg = (f"Installed: {', '.join(ok)}." if ok else "Nothing was installed.") + (f"\n\nNot installed: {', '.join(bad)}." if bad else "")
            if bad:
                msg += f"\n\nThe reason is in the log file (View ▸ Open log file):\n{LOG_FILE}"
                QMessageBox.warning(self, "Install all missing", msg)
            else:
                QMessageBox.information(self, "Install all missing", msg)
        self.task("Install all missing", job, done, steps=len(names))

    def _detect_tools_async(self):
        threading.Thread(target=self._detect_tools, daemon=True).start()

    @staticmethod
    def _wrap(text):
        l = QLabel(text); l.setWordWrap(True); return l

    def page(self, title, sub):
        sc = QScrollArea(); sc.setWidgetResizable(True); sc.setFrameShape(QFrame.NoFrame); sc.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        w = QWidget(); v = QVBoxLayout(w); v.setContentsMargins(36, 24, 36, 30); v.setSpacing(14)
        v.addWidget(h1(title)); v.addWidget(dim(sub)); sc.setWidget(w); sc.body = v
        return sc

    def update_nav(self):
        st = self.p.status()
        for i, pg in enumerate(PAGES):
            k = pg["key"]; x = st.get(k, {})
            if k in S.STEP:
                sub = ("out of date · " if x.get("stale") else "") + (x["summary"] if (x.get("done") or x.get("skipped")) else pg["sub"])
                state = "stale" if x.get("stale") else "done" if (x.get("done") or x.get("skipped")) else ""
            else:
                sub = {"plots": f"{len(self.p.figures)} figures saved", "report": "PPTX, DOCX, tables, objects",
                       "subset": f"subset {self.p.branch}" if self.p.branch else f"{len(self.root.branches)} subset" + ("" if len(self.root.branches) == 1 else "s")}[k]; state = ""
            sub = sub if len(sub) < 70 else sub[:68] + "…"
            lw, r = self._nav_at(k); it = lw.item(r); it.setData(NAV_SUB, sub); it.setData(NAV_STATE, state)
        self._fit_nav(); QTimer.singleShot(0, self._fit_nav)   # again once the sidebar width has settled

    def _about_card(self, s):
        """About this step: input → action → output (with this project's numbers), then Why / What it does / What to check.
        Click the heading to fold it away (remembered)."""
        a = S.ABOUT.get(s["key"], {}); nums = self.p.about_numbers(s["key"])
        box = QFrame(); box.setObjectName("card")
        box.setStyleSheet(f"QFrame#card{{border-left: 5px solid {ACCENT};}}")
        v = QVBoxLayout(box); v.setContentsMargins(20, 12, 20, 16); v.setSpacing(10)
        head = scaled(QPushButton(), 1.2, True); head.setFlat(True); head.setCursor(Qt.PointingHandCursor)
        head.setStyleSheet("QPushButton{text-align:left;border:none;background:transparent;padding:2px 0;min-height:0px;}")
        body = QWidget(); bl = QHBoxLayout(body); bl.setContentsMargins(0, 0, 0, 0); bl.setSpacing(22)

        def node(title, sub, accent=False):
            f = QFrame(); f.setStyleSheet(f"QFrame{{border:1.5px solid {ACCENT if accent else 'palette(mid)'};border-radius:10px;"
                                          f"{'background:' + ACCENT + ';' if accent else ''}}} QLabel{{border:none;background:transparent;"
                                          f"{'color:white;' if accent else ''}}}")
            fl = QVBoxLayout(f); fl.setContentsMargins(12, 8, 12, 8); fl.setSpacing(2)
            t = scaled(QLabel(title), 1.05, True); t.setAlignment(Qt.AlignCenter); t.setWordWrap(True); fl.addWidget(t)
            if sub:
                u = scaled(QLabel(sub), 0.9); u.setAlignment(Qt.AlignCenter); u.setWordWrap(True)
                if not accent:
                    u.setStyleSheet(f"color:{ACCENT};font-weight:600;border:none;background:transparent;")
                fl.addWidget(u)
            f.setMinimumWidth(120); return f
        scheme = QWidget(); sl = QHBoxLayout(scheme); sl.setContentsMargins(0, 0, 0, 0); sl.setSpacing(6)
        for i, (t, sub, acc) in enumerate(((a.get("inp", ""), nums["inp"] or a.get("inp2", ""), False), (a.get("act", ""), "", True),
                                           (a.get("out", ""), nums["out"], False))):
            sl.addWidget(node(t, sub, acc), 1)
            if i < 2:
                ar = scaled(QLabel("→"), 1.4, True); ar.setStyleSheet("color:gray"); sl.addWidget(ar)
        bl.addWidget(scheme, 5)
        txt = QWidget(); tl = QVBoxLayout(txt); tl.setContentsMargins(0, 0, 0, 0); tl.setSpacing(6)
        for lab, key in (("Why", "why"), ("What it does", "does"), ("What to check", "check")):
            l = QLabel(f"<span style='color:{ACCENT};font-weight:700'>{lab}</span>&nbsp;&nbsp;{a.get(key, '')}"); l.setWordWrap(True); scaled(l, 1.05); tl.addWidget(l)
        more = QLabel(f"<a href='#' style='color:gray'>More detail</a>"); scaled(more, 0.9); tl.addWidget(more)
        det = QLabel(s.get("intro", "")); det.setWordWrap(True); det.setStyleSheet("color:gray"); det.hide(); tl.addWidget(det)
        more.linkActivated.connect(lambda *_: (det.setVisible(not det.isVisible()), more.setText(f"<a href='#' style='color:gray'>{'Less detail' if det.isVisible() else 'More detail'}</a>")))
        bl.addWidget(txt, 6)
        v.addWidget(head); v.addWidget(body)
        sk = "about_folded"

        def show(folded):
            body.setVisible(not folded); head.setText(("▸  " if folded else "▾  ") + "About this step")
            head.setToolTip("Click to " + ("show" if folded else "hide") + " the explanation (remembered for every step)")
        folded = str(self.settings.value(sk, False)).lower() == "true"
        head.clicked.connect(lambda: (self.settings.setValue(sk, body.isVisible()), show(body.isVisible())))
        show(folded)
        return box

    def _fit_studio(self):
        """Plot studio fills the window height exactly: each column scrolls on its own, no blank space below."""
        sp = getattr(self, "_studio_split", None)
        try:
            if sp is None or not sp.isVisible():
                return
        except RuntimeError:   # page closed
            self._studio_split = None; return
        sa = sp.parentWidget()
        while sa is not None and not isinstance(sa, QScrollArea):
            sa = sa.parentWidget()
        if sa is None:
            return
        top = sp.mapTo(sa.widget(), QPoint(0, 0)).y()
        sp.setFixedHeight(max(520, sa.viewport().height() - top - 12))

    def eventFilter(self, obj, e):
        if obj is getattr(self, "stack", None) and e.type() == QEvent.Resize:
            QTimer.singleShot(0, self._fit_studio)
        # the step list's font or width changes after zoom/theme/resize: refit its height so no step is cut off
        if obj in (getattr(self, "nav", None), getattr(self, "nav_tools", None)) and e.type() in (QEvent.FontChange, QEvent.Resize, QEvent.StyleChange):
            QTimer.singleShot(0, self._fit_nav)
        return super().eventFilter(obj, e)

    def _nav_at(self, key):
        """(list, row) of a page in the sidebar: the Steps list or the Tools list."""
        ks = [s["key"] for s in S.STEPS]
        return (self.nav, ks.index(key)) if key in ks else (self.nav_tools, [s["key"] for s in S.EXTRA_PAGES].index(key))

    def _fit_nav(self):
        # height = where the laid-out last step ends, so the list never scrolls or clips
        for lw in (self.nav, self.nav_tools):
            lw.scrollToTop(); lw.doItemsLayout()
            last = lw.visualItemRect(lw.item(lw.count() - 1))
            lw.setFixedHeight(last.bottom() + 2 * lw.frameWidth() + 6)
        self.branch_box.clear(); self.branch_box.addItem("main project (all cells)", "")
        for b in self.root.branches:
            self.branch_box.addItem(f"subset: {b}", b)
        self.branch_box.setCurrentIndex(max(0, self.branch_box.findData(self.p.branch or "")))
        self.branch_box.setVisible(bool(self.root.branches))
        self.setWindowTitle(f"ursoUMAP — {self.p.name}" + (f"  [{self.p.outdir}]" if self.p.adata is not None else ""))

    def _keep_studio_edit(self):
        """Leaving Plot studio after editing a step's figure: remember the edit so the step shows the edited figure."""
        o = getattr(self, "_edit_origin", None); self._edit_origin = None
        if not o or not getattr(self, "studio_plot", None) or self.studio_plot[0] != o["kind"]:
            return
        kind, args = self.studio_plot; st = S.coerce_style(self.style)
        if json.dumps([args, st], sort_keys=True, default=str) == o["start"]:
            return   # nothing changed
        self.p.set_preview_edit(o["key"], kind, copy.deepcopy(args), copy.deepcopy(st))

    def go(self, key):
        if getattr(self, "cur", None) == "plots" and key != "plots":
            self._keep_studio_edit()
        if key == "plots" and getattr(self, "cur", None) not in (None, "plots") and not getattr(self, "_studio_rebuild", False):
            self._studio_from_next = self.cur
        self.cur = key
        i = [p["key"] for p in PAGES].index(key)
        lw, r = self._nav_at(key)
        for other in (self.nav, self.nav_tools):   # one highlighted page across both groups
            other.blockSignals(True); other.setCurrentRow(r if other is lw else -1); other.blockSignals(False)
        old = self.stack.currentWidget()
        pg = PAGES[i]
        w = self.page(pg["title"], (f"Subset {self.p.branch} · " if self.p.branch else "") + pg["sub"])
        if key in S.STEP:
            self._page_step(w.body, S.STEP[key])
        else:
            getattr(self, f"_page_{key}")(w.body)
        if key != "plots":   # Plot studio fills the window and has its own Back button
            w.body.addWidget(self._step_nav(i))
        w.body.addStretch(1)
        for cb in w.findChildren(QComboBox):   # long choices must not force the page wider than the window
            cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon); cb.setMinimumContentsLength(8)
        self.stack.addWidget(w); self.stack.setCurrentWidget(w)
        if old is not None:
            self.stack.removeWidget(old); old.deleteLater()
        self.update_nav()

    def _step_nav(self, i):
        """← Previous step / Next step → at the bottom of a page, named after the pages they open."""
        bar = QWidget(); h = QHBoxLayout(bar); h.setContentsMargins(0, 10, 0, 4)
        if i > 0:
            pv = PAGES[i - 1]; b = scaled(QPushButton(f"←  {_num(pv)}{pv['title']}".replace('&', '&&')), 1.0)
            b.setToolTip("Previous step"); b.clicked.connect(lambda: self.go(pv["key"])); h.addWidget(b)
        h.addStretch(1)
        if i + 1 < len(PAGES):
            nx = PAGES[i + 1]; b = scaled(QPushButton(f"Next: {_num(nx)}{nx['title']}  →".replace('&', '&&')), 1.0, True)
            b.setToolTip("Next step"); b.clicked.connect(lambda: self.go(nx["key"])); h.addWidget(b)
        return bar

    # ------------------------------------------------------------ background tasks
    def task(self, title, fn, after=None, steps=0):
        if self.busy:
            QMessageBox.information(self, "Busy", "Something is still running. Wait for it to finish."); return
        self.busy = True; self.run_side.setEnabled(False); self.status.showMessage(f"{title}…")
        if steps:  # step-by-step bar ("2 of 7 steps"); otherwise a busy bar
            self.progress.setRange(0, steps); self.progress.setValue(0); self.progress.setFormat("%v of %m steps")
            self.progress.setStyleSheet(f"QProgressBar {{ border: 1px solid palette(mid); border-radius: 5px; text-align: center; }}"
                                        f"QProgressBar::chunk {{ background: {ACCENT}; border-radius: 4px; }}")
        else:  # native busy animation (a stylesheet would stop it)
            self.progress.setRange(0, 0); self.progress.setFormat(""); self.progress.setStyleSheet("")
        self.progress.show()
        self.log(f"── {title}")
        self._after = after

        def t():
            try:
                res = fn(); self.bridge.done.emit(title, True, "", res)
            except BaseException as e:  # noqa
                import traceback
                self.bridge.line.emit(traceback.format_exc()); self.bridge.done.emit(title, False, f"{type(e).__name__}: {e}", None)
        threading.Thread(target=t, daemon=True).start()

    def _task_done(self, title, ok, err, res):
        self.busy = False; self.run_side.setEnabled(True); self.progress.hide()
        if ok:
            self.status.showMessage(f"✓ {title}", 8000)
        else:
            self.log("ERROR: " + err); self.status.showMessage(f"✗ {title}: {err}", 15000)
            QMessageBox.warning(self, title, err)
        after = getattr(self, "_after", None); self._after = None
        if after and ok:
            after(res)
        else:
            self.go(self.cur)

    def render_image(self, label, kind, args, style=None, dpi=None):
        """Draw a preview at the pixel size it is shown at (x2 on Retina), so it is sharp at any window size."""
        from ..plots import preview_png
        p = self.p
        r = min(2.0, max(1.0, self.devicePixelRatioF()))
        if dpi is None:
            win = float(S.coerce_style(style if style is not None else p.style)["width"])
            px = max(label.width() - 4, 420); label.drawn_for = label.width()
            dpi = max(72, min(500, int(px * r / max(win, 1.0))))
            if isinstance(label, ImageLabel):
                label.rerender = lambda: self.render_image(label, kind, args, style)
        else:
            dpi = int(dpi * r)

        def t():
            try:
                with LOCK:
                    data = preview_png(p, kind, args, style if style is not None else p.style, dpi=dpi)
                self.bridge.image.emit(label, data)
            except Exception as e:
                self.bridge.image.emit(label, e)
        threading.Thread(target=t, daemon=True).start()

    def _image_ready(self, label, data):
        try:
            if isinstance(data, Exception):
                label.setText(str(data)); label.setWordWrap(True)
            else:
                label.set_png(data)
        except RuntimeError:
            pass  # the page was closed

    # ------------------------------------------------------------ project
    def open_data(self):
        f, _ = QFileDialog.getOpenFileName(self, "Open single-cell data", str(Path.home()), "Single-cell data (*.h5ad *.rds *.h5 *.loom)")
        if f:
            self.new_project(f)

    def new_project(self, f):
        base = Path(f).with_suffix("")
        self.p = Project(str(base) + "_ursoumap", name=base.name); self.p.params["data"]["path"] = f; self.root = self.p
        self.p.listeners.append(self.bridge.line.emit); self.style = copy.deepcopy(self.p.style); self.report_sel = None
        self.go("data")

    def blank_project(self):
        """Start over with an empty project (same as the web UI's New project). Saved results on disk are kept."""
        if self.busy:
            QMessageBox.information(self, "Busy", "Something is still running. Wait for it to finish."); return
        if self.p.adata is not None and QMessageBox.question(
                self, "Start over", "Close the current analysis and start an empty one? Its saved results stay in its output folder.") != QMessageBox.Yes:
            return
        self.p = Project(Path.home() / "ursoumap_out"); self.root = self.p
        self.p.listeners.append(self.bridge.line.emit); self.style = copy.deepcopy(self.p.style); self.report_sel = None; self.forms.clear()
        self.go("data")

    def open_project(self):
        d = QFileDialog.getExistingDirectory(self, "Open an earlier ursoUMAP output folder (with project.json)", str(Path.home()))
        if not d:
            return
        if not (Path(d) / "project.json").exists():
            QMessageBox.warning(self, "Open output folder", f"{d} has no ursoUMAP results (project.json)."); return

        def load():
            return Project.load(d)

        def done(p):
            self.p = p; p.listeners.append(self.bridge.line.emit)
            self.root = Project.load(p.parent, load_data=False) if p.parent else p
            self.style = copy.deepcopy(p.style); self.report_sel = None
            self.go("cluster" if "cluster" in p.done else "data")
        self.task(f"Open {d}", load, done)

    def switch_branch(self, name):
        if (name or None) == self.p.branch:
            return
        target = self.root.outdir / "branches" / name if name else self.root.outdir

        def load():
            return Project.load(target)

        def done(p):
            self.p = p; p.listeners.append(self.bridge.line.emit)
            if not name:
                self.root = p
            self.style = copy.deepcopy(p.style); self.report_sel = None; self.go(self.cur)
        self.task(f"Switch to {'subset ' + name if name else 'main project'}", load, done)

    # ------------------------------------------------------------ step pages
    # ------------------------------------------------------------ package report (sessionInfo style)
    def package_report(self, fmt, on_page=False, all_packages=False):
        from ..report.session import build
        p = self.p

        def done(out):
            if on_page:
                self.go("report")
                if getattr(self, "pkg_out", None) is not None:
                    self.pkg_out.setText(f"<a href='{QUrl.fromLocalFile(out).toString()}'>Open {Path(out).name}</a>")
                return
            self.go(self.cur)
            if QMessageBox.question(self, "Package report", f"Saved:\n{out}\n\nOpen it now?") == QMessageBox.Yes:
                QDesktopServices.openUrl(QUrl.fromLocalFile(out))
        self.task(f"Package report (.{fmt})", lambda: build(p, fmt, log=self.bridge.line.emit, only_used=not all_packages), done)

    # ------------------------------------------------------------ "Save after this step" (one file, <name>_latest.<ext>, overwritten each time)
    def _save_bar(self, key):
        p = self.p; fmt = p.autosave.get(key, "")
        w = QWidget(); h = QHBoxLayout(w); h.setContentsMargins(0, 6, 0, 0); h.setSpacing(12)
        cb = QCheckBox("Save after this step"); cb.setChecked(bool(fmt)); h.addWidget(cb)
        combo = QComboBox(); combo.addItem(".h5ad (Scanpy)", "h5ad"); combo.addItem(".rds (Seurat, needs R)", "rds")
        combo.setCurrentIndex(1 if fmt == "rds" else 0); combo.setEnabled(bool(fmt)); combo.setToolTip("File type"); h.addWidget(combo)
        hint = dim(""); h.addWidget(hint, 1)

        def show():
            f = p.autosave.get(key)
            hint.setText(f"Writes {p.latest_file(f).name} in the output folder when this step finishes, replacing the earlier copy." if f
                         else "Off. Tick it to keep an up-to-date copy of the data after this step (one file, updated each time).")

        def changed(*_):
            combo.setEnabled(cb.isChecked())
            try:
                p.set_autosave(key, combo.currentData() if cb.isChecked() else "")
            except Exception as e:
                QMessageBox.warning(self, "Save after this step", str(e))
            show()
            self.status.showMessage(f"Save after {S.STEP[key]['title']}: " + (f".{p.autosave[key]}" if key in p.autosave else "off"), 5000)
        cb.toggled.connect(changed); combo.currentIndexChanged.connect(changed); show()
        return w

    def _page_step(self, v, s):
        p = self.p
        v.addWidget(self._about_card(s))
        c, cv = card("Settings", S.SECTION_HELP["settings"])
        form = Form(s["fields"], p.params[s["key"]], self.obs_cols, pick_parent=self); self.forms[s["key"]] = form; cv.addWidget(form)
        if s["key"] == "data":
            def autofill():
                vals = form.values(); f = vals.get("path")
                if f and vals.get("outdir") in ("", "ursoumap_out", str(Path.home() / "ursoumap_out")):
                    form.set_value("outdir", str(Path(f).with_suffix("")) + "_ursoumap"); form.set_value("name", Path(f).stem)
                if f and Path(f).expanduser().is_file() and str(Path(f).expanduser()) != (p.inspect_info or {}).get("path"):
                    QTimer.singleShot(0, lambda: self.inspect_file(form.values()))   # read the file as soon as it is chosen
            form.changed.connect(autofill)
        row = QHBoxLayout()
        b = primary(f"▶  Run {s['title']}".replace("&", "&&")); b.clicked.connect(lambda: self.run_step(s["key"])); row.addWidget(b)
        if s["key"] != "data":
            b2 = QPushButton("Run this and all later steps"); b2.clicked.connect(lambda: self.run_from(s["key"])); row.addWidget(b2)
            b2.setToolTip(RUN_NOTE)
        else:
            b2 = QPushButton("Open earlier output folder…"); b2.setToolTip("Continue an earlier analysis: pick its output folder (it has a project.json)")
            b2.clicked.connect(self.open_project); row.addWidget(b2)
        row.addStretch(1)
        run_note = dim(RUN_NOTE) if s["key"] != "data" else None
        if s["key"] == "data":   # Data: file details and the cell metadata come before the Run button
            self._file_info(cv); v.addWidget(c)
            if p.meta_target() is not None:
                self._meta_card(v)
            v.addLayout(row); v.addWidget(self._save_bar(s["key"]))
        else:
            cv.addLayout(row); cv.addWidget(run_note); cv.addWidget(self._save_bar(s["key"])); v.addWidget(c)
        d = p.done.get(s["key"])
        c, cv = card("Result" + ("  (out of date: an earlier step was re-run)" if d and d.get("stale") else ""), S.SECTION_HELP["result"])
        if not d or p.adata is None:
            cv.addWidget(dim("Not run yet."))
        else:
            cv.addWidget(self._wrap(f"<b style='color:#3fb950'>{d.get('summary', '')}</b> &nbsp; · &nbsp; {d.get('n_cells', 0):,} cells · {d.get('n_genes', 0):,} genes · "
                                f"{d.get('time', '')} s · {d.get('at', '')}"))
            if d.get("save_error"):
                cv.addWidget(self._wrap(f"<span style='color:#f0716b'>Could not save after this step: {html_escape(d['save_error'])}</span>"))
            elif d.get("saved"):
                sl = QLabel(f"<span style='color:#3fb950'>✓ Saved to</span> <a href='{QUrl.fromLocalFile(d['saved']['path']).toString()}'>{html_escape(Path(d['saved']['path']).name)}</a>"
                            f" · {d['saved'].get('at', '')}"); sl.setOpenExternalLinks(True); cv.addWidget(sl)
            self._result_extra(cv, s["key"], d)
            grid = QGridLayout(); grid.setSpacing(12); n = 0
            figs = []
            for k_, a_ in PREVIEWS.get(s["key"], []):   # (kind, default args, key, edited args, edited style or None)
                if s["key"] == "cluster" and k_ in SWEEP_FIGS and not len(p.adata.uns.get("urso", {}).get("resolutions", [])):
                    continue   # k-means / hierarchical / HDBSCAN make no resolution sweep
                a0 = self._fig_args(a_); key = preview_key(s["key"], k_, a0); ed = p.preview_edits.get(key)
                figs.append((k_, a0, key, ed["args"] if ed else a0, ed["style"] if ed else None))
            if len(figs) > 1:
                ab = QHBoxLayout(); ab.addWidget(dim(f"{len(figs)} figures from this step. Click a figure to see it full size.")); ab.addStretch(1)
                sa = QPushButton(f"Save all {len(figs)} figures"); sa.setToolTip("Save every figure below to the figures folder (and the report list)")
                sa.clicked.connect(lambda _=False, fs=[(f[0], f[3], f[4]) for f in figs]: self.save_figs(fs)); ab.addWidget(sa); cv.addLayout(ab)
            for kind, a0, key, args, est in figs:
                box, bv = card(); hdr = QHBoxLayout()
                lbl = S.PLOT[kind]["label"] + (f" · {args['color']}" if args.get("color") else "") + (f" · {args['stage']}" if args.get("stage") else "")
                tl_ = QLabel(f"<b>{lbl}</b>" + ("  <span style='color:gray'>· edited</span>" if est is not None else "")); tl_.setWordWrap(True); hdr.addWidget(tl_, 1)
                if est is not None:
                    tl_.setToolTip("This figure shows your Plot studio edits")
                    rb = QPushButton("Reset"); rb.setToolTip("Show the default figure again")
                    rb.clicked.connect(lambda _=False, k=key: (p.set_preview_edit(k), self.go(self.cur))); hdr.addWidget(rb)
                sb = QPushButton("Save figure"); sb.setObjectName("small"); sb.clicked.connect(lambda _=False, k=kind, a=args, st=est: self.save_fig(k, a, st)); hdr.addWidget(sb)
                eb = QPushButton("Edit…"); eb.setToolTip("Edit in Plot studio")
                # open Plot studio with exactly the figure shown here: its edited style, or the project style it is drawn with
                eb.clicked.connect(lambda _=False, k=kind, a=args, key=key, st=est: self.edit_in_studio(k, a, key, st if st is not None else p.style)); hdr.addWidget(eb)
                bv.addLayout(hdr); im = ImageLabel(); im.setText("drawing…"); bv.addWidget(im)
                wide = kind in ("integration", "umap_grid", "dotplot", "scib")
                if wide:
                    if n % 2:
                        n += 1
                    grid.addWidget(box, n // 2, 0, 1, 2); n += 2
                else:
                    grid.addWidget(box, n // 2, n % 2); n += 1
                self.render_image(im, kind, args, est)
            cv.addLayout(grid)
            if s["key"] == "cluster" and d.get("sweep"):
                self._res_picker(cv, d)
        v.addWidget(c)
        if s["key"] == "markers" and p.adata is not None:
            self._labels_card(v)

    # ------------------------------------------------------------ file details before Run (step 1)
    def inspect_file(self, vals):
        p = self.p
        p.params["data"].update(vals)
        try:
            info = p.inspect(vals["path"])
        except Exception as e:
            self.status.showMessage(f"Could not read the file: {e}", 10000); return
        sk = p.params["data"].get("sample_key")
        if info.get("sample_key") and (not sk or (p.preview is not None and sk not in p.preview.obs)):
            p.params["data"]["sample_key"] = info["sample_key"]
        self.go(self.cur)

    def _file_info(self, cv):
        from ..project import urso_source
        p = self.p; i = p.inspect_info
        if not i or (p.adata is not None and urso_source(p.adata) == i.get("path")):
            return
        box = QFrame(); box.setObjectName("finfo"); bl = QVBoxLayout(box); bl.setContentsMargins(12, 10, 12, 10)
        if i.get("note"):
            t = f"<b>{Path(i['path']).name}</b> · {i['size_mb']} MB · {i['note']}"
        else:
            bits = [f"<b style='color:#1a7f4b'>{i['n_cells']:,} cells</b>", f"{i['n_genes']:,} genes",
                    f"raw counts in {i['counts']}" if i["counts"] else "<b style='color:#c53030'>no raw counts found: set 'Raw counts are in'</b>",
                    f"species looks {i['species']}", f"sample column: {i['sample_key']}" if i["sample_key"] else "no sample column found"]
            if i.get("layers"):
                bits.append("layers: " + ", ".join(i["layers"]))
            if i.get("obsm"):
                bits.append("embeddings: " + ", ".join(i["obsm"]))
            bits.append(f"{len(p.obs_columns())} metadata columns (below)")
            t = "<b>In this file</b> (read without loading the data; press Run to load it)<br>" + " &nbsp;·&nbsp; ".join(bits)
        lb = QLabel(t); lb.setWordWrap(True); lb.setTextFormat(Qt.RichText); bl.addWidget(lb)
        box.setStyleSheet("#finfo { border: 1px solid palette(mid); border-radius: 8px; }")
        cv.addWidget(box)

    # ------------------------------------------------------------ cell metadata (step 1)
    def _meta_edit(self, op):
        try:
            with LOCK:
                msg = self.p.meta_edit(op)
        except Exception as e:
            QMessageBox.warning(self, "Cell metadata", str(e)); return False
        self.status.showMessage(msg, 10000); self.go(self.cur); return True

    def _meta_card(self, v):
        p = self.p; obs = p.meta_target().obs
        c, cv = card("Cell metadata", S.SECTION_HELP["metadata"])
        tw = QTableWidget(); tw.setColumnCount(3); tw.setHorizontalHeaderLabels(["Column", "Values", "Examples"]); tw.verticalHeader().hide()
        tw.setSelectionBehavior(QAbstractItemView.SelectRows); tw.setSelectionMode(QAbstractItemView.SingleSelection); tw.setEditTriggers(QAbstractItemView.NoEditTriggers)
        tw.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch); tw.setRowCount(len(obs.columns))
        for i, col in enumerate(obs.columns):
            sr = obs[col]; n = sr.nunique()
            num = sr.dtype.kind in "fiu" and n > 60
            ex = (f"{sr.min():.3g} … {sr.max():.3g}" if num else ", ".join(map(str, list(dict.fromkeys(sr.astype(str)))[:6])))
            for j, val in enumerate((str(col), "number" if num else f"{n:,}", ex)):
                tw.setItem(i, j, QTableWidgetItem(val))
        tw.resizeRowsToContents(); rh = tw.verticalHeader().defaultSectionSize()
        tw.setFixedHeight(min(320, tw.horizontalHeader().sizeHint().height() + rh * max(1, len(obs.columns)) + 6))
        bar = QHBoxLayout(); cv.addLayout(bar); cv.addWidget(tw)
        cv.addWidget(dim("Select a column in the table to rename it, change its values or delete it."))
        bar2 = QHBoxLayout(); cv.addLayout(bar2)

        def sel():
            r = tw.currentRow()
            if r < 0:
                QMessageBox.information(self, "Cell metadata", "Select a column in the table first."); return None
            return tw.item(r, 0).text()

        def rename():
            col = sel()
            if col:
                new, ok = QInputDialog.getText(self, "Rename column", f"New name for '{col}'", text=col)
                if ok and new.strip() and new.strip() != col:
                    self._meta_edit(dict(kind="rename", old=col, new=new.strip()))

        def delete():
            col = sel()
            if col and QMessageBox.question(self, "Delete column", f"Delete the column '{col}'?") == QMessageBox.Yes:
                self._meta_edit(dict(kind="delete", column=col))

        def values(col=None, new_name=None):
            col = col or sel()
            if not col:
                return
            vals = p.meta_values(col)
            d = QDialog(self); d.setWindowTitle(f"Values of '{col}'"); d.resize(560, 560); dl = QVBoxLayout(d)
            dl.addWidget(dim("Type a new value next to each value you want to change (paste a column from Excel with Cmd/Ctrl+V). "
                             "Values left empty stay as they are."))
            fr = QHBoxLayout(); fr.addWidget(QLabel("Save as column")); nm = QLineEdit(new_name or col); fr.addWidget(nm, 1); dl.addLayout(fr)
            t = QTableWidget(len(vals), 3); t.setHorizontalHeaderLabels(["Value", "Cells", "New value"]); t.verticalHeader().hide()
            t.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch)
            for i, x in enumerate(vals):
                for j, val in enumerate((x["name"], f"{x['n']:,}", "")):
                    it = QTableWidgetItem(val)
                    if j != 2:
                        it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                    t.setItem(i, j, it)

            def paste(e, orig=t.keyPressEvent):
                if e.matches(QKeySequence.Paste):
                    r0 = max(0, t.currentRow())
                    for k, l in enumerate(QGuiApplication.clipboard().text().splitlines()):
                        if r0 + k < t.rowCount():
                            t.item(r0 + k, 2).setText(l.split("\t")[-1].strip())
                    return
                orig(e)
            t.keyPressEvent = paste; dl.addWidget(t, 1)
            bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel); bb.accepted.connect(d.accept); bb.rejected.connect(d.reject); dl.addWidget(bb)
            if d.exec() == QDialog.Accepted:
                m = {t.item(i, 0).text(): t.item(i, 2).text().strip() for i in range(t.rowCount()) if t.item(i, 2).text().strip()}
                self._meta_edit(dict(kind="map", source=col, column=nm.text().strip(), map=m))

        def from_barcode():
            d = QDialog(self); d.setWindowTitle("New column from the cell barcode"); dl = QVBoxLayout(d)
            ex = [str(x) for x in p.meta_target().obs_names[:3]]
            dl.addWidget(dim("Barcodes look like: " + ", ".join(ex)))
            fl = QFormLayout(); nm = QLineEdit("sample"); sp = QLineEdit("-"); pt = QComboBox(); pt.setEditable(True); pt.addItems(["last", "first", "2", "3", "4"])
            fl.addRow("New column", nm); fl.addRow("Split at", sp); fl.addRow("Take part", pt); dl.addLayout(fl)
            pv = dim(""); dl.addWidget(pv)

            def show():
                from .. import meta as M
                try:
                    pv.setText("Gives: " + ", ".join(M.barcode_part(ex, sp.text(), pt.currentText())))
                except Exception as e:
                    pv.setText(str(e))
            for w_ in (sp.textChanged, pt.currentTextChanged):
                w_.connect(show)
            show()
            bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel); bb.accepted.connect(d.accept); bb.rejected.connect(d.reject); dl.addWidget(bb)
            if d.exec() == QDialog.Accepted:
                self._meta_edit(dict(kind="barcode", column=nm.text().strip(), sep=sp.text(), part=pt.currentText()))

        def imp():
            f, _ = QFileDialog.getOpenFileName(self, "Import cell metadata", str(Path.home()), "Tables (*.csv *.tsv *.txt)")
            if f:
                self._meta_edit(dict(kind="import", table=f))

        def per_sample():
            cols = [o["name"] for o in p.obs_columns() if o["categorical"]]
            if not cols:
                QMessageBox.information(self, "Cell metadata", "There is no column to group by yet. Add one from the barcode or import a table first."); return
            d = QDialog(self); d.setWindowTitle("Add information per sample"); d.resize(760, 560); dl = QVBoxLayout(d)
            dl.addWidget(dim("One row per sample (or per value of the column you pick). Press ＋ Add column for each piece of information "
                             "(condition, age, sex …), then fill in a value for each row. Paste from Excel with Cmd/Ctrl+V. Empty cells keep their current value."))
            fl = QFormLayout(); src = QComboBox(); src.addItems(cols)
            sk = p.params["data"].get("sample_key")
            if sk in cols:
                src.setCurrentText(sk)
            fl.addRow("One row per value of", src); dl.addLayout(fl)
            names = ["condition"]
            tb = QHBoxLayout(); dl.addLayout(tb)
            t = QTableWidget(); t.verticalHeader().hide(); dl.addWidget(t, 1)
            dl.addWidget(dim("Rows are the samples found in your data, so they are fixed here. Double-click a column title to rename it."))
            state = {}

            def cur_names():
                return list(names)

            def add_col():
                n, ok = QInputDialog.getText(d, "Add column", "Name of the new column (e.g. condition, age, sex)")
                n = n.strip()
                if ok and n and n not in names:
                    keep(); names.append(n); build(); t.setCurrentCell(0, t.columnCount() - 1); t.setFocus()

            def remove_col():
                j = t.currentColumn()
                if not names:
                    return
                i = j - 2 if j >= 2 else len(names) - 1
                keep(); names.pop(i); build()

            def rename_col(j):
                if j < 2:
                    return
                old = names[j - 2]
                n, ok = QInputDialog.getText(d, "Rename column", "New name", text=old)
                n = n.strip()
                if ok and n and n not in names:
                    keep()
                    for k in [k for k in state if k[1] == old]:
                        state[(k[0], n)] = state.pop(k)
                    names[j - 2] = n; build()
            for txt, fn in (("＋  Add column", add_col), ("－  Remove column", remove_col)):
                b = QPushButton(txt); b.clicked.connect(fn); tb.addWidget(b)
            tb.addStretch(1)
            t.horizontalHeader().sectionDoubleClicked.connect(rename_col)

            def keep():   # remember what was typed before rebuilding
                for i in range(t.rowCount()):
                    for j in range(2, t.columnCount()):
                        it = t.item(i, j)
                        if it is not None:
                            state[(t.item(i, 0).text(), t.horizontalHeaderItem(j).text())] = it.text()

            def build():
                keep(); nm = cur_names(); rows = p.meta_table(src.currentText(), nm)
                t.setColumnCount(2 + len(nm)); t.setHorizontalHeaderLabels([src.currentText(), "Cells"] + nm); t.setRowCount(len(rows))
                for i, r in enumerate(rows):
                    for j, val in enumerate([r["name"], f"{r['n']:,}"] + [state.get((r["name"], c), r["cols"].get(c, "")) for c in nm]):
                        it = QTableWidgetItem(val)
                        if j < 2:
                            it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                        t.setItem(i, j, it)
                t.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
            src.currentTextChanged.connect(lambda _: (state.clear(), build())); build()

            def paste(e, orig=t.keyPressEvent):
                if e.matches(QKeySequence.Paste):
                    r0, c0 = max(0, t.currentRow()), max(2, t.currentColumn())
                    for a, line in enumerate(QGuiApplication.clipboard().text().splitlines()):
                        for b_, val in enumerate(line.split("\t")):
                            if r0 + a < t.rowCount() and c0 + b_ < t.columnCount():
                                t.item(r0 + a, c0 + b_).setText(val.strip())
                    return
                orig(e)
            t.keyPressEvent = paste
            bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel); bb.button(QDialogButtonBox.Ok).setText("Add to the cells")
            bb.accepted.connect(d.accept); bb.rejected.connect(d.reject); dl.addWidget(bb)
            if d.exec() != QDialog.Accepted:
                return
            build(); ok = 0
            for j in range(2, t.columnCount()):
                col = t.horizontalHeaderItem(j).text()
                m = {t.item(i, 0).text(): t.item(i, j).text().strip() for i in range(t.rowCount()) if t.item(i, j).text().strip()}
                if m:
                    try:
                        with LOCK:
                            p.meta_edit(dict(kind="map", source=src.currentText(), column=col, map=m)); ok += 1
                    except Exception as e:
                        QMessageBox.warning(self, "Cell metadata", f"{col}: {e}")
            self.status.showMessage(f"{ok} column(s) added or updated.", 8000); self.go(self.cur)

        for txt, fn, tip, pri in (("＋  Add info per sample…", per_sample, "A small table, one row per sample: type condition, age, sex …", True),
                                  ("＋  From barcode…", from_barcode, "e.g. AAACCTG-1 → 1", False),
                                  ("＋  Import table (CSV/TSV)…", imp, "Rows keyed by cell barcode or by an existing column such as sample", False)):
            b = primary(txt) if pri else QPushButton(txt); b.setToolTip(tip); b.clicked.connect(fn); bar.addWidget(b)
        bar.addStretch(1)
        for txt, fn in (("Rename…", rename), ("Edit values…", values), ("Delete", delete)):
            b = QPushButton(txt); b.clicked.connect(lambda _=False, f_=fn: f_()); bar2.addWidget(b)
        bar2.addStretch(1)
        if p.meta_ops:
            cv.addWidget(dim(f"{len(p.meta_ops)} edit(s) saved; they are applied again whenever the data is read."))
        v.addWidget(c)

    def _fig_args(self, a):
        a = self._resolve(a)
        for k in ("color", "groupby", "split"):   # a column that does not exist (yet) is left out
            if a.get(k) and a[k] not in self.p.adata.obs:
                a.pop(k)
        return a

    def save_figs(self, figs):
        from ..plots import save_figure
        p = self.p
        self.task(f"Save {len(figs)} figures", lambda: [save_figure(p, k, a, st if st is not None else p.style) for k, a, st in figs],
                  lambda recs: (self.status.showMessage(f"Saved {len(recs)} figures to {p.outdir / 'figures'}", 8000), self.update_nav()))

    def _resolve(self, a):
        ck = clusters_key(self.p.adata)
        sk = self.p.params["data"].get("sample_key"); gb = self.p.params["markers"].get("groupby") or ck
        return {k: (sk or ck) if v == "@sample" else gb if v == "@groupby" else ck if v == "@clusters" else composition_key(self.p) if v == "@composition" else v
                for k, v in a.items()}

    def _result_extra(self, cv, key, d):
        import pandas as pd
        rows = None
        if key in ("qc", "doublets") and d.get("per_sample"):
            rows = d["per_sample"]
        elif key == "integrate" and d.get("scib"):
            from ..steps.integrate import LABEL
            rows = [{"embedding": LABEL.get(r["embedding"], r["embedding"]), **{k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items() if k != "embedding"}}
                    for r in d["scib"]]
            cv.addWidget(dim(f"Used for clustering: {LABEL.get(d.get('used'), d.get('used'))}. Higher is better for every score."))
        elif key == "cluster" and d.get("sweep"):
            rows = [dict(resolution=r["resolution"], clusters=r["n_clusters"], stability=r.get("stability", ""), silhouette=r["silhouette"],
                         ari_vs_previous=r["ari_prev"], tiny_clusters=r["tiny_clusters"]) for r in d["sweep"]]
            cv.addWidget(dim(f"Now using resolution {d.get('resolution')} (suggested {d.get('suggested')}). Choose the final resolution under the figures, "
                             "or double-click a row."))
        elif key == "reduce":
            cv.addWidget(dim(f"Suggested {d.get('suggested_pcs')} PCs, using {d.get('n_pcs')}. Set “PCs to use” and run again to change it."))
        elif key == "markers":
            gb = d.get("groupby", clusters_key(self.p.adata))
            f = self.p.outdir / "tables" / f"markers_{gb}.csv"
            if f.exists():
                from ..steps.cluster import top_table
                t = top_table(pd.read_csv(f, dtype={"cluster": str}), self.p.params["markers"]["top_n"])
                rows = t.to_dict("records")
                l = QLabel(f"Tables (CSV and TSV) in <a href='{QUrl.fromLocalFile(str(f.parent)).toString()}'>{f.parent}</a>: markers_{gb}, markers_{gb}_top{self.p.params['markers']['top_n']}, annotation_template_{gb}")
                l.setOpenExternalLinks(True); l.setWordWrap(True); cv.addWidget(l)
        if rows:
            tw = self.table(rows); cv.addWidget(tw)
            if key == "cluster":
                tw.cellDoubleClicked.connect(lambda r, c: self.use_resolution(float(tw.item(r, 0).text())))

    def _res_picker(self, cv, d):
        """Under "UMAP per resolution": choose the final resolution; the stability-based suggestion is shown as a suggestion only."""
        box = QFrame(); box.setObjectName("respick")
        box.setStyleSheet(f"QFrame#respick {{ border: 1px solid {ACCENT}; border-radius: 10px; }}")
        bl = QVBoxLayout(box); bl.setContentsMargins(14, 10, 14, 10)
        hl = QHBoxLayout(); hl.setSpacing(10); hl.addWidget(QLabel("<b>Final resolution</b>"))
        cb = QComboBox()
        for r in d["sweep"]:
            cb.addItem(f"{r['resolution']} · {r['n_clusters']} clusters" + (" · suggested" if r["resolution"] == d.get("suggested") else ""), r["resolution"])
        cb.setCurrentIndex(max(0, cb.findData(d.get("resolution")))); cb.setMinimumWidth(240); hl.addWidget(cb)
        ub = QPushButton("Use this resolution"); ub.setObjectName("primary"); ub.clicked.connect(lambda _=False: self.use_resolution(cb.currentData())); hl.addWidget(ub)
        if d.get("suggested") != d.get("resolution"):
            sb = QPushButton(f"Use suggested ({d.get('suggested')})"); sb.clicked.connect(lambda _=False: self.use_resolution(d.get("suggested"))); hl.addWidget(sb)
        hl.addStretch(1); bl.addLayout(hl)
        why = f" ({d['suggest_reason']})" if d.get("suggest_reason") else ""
        bl.addWidget(self._wrap(f"<b>Suggested: {d.get('suggested')}</b>{html_escape(why)}. This is only a suggestion. Now using <b>{d.get('resolution')}</b>. "
                                "Nothing is re-run; markers and later steps use the new clusters when you run them again."))
        cv.addWidget(box)

    def use_resolution(self, r):
        """Make another resolution of the sweep the active clusters (no re-run), then show the step again."""
        try:
            info = self.p.use_resolution(float(r))
        except Exception as e:
            QMessageBox.warning(self, "ursoUMAP", str(e)); return
        self.forms["cluster"].set_value("resolution", info["resolution"])
        self.statusBar().showMessage(f"Using resolution {info['resolution']:g}: {info['n_clusters']} clusters. Run Markers (step 9) again to update them.", 8000)
        self.go("cluster")

    def table(self, rows, max_h=320):
        cols = list(rows[0].keys())
        tw = QTableWidget(len(rows), len(cols)); tw.setHorizontalHeaderLabels([str(c) for c in cols]); tw.verticalHeader().hide()
        for i, r in enumerate(rows):
            for j, c in enumerate(cols):
                v = r.get(c); it = QTableWidgetItem("" if v is None else str(v)); it.setFlags(it.flags() & ~Qt.ItemIsEditable); tw.setItem(i, j, it)
        tw.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch if len(cols) <= 8 else QHeaderView.ResizeToContents)
        tw.setMaximumHeight(max_h); tw.setMinimumHeight(min(max_h, 34 * (len(rows) + 1)))
        return tw

    def run_step(self, key):
        p = self.p
        if key in self.forms:
            p.params[key] = S.coerce(key, {**p.params[key], **self.forms[key].values()})
        if key == "data" and p.params["data"]["outdir"] != str(p.outdir):
            pass
        self.task(S.STEP[key]["title"], lambda: p.run_step(key), lambda _: self.go(key))

    def run_from(self, key):
        p = self.p
        if key in self.forms:
            p.params[key] = S.coerce(key, {**p.params[key], **self.forms[key].values()})
        steps = S.STEP_KEYS[S.STEP_KEYS.index(key):]
        self.task("Run " + " → ".join(S.STEP[s]["title"] for s in steps), lambda: p.run_all(steps), lambda _: self.go(steps[-1]), steps=len(steps))

    def run_remaining(self):
        p = self.p
        if self.cur in self.forms:
            p.params[self.cur] = S.coerce(self.cur, {**p.params[self.cur], **self.forms[self.cur].values()})
        steps = [s for s in S.STEP_KEYS if s not in p.done or p.done[s].get("stale")]
        if not steps:
            self.status.showMessage("Every step is up to date.", 5000); return
        self.task("Run remaining steps", lambda: p.run_all(steps), lambda _: self.go(steps[-1]), steps=len(steps))

    def save_fig(self, kind, args, style=None, name=None, title=None):
        from ..plots import save_figure
        p = self.p
        self.task("Save figure", lambda: save_figure(p, kind, args, style if style is not None else p.style, name=name or None, title=title or None),
                  lambda rec: (self.status.showMessage("Saved " + ", ".join(Path(f).name for f in rec["files"].values()), 8000), self.update_nav(),
                               self.go(self.cur) if self.cur in ("plots", "report") else None))

    def edit_in_studio(self, kind, args, origin=None, style=None):
        """origin: the step figure's preview key when Edit… was pressed on a step, so the edit shows on that step afterwards."""
        self.studio_plot = (kind, dict(args))
        if style is not None:
            self.style = copy.deepcopy(style)
        self._edit_origin = dict(key=origin, kind=kind) if origin else None
        if self.cur == "plots":
            self._studio_rebuild = True   # editing a saved figure from the gallery: keep the undo history
        self.go("plots")
        if self._edit_origin:   # compare with the figure as Plot studio opened it, so opening and going back changes nothing
            self._edit_origin["start"] = json.dumps([self.studio_plot[1], S.coerce_style(self.style)], sort_keys=True, default=str)

    def standard_figures(self):
        from ..plots import standard_figures
        p = self.p
        self.task("Make standard figures", lambda: standard_figures(p), lambda _: (setattr(self, "report_sel", None), self.go("report")))

    # ------------------------------------------------------------ labels (step 9)
    def _labels_card(self, v):
        p = self.p
        c, cv = card("Cluster labels", "Type a name for each cluster, paste a column from Excel (Ctrl/Cmd+V into the Label column), or import a "
                                       "cluster,cell_type CSV/TSV (for example ursoTYPE's result). Clusters left empty keep their number.")
        row = QHBoxLayout()
        gb = QComboBox(); gb.addItems(self.obs_cols()); gb.setCurrentText(p.params["markers"].get("groupby") or clusters_key(p.adata))
        col = QComboBox(); col.setEditable(True); col.addItems(list(p.labels) or ["cell_type"]); col.setCurrentText(list(p.labels)[-1] if p.labels else "cell_type")
        row.addWidget(QLabel("Clusters column")); row.addWidget(gb); row.addWidget(QLabel("Save labels as")); row.addWidget(col, 1); cv.addLayout(row)
        tw = QTableWidget(); tw.setColumnCount(4); tw.setHorizontalHeaderLabels(["Cluster", "Cells", "Label", "Top markers"]); tw.verticalHeader().hide()
        tw.horizontalHeader().setSectionResizeMode(3, QHeaderView.Stretch); tw.setMinimumHeight(320); cv.addWidget(tw)

        def fill():
            g = gb.currentText()
            if g not in p.adata.obs:
                tw.setRowCount(0); return
            cats = p.categories(g); cur = p.labels.get(col.currentText(), {})
            cur = cur.get("map", {}) if cur.get("groupby") == g else {}
            top = {}
            f = p.outdir / "tables" / f"markers_{g}.csv"
            if f.exists():
                import pandas as pd
                from ..steps.cluster import top_table
                t = top_table(pd.read_csv(f, dtype={"cluster": str}), 8); top = {c_: ", ".join(x for x in t[c_] if x) for c_ in t.columns}
            tw.setRowCount(len(cats))
            for i, c_ in enumerate(cats):
                for j, val in enumerate((c_["name"], f"{c_['n']:,}", cur.get(c_["name"], ""), top.get(c_["name"], ""))):
                    it = QTableWidgetItem(val)
                    if j != 2:
                        it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                    tw.setItem(i, j, it)
        gb.currentTextChanged.connect(fill); col.currentTextChanged.connect(fill); fill()

        def paste_handler(e, orig=tw.keyPressEvent):
            if e.matches(QKeySequence.Paste):
                lines = [l.split("\t")[-1].strip() for l in QGuiApplication.clipboard().text().splitlines()]
                r0 = max(0, tw.currentRow())
                for k, l in enumerate(lines):
                    if r0 + k < tw.rowCount():
                        tw.item(r0 + k, 2).setText(l)
                return
            orig(e)
        tw.keyPressEvent = paste_handler

        def imp():
            f, _ = QFileDialog.getOpenFileName(self, "Import labels", str(p.outdir), "Tables (*.csv *.tsv *.txt *.xlsx)")
            if not f:
                return
            try:
                m, g, _ = p.read_labels(f)
            except Exception as e:
                QMessageBox.warning(self, "Import", str(e)); return
            if g and gb.findText(g) >= 0:
                gb.setCurrentText(g)
            hit = 0
            for i in range(tw.rowCount()):
                k = tw.item(i, 0).text()
                if k in m:
                    tw.item(i, 2).setText(m[k]); hit += 1
            self.status.showMessage(f"{hit} of {len(m)} labels matched. Check them, then Apply.", 10000)

        def apply():
            m = {tw.item(i, 0).text(): tw.item(i, 2).text().strip() for i in range(tw.rowCount()) if tw.item(i, 2).text().strip()}
            try:
                with LOCK:
                    name = p.set_labels(col.currentText().strip() or "cell_type", gb.currentText(), m)
                self.status.showMessage(f"Saved as '{name}'. Color any plot by it.", 8000); self.go("markers")
            except Exception as e:
                QMessageBox.warning(self, "Labels", str(e))

        def export():
            f, _ = QFileDialog.getSaveFileName(self, "Export labels", str(p.outdir / "tables" / f"labels_{col.currentText() or 'cell_type'}.csv"), "CSV (*.csv)")
            if f:
                import pandas as pd
                pd.DataFrame([dict(groupby=gb.currentText(), cluster=tw.item(i, 0).text(), cell_type=tw.item(i, 2).text()) for i in range(tw.rowCount())]).to_csv(f, index=False)
        row = QHBoxLayout()
        for txt, fn in (("Import CSV/TSV/Excel…", imp), ("Clear", lambda: [tw.item(i, 2).setText("") for i in range(tw.rowCount())]), ("Export as CSV…", export)):
            b = QPushButton(txt); b.clicked.connect(fn); row.addWidget(b)
        row.addStretch(1); a = primary("Apply labels"); a.clicked.connect(apply); row.addWidget(a); cv.addLayout(row)
        v.addWidget(c)

    # ------------------------------------------------------------ plot studio
    def _page_plots(self, v):
        p = self.p
        if p.adata is None:
            v.addWidget(dim("Open and run a dataset first.")); return
        kinds = [k for k in S.PLOT_KINDS if k["after"] == "data" or p.status().get(k["after"], {}).get("done")]
        kind, args = getattr(self, "studio_plot", (None, {}))
        if kind not in [k["key"] for k in kinds]:
            kind, args = ("embedding", {"basis": "X_umap", "color": clusters_key(p.adata)}) if "X_umap" in p.adata.obsm else (kinds[0]["key"], {})
        if args.get("color") == "leiden" and clusters_key(p.adata) != "leiden":
            args = dict(args, color=clusters_key(p.adata))
        if args.get("color") == "leiden" and "leiden" not in p.adata.obs:   # not clustered yet
            sk = p.params["data"].get("sample_key"); args = {k: v for k, v in args.items() if k != "color"} | ({"color": sk} if sk else {})
        self.studio_plot = (kind, args)
        if not getattr(self, "_studio_rebuild", False):   # a fresh visit: start a new undo history
            self.studio_hist, self.studio_redo = [], []
            # where "← Back to …" returns; a redraw of Plot studio itself (e.g. after Save figure) keeps it
            self.studio_from = getattr(self, "_studio_from_next", None) or getattr(self, "studio_from", None); self._studio_from_next = None
        self._studio_rebuild = False
        split = QSplitter(); left = QWidget(); lv = QVBoxLayout(left); lv.setContentsMargins(0, 0, 0, 0)
        c, cv = card("Figure", S.SECTION_HELP["figure"]); kc = QComboBox()
        for k in kinds:
            kc.addItem(k["label"], k["key"])
        kc.setCurrentIndex(kc.findData(kind)); cv.addWidget(kc)
        self.arg_box = QVBoxLayout(); cv.addLayout(self.arg_box); lv.addWidget(c)
        groups = list(dict.fromkeys(f["group"] for f in S.STYLE_FIELDS))
        self.style_forms = []; self.style_cards = []; scols = 2 if self.fontMetrics().averageCharWidth() < 9 else 1   # one column with large text, so the preview stays big
        for g in groups:
            c, cv = card(g, S.SECTION_HELP.get(g))
            f = Form([x for x in S.STYLE_FIELDS if x["group"] == g], self.style, ncols=scols); f.changed.connect(self._studio_changed); self.style_forms.append(f); cv.addWidget(f)
            self.style_cards.append((c, f))
            if g == "Colors":
                self.color_box = QGridLayout(); cv.addLayout(self.color_box)
            lv.addWidget(c)
        row = QHBoxLayout(); b = QPushButton("Save as project style"); b.clicked.connect(lambda: (setattr(p, "style", S.coerce_style(self.style)), p.save(),
                                                                                                  self.status.showMessage("Saved as the project style", 5000)))
        r = QPushButton("Reset style"); r.setToolTip("All style settings back to the defaults (Undo brings them back)")
        r.clicked.connect(lambda: self._studio_restore(dict(plot=copy.deepcopy(self.studio_plot), style=copy.deepcopy(S.STYLE_DEFAULTS))))
        row.addWidget(b); row.addWidget(r); lv.addLayout(row); lv.addStretch(1)
        lsc = QScrollArea(); lsc.setWidgetResizable(True); lsc.setWidget(left); lsc.setMinimumWidth(360); lsc.setFrameShape(QFrame.NoFrame); lsc.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        right = QWidget(); rv = QVBoxLayout(right); rv.setContentsMargins(0, 0, 0, 0)
        hb = QHBoxLayout(); self.undo_b = QPushButton("↶ Undo"); self.redo_b = QPushButton("↷ Redo"); self.disc_b = QPushButton("Discard changes")
        self.undo_b.setToolTip("Undo the last change (Cmd/Ctrl+Z)"); self.redo_b.setToolTip("Redo (Cmd/Ctrl+Shift+Z)")
        self.disc_b.setToolTip("Go back to how this figure looked when you opened Plot studio")
        self.undo_b.clicked.connect(self._studio_undo); self.redo_b.clicked.connect(self._studio_redo); self.disc_b.clicked.connect(self._studio_discard)
        for b_ in (self.undo_b, self.redo_b, self.disc_b):
            hb.addWidget(b_)
        src = getattr(self, "studio_from", None)
        titles = {pg["key"]: pg["title"] for pg in PAGES}
        if src and src != "plots" and src in titles:
            bk = QPushButton(f"← Back to {titles[src]}".replace("&", "&&")); bk.setToolTip("Go back to the step you came from (unsaved changes are kept here until you leave)"); bk.clicked.connect(lambda: self.go(src)); hb.addWidget(bk)
        hb.addStretch(1); rv.addLayout(hb)
        if not hasattr(self, "_undo_keys"):   # Cmd/Ctrl+Z in Plot studio (a focused text box keeps its own undo)
            from PySide6.QtGui import QShortcut
            self._undo_keys = (QShortcut(QKeySequence.Undo, self), QShortcut(QKeySequence.Redo, self))
            self._undo_keys[0].activated.connect(lambda: self.cur == "plots" and self._studio_undo())
            self._undo_keys[1].activated.connect(lambda: self.cur == "plots" and self._studio_redo())
        row = QHBoxLayout(); self.fname = QLineEdit(); self.fname.setPlaceholderText("file name: automatic, from the plot and its settings"); self.ftitle = QLineEdit(); self.ftitle.setPlaceholderText("slide title: automatic, from the plot")
        sb = primary("Save figure"); sb.clicked.connect(lambda: self.save_fig(self.studio_plot[0], self.studio_plot[1], S.coerce_style(self.style), self.fname.text().strip(), self.ftitle.text().strip()))
        row.addWidget(self.fname, 1); row.addWidget(self.ftitle, 1); row.addWidget(sb); rv.addLayout(row)
        self.pmsg = dim(""); rv.addWidget(self.pmsg); self.pimg = ImageLabel(); self.pimg.setMinimumHeight(420); rv.addWidget(self.pimg, 1)
        rv.addWidget(QLabel(f"<b>Saved figures</b> ({len(p.figures)})")); gl = self.gallery(False)
        gl.setIconSize(QSize(120, 82)); gl.setMinimumHeight(0); gl.setFixedHeight(150); gl.setFlow(QListWidget.LeftToRight); gl.setWrapping(False)
        for i in range(gl.count()):
            gl.item(i).setSizeHint(QSize(136, 118))
        gl.setToolTip(f"In {p.outdir / 'figures'}. Pick them for the report on the next page.")
        rv.addWidget(gl if p.figures else dim("None yet. Save figure adds the one above here and to the report."))
        split.addWidget(lsc); split.addWidget(right); split.setStretchFactor(1, 1); split.setMinimumHeight(520)
        v.addWidget(split); self._studio_split = split; QTimer.singleShot(0, self._fit_studio)
        kc.currentIndexChanged.connect(lambda: (setattr(self, "studio_plot", (kc.currentData(), {})), self._arg_form(), self._draw_soon()))
        self._draw_timer = QTimer(self, singleShot=True, interval=350); self._draw_timer.timeout.connect(self._draw)
        self._arg_form(); self._draw()

    def _arg_form(self):
        while self.arg_box.count():
            it = self.arg_box.takeAt(0)
            if it.widget():
                it.widget().deleteLater()
        kind, args = self.studio_plot; k = S.PLOT[kind]; p = self.p; sk = p.params["data"].get("sample_key")
        self.arg_w = {}

        def add(label, key, w):
            self.arg_box.addWidget(QLabel(f"<b>{label}</b>")); self.arg_box.addWidget(w); self.arg_w[key] = w
        for n in k["needs"]:
            if n == "basis":
                w = QComboBox(); w.addItems(p.bases()); w.setCurrentText(args.get("basis", "X_umap")); w.currentTextChanged.connect(self._args_changed); add("Embedding", "basis", w)
            if n == "color":
                import re
                rs = [c for c in p.adata.obs.columns if re.match(r"^(leiden|louvain)_r[0-9.]+$", str(c))] if kind == "embedding" else []
                ck = clusters_key(p.adata)
                if rs:   # pick any clustering resolution of the sweep (sets "Color by")
                    rw = QComboBox(); rw.addItem("(other column)", "")
                    for c in ([ck] if ck in p.adata.obs else []) + rs:
                        n_ = p.adata.obs[c].nunique()
                        rw.addItem(f"Final clustering · {c} · {n_} clusters" if c == ck else f"{c.replace('_r', ' r=', 1)} · {n_} clusters", c)
                    self.arg_box.addWidget(QLabel("<b>Clustering resolution</b>")); self.arg_box.addWidget(rw)
                w = QComboBox(); w.setEditable(True); w.addItems(self.obs_cols(False)); w.setCurrentText(args.get("color", sk if kind == "integration" else ck) or "")
                w.currentTextChanged.connect(self._args_changed); add("Color by (column or gene)", "color", w)
                if rs:
                    def sync(t, rw=rw):
                        i = rw.findData(t); rw.blockSignals(True); rw.setCurrentIndex(max(i, 0)); rw.blockSignals(False)
                    sync(w.currentText()); w.currentTextChanged.connect(sync)
                    rw.currentIndexChanged.connect(lambda _i, rw=rw, w=w: w.setCurrentText(rw.currentData()) if rw.currentData() else None)
                w2 = QLineEdit(",".join(args.get("groups", []))); w2.editingFinished.connect(self._args_changed); add("Highlight only these groups (comma separated)", "groups", w2)
            if n in ("genes", "genes_or_top"):
                w = QLineEdit(", ".join(args.get("genes", []))); w.setPlaceholderText("e.g. CD3D, MS4A1, LYZ"); w.editingFinished.connect(self._args_changed)
                from PySide6.QtWidgets import QCompleter
                comp = QCompleter([str(g) for g in p.adata.var_names]); comp.setCaseSensitivity(Qt.CaseInsensitive); w.setCompleter(comp)
                add("Genes (comma separated)" + (" — empty = top markers" if n == "genes_or_top" else ""), "genes", w)
            if n == "genes_or_top" or kind == "marker_table":
                w = QSpinBox(); w.setRange(1, 50); w.setValue(args.get("n_genes", 10 if kind == "marker_table" else 3)); w.valueChanged.connect(self._args_changed)
                add("Genes per group", "n_genes", w)
            if n == "groupby":
                w = QComboBox(); w.addItems(([""] if kind.startswith("qc") else []) + self.obs_cols()); w.setCurrentText(args.get("groupby", sk if kind.startswith("qc") else clusters_key(p.adata)) or "")
                w.currentTextChanged.connect(self._args_changed); add("Group by", "groupby", w)
            if n == "split":
                w = QComboBox(); w.addItems([""] + self.obs_cols()); w.setCurrentText(args.get("split", sk if kind == "composition" else "") or "")
                w.currentTextChanged.connect(self._args_changed); add("Split by", "split", w)
            if n == "top_n":
                lab_, dflt = S.TOP_N.get(kind, ("Number of genes", 20))
                w = QSpinBox(); w.setRange(1, 100); w.setValue(int(args.get("n_genes", dflt))); w.valueChanged.connect(self._args_changed); add(lab_, "n_genes", w)
            if n == "stage" and not p.status().get("qc", {}).get("done"):
                self.arg_box.addWidget(dim("Before / after filtering can be chosen once Quality control has run.")); continue
            if n == "stage":
                w = QComboBox(); w.addItem("Before filtering", "before"); w.addItem("After filtering", "after"); w.setCurrentIndex(1 if args.get("stage") == "after" else 0)
                w.currentIndexChanged.connect(self._args_changed); add("Filtering stage", "stage", w)
        self._style_scope(kind)
        self._args_changed(draw=False)

    def _style_scope(self, kind):
        """Show only the style options this figure uses (each of them changes it)."""
        use = S.STYLE_FOR.get(kind, set(S.STYLE_DEFAULTS))
        for c, f in getattr(self, "style_cards", []):
            anyv = False
            for key, box in f.rows.items():
                ok = key in use; f.vis[key] = ok; box.setVisible(ok); anyv |= ok
            f._relayout(force=True); c.setVisible(anyv)
        self._colors_on = "colors" in use

    def _args_changed(self, *_, draw=True):
        kind, _ = self.studio_plot; a = {}
        for k, w in self.arg_w.items():
            if isinstance(w, QComboBox):
                v = w.currentData() if k == "stage" else w.currentText()
            elif isinstance(w, QSpinBox):
                v = w.value()
            else:
                v = w.text()
            if k in ("genes", "groups"):
                v = [x for x in v.replace(";", ",").replace(" ", ",").split(",") if x]
            if v not in ("", [], None):
                a[k] = v
        self.studio_plot = (kind, a); self._color_editor()
        if draw:
            self._draw_soon()

    def _color_editor(self):
        box = getattr(self, "color_box", None)
        if box is None:
            return
        while box.count():
            it = box.takeAt(0)
            if it.widget():
                it.widget().deleteLater()
        kind, a = self.studio_plot; col = a.get("color") or a.get("groupby")
        if not getattr(self, "_colors_on", True) or not col or col not in self.p.adata.obs or col not in self.obs_cols():
            return
        from ..plots import style as STY
        cats = [c["name"] for c in self.p.categories(col)][:120]
        cols = STY.group_colors(S.coerce_style(self.style), cats, self.p.adata, col)
        box.addWidget(QLabel(f"<b>Colors per group in “{col}”</b> (click to change)"), 0, 0, 1, 3)
        for i, g in enumerate(cats):
            b = QPushButton(g); c = cols[g]
            b.setStyleSheet(f"QPushButton{{background:{c};color:{'#000' if QColor(c).lightness() > 128 else '#fff'};min-height:22px;}}")
            def pick(_=False, g=g, c=c):
                q = QColorDialog.getColor(QColor(c), self)
                if q.isValid():
                    self.style.setdefault("colors", {}).setdefault(col, {})[g] = q.name(); self._color_editor(); self._draw_soon()
            b.clicked.connect(pick); box.addWidget(b, 1 + i // 3, i % 3)
        r = QPushButton("Back to palette"); r.clicked.connect(lambda: (self.style.get("colors", {}).pop(col, None), self._color_editor(), self._draw_soon()))
        box.addWidget(r, 2 + len(cats) // 3, 0)

    # undo history of Plot studio: snapshots of (figure, style), one per drawn preview
    def _studio_snap(self):
        x = dict(plot=copy.deepcopy(self.studio_plot), style=copy.deepcopy(self.style)); h = self.studio_hist
        if not h or json.dumps(h[-1], sort_keys=True, default=str) != json.dumps(x, sort_keys=True, default=str):
            h.append(x)
            if len(h) > 1:
                self.studio_redo.clear()
            if len(h) > 100:
                del h[1]
        self._studio_buttons()

    def _studio_buttons(self):
        if getattr(self, "undo_b", None) is not None:
            try:
                self.undo_b.setEnabled(len(self.studio_hist) > 1); self.redo_b.setEnabled(bool(self.studio_redo)); self.disc_b.setEnabled(len(self.studio_hist) > 1)
            except RuntimeError:   # buttons of a page that was closed
                pass

    def _studio_restore(self, x):
        self.studio_plot = copy.deepcopy(x["plot"]); self.style = copy.deepcopy(x["style"])
        self._studio_rebuild = True; self.go("plots")

    def _studio_undo(self):
        if len(self.studio_hist) > 1:
            self.studio_redo.append(self.studio_hist.pop()); self._studio_restore(self.studio_hist[-1])

    def _studio_redo(self):
        if self.studio_redo:
            x = self.studio_redo.pop(); self.studio_hist.append(x); self._studio_restore(x)

    def _studio_discard(self):
        if len(self.studio_hist) > 1:
            x = self.studio_hist[0]; self.studio_hist[:] = [x]; self.studio_redo.clear(); self._studio_restore(x)
            self.status.showMessage("Changes discarded", 5000)

    def _studio_changed(self):
        for f in self.style_forms:
            self.style.update(f.values())
        self._draw_soon()

    def _draw_soon(self):
        self._draw_timer.start()

    def _draw(self):
        kind, a = self.studio_plot; st = S.coerce_style(self.style); self._studio_snap()
        self.pmsg.setText(f"Preview drawn at the size shown here. Saved files use {st['dpi']} DPI, {st['width']} × {st['height']} in, {' + '.join(st['fmt']).upper()}.")
        self.render_image(self.pimg, kind, a, st)

    # ------------------------------------------------------------ gallery (studio + report)
    def gallery(self, selectable):
        p = self.p
        lw = QListWidget(); lw.setViewMode(QListWidget.IconMode); lw.setIconSize(QSize(220, 150)); lw.setResizeMode(QListWidget.Adjust)
        lw.setSpacing(8); lw.setWordWrap(True); lw.setMinimumHeight(360); lw.setMovement(QListWidget.Snap if selectable else QListWidget.Static)
        if selectable:
            lw.setDragDropMode(QAbstractItemView.InternalMove)
        sel = self.report_sel if self.report_sel is not None else [f["id"] for f in p.figures]
        for f in p.figures:
            it = QListWidgetItem(QIcon(f["files"].get("png", "")), f["title"]); it.setData(Qt.UserRole, f["id"]); it.setToolTip(f.get("caption", ""))
            it.setSizeHint(QSize(240, 200))
            if selectable:
                it.setFlags(it.flags() | Qt.ItemIsUserCheckable); it.setCheckState(Qt.Checked if f["id"] in sel else Qt.Unchecked)
            lw.addItem(it)
        lw.itemDoubleClicked.connect(lambda it: QDesktopServices.openUrl(QUrl.fromLocalFile(next(f for f in p.figures if f["id"] == it.data(Qt.UserRole))["files"]["png"])))
        lw.setContextMenuPolicy(Qt.CustomContextMenu)

        def menu(pos):
            it = lw.itemAt(pos)
            if not it:
                return
            fid = it.data(Qt.UserRole); f = next(x for x in p.figures if x["id"] == fid)
            from PySide6.QtWidgets import QMenu
            m = QMenu(lw)
            if f.get("kind") != "composite":
                m.addAction("Edit in Plot studio", lambda: (setattr(self, "style", copy.deepcopy(f["style"])), self.edit_in_studio(f["kind"], f["args"])))
            def rename():
                t, ok = QInputDialog.getText(self, "Slide title", "Title", text=f["title"])
                if ok:
                    f["title"] = t; p.save(); it.setText(t)
            m.addAction("Change slide title…", rename)
            m.addAction("Show file", lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(str(Path(f["files"]["png"]).parent))))
            m.addAction("Remove from list", lambda: (p.remove_figure(fid), lw.takeItem(lw.row(it))))
            m.exec(lw.mapToGlobal(pos))
        lw.customContextMenuRequested.connect(menu)
        return lw

    # ------------------------------------------------------------ report & export
    def _page_report(self, v):
        p = self.p
        c, cv = card("Figures for the report", "Tick the figures to include and drag them into slide order. Right-click a figure to change its "
                                                "slide title. Each becomes one slide with a caption of the settings that made it.")
        row = QHBoxLayout()
        sa = primary("Save all figures (every step)")
        sa.setToolTip("Every figure every step shows (with your Plot studio edits), saved as PNG / PDF / SVG into figures/ and added here")
        def save_all():
            from ..report.panels import save_all as _sa
            self.task("Save all figures", lambda: _sa(p), lambda r: (setattr(self, "report_sel", None), self.go("report"),
                                                                     self.status.showMessage(f"Saved {len(r[0])} figures to {p.outdir / 'figures'}", 8000)))
        sa.clicked.connect(save_all); row.addWidget(sa)
        b = QPushButton("Make standard figures"); b.clicked.connect(self.standard_figures); row.addWidget(b)
        self.rep_list = self.gallery(True)
        for t, on in (("Select all", True), ("Select none", False)):
            bb = QPushButton(t); bb.clicked.connect(lambda _=False, on=on: [self.rep_list.item(i).setCheckState(Qt.Checked if on else Qt.Unchecked) for i in range(self.rep_list.count())])
            row.addWidget(bb)
        row.addStretch(1); cv.addLayout(row); cv.addWidget(self.rep_list); v.addWidget(c)
        c, cv = card("Report options", S.SECTION_HELP["report_options"])
        from ..report import templates as _tpls, add_template
        row = QHBoxLayout(); row.addWidget(QLabel("PowerPoint template")); tplc = QComboBox(); tplc.addItem("ursoUMAP style (no template)", "")
        for t_ in _tpls(p):
            tplc.addItem(t_, t_)
        tplc.setCurrentIndex(max(0, tplc.findData(self.settings.value("template", "")))); row.addWidget(tplc, 1)
        tb = QPushButton("Add a template…"); tb.setToolTip("Your own .pptx or .potx: slides use its layouts, fonts, colours and logo")
        def add_tpl():
            fn, _ = QFileDialog.getOpenFileName(self, "PowerPoint template", str(Path.home()), "PowerPoint (*.pptx *.potx)")
            if not fn:
                return
            try:
                nm_ = add_template(p, fn)
            except Exception as e:
                QMessageBox.warning(self, "Template", str(e)); return
            self.settings.setValue("template", nm_); self.go("report")
        tb.clicked.connect(add_tpl); row.addWidget(tb); cv.addLayout(row)
        from ..report import DEFAULTS, report_defaults
        rd = report_defaults(p)
        fields = [dict(key="title", label="Title", type="text", default="", placeholder=rd["title"]),
                  dict(key="subtitle", label="Subtitle", type="text", default="", placeholder=rd["subtitle"]),
                  dict(key="author", label="Author", type="text", default=self.settings.value("author", ""), placeholder=rd["author"]),
                  dict(key="file_name", label="File name", type="text", default="", placeholder=rd["file_name"]),
                  dict(key="title_slide", label="Title slide", type="bool", default=True), dict(key="summary_slide", label="Data summary", type="bool", default=True),
                  dict(key="params_slide", label="Settings slide", type="bool", default=True), dict(key="captions", label="Captions under figures", type="bool", default=True),
                  dict(key="marker_slides", label="Marker table slides (at the end)", type="bool", default=True),
                  dict(key="marker_groupby", label="Markers of", type="obs", default=p.params["markers"].get("groupby") or clusters_key(p.adata)),
                  dict(key="marker_top", label="Genes per cluster", type="int", default=p.params["markers"].get("top_n", 10), min=1, max=30),
                  dict(key="clusters_per_slide", label="Clusters per slide", type="int", default=8, min=2, max=20),
                  dict(key="label_col", label="Show labels from", type="choice", default="", choices=[["", "(none)"]] + [[k, k] for k in p.labels])]
        rf = Form(fields, {}, self.obs_cols); cv.addWidget(rf)
        cv.addWidget(dim("Greyed text is what is used when a box is left empty."))
        row = QHBoxLayout(); bb = primary("Build PPTX report"); row.addWidget(bb)
        bw = QPushButton("Build Word report (.docx)"); bw.setToolTip("The same report as a Word document: summary, settings, each figure with its title and legend, marker genes")
        row.addWidget(bw); self.rep_out = QLabel(""); self.rep_out.setOpenExternalLinks(True); row.addWidget(self.rep_out, 1)
        cv.addLayout(row)

        def build(fmt="pptx"):
            ids = [self.rep_list.item(i).data(Qt.UserRole) for i in range(self.rep_list.count()) if self.rep_list.item(i).checkState() == Qt.Checked]
            order = [self.rep_list.item(i).data(Qt.UserRole) for i in range(self.rep_list.count())]
            pos = {k: i for i, k in enumerate(order)}; p.figures.sort(key=lambda f: pos.get(f["id"], 10 ** 6)); p.save()
            self.report_sel = ids; o = rf.values(); self.settings.setValue("author", o.get("author", ""))
            o["template"] = tplc.currentData() or ""; self.settings.setValue("template", o["template"])
            from .. import report as R
            from ..report.docx_report import build as build_docx
            self.task("Build Word report" if fmt == "docx" else "Build PPTX report", lambda: (build_docx if fmt == "docx" else R.build)(p, ids, o),
                      lambda out: (self.go("report"), self.rep_out.setText(f"<a href='{QUrl.fromLocalFile(out).toString()}'>Open {Path(out).name}</a>")))
        bb.clicked.connect(lambda: build("pptx")); bw.clicked.connect(lambda: build("docx")); v.addWidget(c)
        from ..report import visible
        reps = sorted(visible([x for x in [*(p.outdir / "report").glob("*.pptx"), *(p.outdir / "report").glob("*.docx")]
                               if not x.name.endswith(("_packages.docx", "_methods.docx", "_methods.pptx"))])) if (p.outdir / "report").exists() else []
        if reps:
            l = QLabel("Reports: " + " · ".join(f"<a href='{QUrl.fromLocalFile(str(r)).toString()}'>{r.name}</a>" for r in reps)); l.setOpenExternalLinks(True); cv.addWidget(l)
        self._panels_card(v); self._panels_report_card(v); self._methods_card(v)
        c, cv = card("Package report", "A record of the software behind this analysis, in the style of R's sessionInfo(): operating system and platform, "
                                       "Python and R versions, every Python and R package ursoUMAP uses with its version and whether it is installed (and whether "
                                       "this project used it), and the methods and settings of each step you ran. It lists only the packages this analysis "
                                       "actually used (from the steps and options you ran); tick the box below to list every package ursoUMAP can use instead. "
                                       "Handy for a methods section or for repeating the analysis on another machine.")
        pkg_all = QCheckBox("List every package ursoUMAP can use (installed or not), not only the ones this analysis used"); cv.addWidget(pkg_all)
        row = QHBoxLayout()
        bd = primary("Package report (.docx)"); bd.setToolTip("Word document (needs python-docx)"); bd.clicked.connect(lambda: self.package_report("docx", True, pkg_all.isChecked())); row.addWidget(bd)
        bp = QPushButton("Package report (.pdf)"); bp.clicked.connect(lambda: self.package_report("pdf", True, pkg_all.isChecked())); row.addWidget(bp)
        self.pkg_out = QLabel(""); self.pkg_out.setOpenExternalLinks(True); row.addWidget(self.pkg_out, 1); cv.addLayout(row)
        prs = sorted(visible([*(p.outdir / "report").glob("*_packages.docx"), *(p.outdir / "report").glob("*_packages.pdf")])) if (p.outdir / "report").exists() else []
        if prs:
            l = QLabel("Earlier: " + " · ".join(f"<a href='{QUrl.fromLocalFile(str(r)).toString()}'>{r.name}</a>" for r in prs)); l.setOpenExternalLinks(True); cv.addWidget(l)
        v.addWidget(c)
        c, cv = card("Export", "The analysed object with everything added: cell metadata (QC, doublets, phases, clusters, labels), embeddings and raw counts.")
        row = QHBoxLayout()
        from ..cli import _export
        b1 = primary("Write .h5ad"); b1.clicked.connect(lambda: self.task("Export .h5ad", lambda: _export(p, False))); row.addWidget(b1)
        b2 = QPushButton("Write .h5ad + Seurat .rds"); b2.clicked.connect(lambda: self.task("Export .h5ad + .rds", lambda: _export(p, True))); row.addWidget(b2)
        b3 = QPushButton("Show output folder"); b3.clicked.connect(lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(str(p.outdir)))); row.addWidget(b3)
        row.addStretch(1); cv.addLayout(row); v.addWidget(c)
        c, cv = card("Tables", f"Marker lists (CSV and TSV) for cell-type annotation, QC and clustering tables, in {p.outdir / 'tables'}.")
        cv.addWidget(dim("Click a file to preview its first rows below; double-click opens it."))
        tl = QListWidget(); tl.setMinimumHeight(200)
        for f in sorted(visible(list((p.outdir / "tables").glob("*")))) if (p.outdir / "tables").exists() else []:
            it = QListWidgetItem(f.name); it.setData(Qt.UserRole, str(f)); tl.addItem(it)
        tl.itemDoubleClicked.connect(lambda it: QDesktopServices.openUrl(QUrl.fromLocalFile(it.data(Qt.UserRole))))
        cv.addWidget(tl)
        info = QLabel(""); info.setOpenExternalLinks(True); cv.addWidget(info)
        tv = QTableWidget(); tv.setMinimumHeight(320); tv.setEditTriggers(QAbstractItemView.NoEditTriggers); tv.hide(); cv.addWidget(tv)

        def preview(it):
            from ..report.panels import table_preview
            try:
                t = table_preview(it.data(Qt.UserRole))
            except Exception as e:
                info.setText(f"Could not read {html_escape(it.text())}: {html_escape(str(e))}"); tv.hide(); return
            tv.clear(); tv.setColumnCount(len(t["columns"])); tv.setRowCount(len(t["rows"])); tv.setHorizontalHeaderLabels(t["columns"])
            for i, r in enumerate(t["rows"]):
                for j, x in enumerate(r):
                    tv.setItem(i, j, QTableWidgetItem(x))
            tv.resizeColumnsToContents(); tv.show()
            info.setText(f"<b>{html_escape(it.text())}</b> · {t['n_rows']:,} rows × {len(t['columns'])} columns"
                         + (f" · first {len(t['rows'])} shown" if t["n_rows"] > len(t["rows"]) else "")
                         + f" · <a href='{QUrl.fromLocalFile(it.data(Qt.UserRole)).toString()}'>Open file</a>")
        tl.itemClicked.connect(preview)
        v.addWidget(c)

    def _edit_write_up(self, f):
        """Edit the legend and write-up of a multi-panel figure (used in the PowerPoint notes and the Word files)."""
        from ..report import panels as PN
        dlg = QDialog(self); dlg.setWindowTitle(f.get("title", "Figure")); dlg.resize(760, 640); lay = QVBoxLayout(dlg)
        eds = {}
        for k, lab in (("caption", "Legend"), ("summary", "Summary"), ("key_findings", "Key findings (one per line)"), ("results", "Results")):
            lay.addWidget(QLabel(f"<b>{lab}</b>")); te = QTextEdit()
            v = f.get(k) or ""; te.setPlainText("\n".join(v) if isinstance(v, list) else str(v)); lay.addWidget(te, 2 if k == "results" else 1); eds[k] = te
        bb = QDialogButtonBox(QDialogButtonBox.Save | QDialogButtonBox.Cancel); bb.accepted.connect(dlg.accept); bb.rejected.connect(dlg.reject); lay.addWidget(bb)
        if dlg.exec():
            PN.set_texts(self.p, f["id"], {k: te.toPlainText() for k, te in eds.items()})
            self.status.showMessage("Text saved", 5000); self.go("report")

    def _panels_card(self, v):
        """Multi-panel figures: click saved figures in order (panels A, B, C …); title and legend are written automatically."""
        p = self.p
        from ..report import panels as PN
        figs = [f for f in p.figures if f.get("kind") != "composite"]
        comps = [f for f in p.figures if f.get("kind") == "composite"]
        c, cv = card("Multi-panel figures (Figure 1, 2 …)",
                     "Put saved figures together as one figure, like a paper figure: click the figures in the order you want them; they get the "
                     "panel letters A, B, C … The title and the legend “(A) … (B) …” are written from the real settings and numbers (results only, "
                     "no cell-type calls); type your own to replace them. Each figure is saved as PNG and PDF, goes into the report list above as one "
                     "slide with its legend, and the PDF button puts each figure on its own page.")
        sel = []
        lw = QListWidget(); lw.setViewMode(QListWidget.IconMode); lw.setIconSize(QSize(150, 100)); lw.setResizeMode(QListWidget.Adjust)
        lw.setSpacing(6); lw.setWordWrap(True); lw.setMinimumHeight(260); lw.setMovement(QListWidget.Static); lw.setSelectionMode(QAbstractItemView.NoSelection)
        for f in figs:
            it = QListWidgetItem(QIcon(f["files"].get("png", "")), f["title"]); it.setData(Qt.UserRole, f["id"]); it.setSizeHint(QSize(170, 150))
            it.setToolTip(f.get("caption", "")); lw.addItem(it)

        def relabel():
            for i in range(lw.count()):
                it = lw.item(i); fid = it.data(Qt.UserRole); f = next(x for x in figs if x["id"] == fid)
                k = sel.index(fid) if fid in sel else -1
                it.setText((f"({chr(65 + k)})  " if k >= 0 else "") + f["title"])
                it.setBackground(QColor(ACCENT) if k >= 0 else QColor(0, 0, 0, 0)); it.setForeground(QColor("white") if k >= 0 else QColor(self.palette().text().color()))

        def toggle(it):
            fid = it.data(Qt.UserRole)
            sel.remove(fid) if fid in sel else sel.append(fid)
            relabel()
        lw.itemClicked.connect(toggle); cv.addWidget(lw)
        nxt = max([int(f["id"].split("_")[1]) for f in comps if f["id"].split("_")[-1].isdigit()] or [0]) + 1
        row = QHBoxLayout(); num = QSpinBox(); num.setRange(1, 99); num.setValue(nxt); cols = QComboBox(); cols.addItem("automatic", 0)
        for k in (1, 2, 3, 4):
            cols.addItem(str(k), k)
        ttl = QLineEdit(); ttl.setPlaceholderText("Title: automatic, from what the panels show")
        row.addWidget(QLabel("Figure number")); row.addWidget(num); row.addWidget(QLabel("Panels per row")); row.addWidget(cols); row.addWidget(ttl, 1); cv.addLayout(row)
        leg = QTextEdit(); leg.setPlaceholderText("Legend: automatic, (A) … (B) … from each panel's settings and results"); leg.setFixedHeight(60); cv.addWidget(leg)
        # layout for a journal: one final width, same height per row, trimmed margins, letters styled
        cv.addWidget(QLabel("<b>Layout and panel letters</b>"))
        cv.addWidget(dim("Panels in a row get the same height (each keeps its shape), white margins are trimmed and the figure is made at one "
                         "final width. Each panel is drawn again at its final size, so its text prints at about the size chosen (a busy plot is "
                         "never squeezed so far that its own labels overlap)."))
        try:
            lay0 = PN.layout_options(json.loads(self.settings.value("panel_layout", "{}") or "{}"))
        except Exception:
            lay0 = PN.layout_options()
        lay_form = Form(PN.LAYOUT_FIELDS, dict(lay0), ncols=3); cv.addWidget(lay_form)
        lay_form.changed.connect(lambda: self.settings.setValue("panel_layout", json.dumps(lay_form.values())))
        rst = QPushButton("Journal defaults"); rst.clicked.connect(lambda: (self.settings.remove("panel_layout"), self.go("report")))
        hl = QHBoxLayout(); hl.addWidget(rst); hl.addStretch(1); cv.addLayout(hl)
        row = QHBoxLayout(); go = primary("Make figure"); clr = QPushButton("Clear the panels"); row.addWidget(go); row.addWidget(clr)
        out = QLabel(""); out.setOpenExternalLinks(True)

        def make():
            if not sel:
                QMessageBox.information(self, "Multi-panel figure", "Click the figures to use as panels first."); return
            ids, n, t_, k, lg = list(sel), num.value(), ttl.text().strip(), cols.currentData() or None, leg.toPlainText().strip()
            lay = lay_form.values()
            def done(rec):
                if self.report_sel is not None and rec["id"] not in self.report_sel:
                    self.report_sel.append(rec["id"])
                self.status.showMessage(f"{rec['title'].split('.')[0]} saved", 8000); self.go("report")
            self.task(f"Make Figure {n}", lambda: PN.compose(p, ids, n, t_, k, lg, lay), done)
        go.clicked.connect(make); clr.clicked.connect(lambda: (sel.clear(), relabel()))
        row.addWidget(out, 1); cv.addLayout(row)
        for f in comps:
            letters = ", ".join(chr(65 + i) for i in range(len(f.get("panels", []))))
            l = QLabel(f"<b>{html_escape(f['title'])}</b> <span style='color:gray'>panels {letters} · "
                       f"<a href='{QUrl.fromLocalFile(f['files']['png']).toString()}'>PNG</a> · "
                       f"<a href='{QUrl.fromLocalFile(f['files'].get('pdf', f['files']['png'])).toString()}'>PDF</a>"
                       + (f" · {f['size_mm'][0]} × {f['size_mm'][1]} mm" if f.get("size_mm") else "") + "</span>")
            l.setWordWrap(True); l.setOpenExternalLinks(True); cv.addWidget(l)
        v.addWidget(c)

    def _panels_report_card(self, v):
        """Multi-panel report: every Figure N as Word / PDF / PowerPoint, and each figure's legend, summary, key findings and results."""
        p = self.p
        from ..report import panels as PN
        comps = [f for f in p.figures if f.get("kind") == "composite"]
        c, cv = card("Multi-panel report (Word, PowerPoint, PDF)",
                     "Every multi-panel figure in manuscript style, one per page or slide: the figure, its title and legend, then an automatic "
                     "Summary, Key findings and Results paragraph written from this project's numbers and settings (results only, no cell-type "
                     "calls). Word puts them under the legend, PowerPoint in the speaker notes. Edit any text below before building.")
        if not comps:
            cv.addWidget(dim("Make a multi-panel figure first (the card above).")); v.addWidget(c); return
        row = QHBoxLayout(); out = QLabel(""); out.setOpenExternalLinks(True)
        link = lambda name: (lambda f: out.setText(f"<a href='{QUrl.fromLocalFile(f).toString()}'>Open {name}</a>"))
        wb = primary("Word file (.docx)"); wb.clicked.connect(lambda: self.task("Figures Word file", lambda: PN.figures_docx(p), link("Figures.docx")))
        pp = QPushButton("PowerPoint (.pptx)"); pp.clicked.connect(lambda: self.task("Figures PowerPoint", lambda: PN.figures_pptx(p), link("Figures.pptx")))
        pb = QPushButton("PDF (one per page)"); pb.clicked.connect(lambda: self.task("Figures PDF", lambda: PN.figures_pdf(p), link("Figures.pdf")))
        for b in (wb, pp, pb):
            row.addWidget(b)
        row.addWidget(out, 1); cv.addLayout(row)
        for f in comps:
            l = QLabel(f"<b>{html_escape(f['title'])}</b><br><span style='color:gray'>{html_escape(f.get('caption', ''))}</span>"
                       + (f"<br><i>Summary:</i> {html_escape(f.get('summary', ''))}" if f.get("summary") else ""))
            l.setWordWrap(True); cv.addWidget(l)
            eb = QPushButton("Edit legend, summary, key findings and results…"); eb.clicked.connect(lambda _=False, f=f: self._edit_write_up(f))
            hl = QHBoxLayout(); hl.addWidget(eb); hl.addStretch(1); cv.addLayout(hl)
        v.addWidget(c)

    def _methods_card(self, v):
        """Methods: a manuscript Methods section written from the steps run, with package versions, tests and references."""
        p = self.p
        from ..report import methods as MT
        from ..report import visible
        c, cv = card("Methods", "A Methods section for your manuscript, written from the steps this project ran: quality control, ambient RNA "
                                "and doublets, normalization and variable genes, PCA and embedding, cell cycle, integration, clustering, marker "
                                "tests with their multiple-testing correction, and subsets, each with its parameters and the version of every "
                                "Python and R package used (the same versions as the Package report), followed by the references. Methods only: "
                                "no results or cell-type calls. Word uses Arial in black; PowerPoint puts one section per slide.")
        if not p.done:
            cv.addWidget(dim("Run at least one step first.")); v.addWidget(c); return
        row = QHBoxLayout(); out = QLabel(""); out.setOpenExternalLinks(True)
        link = lambda f: out.setText(f"<a href='{QUrl.fromLocalFile(f).toString()}'>Open {Path(f).name}</a>")
        bd = primary("Methods (.docx)"); bd.setToolTip("Word document, Arial, black text")
        bd.clicked.connect(lambda: self.task("Methods (.docx)", lambda: MT.build(p, "docx", log=self.bridge.line.emit), link))
        bp = QPushButton("Methods (.pptx)"); bp.clicked.connect(lambda: self.task("Methods (.pptx)", lambda: MT.build(p, "pptx", log=self.bridge.line.emit), link))
        bv = QPushButton("Preview text…")

        def preview():
            def show(t):
                d = QDialog(self); d.setWindowTitle("Methods (preview)"); d.resize(760, 640); dl = QVBoxLayout(d)
                te = QTextEdit(); te.setReadOnly(True); te.setPlainText(t); dl.addWidget(te)
                bb = QDialogButtonBox(QDialogButtonBox.Close); bb.rejected.connect(d.reject); dl.addWidget(bb); d.exec()
            self.task("Methods preview", lambda: MT.text(p, log=self.bridge.line.emit), show)
        bv.clicked.connect(preview)
        for b in (bd, bp, bv):
            row.addWidget(b)
        row.addWidget(out, 1); cv.addLayout(row)
        ms = sorted(visible([*(p.outdir / "report").glob("*_methods.docx"), *(p.outdir / "report").glob("*_methods.pptx")])) if (p.outdir / "report").exists() else []
        if ms:
            l = QLabel("Earlier: " + " · ".join(f"<a href='{QUrl.fromLocalFile(str(r)).toString()}'>{r.name}</a>" for r in ms)); l.setOpenExternalLinks(True); cv.addWidget(l)
        v.addWidget(c)

    # ------------------------------------------------------------ subset & recluster
    def _page_subset(self, v):
        p = self.p
        if p.adata is None or clusters_key(p.adata) not in p.adata.obs:
            v.addWidget(dim("Run clustering first.")); return
        c, cv = card(f"You are in subset {p.branch}" if p.branch else "Subsets",
                     "A subset is a group of cells (for example all T cells) analysed again from normalization: new variable genes, PCA, integration "
                     "and clustering. It lives in branches/<name> of the main project, with its own figures, tables and report. Click a name to switch to it.")
        row = QHBoxLayout()
        for b in [""] + self.root.branches:
            bt = primary(b or "main project (all cells)") if (b or None) == p.branch else QPushButton(b or "main project (all cells)")
            bt.clicked.connect(lambda _=False, b=b: self.switch_branch(b)); row.addWidget(bt)
        row.addStretch(1); cv.addLayout(row)
        if p.branch:
            row = QHBoxLayout(); sn = QLineEdit(p.branch); sf = QComboBox(); sf.addItem(".h5ad (Scanpy)", "h5ad"); sf.addItem(".rds (Seurat)", "rds")
            sbt = QPushButton("Save file"); sbt.setToolTip("Saved in this subset's folder. .rds needs R with Seurat.")
            def save_as():
                nm_, fm_ = sn.text().strip(), sf.currentData()
                if not nm_:
                    QMessageBox.information(self, "Save subset", "Give the file a name."); return
                self.task(f"Save as {nm_}.{fm_}", lambda: p.save_as(nm_, fm_), lambda f: self.status.showMessage(f"Saved {f}", 10000))
            sbt.clicked.connect(save_as)
            row.addWidget(QLabel("Save this subset as")); row.addWidget(sn, 1); row.addWidget(sf); row.addWidget(sbt); cv.addLayout(row)
            row = QHBoxLayout(); wc = QComboBox(); wc.addItems(self.obs_cols()); wc.setCurrentText(list(p.labels)[-1] if p.labels else clusters_key(p.adata))
            wn = QLineEdit(); wn.setPlaceholderText("new column in the main project, e.g. cell_type_fine")
            wb = QPushButton("Write back to main project")
            def wback():
                def job():
                    root = Project.load(self.root.outdir)
                    return write_back(root, p, wc.currentText(), wn.text().strip() or None)
                self.task("Write labels back", job, lambda col: self.status.showMessage(f"Written to '{col}' in the main project", 8000))
            wb.clicked.connect(wback); row.addWidget(QLabel("Labels")); row.addWidget(wc); row.addWidget(wn, 1); row.addWidget(wb); cv.addLayout(row)
        v.addWidget(c)
        c, cv = card("New subset", S.SECTION_HELP["new_branch"])
        row = QHBoxLayout(); name = QLineEdit(); name.setPlaceholderText("Required, e.g. T_cells"); gb = QComboBox(); gb.addItems(self.obs_cols())
        gb.setCurrentText(list(p.labels)[-1] if p.labels else clusters_key(p.adata))
        row.addWidget(QLabel(f"Subset name <span style='color:{ACCENT}'>*</span>")); row.addWidget(name, 1); row.addWidget(QLabel("Pick groups from")); row.addWidget(gb, 1); cv.addLayout(row)
        lst = QListWidget(); lst.setMinimumHeight(220); lst.setStyleSheet("QListWidget::item { padding: 4px 2px; }"); cv.addWidget(lst)

        def fill():
            lst.clear()
            for c_ in p.categories(gb.currentText()):
                it = QListWidgetItem(f"{c_['name']}   ({c_['n']:,} cells)"); it.setData(Qt.UserRole, c_["name"]); it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
                it.setCheckState(Qt.Unchecked); lst.addItem(it)
        gb.currentTextChanged.connect(fill); fill()
        q = QLineEdit(); q.setPlaceholderText("…or a rule, e.g. cell_type == 'T cells' and pct_counts_mt < 10  (used instead of the ticked groups)"); cv.addWidget(q)
        runit = QCheckBox("Recluster now (one click): normalize, variable genes, PCA && UMAP, integration, clustering and markers, with the main project's settings")
        runit.setChecked(True); cv.addWidget(runit)
        row = QHBoxLayout(); go = primary("Create and recluster"); row.addWidget(go)
        nh = QLabel("Required: name the subset to create it."); nh.setStyleSheet(f"color: {ACCENT}"); row.addWidget(nh); row.addStretch(1); cv.addLayout(row)

        def ok_state(*_):
            has = bool(name.text().strip()); go.setEnabled(has); nh.setVisible(not has)
            go.setText("Create and recluster" if runit.isChecked() else "Create subset")
        name.textChanged.connect(ok_state); runit.toggled.connect(ok_state); ok_state()

        def create():
            nm = name.text().strip()
            if not nm:
                QMessageBox.information(self, "Subset", "Give the subset a name."); return
            groups = [lst.item(i).data(Qt.UserRole) for i in range(lst.count()) if lst.item(i).checkState() == Qt.Checked]
            rule = q.text().strip() or None

            def job():
                with LOCK:
                    b = make_branch(p, nm, gb.currentText(), groups, rule)
                b.listeners.append(self.bridge.line.emit)
                if runit.isChecked():
                    b.run_all([s for s in S.STEP_KEYS if s not in b.done])
                return b

            def done(b):
                self.root = p if not p.branch else self.root
                self.p = b; self.style = copy.deepcopy(b.style); self.report_sel = None
                self.go("cluster" if runit.isChecked() else "normalize")
            self.task(f"Create subset {nm}", job, done)
        go.clicked.connect(create); v.addWidget(c)


def default_font_size():
    sys_pt = QFontDatabase.systemFont(QFontDatabase.GeneralFont).pointSizeF()
    return round((sys_pt if sys_pt > 0 else 13.0) + 2, 1)   # a bit larger than the system text (A A A switch or View → Zoom to change)


def _mac_app_name(name):
    """Show `name` instead of "python" in the macOS menu bar (the process has no .app bundle). Must run before QApplication."""
    if sys.platform != "darwin":
        return
    try:
        import ctypes, ctypes.util
        objc = ctypes.cdll.LoadLibrary(ctypes.util.find_library("objc"))
        ctypes.cdll.LoadLibrary(ctypes.util.find_library("Foundation"))
        objc.objc_getClass.restype = objc.sel_registerName.restype = ctypes.c_void_p
        objc.objc_getClass.argtypes = objc.sel_registerName.argtypes = [ctypes.c_char_p]
        vp = ctypes.c_void_p
        send = lambda res, *args: ctypes.cast(objc.objc_msgSend, ctypes.CFUNCTYPE(res, vp, vp, *args))
        sel = objc.sel_registerName
        nsstr = lambda s: send(vp, ctypes.c_char_p)(objc.objc_getClass(b"NSString"), sel(b"stringWithUTF8String:"), s.encode())
        bundle = send(vp)(objc.objc_getClass(b"NSBundle"), sel(b"mainBundle"))
        info = send(vp)(bundle, sel(b"infoDictionary"))
        if info:
            send(None, vp, vp)(info, sel(b"setObject:forKey:"), nsstr(name), nsstr("CFBundleName"))
    except Exception:
        pass


def main(argv=None):
    _mac_app_name("ursoUMAP")
    QApplication.setApplicationName("ursoUMAP"); QApplication.setApplicationDisplayName("ursoUMAP"); QApplication.setOrganizationName("ursoSOFT")
    if hasattr(Qt, "HighDpiScaleFactorRoundingPolicy"):
        QApplication.setHighDpiScaleFactorRoundingPolicy(Qt.HighDpiScaleFactorRoundingPolicy.PassThrough)
    app = QApplication.instance() or QApplication(sys.argv if argv is None else [sys.argv[0], *argv])
    ic = STATIC / "logo-1024.png"   # Dock and window icon
    if ic.exists():
        app.setWindowIcon(QIcon(str(ic)))
    s = QSettings("ursoSOFT", "ursoUMAP")
    if s.value("font_scheme") != "2":   # default text got smaller (Dec 2026): drop a size saved under the old default
        s.remove("font_size"); s.setValue("font_scheme", "2")
    f = app.font(); f.setPointSizeF(float(s.value("font_size", default_font_size()))); app.setFont(f)
    apply_appearance(app, s.value("appearance", "dark"))
    w = Main(); w.show()
    if argv and Path(argv[0]).exists():
        p = Path(argv[0])
        (w.new_project(str(p)) if p.suffix in (".h5ad", ".rds") else None)
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
