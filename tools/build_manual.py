"""Build docs/MANUAL.pdf from docs/MANUAL.md and copy both into the package (src/ursoumap/manual/).

    python tools/build_manual.py

Needs the `markdown` package and Google Chrome / Chromium (headless print to PDF).
The PDF uses black Arial text, with a linked table of contents.
"""
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import markdown

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
PKG = ROOT / "src" / "ursoumap" / "manual"

CSS = """
@page { size: A4; margin: 18mm 17mm 18mm 17mm; }
html { font-family: Arial, Helvetica, sans-serif; color: #000; font-size: 10pt; line-height: 1.42; }
body { margin: 0; }
h1 { font-size: 22pt; margin: 0 0 6pt; }
h2 { font-size: 15pt; margin: 20pt 0 6pt; padding-bottom: 3pt; border-bottom: 0.8pt solid #000; page-break-after: avoid; break-before: page; }
h3 { font-size: 11.5pt; margin: 14pt 0 4pt; page-break-after: avoid; }
p, li { margin: 0 0 5pt; }
a { color: #000; text-decoration: none; }
code { font-family: Menlo, Consolas, monospace; font-size: 8.6pt; }
pre { font-family: Menlo, Consolas, monospace; font-size: 7.2pt; border: 0.6pt solid #000; padding: 6pt 8pt; white-space: pre; page-break-inside: avoid; }
pre code { font-size: inherit; }
table { border-collapse: collapse; width: 100%; margin: 4pt 0 10pt; font-size: 8.6pt; page-break-inside: auto; }
th { text-align: left; border-top: 0.8pt solid #000; border-bottom: 0.6pt solid #000; padding: 3pt 5pt; }
td { vertical-align: top; padding: 3pt 5pt; border-bottom: 0.3pt solid #999; }
tr { page-break-inside: avoid; }
img { display: block; max-width: 100%; max-height: 120mm; margin: 6pt auto 10pt; border: 0.4pt solid #999; }
blockquote { margin: 6pt 0; padding: 2pt 10pt; border-left: 2pt solid #000; }
hr { display: none; }
.toc { break-before: page; }
.toc > ul > li { margin-top: 4pt; font-weight: bold; }
.toc ul ul li { font-weight: normal; }
.toc ul { list-style: none; padding-left: 14pt; }
.toc > ul { padding-left: 0; }
.toc::before { content: "Contents"; display: block; font-size: 15pt; font-weight: bold; margin-bottom: 6pt; border-bottom: 0.8pt solid #000; padding-bottom: 3pt; }
"""


def chrome():
    for c in (os.environ.get("CHROME"), "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
              "/Applications/Chromium.app/Contents/MacOS/Chromium", shutil.which("google-chrome"), shutil.which("chromium"),
              shutil.which("chromium-browser"), "/opt/pw-browsers/chromium"):
        if c and Path(c).exists():
            return c
    sys.exit("Chrome or Chromium not found (set CHROME=/path/to/chrome).")


def main():
    md = (DOCS / "MANUAL.md").read_text(encoding="utf-8")
    body = markdown.markdown(md, extensions=["toc", "tables", "fenced_code"], extension_configs={"toc": {"toc_depth": "2-3"}})
    body = body.replace('src="images/', f'src="{(DOCS / "images").as_uri()}/')
    html = f'<!DOCTYPE html><html><head><meta charset="utf-8"><title>ursoUMAP user manual</title><style>{CSS}</style></head><body>{body}</body></html>'
    out = DOCS / "MANUAL.pdf"
    with tempfile.TemporaryDirectory() as td:
        page = Path(td) / "manual.html"; page.write_text(html, encoding="utf-8")
        subprocess.run([chrome(), "--headless=new", "--disable-gpu", "--no-sandbox", "--allow-file-access-from-files",
                        "--no-pdf-header-footer", f"--print-to-pdf={out}", page.as_uri()], check=True, capture_output=True, timeout=180)
    PKG.mkdir(parents=True, exist_ok=True)
    shutil.copy(out, PKG / "MANUAL.pdf"); shutil.copy(DOCS / "MANUAL.md", PKG / "MANUAL.md")
    print(out, f"{out.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
