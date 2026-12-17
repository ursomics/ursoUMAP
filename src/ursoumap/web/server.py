"""Local web UI (Flask). Start with:  um web   (default http://127.0.0.1:8766)
For remote use (e.g. AWS EC2) bind to 0.0.0.0: a random access token is then required (printed at start)."""
from __future__ import annotations
import io, json, os, secrets, shutil, subprocess, sys, tempfile, threading, warnings
from pathlib import Path

warnings.filterwarnings("ignore", category=FutureWarning)
import numpy as np
import pandas as pd
from flask import Flask, jsonify, request, send_file, send_from_directory, abort

from .. import schema as S, __version__
from ..project import Project, JOBS, start_job, make_branch, write_back, LOCK
from ..steps.cluster import clusters_key

STATIC = Path(__file__).parent / "static"


class State:
    root: Project | None = None      # the main project
    cur: Project | None = None       # the project shown (root or one of its branches)


def create_app(token: str | None = None) -> Flask:
    app = Flask(__name__, static_folder=None)
    app.json.sort_keys = False
    app.config["MAX_CONTENT_LENGTH"] = 50 * 1024 ** 3
    st = State()

    @app.before_request
    def _auth():
        if token and not (request.args.get("token") == token or request.cookies.get("urso_token") == token):
            abort(401)

    @app.after_request
    def _cookie(resp):
        if token and request.args.get("token") == token:
            resp.set_cookie("urso_token", token, httponly=True, samesite="Strict")
        return resp

    def P() -> Project:
        if st.cur is None:
            st.root = st.cur = Project(Path.home() / "ursoumap_out")
        return st.cur

    def err(msg, code=400):
        return jsonify(error=str(msg)), code

    # ------------------------------------------------------------------ static
    @app.get("/")
    def index():
        return send_from_directory(STATIC, "index.html")

    @app.get("/<name>.<ext>")
    def static_file(name, ext):
        if ext not in ("png", "ico", "js", "css"):
            abort(404)
        return send_from_directory(STATIC, f"{name}.{ext}")

    # ------------------------------------------------------------------ state
    def _templates(p):
        from ..report import templates
        return templates(p)

    def _vis(files):
        from ..report import visible
        return sorted(visible(list(files)))

    def _rdefaults(p):
        from ..report import report_defaults
        try:
            return report_defaults(p)
        except Exception:
            return {}

    def project_state(p: Project):
        a = p.adata
        return dict(params=p.params, status=p.status(), about={s['key']: p.about_numbers(s['key']) for s in S.STEPS}, done=_clean(p.done), figures=p.figures, labels=p.labels, meta_ops=p.meta_ops, preview_edits=p.preview_edits, autosave=p.autosave, latest={f: p.latest_file(f).name for f in ("h5ad", "rds")}, inspect=_clean(p.inspect_info) if p.inspect_info else None, has_obs=p.meta_target() is not None, style=p.style,
                    outdir=str(p.outdir), name=p.name, branch=p.branch, branches=(st.root.branches if st.root else []),
                    has_data=a is not None, n_cells=int(a.n_obs) if a is not None else 0, n_genes=int(a.n_vars) if a is not None else 0,
                    obs=p.obs_columns(), bases=p.bases(), layers=list(a.layers) if a is not None else [],
                    tables=_vis(str(x.relative_to(p.outdir)) for x in (p.outdir / "tables").glob("*") if x.is_file()) if (p.outdir / "tables").exists() else [],
                    reports=_vis(str(x.relative_to(p.outdir)) for x in [*(p.outdir / "report").glob("*.pptx"), *(p.outdir / "report").glob("*.docx")]
                                 if not x.name.endswith(("_packages.docx", "_methods.docx", "_methods.pptx"))) if (p.outdir / "report").exists() else [],
                    report_defaults=_rdefaults(p),
                    templates=_templates(p), figures_pdf=(p.outdir / "figures" / "Figures.pdf").exists(),
                    exports=_vis(str(x.relative_to(p.outdir)) for x in [*p.outdir.glob("*_final.*"), *p.outdir.glob("*_latest.h5ad"), *p.outdir.glob("*_latest.rds")]) if p.outdir.exists() else [],
                    methods_reports=_vis(str(x.relative_to(p.outdir)) for x in [*(p.outdir / "report").glob("*_methods.docx"), *(p.outdir / "report").glob("*_methods.pptx")]) if (p.outdir / "report").exists() else [],
                    pkg_reports=_vis(str(x.relative_to(p.outdir)) for x in [*(p.outdir / "report").glob("*_packages.docx"), *(p.outdir / "report").glob("*_packages.pdf")]) if (p.outdir / "report").exists() else [],
                    urso=_clean(dict(a.uns.get("urso", {}))) if a is not None else {})

    @app.get("/manual")
    def manual():
        from flask import send_file
        from ..manual import PDF
        return send_file(str(PDF), mimetype="application/pdf")

    @app.get("/api/state")
    def state():
        from ..tools import describe, install_info
        return jsonify(version=__version__, steps=S.STEPS, extra=S.EXTRA_PAGES, style_fields=S.STYLE_FIELDS, plot_kinds=S.PLOT_KINDS, style_for={k: sorted(v) for k, v in S.STYLE_FOR.items()}, about=S.ABOUT, top_n=S.TOP_N, section_help=S.SECTION_HELP,
                       tool_desc=describe(), installer=install_info(), native_pick=_native_pick_ok(), home=str(Path.home()), cwd=os.getcwd(),
                       project=project_state(P()))

    @app.get("/api/project")
    def project():
        return jsonify(project_state(P()))

    @app.get("/api/tools")
    def tools():
        from ..tools import detect
        return jsonify(detect(refresh=request.args.get("refresh") == "1"))

    @app.post("/api/tools/install")
    def tools_install():
        from ..tools import install, install_info, TOOLS
        names = (request.get_json() or {}).get("names") or []
        if not install_info()["available"]:
            return err(install_info()["reason"])
        if any(n not in TOOLS for n in names):
            return err("unknown tool")
        if (request.get_json(silent=True) or {}).get("each"):   # Install all missing: one after another, a failure does not stop the rest
            from ..tools import install_each
            j = start_job("Install all missing", lambda: install_each(names, log=j.write))
        else:
            j = start_job("Install " + ", ".join(names), lambda: install(names, log=j.write))
        return jsonify(job=j.id)

    # ------------------------------------------------------------------ project open / new / params
    @app.post("/api/project/new")
    def project_new():
        d = request.get_json() or {}
        out = d.get("outdir") or (str(Path(d["path"]).expanduser().with_suffix("")) + "_ursoumap" if d.get("path") else str(Path.home() / "ursoumap_out"))
        p = Project(out, name=d.get("name") or (Path(d["path"]).stem if d.get("path") else "project"))
        if d.get("path"):
            p.params["data"]["path"] = d["path"]
        st.root = st.cur = p
        return jsonify(project_state(p))

    @app.post("/api/project/open")
    def project_open():
        d = request.get_json() or {}
        path = Path(d.get("path", "")).expanduser()
        if path.suffix.lower() in (".h5ad", ".rds", ".h5", ".loom"):
            return project_new()
        if not (path / "project.json").exists() and not (path.name == "project.json" and path.exists()):
            return err(f"No project.json in {path}")
        try:
            p = Project.load(path)
        except Exception as e:
            return err(e)
        st.root = st.cur = p
        if p.parent:  # opened a branch directly: its parent is the root
            try:
                st.root = Project.load(p.parent, load_data=False)
            except Exception:
                st.root = p
        return jsonify(project_state(p))

    @app.post("/api/params")
    def params():
        d = request.get_json() or {}
        p = P(); step = d["step"]
        if step not in S.STEP:
            return err("unknown step")
        p.params[step] = S.coerce(step, {**p.params[step], **(d.get("params") or {})})
        if p.outdir.exists() or p.adata is not None:
            p.save()
        return jsonify(params=p.params[step])

    @app.post("/api/use_resolution")
    def use_resolution():
        """Make another resolution of the sweep the active clusters (no re-run). Body {resolution}."""
        p = P()
        try:
            p.use_resolution(float((request.get_json() or {}).get("resolution")))
        except Exception as e:
            return err(e)
        return jsonify(project_state(p))

    @app.post("/api/autosave")
    def autosave():
        """"Save after this step": body {step, fmt} with fmt "h5ad", "rds" or "" (off)."""
        d = request.get_json() or {}
        p = P()
        try:
            p.set_autosave(d.get("step"), d.get("fmt") or "")
        except Exception as e:
            return err(e)
        return jsonify(autosave=p.autosave)

    @app.post("/api/preview_edit")
    def preview_edit():
        """A step's figure edited in Plot studio: body {key, kind, args, style}; {key, reset: true} goes back to the default figure."""
        d = request.get_json() or {}
        p = P()
        if not d.get("key"):
            return err("key missing")
        p.set_preview_edit(d["key"], None if d.get("reset") else d.get("kind"), d.get("args"), d.get("style"))
        return jsonify(preview_edits=p.preview_edits)

    @app.post("/api/run")
    def run():
        d = request.get_json() or {}
        p = P(); step = d.get("step")
        if d.get("params") and step in S.STEP:
            p.params[step] = S.coerce(step, {**p.params[step], **d["params"]})
        if step == "all" or step == "rest":
            first = d.get("from") or "data"
            steps = S.STEP_KEYS[S.STEP_KEYS.index(first):]
            if d.get("only_missing"):
                steps = [s for s in steps if s not in p.done or p.done[s].get("stale")]
            j = start_job("Run " + " → ".join(S.STEP[s]["title"] for s in steps), lambda: (p.run_all(steps), "ok")[1], p)
        elif step in S.STEP:
            j = start_job(S.STEP[step]["title"], lambda: p.run_step(step), p)
        else:
            return err("unknown step")
        return jsonify(job=j.id)

    @app.get("/api/jobs/<jid>")
    def job(jid):
        j = JOBS.get(jid) or abort(404)
        return jsonify(_clean(j.summary(int(request.args.get("since", 0)))))

    @app.get("/api/log")
    def plog():
        p = P(); since = int(request.args.get("since", 0))
        return jsonify(log=p.log_lines[since:], n=len(p.log_lines))

    # ------------------------------------------------------------------ data helpers
    @app.get("/api/obs/<path:col>")
    def obs(col):
        p = P()
        if p.adata is None or col not in p.adata.obs:
            return err("no such column", 404)
        return jsonify(categories=p.categories(col))

    @app.get("/api/genes")
    def genes():
        return jsonify(P().search_genes(request.args.get("q", "")))

    @app.get("/api/embedding")
    def embedding():
        """Coordinates for the lasso (subsampled to 40,000 points)."""
        p = P(); a = p.adata
        basis = request.args.get("basis", "X_umap"); color = request.args.get("color") or clusters_key(a)
        if a is None or basis not in a.obsm:
            return err("no embedding")
        n = a.n_obs; idx = np.arange(n)
        if n > 40000:
            idx = np.sort(np.random.default_rng(0).choice(n, 40000, replace=False))
        xy = np.asarray(a.obsm[basis])[idx, :2]
        out = dict(x=xy[:, 0].round(3).tolist(), y=xy[:, 1].round(3).tolist(), cells=a.obs_names[idx].tolist())
        if color in a.obs:
            from ..plots import style as ST
            s = a.obs[color].astype(str).values[idx]
            cats = [c["name"] for c in p.categories(color)] if (str(a.obs[color].dtype) == "category" or a.obs[color].nunique() < 200) else []
            cols = ST.group_colors(S.coerce_style(p.style), cats, a, color) if cats else {}
            out["c"] = [cols.get(v, "#999999") for v in s]; out["g"] = s.tolist(); out["legend"] = cols
        return jsonify(out)

    @app.get("/api/markers")
    def markers():
        p = P(); gb = request.args.get("groupby") or p.params["markers"].get("groupby") or clusters_key(p.adata)
        f = p.outdir / "tables" / f"markers_{gb}.csv"
        if not f.exists():
            return jsonify(rows=[], top=[], groupby=gb)
        df = pd.read_csv(f, dtype={"cluster": str})
        n = int(request.args.get("n", p.params["markers"].get("top_n", 10)))
        from ..steps.cluster import top_table
        t = top_table(df, n)
        cl = request.args.get("cluster")
        rows = df[df["cluster"] == cl].head(200) if cl else df.groupby("cluster", sort=False).head(n)
        sizes = p.adata.obs[gb].astype(str).value_counts().to_dict() if p.adata is not None and gb in p.adata.obs else {}
        return jsonify(groupby=gb, columns=list(t.columns), top={c: t[c].tolist() for c in t.columns}, sizes=sizes,
                       rows=_clean(rows.replace({np.nan: None}).to_dict("records")))

    # ------------------------------------------------------------------ labels (typed or imported, e.g. from ursoTYPE)
    @app.post("/api/labels")
    def labels():
        d = request.get_json() or {}
        p = P()
        try:
            with LOCK:
                col = p.set_labels(d.get("column") or "cell_type", d.get("groupby") or clusters_key(p.adata), d.get("map") or {})
        except Exception as e:
            return err(e)
        return jsonify(column=col, project=project_state(p))

    @app.post("/api/labels/read")
    def labels_read():
        """Read a cluster,cell_type file (upload or path) and return the mapping for the editor (not applied yet)."""
        p = P()
        tmp = None
        try:
            if request.files.get("file"):
                fobj = request.files["file"]
                tmp = Path(tempfile.mkdtemp()) / Path(fobj.filename).name; fobj.save(tmp); path = tmp
            else:
                path = Path((request.get_json() or {}).get("path", "")).expanduser()
            m, gb, lk = p.read_labels(path)
        except Exception as e:
            return err(e)
        finally:
            if tmp:
                shutil.rmtree(tmp.parent, ignore_errors=True)
        return jsonify(map=m, groupby=gb, label_column=lk)

    @app.delete("/api/labels/<path:col>")
    def labels_delete(col):
        p = P()
        p.labels.pop(col, None)
        if p.adata is not None and col in p.adata.obs:
            del p.adata.obs[col]
        p._save_current(); p.save()
        return jsonify(project_state(p))

    # ------------------------------------------------------------------ cell metadata edits (rename, delete, new column, import)
    @app.post("/api/meta")
    def meta_edit():
        """JSON op (see meta.py), or a multipart upload 'file' for kind=import."""
        p = P(); tmp = None
        try:
            if request.files.get("file"):
                fobj = request.files["file"]
                tmp = Path(tempfile.mkdtemp()) / Path(fobj.filename).name; fobj.save(tmp)
                op = dict(kind="import", table=str(tmp))
            else:
                op = request.get_json() or {}
            with LOCK:
                msg = p.meta_edit(op)
        except Exception as e:
            return err(e)
        finally:
            if tmp:
                shutil.rmtree(tmp.parent, ignore_errors=True)
        return jsonify(message=msg, project=project_state(p))

    @app.get("/api/meta/values")
    def meta_values():
        p = P(); col = request.args.get("column", ""); a = p.meta_target()
        if a is None or col not in a.obs:
            return err(f"No column '{col}'")
        return jsonify(column=col, values=p.meta_values(col))

    @app.get("/api/meta/table")
    def meta_table():
        p = P(); a = p.meta_target(); src = request.args.get("source", "")
        if a is None or src not in a.obs:
            return err(f"No column '{src}'")
        cols = [c.strip() for c in request.args.get("columns", "").split(",") if c.strip()]
        return jsonify(rows=p.meta_table(src, cols))

    @app.get("/api/meta/barcodes")
    def meta_barcodes():
        p = P(); a = p.meta_target()
        if a is None:
            return err("Choose an input file first.")
        return jsonify(barcodes=[str(x) for x in a.obs_names[:5]])

    @app.post("/api/inspect")
    def inspect_file():
        """Look into the chosen input file before Run: cells, genes, raw counts, columns, likely sample column, species."""
        d = request.get_json() or {}; p = P()
        try:
            if d.get("params"):
                p.params["data"] = S.coerce("data", {**p.params["data"], **d["params"]})
            path = d.get("path") or p.params["data"].get("path")
            info = p.inspect(path)
            p.params["data"]["path"] = str(path)
            sk = p.params["data"].get("sample_key")
            if info.get("sample_key") and (not sk or (p.preview is not None and sk not in p.preview.obs)):
                p.params["data"]["sample_key"] = info["sample_key"]
        except Exception as e:
            return err(e)
        return jsonify(info=_clean(info), project=project_state(p))

    # ------------------------------------------------------------------ plots
    @app.post("/api/plot/preview")
    def plot_preview():
        from ..plots import preview_png
        d = request.get_json() or {}
        p = P()
        try:
            with LOCK:
                png = preview_png(p, d["kind"], d.get("args") or {}, d.get("style") if d.get("style") is not None else p.style, dpi=d.get("dpi"))
        except Exception as e:
            return err(f"{type(e).__name__}: {e}")
        return send_file(io.BytesIO(png), mimetype="image/png")

    @app.post("/api/plot/save")
    def plot_save():
        from ..plots import save_figure
        d = request.get_json() or {}
        p = P()
        try:
            with LOCK:
                rec = save_figure(p, d["kind"], d.get("args") or {}, d.get("style") if d.get("style") is not None else p.style,
                                  name=d.get("name") or None, title=d.get("title") or None)
        except Exception as e:
            return err(f"{type(e).__name__}: {e}")
        return jsonify(figure=rec, figures=p.figures)

    @app.post("/api/plot/standard")
    def plot_standard():
        from ..plots import standard_figures
        p = P()
        j = start_job("Make standard figures", lambda: len(standard_figures(p)), p)
        return jsonify(job=j.id)

    @app.post("/api/figures/save_all")
    def figures_save_all():
        """Save every step's figure (with its Plot studio edits) into figures/ and the report list."""
        from ..report.panels import save_all
        p = P()
        j = start_job("Save all figures", lambda: len(save_all(p)[0]), p)
        return jsonify(job=j.id)

    @app.post("/api/figures/compose")
    def figures_compose():
        """Multi-panel figure. Body {ids (panel order), number, title, ncols, legend}; empty title / legend are written automatically."""
        from ..report.panels import compose
        d = request.get_json() or {}
        p = P()
        try:
            rec = compose(p, d.get("ids") or [], d.get("number") or None, d.get("title") or "", d.get("ncols") or None, d.get("legend") or "",
                          d.get("layout") or {}, d.get("texts") or {})
        except Exception as e:
            return err(e)
        return jsonify(figure=rec, figures=p.figures)

    @app.post("/api/figures/docx")
    def figures_docx_():
        """figures/Figures.docx: every multi-panel figure on its own page with its title, legend, summary, key findings and results."""
        from ..report.panels import figures_docx
        p = P()
        try:
            out = figures_docx(p)
        except Exception as e:
            return err(e)
        return jsonify(path=str(Path(out).relative_to(p.outdir)))

    @app.post("/api/figures/pptx")
    def figures_pptx_():
        """figures/Figures.pptx: every multi-panel figure as a slide, its write-up in the speaker notes."""
        from ..report.panels import figures_pptx
        p = P()
        try:
            out = figures_pptx(p)
        except Exception as e:
            return err(e)
        return jsonify(path=str(Path(out).relative_to(p.outdir)))

    @app.get("/api/table_preview")
    def table_preview_():
        """First rows of a table in the project folder (tables/...), for the preview under Tables."""
        from ..report.panels import table_preview
        p = P()
        f = (p.outdir / (request.args.get("path") or "")).resolve()
        if not str(f).startswith(str(p.outdir.resolve())) or not f.is_file():
            return err(ValueError("No such table"))
        try:
            return jsonify(table_preview(f))
        except Exception as e:
            return err(e)

    @app.post("/api/figures/texts")
    def figures_texts():
        """Edit the write-up of a multi-panel figure. Body {id, summary, key_findings (list or lines), results, caption}."""
        from ..report.panels import set_texts
        d = request.get_json() or {}
        p = P()
        try:
            set_texts(p, d.get("id"), d)
        except Exception as e:
            return err(e)
        return jsonify(figures=p.figures)

    @app.post("/api/figures/pdf")
    def figures_pdf_():
        """figures/Figures.pdf: every multi-panel figure on its own page with its title and legend."""
        from ..report.panels import figures_pdf
        p = P()
        try:
            out = figures_pdf(p)
        except Exception as e:
            return err(e)
        return jsonify(path=str(Path(out).relative_to(p.outdir)))

    @app.post("/api/report/template")
    def report_template():
        """Upload a PowerPoint template (.pptx or .potx) for the report."""
        from ..report import add_template, templates
        p = P(); fobj = request.files.get("file")
        if not fobj:
            return err("No file")
        try:
            name = add_template(p, fobj.filename, fobj.read())
        except Exception as e:
            return err(e)
        return jsonify(name=name, templates=templates(p))

    @app.post("/api/style")
    def style():
        p = P(); p.style = S.coerce_style((request.get_json() or {}).get("style") or {}); p.save()
        return jsonify(style=p.style)

    @app.post("/api/figures/update")
    def figures_update():
        """Rename / reorder / delete figures: body {figures:[{id,title}], delete:[id]}"""
        p = P(); d = request.get_json() or {}
        for fid in d.get("delete") or []:
            rec = next((f for f in p.figures if f["id"] == fid), None)
            if rec and d.get("delete_files"):
                for fn in rec["files"].values():
                    Path(fn).unlink(missing_ok=True)
            p.figures = [f for f in p.figures if f["id"] != fid]
        if d.get("order"):
            pos = {k: i for i, k in enumerate(d["order"])}
            p.figures.sort(key=lambda f: pos.get(f["id"], 10 ** 6))
        for upd in d.get("titles") or []:
            for f in p.figures:
                if f["id"] == upd["id"]:
                    f["title"] = upd["title"]
        p.save()
        return jsonify(figures=p.figures)

    @app.get("/api/figure/<fid>/<fmt>")
    def figure_file(fid, fmt):
        p = P()
        f = next((x for x in p.figures if x["id"] == fid), None)
        if not f or fmt not in f["files"] or not Path(f["files"][fmt]).exists():
            abort(404)
        return send_file(f["files"][fmt], as_attachment=request.args.get("dl") == "1")

    # ------------------------------------------------------------------ report / export / files
    @app.post("/api/report")
    def report():
        from .. import report as R
        d = request.get_json() or {}
        p = P()
        if d.get("fmt") == "docx":   # the same report as a Word document
            from ..report.docx_report import build as build_docx
            j = start_job("Build Word report", lambda: build_docx(p, d.get("ids") or [], d.get("options") or {}), p)
        else:
            j = start_job("Build PPTX report", lambda: R.build(p, d.get("ids") or [], d.get("options") or {}), p)
        return jsonify(job=j.id)

    @app.post("/api/packages_report")
    def packages_report():
        """Package report (sessionInfo style): OS, Python, R, every package with its version, and this project's methods and settings."""
        from ..report.session import build
        d = request.get_json() or {}
        fmt = (d.get("fmt") or "docx").lower(); only_used = not d.get("all")
        if fmt not in ("docx", "pdf"):
            return err("Format must be docx or pdf")
        p = P()
        j = start_job(f"Package report (.{fmt})", lambda: build(p, fmt, only_used=only_used), p)
        return jsonify(job=j.id)

    @app.post("/api/methods")
    def methods_report():
        """Methods section for a manuscript (.docx or .pptx), written from the steps run, with package versions, tests and references."""
        from ..report.methods import build
        fmt = ((request.get_json() or {}).get("fmt") or "docx").lower()
        if fmt not in ("docx", "pptx"):
            return err("Format must be docx or pptx")
        p = P()
        j = start_job(f"Methods (.{fmt})", lambda: build(p, fmt), p)
        return jsonify(job=j.id)

    @app.get("/api/methods_text")
    def methods_text():
        """The Methods as plain text, for the preview on the Report page."""
        from ..report.methods import text
        return jsonify(text=text(P()))

    @app.post("/api/save_as")
    def save_as():
        """Save the current data (main project or subset) under a file name you choose. Body {name, fmt: "h5ad" | "rds"}."""
        d = request.get_json() or {}
        p = P()
        name, fmt = (d.get("name") or "").strip(), d.get("fmt") or "h5ad"
        if not name or fmt not in ("h5ad", "rds"):
            return err("Give a file name and choose .h5ad or .rds.")
        j = start_job(f"Save as {name}.{fmt}", lambda: str(p.save_as(name, fmt).relative_to(p.outdir)), p)
        return jsonify(job=j.id)

    @app.post("/api/export")
    def export():
        from ..cli import _export
        d = request.get_json() or {}
        p = P()
        j = start_job("Export objects", lambda: _export(p, bool(d.get("rds"))), p)
        return jsonify(job=j.id)

    @app.get("/api/file")
    def file():
        p = P()
        rel = request.args.get("path", "")
        f = (p.outdir / rel).resolve()
        if p.outdir.resolve() not in f.parents or not f.exists():
            abort(404)
        return send_file(f, as_attachment=request.args.get("dl", "1") == "1")

    @app.post("/api/reveal")
    def reveal():
        p = P(); rel = (request.get_json() or {}).get("path", "")
        f = (p.outdir / rel).resolve()
        if request.remote_addr not in ("127.0.0.1", "::1") or not f.exists():
            return err("not available")
        if sys.platform == "darwin":
            subprocess.Popen(["open", "-R", str(f)])
        elif os.name == "nt":
            subprocess.Popen(["explorer", "/select,", str(f)])
        else:
            subprocess.Popen(["xdg-open", str(f.parent)])
        return jsonify(ok=True)

    # ------------------------------------------------------------------ subset / branches
    @app.post("/api/subset")
    def subset():
        d = request.get_json() or {}
        p = P()
        try:
            with LOCK:
                b = make_branch(p, d.get("name") or "subset", d.get("groupby"), d.get("groups"), d.get("query") or None, d.get("cells"))
        except Exception as e:
            return err(e)
        if st.root is p:
            pass
        st.cur = b
        return jsonify(project_state(b))

    @app.post("/api/branch")
    def branch():
        d = request.get_json() or {}
        name = d.get("name") or ""
        root = st.root or P()
        try:
            if not name:
                if st.cur is not root and root.adata is None:
                    root = Project.load(root.outdir); st.root = root
                st.cur = root
            else:
                st.cur = Project.load(root.outdir / "branches" / name)
        except Exception as e:
            return err(e)
        return jsonify(project_state(st.cur))

    @app.post("/api/writeback")
    def writeback():
        d = request.get_json() or {}
        b = P(); root = st.root
        if root is None or b is root:
            return err("Open a branch first")
        if root.adata is None:
            root = Project.load(root.outdir); st.root = root
        try:
            col = write_back(root, b, d.get("column") or "cell_type", d.get("new_column") or None)
        except Exception as e:
            return err(e)
        return jsonify(column=col)

    # ------------------------------------------------------------------ file browser + native picker (same as ursoDATA)
    def _native_pick_ok() -> bool:
        if request.remote_addr not in ("127.0.0.1", "::1"):
            return False
        if sys.platform == "darwin":
            return shutil.which("osascript") is not None
        if sys.platform.startswith("linux"):
            return bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")) and shutil.which("zenity") is not None
        return False

    @app.get("/api/native_pick")
    def native_pick():
        if not _native_pick_ok():
            return jsonify(unavailable=True)
        folder = request.args.get("kind", "file") == "folder"
        start = Path(request.args.get("start") or Path.home()).expanduser()
        if start.is_file():
            start = start.parent
        if not start.is_dir():
            start = Path.home()
        try:
            if sys.platform == "darwin":
                what = "choose folder" if folder else "choose file"
                prompt = "Choose a folder" if folder else "Choose a file"
                script = f'POSIX path of ({what} with prompt "{prompt}" default location (POSIX file {json.dumps(str(start))}))'
                r = subprocess.run(["osascript", "-e", "activate", "-e", script], capture_output=True, text=True, timeout=900)
                if r.returncode != 0:
                    return jsonify(cancelled=True) if "-128" in r.stderr else jsonify(unavailable=True, error=r.stderr.strip())
            else:
                cmd = ["zenity", "--file-selection", f"--filename={start}/"] + (["--directory"] if folder else [])
                r = subprocess.run(cmd, capture_output=True, text=True, timeout=900)
                if r.returncode == 1:
                    return jsonify(cancelled=True)
                if r.returncode != 0:
                    return jsonify(unavailable=True, error=r.stderr.strip())
        except (OSError, subprocess.TimeoutExpired) as e:
            return jsonify(unavailable=True, error=str(e))
        path = r.stdout.strip()
        return jsonify(path=path.rstrip("/") if len(path) > 1 else path)

    @app.get("/api/browse")
    def browse():
        p = Path(request.args.get("path") or Path.home()).expanduser()
        if p.is_file():
            p = p.parent
        if not p.exists():
            return err(f"{p} does not exist")
        items = []
        try:
            for c in sorted(p.iterdir(), key=lambda x: (not x.is_dir(), x.name.lower())):
                if not c.name.startswith("."):
                    items.append(dict(name=c.name, dir=c.is_dir(), path=str(c)))
        except PermissionError:
            return err("Permission denied", 403)
        return jsonify(path=str(p), parent=str(p.parent), items=items[:1000])

    return app


def _clean(o):
    """JSON-safe (numpy types, NaN -> None)."""
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        f = float(o)
        return None if f != f or f in (float("inf"), float("-inf")) else f
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, (str, int, bool)) or o is None:
        return o
    return str(o)


def serve(host="127.0.0.1", port=8766, open_browser=True):
    token = None
    if host not in ("127.0.0.1", "localhost"):
        token = os.environ.get("URSO_TOKEN") or secrets.token_urlsafe(16)
        print(f"\nRemote mode: open  http://<server-address>:{port}/?token={token}\n"
              "Tip (AWS EC2): keep the port closed and use an SSH tunnel instead:  ssh -L 8766:localhost:8766 user@ec2-host\n", flush=True)
    app = create_app(token)
    if open_browser and host in ("127.0.0.1", "localhost"):
        import webbrowser
        threading.Timer(1.0, lambda: webbrowser.open(f"http://{host}:{port}/")).start()
    print(f"ursoUMAP web UI on http://{host}:{port}", flush=True)
    app.run(host=host, port=port, threaded=True, debug=False)


def main():
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("--host", default="127.0.0.1"); ap.add_argument("--port", type=int, default=8766)
    ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args(); serve(a.host, a.port, not a.no_browser)


if __name__ == "__main__":
    main()
