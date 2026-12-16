"""Command line:  um <command>   (also: ursoumap <command>)"""
from __future__ import annotations
import argparse, json, os, sys, warnings
from pathlib import Path

warnings.filterwarnings("ignore", category=FutureWarning)


def _set(p, pairs):
    from . import schema as S
    for kv in pairs or []:
        if "=" not in kv or "." not in kv.split("=")[0]:
            raise SystemExit(f"--set expects step.option=value, got '{kv}'")
        k, v = kv.split("=", 1); step, key = k.split(".", 1)
        if step not in S.STEP:
            raise SystemExit(f"Unknown step '{step}'. Steps: {', '.join(S.STEP_KEYS)}")
        if v.startswith("[") or v.startswith("{"):
            v = json.loads(v)
        p.params[step] = S.coerce(step, {**p.params[step], key: v})


def main(argv=None):
    ap = argparse.ArgumentParser(prog="um", description="ursoUMAP: QC, normalization, PCA/UMAP, integration, clustering, markers, plots and PPTX report "
                                                       "from a Scanpy .h5ad or Seurat .rds.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run the pipeline on an .h5ad/.rds, or re-run a project.json")
    r.add_argument("input", help=".h5ad, .rds, or a project folder / project.json")
    r.add_argument("-o", "--outdir"); r.add_argument("--name")
    r.add_argument("--sample-key"); r.add_argument("--steps", help="comma list, e.g. qc,doublets,normalize (default: all)")
    r.add_argument("--set", action="append", metavar="STEP.OPTION=VALUE", help="e.g. --set qc.max_pct_mt=15 --set integrate.methods='[\"harmony\",\"scvi\"]'")
    r.add_argument("--figures", action="store_true", help="make the standard figures afterwards")
    r.add_argument("--report", action="store_true", help="make the PPTX report (implies --figures)")
    r.add_argument("--rds", action="store_true", help="also write <name>_final.rds (needs R + Seurat)")
    o = sub.add_parser("options", help="list every option of every step"); o.add_argument("step", nargs="?")
    lb = sub.add_parser("labels", help="import cluster labels (cluster,cell_type CSV/TSV, e.g. from ursoTYPE)")
    lb.add_argument("project"); lb.add_argument("file"); lb.add_argument("--column", default="cell_type"); lb.add_argument("--groupby")
    ss = sub.add_parser("subset", help="make a branch with some clusters / cell types and re-run it")
    ss.add_argument("project"); ss.add_argument("--name", required=True); ss.add_argument("--groupby", default="leiden"); ss.add_argument("--groups", help="comma list")
    ss.add_argument("--query", help='pandas rule, e.g. "cell_type == \'T cells\'"'); ss.add_argument("--run", action="store_true", help="run normalize → markers on it")
    rp = sub.add_parser("report", help="make the PPTX from saved figures"); rp.add_argument("project"); rp.add_argument("--figures", help="comma list of figure ids (default: all)")
    rp.add_argument("--title"); rp.add_argument("--author", default="")
    fg = sub.add_parser("figure", help="save one figure"); fg.add_argument("project"); fg.add_argument("kind"); fg.add_argument("--args", default="{}", help="JSON")
    fg.add_argument("--style", default="{}", help="JSON, e.g. '{\"dpi\":600,\"fmt\":[\"pdf\"],\"axes\":\"arrows\"}'"); fg.add_argument("--name")
    ex = sub.add_parser("export", help="write final.h5ad (and .rds)"); ex.add_argument("project"); ex.add_argument("--rds", action="store_true")
    sub.add_parser("tools", help="show which optional packages are installed")
    mn = sub.add_parser("manual", help="open the user manual (PDF; --md for the Markdown file)"); mn.add_argument("--md", action="store_true")
    d = sub.add_parser("demo", help="synthetic data → full run → figures → report"); d.add_argument("-o", "--outdir", default="ursoumap_demo")
    w = sub.add_parser("web", help="start the web UI"); w.add_argument("--host", default="127.0.0.1"); w.add_argument("--port", type=int, default=8766)
    w.add_argument("--no-browser", action="store_true")
    dk = sub.add_parser("desktop", help="start the desktop app (needs PySide6); on macOS it opens through ursoUMAP.app (one Dock icon)")
    dk.add_argument("--here", action="store_true", help="run in this process instead of through ursoUMAP.app")
    sub.add_parser("make-launcher", help="macOS: make ~/Applications/ursoUMAP.app (Dock and menu bar show ursoUMAP)")
    a = ap.parse_args(argv)
    from .project import Project, make_branch

    if a.cmd == "run":
        inp = Path(a.input).expanduser()
        if inp.is_dir() or inp.name == "project.json":
            p = Project.load(inp, load_data=False, log=print)
        else:
            p = Project(a.outdir or (inp.parent / (inp.stem + "_ursoumap")), name=a.name or inp.stem); p.listeners.append(print)
            p.params["data"]["path"] = str(inp.resolve())
        if a.outdir:
            p.params["data"]["outdir"] = a.outdir
        if a.sample_key:
            p.params["data"]["sample_key"] = a.sample_key
        _set(p, a.set)
        steps = a.steps.split(",") if a.steps else None
        if steps and steps[0] != "data" and p.last_done(before=steps[0]) is None:
            steps = None
        p.run_all(steps)
        _finish(p, a.figures or a.report, a.report, a.rds)
    elif a.cmd == "options":
        from . import schema as S
        for s in S.STEPS:
            if a.step and s["key"] != a.step:
                continue
            print(f"\n[{s['key']}] {s['title']}")
            for f in s["fields"]:
                ch = f"  ({'|'.join(c[0] for c in f['choices'])})" if f.get("choices") else ""
                print(f"  {s['key']}.{f['key']:16s} = {json.dumps(f['default'])}{ch}   {f.get('label', '')}")
    elif a.cmd == "labels":
        p = Project.load(a.project, log=print); p.import_labels(a.file, a.column, a.groupby)
    elif a.cmd == "subset":
        p = Project.load(a.project, log=print)
        b = make_branch(p, a.name, a.groupby, a.groups.split(",") if a.groups else None, a.query)
        b.listeners.append(print)
        if a.run:
            from . import schema as S
            b.run_all([s for s in S.STEP_KEYS if s not in b.done])
            _finish(b, True, True, False)
    elif a.cmd == "report":
        from . import report as R
        p = Project.load(a.project, log=print)
        ids = a.figures.split(",") if a.figures else [f["id"] for f in p.figures]
        print(R.build(p, ids, dict(title=a.title or "", author=a.author)))
    elif a.cmd == "figure":
        from . import plots as PL
        p = Project.load(a.project, log=print)
        print(PL.save_figure(p, a.kind, json.loads(a.args), {**p.style, **json.loads(a.style)}, name=a.name)["files"])
    elif a.cmd == "export":
        p = Project.load(a.project, log=print); _export(p, a.rds)
    elif a.cmd == "manual":
        from .manual import open_manual
        print(open_manual("md" if a.md else "pdf"))
    elif a.cmd == "tools":
        from .tools import detect, describe
        d = describe()
        for k, v in detect().items():
            print(f"{'OK     ' if v else 'missing'}  {k:14s} {d[k]}")
    elif a.cmd == "demo":
        from .demo_data import write_demo
        out = Path(a.outdir).resolve(); out.mkdir(parents=True, exist_ok=True)
        f = write_demo(out / "demo_pbmc_like.h5ad")
        p = Project(out / "project", name="demo"); p.listeners.append(print); p.params["data"]["path"] = f
        p.params["integrate"]["methods"] = ["harmony"]
        p.run_all()
        _finish(p, True, True, False)
        print(f"\nDemo project in {p.outdir}. Open it in the app (File → Open project) or run: um web")
    elif a.cmd == "web":
        from .web.server import serve
        serve(a.host, a.port, not a.no_browser)
    elif a.cmd == "desktop":
        from .launcher import open_in_app
        if not a.here and open_in_app():
            return
        from .qt.app import main as qt_main
        qt_main()
    elif a.cmd == "make-launcher":
        from .launcher import make_mac_app
        print(f"Made {make_mac_app()}  (open it from Finder, Launchpad or Spotlight; drag it to the Dock to keep it there)")


def _export(p, rds=False):
    from .io import write_h5ad, write_rds
    f = write_h5ad(p.adata, p.path(f"{p.name.replace('/', '_')}_final.h5ad")); p.log(f"Wrote {f}")
    if rds:
        f2 = write_rds(p.adata, p.path(f"{p.name.replace('/', '_')}_final.rds"), p.outdir, log=p.log); p.log(f"Wrote {f2}")


def _finish(p, figures, report, rds):
    _export(p, rds)
    if figures:
        from . import plots as PL
        PL.standard_figures(p)
    if report:
        from . import report as R
        R.build(p, [f["id"] for f in p.figures] + ["__markers__"], dict(marker_slides=False))


if __name__ == "__main__":
    main()
