"""A project: one dataset, the settings of every step, what has been run, the figures made, annotations and branches.

Everything is saved in <outdir>/project.json, so a project can be reopened in the web UI, the desktop app or re-run with
`um run <outdir>/project.json`. Each step reads the output of the last step run before it (from memory, or from its
checkpoint in <outdir>/checkpoints/) so you can re-run any step with new settings.
"""
from __future__ import annotations
import copy, json, re, shutil, threading, time, traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from . import schema as S
from . import __version__

LOCK = threading.RLock()
SAVE_FORMATS = ("h5ad", "rds")
STYLE_REV = 2   # 2: the legend of UMAPs is on the right by default (was "on data")


def slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(s)).strip("_") or "x"


class Project:
    def __init__(self, outdir="ursoumap_out", name="project", parent=None, branch=None):
        self.params = S.all_defaults()
        self.params["data"]["outdir"] = str(outdir); self.params["data"]["name"] = name
        self.adata: ad.AnnData | None = None
        self.done: dict = {}            # step -> info (summary, time, stale)
        self.figures: list = []         # dicts: id, kind, title, caption, files{png,pdf}, args, style
        self.labels: dict = {}          # column -> {groupby, map{cluster: label}}
        self.branches: list = []        # names of sub-projects in branches/
        self.meta_ops: list = []        # cell-metadata edits (see meta.py), replayed whenever data is loaded
        self.preview_edits: dict = {}   # a step's figure edited in Plot studio: preview_key -> {kind, args, style}; the step shows this version
        self.autosave: dict = {}        # step -> "h5ad" | "rds": save the data after that step to one file (<name>_latest.<ext>), overwritten each time
        self.preview = None             # obs-only AnnData of an input file that was looked at but not run yet
        self.inspect_info = None        # what io.inspect found in that file
        self.parent = parent            # path of the parent project's folder (for branches)
        self.branch = branch            # this branch's name
        self.style = copy.deepcopy(S.STYLE_DEFAULTS)
        self._mem: dict = {}            # step -> AnnData kept in memory when checkpoints are off
        self.log_lines: list = []
        self.listeners: list = []

    # ------------------------------------------------------------------ paths
    @property
    def outdir(self) -> Path:
        return Path(self.params["data"]["outdir"]).expanduser().resolve()

    def path(self, *parts) -> Path:
        p = self.outdir.joinpath(*parts); p.parent.mkdir(parents=True, exist_ok=True); return p

    @property
    def name(self):
        return self.params["data"].get("name") or "project"

    # ------------------------------------------------------------------ log
    def log(self, msg):
        msg = str(msg)
        self.log_lines.append(msg)
        for f in list(self.listeners):
            try:
                f(msg)
            except Exception:
                pass

    # ------------------------------------------------------------------ save / load
    def to_dict(self):
        return dict(ursoumap=__version__, params=self.params, done=self.done, figures=self.figures, labels=self.labels, meta_ops=self.meta_ops, autosave=self.autosave, preview_edits=self.preview_edits,
                    branches=self.branches, parent=self.parent, branch=self.branch, style=self.style, style_rev=STYLE_REV)

    def save(self):
        self.outdir.mkdir(parents=True, exist_ok=True)
        tmp = self.outdir / "project.json.tmp"
        tmp.write_text(json.dumps(self.to_dict(), indent=1, default=_json_default))
        tmp.replace(self.outdir / "project.json")

    @classmethod
    def load(cls, path, load_data=True, log=None):
        path = Path(path).expanduser()
        if path.is_dir():
            path = path / "project.json"
        d = json.loads(path.read_text())
        p = cls()
        for s in S.STEP_KEYS:
            p.params[s].update(d.get("params", {}).get(s, {}))
        p.params["data"]["outdir"] = str(path.parent.resolve())
        p.done = d.get("done", {}); p.figures = d.get("figures", []); p.labels = d.get("labels", {})
        p.meta_ops = d.get("meta_ops", [])
        p.preview_edits = d.get("preview_edits") or {}
        p.autosave = {k: v for k, v in (d.get("autosave") or {}).items() if k in S.STEP and v in SAVE_FORMATS}
        p.branches = d.get("branches", []); p.parent = d.get("parent"); p.branch = d.get("branch")
        st = dict(d.get("style", {}))
        if d.get("style_rev", 1) < 2 and st.get("legend", "on data") == "on data":
            st["legend"] = "right"   # projects saved before the legend moved to the right by default
        p.style = S.coerce_style(st)
        if log:
            p.listeners.append(log)
        if load_data:
            last = p.last_done()
            if last:
                ck = p.checkpoint(last)
                if ck.exists():
                    p.adata = ad.read_h5ad(ck)
                    p.log(f"Opened {p.name} at step '{S.STEP[last]['title']}' ({p.adata.n_obs:,} cells)")
                else:
                    p.log(f"No checkpoint for step '{last}' (checkpoints were off). Re-run from step 1.")
        return p

    # ------------------------------------------------------------------ step bookkeeping
    def checkpoint(self, step) -> Path:
        return self.outdir / "checkpoints" / f"{S.STEP[step]['n']:02d}_{step}.h5ad"

    def write_checkpoint(self, step):
        ck = self.checkpoint(step); ck.parent.mkdir(parents=True, exist_ok=True)
        self.adata.write_h5ad(ck)

    def last_done(self, before=None):
        keys = S.STEP_KEYS if before is None else S.STEP_KEYS[: S.STEP_KEYS.index(before)]
        for k in reversed(keys):
            if k in self.done and not self.done[k].get("skipped"):
                return k
        return None

    def input_for(self, step) -> ad.AnnData:
        """The AnnData a step starts from: the output of the last step run before it."""
        prev = self.last_done(before=step)
        if prev is None:
            raise RuntimeError("Open a data file first (step 1).")
        if self.last_done() == prev and self.adata is not None:
            return self.adata.copy()
        if prev in self._mem:
            return self._replay(self._mem[prev].copy())
        ck = self.checkpoint(prev)
        if ck.exists():
            self.log(f"Starting from the checkpoint of '{S.STEP[prev]['title']}'")
            return self._replay(ad.read_h5ad(ck))
        if self.adata is not None:
            self.log("No checkpoint of the earlier step was saved, so the current data is used.")
            return self.adata.copy()
        raise RuntimeError(f"No data for step '{prev}'. Re-run it.")

    def run_step(self, step, params=None):
        """Run one analysis step with the given (partial) settings. Returns its info dict."""
        from . import steps as ST
        with LOCK:
            if params is not None:
                self.params[step] = S.coerce(step, {**self.params[step], **params})
            prm = self.params[step]
            t0 = time.time()
            self.log(f"▶ {S.STEP[step]['title']}")
            if step == "data":
                adata = None
            else:
                adata = self.input_for(step)
            adata, info = ST.RUN[step](self, adata, prm)
            self.adata = adata
            info = dict(info or {}); info["time"] = round(time.time() - t0, 1); info["at"] = time.strftime("%Y-%m-%d %H:%M")
            info["params"] = copy.deepcopy(prm); info["n_cells"] = int(adata.n_obs); info["n_genes"] = int(adata.n_vars)
            self.done[step] = info
            # later steps now describe older data
            for k in S.STEP_KEYS[S.STEP_KEYS.index(step) + 1:]:
                if k in self.done:
                    self.done[k]["stale"] = True
            self.done[step].pop("stale", None)
            if step == "data" and prm.get("use_existing", True):
                from .steps.existing import import_existing
                imp = import_existing(self, self.adata)
                if imp:
                    info["imported"] = imp
            if self.params["data"].get("checkpoints", True):
                self.write_checkpoint(step)
            else:
                if step == "data":
                    self._mem["data"] = self.adata.copy()
            self.log(f"✓ {S.STEP[step]['title']}: {info.get('summary', '')}  ({info['time']} s)")
            if self.autosave.get(step):
                self.save_after(step)
            self.save()
            return info

    def use_resolution(self, r):
        """Pick another resolution of the last sweep as the active clusters (no re-run). Later steps are marked to run again."""
        from .steps.cluster import use_resolution
        with LOCK:
            if self.adata is None or "cluster" not in self.done:
                raise RuntimeError("Run clustering (step 8) first.")
            info = use_resolution(self, self.adata, r)
            self.params["cluster"]["resolution"] = info["resolution"]
            d = self.done["cluster"]; d.update(info); d.setdefault("params", {})["resolution"] = info["resolution"]
            for k in S.STEP_KEYS[S.STEP_KEYS.index("cluster") + 1:]:
                if k in self.done:
                    self.done[k]["stale"] = True
            if self.params["data"].get("checkpoints", True):
                self.write_checkpoint("cluster")
            if self.autosave.get("cluster"):
                self.save_after("cluster")
            self.save()
            return info

    # ------------------------------------------------------------------ step figures edited in Plot studio
    def set_preview_edit(self, key, kind=None, args=None, style=None):
        """Remember how a step's figure (preview_key) was edited in Plot studio, so the step shows that version; kind None forgets it."""
        if kind is None:
            self.preview_edits.pop(key, None)
        else:
            self.preview_edits[key] = dict(kind=kind, args=dict(args or {}), style=S.coerce_style(style or self.style))
        if self.outdir.exists() or self.adata is not None:
            self.save()

    # ------------------------------------------------------------------ "Save after this step"
    def latest_file(self, fmt) -> Path:
        """The one file "Save after this step" writes and overwrites: <outdir>/<name>_latest.h5ad or .rds."""
        return self.outdir / f"{slug(self.name.replace('/', '_'))}_latest.{fmt}"

    def set_autosave(self, step, fmt):
        """Turn "Save after this step" on (fmt "h5ad" or "rds") or off (fmt empty) for one step."""
        if step not in S.STEP:
            raise KeyError(f"Unknown step '{step}'")
        if fmt:
            if fmt not in SAVE_FORMATS:
                raise ValueError("Format must be h5ad or rds")
            self.autosave[step] = fmt
        else:
            self.autosave.pop(step, None)
        if self.outdir.exists() or self.adata is not None:
            self.save()

    def save_after(self, step):
        """Write the current data to <name>_latest.<fmt>, replacing the earlier one. A failure is logged and noted on the step; the step itself stays done."""
        fmt = self.autosave.get(step)
        out = self.latest_file(fmt); out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_name(out.stem + ".saving." + fmt)
        t0 = time.time()
        try:
            self.log(f"Saving after '{S.STEP[step]['title']}' → {out.name} (replaces the earlier copy)")
            if fmt == "h5ad":
                a = self.adata.copy()
                for k in list(a.uns):
                    if k.startswith("_"):
                        del a.uns[k]
                u = dict(a.uns.get("urso", {})); u["saved_after"] = step; u["saved_at"] = time.strftime("%Y-%m-%d %H:%M"); a.uns["urso"] = u
                a.write_h5ad(str(tmp), compression="gzip")
            else:
                from .io import write_rds
                write_rds(self.adata, tmp, self.outdir, log=self.log)
            tmp.replace(out)
            self.done[step]["saved"] = dict(path=str(out), fmt=fmt, at=time.strftime("%Y-%m-%d %H:%M"))
            self.done[step].pop("save_error", None)
            self.log(f"✓ Saved {out}  ({time.time() - t0:.1f} s)")
        except Exception as e:  # noqa: keep the step's result even if saving fails (e.g. R missing for .rds)
            tmp.unlink(missing_ok=True)
            self.done[step].pop("saved", None)
            self.done[step]["save_error"] = f"{type(e).__name__}: {e}"
            self.log(f"✗ Could not save {out.name}: {type(e).__name__}: {e}")

    def save_as(self, name, fmt="h5ad"):
        """Write the current data (main project or a subset) to <outdir>/<name>.h5ad or .rds. Returns the file."""
        if self.adata is None:
            raise RuntimeError("Nothing to save yet.")
        if fmt not in ("h5ad", "rds"):
            raise ValueError("Choose .h5ad or .rds.")
        raw = str(name or "").strip().removesuffix("." + fmt)
        if not raw:
            raise ValueError("Give the file a name.")
        stem = slug(raw)
        out = self.outdir / f"{stem}.{fmt}"
        tmp = out.with_name(out.stem + ".saving." + fmt)
        self.log(f"Saving as {out.name}")
        try:
            if fmt == "h5ad":
                a = self.adata.copy()
                for k in list(a.uns):
                    if k.startswith("_"):
                        del a.uns[k]
                a.write_h5ad(str(tmp), compression="gzip")
            else:
                from .io import write_rds
                write_rds(self.adata, tmp, self.outdir, log=self.log)
            tmp.replace(out)
        finally:
            tmp.unlink(missing_ok=True)
        self.log(f"✓ Saved {out}")
        return out

    def run_all(self, steps=None):
        for s in steps or S.STEP_KEYS:
            if s == "integrate" and not self._has_batches():
                self.log("Integration skipped: only one batch."); self.done[s] = dict(summary="skipped (one batch)", skipped=True); continue
            self.run_step(s)
        return self.done

    def _has_batches(self):
        if self.adata is None:
            return False
        k = self.params["integrate"].get("batch_key") or self.params["data"].get("sample_key")
        return bool(k) and k in self.adata.obs and self.adata.obs[k].nunique() > 1

    # ------------------------------------------------------------------ helpers used by the UIs
    def obs_columns(self):
        a = self.meta_target()
        if a is None:
            return []
        out = []
        for c in a.obs.columns:
            s = a.obs[c]
            cat = str(s.dtype) in ("category", "object", "bool") or (s.dtype.kind in "iu" and s.nunique() <= 60)
            ex = list(map(str, dict.fromkeys(s.astype(str))))[:6] if cat else [f"{s.min():.3g} … {s.max():.3g}"] if s.dtype.kind in "fiu" else []
            out.append(dict(name=c, categorical=bool(cat), n=int(s.nunique()) if cat else None, examples=ex))
        return out

    def categories(self, col):
        s = self.adata.obs[col]
        if str(s.dtype) == "category":
            cats = list(s.cat.categories)
        else:
            cats = sorted(s.dropna().unique().tolist(), key=_natkey)
        counts = s.value_counts()
        return [dict(name=str(c), n=int(counts.get(c, 0))) for c in cats]

    def bases(self):
        if self.adata is None:
            return []
        order = ["X_umap", "X_pca", "X_harmony", "X_scVI", "X_tsne"]
        ks = [k for k in self.adata.obsm if np.asarray(self.adata.obsm[k]).ndim == 2 and np.asarray(self.adata.obsm[k]).shape[1] >= 2]
        return sorted(ks, key=lambda k: (order.index(k) if k in order else 99, k))

    def search_genes(self, q, n=30):
        if self.adata is None or not q:
            return []
        q = q.upper()
        names = self.adata.var_names
        up = names.str.upper()
        exact = names[up == q].tolist()
        starts = names[up.str.startswith(q)].tolist()
        return list(dict.fromkeys(exact + sorted(starts, key=len)))[:n]

    def about_numbers(self, key: str) -> dict:
        """Real numbers for the "About this step" scheme: what goes in (cells from the step before) and what came out."""
        keys = [x["key"] for x in S.STEPS]; i = keys.index(key) if key in keys else 0
        inp = out = ""
        for k in reversed(keys[:i]):
            d = self.done.get(k)
            if d and d.get("n_cells"):
                inp = f"{d['n_cells']:,} cells"; break
        if not inp and key == "data" and self.inspect_info and self.inspect_info.get("n_cells"):
            inp = f"{self.inspect_info['n_cells']:,} cells"
        d = self.done.get(key)
        if d and not d.get("skipped"):
            out = d.get("summary") or (f"{d['n_cells']:,} cells" if d.get("n_cells") else "")
        return dict(inp=inp, out=out)

    def status(self):
        st = {}
        for s in S.STEPS:
            d = self.done.get(s["key"])
            st[s["key"]] = dict(done=bool(d) and not d.get("skipped"), skipped=bool(d and d.get("skipped")), stale=bool(d and d.get("stale")),
                                summary=(d or {}).get("summary", ""))
        return st

    # ------------------------------------------------------------------ cluster labels (typed by hand or imported from ursoTYPE)
    def set_labels(self, column, groupby, mapping: dict, unknown=None):
        """obs[column] = label of each cell's group. Groups without a label keep their own id (or `unknown` if given)."""
        column = column or "cell_type"
        if groupby not in self.adata.obs:
            raise KeyError(f"No column '{groupby}'")
        if column == groupby:
            raise ValueError("Give the labels a new column name (e.g. cell_type), not the cluster column itself.")
        g = self.adata.obs[groupby].astype(str)
        m = {str(k): str(v).strip() for k, v in mapping.items() if str(v).strip()}
        lab = g.map(m)
        lab = lab.fillna(unknown) if unknown else lab.fillna(g)
        order = [str(c) for c in (self.adata.obs[groupby].cat.categories if str(self.adata.obs[groupby].dtype) == "category" else sorted(g.unique(), key=_natkey))]
        cats = list(dict.fromkeys(m.get(c, unknown or c) for c in order))
        self.adata.obs[column] = pd.Categorical(lab, categories=cats)
        self.labels[column] = dict(groupby=groupby, map=m)
        df = pd.DataFrame(dict(groupby=groupby, cluster=list(m.keys()), cell_type=list(m.values())))
        df.to_csv(self.path("tables", f"labels_{slug(column)}.csv"), index=False)
        self._save_current()
        self.save()
        self.log(f"Labels '{column}': {len(m)} of {g.nunique()} groups labelled")
        return column

    @staticmethod
    def read_labels(path):
        """A cluster -> label table from CSV/TSV/Excel. Column names are flexible: cluster/leiden/group/id and cell_type/label/celltype/annotation.
        Returns (mapping, groupby or None, label column name)."""
        path = Path(path)
        if path.suffix.lower() in (".xlsx", ".xls"):
            df = pd.read_excel(path, dtype=str)
        else:
            df = pd.read_csv(path, sep=None, engine="python", dtype=str)
        cols = {c.lower().strip(): c for c in df.columns}
        ck = next((cols[c] for c in ("cluster", "clusters", "leiden", "group", "cluster_id", "id", "seurat_clusters") if c in cols), df.columns[0])
        lk = next((cols[c] for c in ("cell_type", "celltype", "cell type", "label", "labels", "annotation", "predicted_label", "majority_voting") if c in cols),
                  df.columns[-1] if len(df.columns) > 1 else None)
        if lk is None or lk == ck:
            raise ValueError("The file needs two columns: cluster and cell_type")
        gb = None
        if "groupby" in cols:
            v = df[cols["groupby"]].dropna().unique()
            gb = str(v[0]) if len(v) else None
        m = {str(a).strip(): str(b).strip() for a, b in zip(df[ck], df[lk]) if str(a).strip() not in ("", "nan") and str(b).strip() not in ("", "nan")}
        return m, gb, lk

    def import_labels(self, path, column="cell_type", groupby=None):
        m, gb, _ = self.read_labels(path)
        from .steps.cluster import clusters_key
        gb = groupby or gb or self.params["markers"].get("groupby") or clusters_key(self.adata)
        known = set(self.adata.obs[gb].astype(str))
        miss = [k for k in m if k not in known]
        if miss:
            self.log(f"{len(miss)} cluster ids in the file are not in '{gb}': {', '.join(miss[:10])}")
        return self.set_labels(column, gb, {k: v for k, v in m.items() if k in known})

    # ------------------------------------------------------------------ cell metadata edits
    def _replay(self, adata):
        from . import meta as M
        M.replay(adata, self.meta_ops, self.log)
        return adata

    def inspect(self, path) -> dict:
        """Look into an input file before running step 1 (no expression matrix is loaded)."""
        from . import io as IO, meta as M
        info, obs = IO.inspect(path)
        self.inspect_info = info
        self.preview = None
        if obs is not None:
            self.preview = ad.AnnData(obs=obs)
            self.preview.obs_names_make_unique()
            M.replay(self.preview, self.meta_ops, lambda m: None)
        return info

    def meta_target(self):
        """The cell table that metadata edits and column lists use: the file just chosen, until it is run, else the data."""
        if self.preview is not None:
            src = urso_source(self.adata) if self.adata is not None else None
            if self.adata is None or src != (self.inspect_info or {}).get("path"):
                return self.preview
        return self.adata

    def meta_edit(self, op: dict) -> str:
        """Apply one metadata edit (meta.py) to the current data, remember it and save."""
        from . import meta as M
        a = self.meta_target()
        if a is None:
            raise RuntimeError("Choose an input file first (step 1).")
        op = {k: v for k, v in dict(op).items() if v not in (None, "")}
        msg = M.apply(a, op, self.log)
        if op["kind"] == "import":   # keep a copy, so the edit still works if the original table moves
            src = Path(op["table"]).expanduser()
            n = sum(o["kind"] == "import" for o in self.meta_ops) + 1
            dst = self.path("tables", f"metadata_import_{n}{src.suffix.lower() or '.csv'}")
            if src.resolve() != dst.resolve():
                shutil.copyfile(src, dst)
            op["table"] = str(dst)
        if op["kind"] in ("rename", "delete"):   # settings that name the column follow it
            old = op.get("old") or op.get("column"); new = op.get("new", "")
            for step in self.params.values():
                for k, v in step.items():
                    if v == old and (k.endswith("_key") or k == "groupby"):
                        step[k] = new
        self.meta_ops.append(op)
        if a is self.adata:
            self._save_current()
        self.save(); self.log(msg)
        return msg

    def meta_table(self, source, columns):
        """One row per value of `source` (e.g. each sample) with the current value of each of `columns`
        when it is the same for all of that value's cells (for the 'info per sample' table)."""
        obs = self.meta_target().obs; g = obs[source].astype(str); rows = []
        for v in sorted(g.unique(), key=_natkey)[:500]:
            idx = g == v; r = dict(name=v, n=int(idx.sum()), cols={})
            for c in columns:
                if c in obs and c != source:
                    u = obs.loc[idx, c].astype(str).unique()
                    r["cols"][c] = u[0] if len(u) == 1 else ""
            rows.append(r)
        return rows

    def meta_values(self, col):
        """Values of one column with their cell counts (for the 'edit values' table)."""
        s = self.meta_target().obs[col].astype(str); n = s.value_counts()
        return [dict(name=v, n=int(n[v])) for v in sorted(n.index, key=_natkey)[:500]]

    def _save_current(self):
        last = self.last_done()
        if last and self.params["data"].get("checkpoints", True):
            self.write_checkpoint(last)

    # ------------------------------------------------------------------ figures
    def add_figure(self, rec):
        self.figures = [f for f in self.figures if f["id"] != rec["id"]] + [rec]
        self.save()
        return rec

    def remove_figure(self, fid):
        self.figures = [f for f in self.figures if f["id"] != fid]; self.save()


def preview_key(step, kind, args) -> str:
    """Same key as the web UI builds: step|kind|args as compact JSON with sorted keys."""
    return f"{step}|{kind}|" + json.dumps({k: args[k] for k in sorted(args)}, separators=(",", ":"), ensure_ascii=False)


def urso_source(adata):
    u = adata.uns.get("urso", {}) if adata is not None else {}
    return str(Path(u["source"]).expanduser()) if isinstance(u, dict) and u.get("source") else None


def _natkey(x):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(x))]


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    return str(o)


# ------------------------------------------------------------------ background jobs (shared by web UI and desktop app)
class Job:
    def __init__(self, title):
        import uuid
        self.id = uuid.uuid4().hex[:8]; self.title = title; self.status = "running"; self.log = []; self.error = ""
        self.result = None; self.t0 = time.time(); self.t1 = None

    def write(self, m):
        self.log.append(str(m))

    def summary(self, since=0):
        return dict(id=self.id, title=self.title, status=self.status, error=self.error, log=self.log[since:], n=len(self.log),
                    elapsed=round((self.t1 or time.time()) - self.t0, 1), result=self.result if self.status == "done" else None)


JOBS: dict = {}


def start_job(title, fn, project: Project | None = None, on_done=None) -> Job:
    """Run fn() in a thread; the project's log lines go to the job's log while it runs."""
    job = Job(title); JOBS[job.id] = job

    def target():
        if project is not None:
            project.listeners.append(job.write)
        try:
            job.result = fn(); job.status = "done"
        except BaseException as e:  # noqa
            job.error = f"{type(e).__name__}: {e}"; job.write("ERROR: " + job.error); job.write(traceback.format_exc()); job.status = "failed"
        finally:
            if project is not None and job.write in project.listeners:
                project.listeners.remove(job.write)
            job.t1 = time.time()
            if on_done:
                on_done(job)
    threading.Thread(target=target, daemon=True).start()
    return job


# ------------------------------------------------------------------ subset & recluster (branches)
CLUSTER_COLS = ("leiden", "louvain", "kmeans", "hclust", "hdbscan")   # result columns of step 8


def make_branch(p: Project, name, groupby=None, groups=None, query=None, cells=None, start="normalize"):
    """A new project in <outdir>/branches/<name> with the chosen cells. Raw counts and all cell metadata are kept (cluster columns are renamed
    to parent_<column>); analysis restarts at `start` (normalize by default: new HVGs, PCA, integration, clustering)."""
    import scipy.sparse as sp_
    a = p.adata
    if a is None:
        raise RuntimeError("No data")
    if cells is not None:
        mask = a.obs_names.isin(list(cells))
    elif query:
        mask = a.obs.eval(query).values.astype(bool)
    elif groupby and groups:
        mask = a.obs[groupby].astype(str).isin([str(g) for g in groups]).values
    else:
        raise ValueError("Pick groups (or write a rule, or lasso cells) to subset.")
    n = int(mask.sum())
    if n < 20:
        raise ValueError(f"Only {n} cells selected; pick more.")
    name = slug(name or "subset")
    sub = a[mask].copy()
    obs = sub.obs.copy()
    for c in list(obs.columns):
        if c in CLUSTER_COLS or c.startswith(("leiden_r", "louvain_r")) or c in ("scib_labels",):
            if c in CLUSTER_COLS:   # the parent's clusters stay visible as parent_<method>
                obs[f"parent_{c}"] = obs[c].astype(str)
            del obs[c]
    import anndata as ad_
    keep_layers = {k: v for k, v in sub.layers.items() if k in ("counts", "counts_raw")}
    new = ad_.AnnData(X=sub.layers["counts"].copy(), obs=obs, var=sub.var[[c for c in ("mt", "ribo", "hb") if c in sub.var]].copy(), layers=keep_layers)
    new.uns["urso"] = {k: v for k, v in sub.uns.get("urso", {}).items() if k in ("species", "source", "qc_thresholds")}
    new.uns["urso"]["parent"] = str(p.outdir); new.uns["urso"]["subset"] = (f"{len(cells)} selected cells" if cells is not None else (query or f"{groupby} in {list(groups or [])}"))
    for c in new.obs.columns:
        if str(new.obs[c].dtype) == "category":
            new.obs[c] = new.obs[c].cat.remove_unused_categories()
    b = Project(p.outdir / "branches" / name, name=f"{p.name}/{name}", parent=str(p.outdir), branch=name)
    for s in S.STEP_KEYS:
        b.params[s] = copy.deepcopy(p.params[s])
    b.params["data"]["outdir"] = str(p.outdir / "branches" / name); b.params["data"]["name"] = f"{p.name}/{name}"
    b.params["cluster"]["resolution"] = 0
    b.style = copy.deepcopy(p.style)
    b.autosave = dict(p.autosave)
    b.adata = new
    desc = new.uns["urso"]["subset"]
    for s in ("data", "qc", "doublets"):
        if s in p.done:
            b.done[s] = dict(summary=f"inherited from parent ({n:,} cells: {desc})", inherited=True, n_cells=n)
    if "data" not in b.done:
        b.done["data"] = dict(summary=f"from parent ({n:,} cells)", inherited=True, n_cells=n)
    b.write_checkpoint([s for s in ("data", "qc", "doublets") if s in b.done][-1])
    b.save()
    if name not in p.branches:
        p.branches.append(name)
    p.save()
    p.log(f"Branch '{name}': {n:,} cells. Continue from '{S.STEP[start]['title']}'.")
    return b


def write_back(parent: Project, branch: Project, column, new_column=None, sep=": "):
    """Copy a label column of a branch back to the parent: parent label for all cells, '<parent label>: <branch label>' for the branch's cells."""
    if column not in branch.adata.obs:
        raise KeyError(f"'{column}' is not in the branch")
    new_column = new_column or f"{column}_sub"
    from .steps.cluster import clusters_key
    ck = clusters_key(parent.adata)
    base_col = column if column in parent.adata.obs else (ck if ck in parent.adata.obs else None)
    base = parent.adata.obs[base_col].astype(str) if base_col else pd.Series("", index=parent.adata.obs_names)
    lab = base.copy()
    common = branch.adata.obs_names.intersection(parent.adata.obs_names)
    sub = branch.adata.obs.loc[common, column].astype(str)
    lab.loc[common] = [f"{b}{sep}{s}" if b else s for b, s in zip(base.loc[common], sub)]
    parent.adata.obs[new_column] = pd.Categorical(lab)
    parent._save_current(); parent.save()
    parent.log(f"Wrote '{column}' of branch '{branch.branch}' back to '{new_column}' ({len(common):,} cells)")
    return new_column
