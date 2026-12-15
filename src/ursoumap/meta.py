"""Cell metadata (adata.obs) edits: rename, delete, map the values of a column, take part of the cell barcode, import a table.

Every edit is a small dict ("op") saved in project.json. Ops are replayed whenever data is loaded (the Data step re-reads the
input file, and later steps may start from an older checkpoint), so they are written to be safe to apply more than once.
"""
from __future__ import annotations
import re
from pathlib import Path

import pandas as pd

KINDS = ("rename", "delete", "map", "barcode", "import")


def _cat(values, order=None):
    s = pd.Series(values, dtype="object").astype(str)
    cats = list(dict.fromkeys(order or [])) + sorted(set(s) - set(order or []), key=_natkey)
    return pd.Categorical(s, categories=[c for c in cats if c in set(s)])


def _natkey(x):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(x))]


def check_name(name: str) -> str:
    name = str(name or "").strip()
    if not name:
        raise ValueError("Give the column a name.")
    if len(name) > 80 or "/" in name:
        raise ValueError("Use a short column name without '/'.")
    return name


def barcode_part(names, sep: str, part) -> list:
    """Piece `part` (1-based number, 'first' or 'last') of each barcode split at `sep`."""
    if not sep:
        raise ValueError("Give the separator, for example '-' or '_'.")
    out = []
    for n in map(str, names):
        bits = n.split(sep)
        if part == "first":
            out.append(bits[0])
        elif part == "last":
            out.append(bits[-1])
        else:
            i = int(part) - 1
            out.append(bits[i] if 0 <= i < len(bits) else "")
    return out


def read_table(path) -> pd.DataFrame:
    path = Path(path).expanduser()
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt", ".tab") else ","
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    if df.shape[1] < 2:
        raise ValueError("The table needs at least two columns: a key (cell barcode or an existing column such as sample) and new values.")
    return df


def match_key(adata, df: pd.DataFrame):
    """How the table's rows match cells: ('barcode', key column) or ('column', obs column name)."""
    obs_names = set(map(str, adata.obs_names))
    for c in df.columns:
        vals = df[c].astype(str)
        if vals.isin(obs_names).mean() >= 0.5:
            return "barcode", c
    for c in df.columns:
        if c in adata.obs.columns:
            return "column", c
    raise ValueError("No column of the table matches the cell barcodes or a metadata column name (e.g. 'sample'). "
                     f"Table columns: {', '.join(map(str, df.columns))}")


def apply(adata, op: dict, log=print) -> str:
    """Apply one edit to adata.obs. Returns a short description."""
    k = op.get("kind"); obs = adata.obs
    if k == "rename":
        old, new = op["old"], check_name(op["new"])
        if old not in obs and new in obs:
            return f"'{old}' already renamed to '{new}'"
        if old not in obs:
            raise KeyError(f"No column '{old}'")
        if new in obs and new != old:
            raise ValueError(f"There is already a column '{new}'.")
        adata.obs = obs.rename(columns={old: new})
        return f"Renamed '{old}' to '{new}'"
    if k == "delete":
        if op["column"] in obs:
            del adata.obs[op["column"]]
        return f"Deleted column '{op['column']}'"
    if k == "map":
        src, new = op["source"], check_name(op["column"])
        if src not in obs:
            raise KeyError(f"No column '{src}'")
        m = {str(a): str(b).strip() for a, b in op.get("map", {}).items() if str(b).strip()}
        s = obs[src].astype(str)
        # values left empty keep what they had: the old value of the column, or the source value when editing in place
        keep = s if new == src else obs[new].astype(str) if new in obs else pd.Series("NA", index=obs.index)
        adata.obs[new] = _cat(s.map(m).fillna(keep), order=list(m.values()))
        return f"'{new}' from '{src}': {len(m)} of {s.nunique()} values mapped"
    if k == "barcode":
        new = check_name(op["column"])
        adata.obs[new] = _cat(barcode_part(adata.obs_names, op.get("sep", "-"), op.get("part", "last")))
        return f"'{new}' = part {op.get('part', 'last')} of the barcode split at '{op.get('sep')}' ({adata.obs[new].nunique()} values)"
    if k == "import":
        df = read_table(op["table"])
        how, key = match_key(adata, df)
        cols = [c for c in df.columns if c != key]
        if how == "barcode":
            t = df.drop_duplicates(key).set_index(key)
            for c in cols:
                v = pd.Series(adata.obs_names.astype(str), index=adata.obs_names).map(t[c])
                adata.obs[c] = _cat(v.fillna("NA"))
            hit = int(pd.Index(adata.obs_names.astype(str)).isin(t.index).sum())
            return f"Imported {', '.join(cols)} by cell barcode ({hit:,} of {adata.n_obs:,} cells matched)"
        t = df.drop_duplicates(key).set_index(key)
        g = adata.obs[key].astype(str)
        for c in cols:
            if c == key:
                continue
            adata.obs[c] = _cat(g.map(t[c]).fillna("NA"))
        return f"Imported {', '.join(cols)} by '{key}' ({g.isin(t.index).mean():.0%} of cells matched)"
    raise ValueError(f"Unknown metadata edit '{k}'")


def replay(adata, ops, log=print):
    for op in ops or []:
        try:
            apply(adata, op, log)
        except Exception as e:  # keep going: one stale edit should not block loading the data
            log(f"Metadata edit skipped ({op.get('kind')}): {e}")
