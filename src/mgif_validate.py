#!/usr/bin/env python3
"""
mgif_validate.py -- check that a folder is a valid mgif v1.x dataset.

    python mgif_validate.py path/to/dataset.mgif [--all] [--sample 25]

Exit status 0 = valid (warnings allowed), 1 = errors found.
Requires: pandas, PyYAML
"""

import argparse
import gzip
import os
import random
import sys

import pandas as pd
import yaml


class Report:
    def __init__(self):
        self.errors, self.warnings = [], []

    def err(self, m):
        self.errors.append(m)

    def warn(self, m):
        self.warnings.append(m)


def validate(path, check_all=False, sample=25, seed=0):
    r = Report()
    mpath = os.path.join(path, "mgif.yaml")
    if not os.path.isfile(mpath):
        r.err("mgif.yaml not found (incomplete or not an mgif folder)")
        return r
    m = yaml.safe_load(open(mpath))

    ver = str(m.get("mgif_version", ""))
    if not ver.startswith("1."):
        r.err(f"unsupported or missing mgif_version: {ver!r}")
    for key in ("n_cells", "n_genes", "var", "quant", "obs"):
        if key not in m:
            r.err(f"manifest missing required key '{key}'")
    if r.errors:
        return r

    base = os.path.join(path, m.get("mgifPath", "."))
    # ---- obs ----
    obs_f = os.path.join(base, m["obs"]["file"])
    if not os.path.isfile(obs_f):
        r.err(f"obs file missing: {m['obs']['file']}")
        return r
    obs = pd.read_csv(obs_f)
    cols = m["obs"].get("columns", {})
    bc_col = cols.get("barcode", "barcode")
    if bc_col not in obs.columns:
        r.err(f"obs barcode column '{bc_col}' not in obs file")
        return r
    barcodes = obs[bc_col].astype(str)
    if barcodes.duplicated().any():
        r.err("obs barcodes are not unique")
    if len(obs) != m["n_cells"]:
        r.err(f"n_cells={m['n_cells']} but obs has {len(obs)} rows")
    for role, col in cols.items():
        if col is not None and col not in obs.columns:
            r.err(f"obs.columns.{role} -> '{col}' is not a column of obs")
    for role in ("embedding1", "embedding2"):
        if role in cols and cols[role] in obs.columns \
                and not pd.api.types.is_numeric_dtype(obs[cols[role]]):
            r.err(f"{role} column '{cols[role]}' is not numeric")
    for role in ("celltype",):
        if role not in cols:
            r.warn(f"no obs.columns.{role} set; viewers will need a manual choice")

    # ---- var ----
    var_f = os.path.join(base, m["var"]["file"])
    if not os.path.isfile(var_f):
        r.err(f"var file missing: {m['var']['file']}")
        return r
    var = pd.read_csv(var_f)
    gcol, fcol = m["var"].get("gene_column", "gene"), m["var"].get("file_column", "file")
    for c in (gcol, fcol):
        if c not in var.columns:
            r.err(f"var column '{c}' missing")
            return r
    if len(var) != m["n_genes"]:
        r.err(f"n_genes={m['n_genes']} but var has {len(var)} rows")
    if var[gcol].duplicated().any():
        r.err("var gene ids are not unique")
    if var[fcol].str.lower().duplicated().any():
        r.err("var file names are not (case-insensitively) unique")

    # ---- gene files ----
    gdir = os.path.join(base, m["quant"].get("dir", "genes"))
    if not os.path.isdir(gdir):
        r.err(f"gene directory missing: {m['quant'].get('dir', 'genes')}")
        return r
    on_disk = set(os.listdir(gdir))
    missing = [f for f in var[fcol] if f not in on_disk]
    if missing:
        r.err(f"{len(missing)} gene files listed in var are missing, e.g. {missing[:3]}")
    extra = on_disk - set(var[fcol])
    if extra:
        r.warn(f"{len(extra)} files in gene dir are not listed in var, e.g. {sorted(extra)[:3]}")

    bc_set = set(barcodes)
    bcq, exq = m["quant"].get("barcode", "barcode"), m["quant"].get("expression", "expression")
    files = [f for f in var[fcol] if f in on_disk]
    if not check_all:
        random.Random(seed).shuffle(files)
        files = files[:sample]
    for f in files:
        try:
            g = pd.read_csv(os.path.join(gdir, f))
        except Exception as e:  # noqa: BLE001
            r.err(f"{f}: unreadable ({e})")
            continue
        if list(g.columns) != [bcq, exq]:
            r.err(f"{f}: header is {list(g.columns)}, expected {[bcq, exq]}")
            continue
        if len(g) == 0:
            continue
        if not pd.api.types.is_numeric_dtype(g[exq]):
            r.err(f"{f}: expression column not numeric")
        if g[bcq].duplicated().any():
            r.err(f"{f}: duplicate barcodes")
        unk = set(g[bcq].astype(str)) - bc_set
        if unk:
            r.err(f"{f}: {len(unk)} barcodes not in obs, e.g. {sorted(unk)[:2]}")
        if (g[exq] == 0).any():
            r.warn(f"{f}: contains explicit zeros (spec says omit)")

    # ---- embeddings ----
    for e in m.get("embeddings") or []:
        ef = os.path.join(base, e["file"])
        if not os.path.isfile(ef):
            r.err(f"embedding file missing: {e['file']}")
            continue
        df = pd.read_csv(ef)
        if "barcode" not in df.columns or set(df["barcode"].astype(str)) != bc_set:
            r.err(f"{e['file']}: barcodes differ from obs")
        for c in e.get("columns", []):
            if c not in df.columns:
                r.err(f"{e['file']}: column '{c}' missing")
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("path")
    ap.add_argument("--all", action="store_true", help="check every gene file (slow)")
    ap.add_argument("--sample", type=int, default=25, help="gene files to spot-check")
    a = ap.parse_args()
    rep = validate(a.path, a.all, a.sample)
    for w in rep.warnings:
        print("WARN :", w)
    for e in rep.errors:
        print("ERROR:", e)
    print("VALID" if not rep.errors else f"INVALID ({len(rep.errors)} errors)")
    sys.exit(1 if rep.errors else 0)


if __name__ == "__main__":
    main()
