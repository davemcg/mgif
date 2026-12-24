"""
mgif_core.py -- shared writer logic for the mgif (v1.0) format.

Only depends on numpy + pandas, so the format logic can be tested without
scanpy/anndata/scipy.  Converters (e.g. h5ad_to_mgif.py) are responsible for
turning their source object into:

  * a CSC sparse matrix given as three numpy arrays (indptr, indices, data)
    with shape (n_cells, n_genes)  -> columns are genes
  * an obs DataFrame (index = cell barcodes)
  * a var DataFrame (index = gene ids)
  * a dict of embeddings {key: 2-D numpy array (n_cells, k)}

and then calling write_mgif().  See SPEC.md for the on-disk layout.
"""

import csv
import gzip
import multiprocessing as mp
import os
import re
import sys
import time
from datetime import datetime, timezone

import numpy as np
import pandas as pd

MGIF_VERSION = "1.0"

CELLTYPE_CANDIDATES = [
    "cell_type", "celltype", "cell_ontology_class", "celltype_final",
    "cell_type_annotation", "annotation", "cell_annotation", "identity",
    "ident", "cluster_annotation",
]
CLUSTER_CANDIDATES = [
    "cluster", "clusters", "seurat_clusters", "leiden", "louvain",
    "cluster_id",
]
TOTAL_COUNTS_CANDIDATES = [
    "total_counts", "ncount_rna", "n_counts", "numi", "nucleotides", "sum",
    "library_size",
]
# var columns that already hold a readable label, e.g. "PRDM16 (ENSG...)"
LABEL_CANDIDATES = ["gene_label", "id_name"]
SYMBOL_CANDIDATES = [
    "symbol", "gene_symbol", "gene_symbols", "gene_name", "feature_name",
]
EMBEDDING_PREFERENCE = ["umap", "tsne", "t-sne", "phate", "pca"]


# --------------------------------------------------------------------------
# name handling
# --------------------------------------------------------------------------
def make_unique(names, sep="-"):
    """Scanpy-style uniquifier: second 'A' becomes 'A-1', third 'A-2', ..."""
    names = [str(n) for n in names]
    seen, out = {}, []
    taken = set(names)
    for n in names:
        if n not in seen:
            seen[n] = 0
            out.append(n)
            continue
        while True:
            seen[n] += 1
            cand = f"{n}{sep}{seen[n]}"
            if cand not in taken:
                taken.add(cand)
                out.append(cand)
                break
    return out


def sanitize_file_stems(names, max_len=200):
    """
    Turn gene ids into safe, unique, case-insensitively-unique file stems.
    Allowed characters: A-Z a-z 0-9 . _ -   ; everything else -> '_'.
    """
    out, used = [], set()
    for n in names:
        s = re.sub(r"[^A-Za-z0-9._-]+", "_", str(n)).lstrip(".")
        s = s[:max_len] or "gene"
        base, k = s, 1
        while s.lower() in used:  # case-insensitive: macOS/Windows safe
            k += 1
            s = f"{base}__{k}"
        used.add(s.lower())
        out.append(s)
    return out


def guess_column(columns, candidates):
    """Case-insensitive exact match against a priority list."""
    lowered = {str(c).lower(): c for c in columns}
    for cand in candidates:
        if cand.lower() in lowered:
            return lowered[cand.lower()]
    return None


def pick_default_embedding(keys):
    for pref in EMBEDDING_PREFERENCE:
        for k in keys:
            if pref in k.lower():
                return k
    return keys[0] if keys else None


# --------------------------------------------------------------------------
# YAML (tiny emitter -- avoids a PyYAML dependency for writing)
# --------------------------------------------------------------------------
def _yaml_scalar(v):
    import json
    if v is None:
        return "null"
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return repr(float(v))
    return json.dumps(str(v), ensure_ascii=False)  # JSON string == valid YAML


def dump_yaml(obj, indent=0):
    pad = "  " * indent
    lines = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            if v is None:
                continue  # omit unset keys
            if isinstance(v, dict):
                lines.append(f"{pad}{k}:")
                lines.extend(dump_yaml(v, indent + 1))
            elif isinstance(v, list) and v and isinstance(v[0], dict):
                lines.append(f"{pad}{k}:")
                for item in v:
                    sub = dump_yaml(item, indent + 2)
                    lines.append(f"{pad}  - " + sub[0].lstrip())
                    lines.extend(sub[1:])
            elif isinstance(v, list):
                lines.append(f"{pad}{k}: [" + ", ".join(_yaml_scalar(x) for x in v) + "]")
            else:
                lines.append(f"{pad}{k}: {_yaml_scalar(v)}")
    return lines


# --------------------------------------------------------------------------
# gene-file writing
# --------------------------------------------------------------------------
def _fmt(v, digits):
    s = f"{v:.{digits}f}"
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s


def write_gene_file(path, barcodes, idx, vals, digits):
    """Write one genes/<stem>.csv.gz. idx are cell indices, vals the values."""
    vals = np.round(np.asarray(vals, dtype=np.float64), digits)
    keep = vals != 0
    idx, vals = np.asarray(idx)[keep], vals[keep]
    order = np.argsort(idx, kind="stable")  # keep obs order
    idx, vals = idx[order], vals[order]
    with gzip.open(path, "wt", newline="", compresslevel=6) as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["barcode", "expression"])
        w.writerows((barcodes[i], _fmt(v, digits)) for i, v in zip(idx, vals))


# Module-level state so forked workers share the matrix without pickling it.
_G = {}


def _chunk_worker(span):
    g0, g1 = span
    indptr, indices, data = _G["indptr"], _G["indices"], _G["data"]
    for j in range(g0, g1):
        a, b = indptr[j], indptr[j + 1]
        write_gene_file(
            os.path.join(_G["gene_dir"], _G["stems"][j] + ".csv.gz"),
            _G["barcodes"], indices[a:b], data[a:b], _G["digits"],
        )
    return g1 - g0


def write_gene_files(indptr, indices, data, barcodes, stems, gene_dir,
                     digits=2, processes=1, chunk_size=250, verbose=True):
    n_genes = len(stems)
    os.makedirs(gene_dir, exist_ok=True)
    _G.update(indptr=indptr, indices=indices, data=data, barcodes=barcodes,
              stems=stems, gene_dir=gene_dir, digits=digits)
    spans = [(s, min(s + chunk_size, n_genes)) for s in range(0, n_genes, chunk_size)]
    t0, done = time.time(), 0

    def _progress(n):
        nonlocal done
        done += n
        if verbose:
            print(f"  genes: {done}/{n_genes}  ({time.time() - t0:.0f}s)", file=sys.stderr)

    can_fork = "fork" in mp.get_all_start_methods()
    if processes > 1 and can_fork:
        with mp.get_context("fork").Pool(processes) as pool:
            for n in pool.imap_unordered(_chunk_worker, spans):
                _progress(n)
    else:
        if processes > 1:
            print("WARNING: 'fork' unavailable on this platform; running serially.", file=sys.stderr)
        for sp in spans:
            _progress(_chunk_worker(sp))


def make_gene_label(symbol, gene_id):
    """'SYMBOL (id)', or just the id when there is no separate symbol."""
    s = "" if pd.isna(symbol) else str(symbol).strip()
    if not s or s == gene_id:
        return gene_id
    return s if gene_id in s else f"{s} ({gene_id})"


def looks_like_counts(data, step=1_000_000):
    """True if the non-zero values are all non-negative whole numbers."""
    data = np.asarray(data)
    if not data.size:
        return False
    for a in range(0, data.size, step):  # in pieces, to limit temporary memory
        x = data[a:a + step]
        if not np.all((x >= 0) & (np.mod(x, 1) == 0)):
            return False
    return True


# --------------------------------------------------------------------------
# dataset writer
# --------------------------------------------------------------------------
def write_mgif(out_dir, csc, obs, var, embeddings=None, *,
               source_format="unknown", source_file=None, layer=None,
               title=None, description=None, digits=2, processes=1,
               chunk_size=250, embedding_key=None, celltype_column=None,
               cluster_column=None, total_counts_column=None,
               max_embedding_dims=50, overwrite=False, embedding_columns=None,
               label_column=None, symbol_column=None):
    """
    csc: tuple (indptr, indices, data) of a CSC matrix, shape (n_cells, n_genes)
    obs: DataFrame indexed by barcode;  var: DataFrame indexed by gene id
    embeddings: {key: ndarray (n_cells, k>=2)}
    embedding_columns: two numeric obs columns to plot, instead of an entry of
    embeddings (embedding_key)
    """
    indptr, indices, data = csc
    embeddings = dict(embeddings or {})
    n_cells, n_genes = len(obs), len(var)
    if len(indptr) != n_genes + 1:
        raise ValueError(f"CSC indptr length {len(indptr)} != n_genes+1 ({n_genes + 1})")
    if n_cells and len(indices) and indices.max() >= n_cells:
        raise ValueError("CSC row index exceeds number of cells in obs")

    if embedding_columns is not None:  # check before anything is written
        embedding_columns = list(embedding_columns)
        if embedding_key is not None:
            raise ValueError("Give either embedding_key or embedding_columns, not both")
        if len(embedding_columns) != 2 or embedding_columns[0] == embedding_columns[1]:
            raise ValueError("embedding_columns must be two different obs columns")
        for c in embedding_columns:
            if c == "barcode" or c not in obs.columns:
                raise ValueError(f"Embedding column '{c}' not found in obs: {list(obs.columns)}")
            if obs[c].dtype.kind not in "iuf":
                raise ValueError(f"Embedding column '{c}' is not numeric ({obs[c].dtype})")
            n_empty = int(obs[c].isna().sum())
            if n_empty:
                print(f"WARNING: embedding column '{c}' is empty for {n_empty} cells.",
                      file=sys.stderr)

    if os.path.exists(os.path.join(out_dir, "mgif.yaml")) and not overwrite:
        raise FileExistsError(f"{out_dir} already holds an mgif dataset; use overwrite=True")
    os.makedirs(os.path.join(out_dir, "embeddings"), exist_ok=True)

    # ---- barcodes -------------------------------------------------------
    barcodes = np.asarray(obs.index.astype(str), dtype=object)
    if len(set(barcodes)) != len(barcodes):
        raise ValueError("Cell barcodes (obs index) are not unique; make them unique first.")
    if any(("\n" in b) for b in barcodes[:1000]):
        raise ValueError("Barcodes contain newlines")

    # ---- var ------------------------------------------------------------
    gene_ids_raw = [str(g) for g in var.index]
    gene_ids = make_unique(gene_ids_raw)
    stems = sanitize_file_stems(gene_ids)
    var_out = var.copy().reset_index(drop=True)
    var_out = var_out.rename(columns={c: f"{c}_var" for c in var_out.columns
                                      if c in ("gene", "file", "gene_original")})
    first = {"gene": gene_ids, "file": [s + ".csv.gz" for s in stems]}
    if gene_ids != gene_ids_raw:
        first["gene_original"] = gene_ids_raw
        print("NOTE: duplicate gene ids were made unique; originals kept in var 'gene_original'.",
              file=sys.stderr)
    var_out = pd.concat([pd.DataFrame(first), var_out], axis=1)
    # ---- column shown to people in place of the gene id
    label = _pick(var_out.columns, label_column,
                  [] if symbol_column else LABEL_CANDIDATES)
    if label is None:
        symbol = _pick(var_out.columns, symbol_column, SYMBOL_CANDIDATES)
        if symbol is not None:
            label = _unique_col(var_out.columns, "gene_label")
            var_out[label] = [make_gene_label(s, g)
                              for s, g in zip(var_out[symbol], gene_ids)]
    var_out.to_csv(os.path.join(out_dir, "var.csv.gz"), index=False)

    # ---- embeddings -----------------------------------------------------
    emb_entries, emb_arrays = [], {}
    for key, arr in embeddings.items():
        arr = np.asarray(arr)
        if arr.ndim != 2 or arr.shape[0] != n_cells or arr.shape[1] < 2:
            continue
        arr = arr[:, :max_embedding_dims]
        skey = re.sub(r"[^A-Za-z0-9._-]+", "_", str(key))
        cols = [f"{skey}_{i + 1}" for i in range(arr.shape[1])]
        df = pd.DataFrame(arr, columns=cols)
        df.insert(0, "barcode", barcodes)
        df.to_csv(os.path.join(out_dir, "embeddings", f"{skey}.csv.gz"), index=False)
        emb_entries.append({"key": str(key), "file": f"embeddings/{skey}.csv.gz",
                            "columns": cols})
        emb_arrays[str(key)] = arr
    default_key = embedding_key if embedding_key in emb_arrays else \
        pick_default_embedding(list(emb_arrays))

    # ---- obs ------------------------------------------------------------
    obs_out = obs.copy().reset_index(drop=True)
    if "barcode" in obs_out.columns:
        obs_out = obs_out.rename(columns={"barcode": "barcode_original"})
    obs_cols = {"barcode": "barcode"}
    if embedding_columns is not None:
        obs_cols.update(embedding1=embedding_columns[0], embedding2=embedding_columns[1])
    elif default_key is not None:
        e = emb_arrays[default_key]
        e1 = _unique_col(obs_out.columns, "embedding1")
        e2 = _unique_col(obs_out.columns, "embedding2")
        obs_out[e1], obs_out[e2] = e[:, 0], e[:, 1]
        obs_cols.update(embedding1=e1, embedding2=e2)
    obs_cols["celltype"] = _pick(obs_out.columns, celltype_column, CELLTYPE_CANDIDATES)
    obs_cols["cluster"] = _pick(obs_out.columns, cluster_column, CLUSTER_CANDIDATES)
    obs_cols["total_counts"] = _pick(obs_out.columns, total_counts_column, TOTAL_COUNTS_CANDIDATES)
    # viewers need to know about raw counts, and the depth to normalize them by
    values = "counts" if looks_like_counts(data) else "other"
    if values == "counts" and obs_cols["total_counts"] is None:
        name = _unique_col(obs_out.columns, "total_counts")
        obs_out[name] = np.bincount(np.asarray(indices, dtype=np.int64),
                                    weights=np.asarray(data, dtype=np.float64),
                                    minlength=n_cells).astype(np.int64)
        obs_cols["total_counts"] = name
        print(f"NOTE: values are raw counts; per-cell totals written to obs '{name}'.",
              file=sys.stderr)
    obs_out.insert(0, "barcode", barcodes)
    obs_out.to_csv(os.path.join(out_dir, "obs.csv.gz"), index=False)

    # ---- per-gene files -------------------------------------------------
    gene_dir = os.path.join(out_dir, "genes")
    write_gene_files(indptr, indices, data, barcodes, stems, gene_dir,
                     digits=digits, processes=processes, chunk_size=chunk_size)

    # ---- manifest (written last: its presence marks a complete dataset) -
    manifest = {
        "mgif_version": MGIF_VERSION,
        "title": title or os.path.basename(os.path.normpath(out_dir)),
        "description": description,
        "created": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": {"format": source_format,
                   "file": os.path.basename(source_file) if source_file else None,
                   "layer": layer},
        "n_cells": n_cells,
        "n_genes": n_genes,
        "mgifPath": ".",
        "var": {"file": "var.csv.gz", "gene_column": "gene", "file_column": "file",
                "active_gene_column": label or "gene"},
        "quant": {"dir": "genes", "barcode": "barcode", "expression": "expression",
                  "digits": digits, "zeros": "omitted", "layer": layer,
                  "values": values},
        "obs": {"file": "obs.csv.gz", "columns": obs_cols},
        "embeddings": emb_entries or None,
    }
    with open(os.path.join(out_dir, "mgif.yaml"), "w") as fh:
        fh.write("# mgif v1.0 manifest -- see SPEC.md\n")
        fh.write("\n".join(dump_yaml(manifest)) + "\n")
    return manifest


def _unique_col(existing, name):
    existing, cand, k = set(existing), name, 1
    while cand in existing:
        k += 1
        cand = f"{name}_{k}"
    return cand


def _pick(columns, requested, candidates):
    if requested:
        if requested not in columns:
            raise KeyError(f"Requested column '{requested}' not found")
        return requested
    return guess_column(columns, candidates)
