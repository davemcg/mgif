#!/usr/bin/env python3
"""
h5ad_to_mgif.py -- convert an AnnData (.h5ad) file to an mgif v1.0 folder.

Example
-------
    python h5ad_to_mgif.py data.h5ad out/my_dataset.mgif \
        --layer log1p_norm --processes 8 --title "My dataset"

Requires: anndata, numpy, pandas, scipy   (scanpy is NOT required)
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mgif_core import write_mgif  # noqa: E402


def _to_csc_arrays(X):
    """Return (indptr, indices, data) of a cells x genes CSC matrix."""
    from scipy import sparse

    if not sparse.isspmatrix_csc(X):
        X = sparse.csc_matrix(X)  # works for dense ndarray, CSR, COO, ...
    X = X.astype(np.float64) if X.dtype.kind not in "fiu" else X
    if not X.has_sorted_indices:
        X.sort_indices()
    return X.indptr, X.indices, X.data


def convert(h5ad, out_dir, layer=None, use_raw=False, var_name_column=None, **kw):
    import anndata as ad

    adata = ad.read_h5ad(h5ad)
    if use_raw:
        if adata.raw is None:
            raise SystemExit("--use-raw was given but this object has no .raw")
        X, var = adata.raw.X, adata.raw.var.copy()
        var.index = adata.raw.var_names
        layer_name = "raw.X"
    elif layer:
        if layer not in adata.layers:
            raise SystemExit(f"Layer '{layer}' not found. Available: {list(adata.layers)}")
        X, var, layer_name = adata.layers[layer], adata.var.copy(), layer
    else:
        X, var, layer_name = adata.X, adata.var.copy(), "X"

    if var_name_column:
        if var_name_column not in var.columns:
            raise SystemExit(f"--var-name-column '{var_name_column}' not in var: {list(var.columns)}")
        var.index = var[var_name_column].astype(str)
        var = var.drop(columns=[var_name_column])

    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)

    embeddings = {}
    for key in adata.obsm_keys():
        v = adata.obsm[key]
        if isinstance(v, pd.DataFrame):
            v = v.to_numpy()
        if isinstance(v, np.ndarray) and v.ndim == 2 and v.dtype.kind in "fiu":
            embeddings[key] = v

    return write_mgif(
        out_dir, _to_csc_arrays(X), obs, var, embeddings,
        source_format="h5ad", source_file=h5ad, layer=layer_name, **kw,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("h5ad")
    p.add_argument("out_dir", help="output mgif folder (created if missing)")
    p.add_argument("--layer", help="AnnData layer to export (default: .X)")
    p.add_argument("--use-raw", action="store_true", help="export adata.raw.X instead of .X")
    p.add_argument("--var-name-column",
                   help="use this var column as the gene id instead of the var index "
                        "(e.g. 'gene_symbols' when the index is Ensembl)")
    p.add_argument("--embedding", dest="embedding_key",
                   help="obsm key used as the default plotting embedding (default: umap > tsne > pca)")
    p.add_argument("--celltype-column")
    p.add_argument("--cluster-column")
    p.add_argument("--total-counts-column")
    p.add_argument("--title")
    p.add_argument("--description")
    p.add_argument("--digits", type=int, default=2, help="decimal places kept (default 2)")
    p.add_argument("--processes", type=int, default=1)
    p.add_argument("--chunk-size", type=int, default=250, help="genes per worker task")
    p.add_argument("--max-embedding-dims", type=int, default=50)
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()

    m = convert(
        a.h5ad, a.out_dir, layer=a.layer, use_raw=a.use_raw,
        var_name_column=a.var_name_column, title=a.title, description=a.description,
        digits=a.digits, processes=a.processes, chunk_size=a.chunk_size,
        embedding_key=a.embedding_key, celltype_column=a.celltype_column,
        cluster_column=a.cluster_column, total_counts_column=a.total_counts_column,
        max_embedding_dims=a.max_embedding_dims, overwrite=a.overwrite,
    )
    print(f"Wrote mgif: {a.out_dir}  ({m['n_cells']} cells x {m['n_genes']} genes)")


if __name__ == "__main__":
    main()
