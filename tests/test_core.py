#!/usr/bin/env python3
"""
Tests for mgif_core + mgif_validate using only numpy/pandas/yaml
(no scipy/anndata needed).   Run:  python3 tests/test_core.py
"""
import gzip
import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from mgif_core import (dump_yaml, make_unique, sanitize_file_stems,  # noqa: E402
                       write_mgif)
from mgif_validate import validate  # noqa: E402


def dense_to_csc(M):
    """Minimal dense -> CSC (cells x genes) so we don't need scipy."""
    indptr, indices, data = [0], [], []
    for j in range(M.shape[1]):
        nz = np.nonzero(M[:, j])[0]
        indices.extend(nz)
        data.extend(M[nz, j])
        indptr.append(len(indices))
    return np.array(indptr), np.array(indices), np.array(data)


def read_gene(out, stem):
    return pd.read_csv(os.path.join(out, "genes", stem + ".csv.gz"))


def main():
    rng = np.random.default_rng(1)
    n_cells, n_genes = 60, 12
    M = rng.poisson(0.7, size=(n_cells, n_genes)).astype(float) * rng.random((n_cells, n_genes))
    M[:, 3] = 0  # a gene with no expression at all
    barcodes = [f"AAAC{i:03d}-1" for i in range(n_cells)]
    obs = pd.DataFrame({"CellType": rng.choice(["rod", "cone", "MG"], n_cells),
                        "nCount_RNA": rng.integers(500, 5000, n_cells),
                        "barcode": "clash"}, index=barcodes)  # 'barcode' col must be renamed
    genes = ["RHO", "rho", "HLA-A", "HLA/A", "A1BG.AS1", "ENSG1.5", "RHO",  # collisions
             "GENE 8", "x", "X", "y", "z"]
    var = pd.DataFrame({"gene": "clash", "symbol": genes}, index=genes)
    emb = {"X_pca": rng.normal(size=(n_cells, 10)), "X_umap": rng.normal(size=(n_cells, 2)),
           "bad_1d": rng.normal(size=(n_cells, 1))}

    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "t.mgif")
        man = write_mgif(out, dense_to_csc(M), obs, var, emb, source_format="test",
                         digits=2, processes=2, chunk_size=4, title="t")

        # ---- manifest sanity
        assert man["obs"]["columns"]["celltype"] == "CellType"
        assert man["obs"]["columns"]["total_counts"] == "nCount_RNA"
        assert man["obs"]["columns"]["embedding1"] == "embedding1"
        assert [e["key"] for e in man["embeddings"]] == ["X_pca", "X_umap"], man["embeddings"]
        assert os.path.isfile(os.path.join(out, "mgif.yaml"))

        # ---- structure + validator
        rep = validate(out, check_all=True)
        assert not rep.errors, rep.errors

        # ---- values round-trip (rounded to 2 dp, zeros omitted, obs order kept)
        var_out = pd.read_csv(os.path.join(out, "var.csv.gz"))
        assert list(var_out.columns[:3]) == ["gene", "file", "gene_original"], var_out.columns
        assert var_out["gene"].is_unique and var_out["file"].str.lower().is_unique
        for j, (g, f) in enumerate(zip(var_out["gene"], var_out["file"])):
            d = read_gene(out, f[:-7])
            dense = pd.Series(0.0, index=barcodes)
            if len(d):
                dense[d["barcode"]] = d["expression"].astype(float).values
            np.testing.assert_allclose(dense.values, np.round(M[:, j], 2), atol=1e-9,
                                       err_msg=f"gene {g}")
            assert list(d["barcode"]) == [b for b in barcodes if b in set(d["barcode"])]
        assert len(read_gene(out, var_out["file"][3][:-7])) == 0  # all-zero gene: header only

        obs_out = pd.read_csv(os.path.join(out, "obs.csv.gz"))
        assert obs_out.columns[0] == "barcode" and "barcode_original" in obs_out.columns
        assert list(obs_out["barcode"]) == barcodes
        np.testing.assert_allclose(obs_out["embedding1"], emb["X_umap"][:, 0], rtol=1e-6)

        # ---- validator catches damage
        os.remove(os.path.join(out, "genes", var_out["file"][0]))
        assert any("missing" in e for e in validate(out).errors)

    mu = make_unique(["a", "a", "a-1", "a"])
    assert len(set(mu)) == 4 and mu[0] == "a" and mu[2] == "a-1", mu
    st = sanitize_file_stems(["A/B", "a/b", "../x", ""])
    assert st == ["A_B", "a_b__2", "_x", "gene"], st
    assert dump_yaml({"a": 1, "b": None, "c": {"d": "x:y"}, "e": [1, "z"]}) == \
        ['a: 1', 'c:', '  d: "x:y"', 'e: [1, "z"]']
    print("ALL TESTS PASSED")


if __name__ == "__main__":
    main()
