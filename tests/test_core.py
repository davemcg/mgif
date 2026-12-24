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
from h5ad_to_mgif import merge_obs_file  # noqa: E402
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


def test_merge_obs_file():
    obs = pd.DataFrame({"keep": [1, 2, 3], "celltype": ["a", "b", "c"]},
                       index=["001", "002", "003"])
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "meta.tsv.gz")
        # shuffled, one cell missing, one extra row, leading zeros in barcodes
        pd.DataFrame({"id": ["003", "001", "999"], "celltype": ["C", "A", "Z"],
                      "cluster": [3, 1, 9]}).to_csv(path, sep="\t", index=False)
        out = merge_obs_file(obs, path)  # first column is the barcode
        assert list(out.index) == ["001", "002", "003"]
        assert list(out.columns) == ["keep", "celltype", "cluster"]
        assert out["celltype"].fillna("-").tolist() == ["A", "-", "C"]
        assert out["cluster"].astype(str).tolist() == ["1", "<NA>", "3"]

        for rows, column in ((["001", "001"], None), (["nope"], None), (["001"], "absent")):
            pd.DataFrame({"barcode": rows}).to_csv(path, sep="\t", index=False)
            try:
                merge_obs_file(obs, path, column)
            except SystemExit:
                pass
            else:
                raise AssertionError(f"expected failure for {rows}, {column}")


def main():
    test_merge_obs_file()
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

        # ---- embedding taken from obs columns
        obs2 = obs.assign(umap1=emb["X_umap"][:, 0], umap2=emb["X_umap"][:, 1])
        out2 = os.path.join(tmp, "cols.mgif")
        man2 = write_mgif(out2, dense_to_csc(M), obs2, var, emb,
                          embedding_columns=["umap1", "umap2"])
        assert man2["obs"]["columns"]["embedding1"] == "umap1"
        assert man2["obs"]["columns"]["embedding2"] == "umap2"
        assert "embedding1" not in pd.read_csv(os.path.join(out2, "obs.csv.gz")).columns
        assert not validate(out2, check_all=True).errors
        for bad in (["umap1", "absent"], ["umap1", "CellType"], ["umap1", "umap1"]):
            try:
                write_mgif(os.path.join(tmp, "bad.mgif"), dense_to_csc(M), obs2, var,
                           embedding_columns=bad)
            except ValueError:
                pass
            else:
                raise AssertionError(f"expected failure for {bad}")
        assert not os.path.exists(os.path.join(tmp, "bad.mgif"))

        # ---- raw counts are flagged, and totals added when obs has none
        assert man["quant"]["values"] == "other"
        C = np.random.default_rng(2).poisson(0.7, size=(n_cells, n_genes)).astype(float)
        out3 = os.path.join(tmp, "counts.mgif")
        man3 = write_mgif(out3, dense_to_csc(C), obs[["CellType"]], var)
        assert man3["quant"]["values"] == "counts"
        assert man3["obs"]["columns"]["total_counts"] == "total_counts"
        np.testing.assert_allclose(
            pd.read_csv(os.path.join(out3, "obs.csv.gz"))["total_counts"], C.sum(axis=1))
        assert not validate(out3, check_all=True).errors
        man4 = write_mgif(os.path.join(tmp, "counts_tc.mgif"), dense_to_csc(C), obs, var)
        assert man4["obs"]["columns"]["total_counts"] == "nCount_RNA"

        # ---- readable gene labels
        ids = pd.Index(["ENSG1.1", "ENSG2.1", "ENSG3.1"])
        M3 = dense_to_csc(np.ones((n_cells, 3)))
        for name, columns, extra, column, expected in (
                ("existing", {"id_name": ["A (ENSG1.1)", "ENSG2.1", "C (ENSG3.1)"]}, {},
                 "id_name", ["A (ENSG1.1)", "ENSG2.1", "C (ENSG3.1)"]),
                ("built", {"Symbol": ["A", None, "ENSG3.1"]}, {},
                 "gene_label", ["A (ENSG1.1)", "ENSG2.1", "ENSG3.1"]),
                ("asked", {"id_name": ["x", "y", "z"], "alias": ["A", "A", ""]},
                 {"symbol_column": "alias"},
                 "gene_label", ["A (ENSG1.1)", "A (ENSG2.1)", "ENSG3.1"])):
            d = os.path.join(tmp, name + ".mgif")
            m = write_mgif(d, M3, obs, pd.DataFrame(columns, index=ids), **extra)
            assert m["var"]["active_gene_column"] == column
            assert pd.read_csv(os.path.join(d, "var.csv.gz"))[column].tolist() == expected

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
