# mgif — per-gene single-cell export

`mgif` turns a single-cell object into a folder with cell metadata, a gene table,
optional embeddings, and **one small file per gene**, so a viewer (e.g. the
`ocular_gene_assess` Shiny app) can plot a gene without loading the whole
object. Format definition: **[SPEC.md](SPEC.md)**.

```
src/
  mgif_core.py                     shared writer (Python; numpy + pandas only)
  h5ad_to_mgif.py                  .h5ad  -> mgif
  mgif_core.R                      shared writer (R)
  seurat_to_mgif.R                 Seurat .rds (v4 or v5) -> mgif
  summarizedexperiment_to_mgif.R   SummarizedExperiment / SingleCellExperiment /
                                   HDF5-backed SE -> mgif
  mgif_validate.py                 check a mgif folder
tests/test_core.py                 tests for the Python core + validator
```

## Usage

```bash
# AnnData (needs: anndata, scipy, numpy, pandas; scanpy not required)
python src/h5ad_to_mgif.py data.h5ad out/ds.mgif --layer log1p_norm --processes 8 \
    --title "My dataset"          # --use-raw, --var-name-column gene_symbols, --embedding X_umap ...

# AnnData plus cell metadata kept in a separate file (.csv/.tsv, optionally .gz)
python src/h5ad_to_mgif.py data.h5ad out/ds.mgif \
    --obs-file cell_meta.csv --obs-barcode-column barcode

# plot two obs (or --obs-file) columns instead of an obsm embedding
python src/h5ad_to_mgif.py data.h5ad out/ds.mgif --embedding-columns umap1 umap2

# Seurat v4/v5
Rscript src/seurat_to_mgif.R --input obj.rds --output out/ds.mgif --assay RNA --layer data --cores 8

# SummarizedExperiment / SingleCellExperiment (rds) or HDF5-backed SE folder
Rscript src/summarizedexperiment_to_mgif.R --input sce.rds --output out/ds.mgif \
    --assay logcounts --gene-name-column Symbol --cores 8
Rscript src/summarizedexperiment_to_mgif.R --input path/to/hdf5_se_dir --output out/ds.mgif

# check the result
python src/mgif_validate.py out/ds.mgif            # spot-checks 25 gene files
python src/mgif_validate.py out/ds.mgif --all      # every gene file
```

From an R session: `source("src/summarizedexperiment_to_mgif.R"); se_to_mgif(sce, "out/ds.mgif")`
(same for `seurat_to_mgif()`).

Common options (all three converters): `--digits` (decimals kept, default 2),
`--celltype-column / --cluster-column / --total-counts-column` (otherwise
auto-detected from common names), `--embedding` (default plotting embedding;
default umap > tsne > pca), `--title`, `--description`, `--overwrite`.

Which matrix is exported when you don't say: h5ad → `.X`; Seurat → `data`
layer of the default assay; SE/SCE → `logcounts` > `normcounts` > `counts` > first
assay. Check `quant.layer` in `mgif.yaml` afterwards — plotters expect
normalised values.

## Test status

Verified here (`python3 tests/test_core.py`): the Python core + validator —
sanitising/collision handling, value round-trip, obs ordering, embeddings,
manifest, and validator error detection.

**Not executed**: `h5ad_to_mgif.py` (needs anndata/scipy) and all three R
scripts (no R in the authoring sandbox). They mirror the tested logic but
should be smoke-tested on a small object before a real run:

```bash
python src/h5ad_to_mgif.py small.h5ad /tmp/t.mgif && python src/mgif_validate.py /tmp/t.mgif --all
```

## Notes vs. the older converters in `ocular_gene_assess/src`

* Gene files go in `genes/`, looked up through `var.csv.gz$file` (no more
  `HLA/A` vs `HLA-A` collisions, no case clashes on macOS).
* CSC column access + chunked workers (the old h5ad script sliced columns of a
  CSR matrix and shipped the whole matrix to each task); R uses
  `data.table::fwrite(compress="gzip")` instead of shelling out to `gzip`.
* Ensembl version suffixes (`.12`) are **not** stripped any more — that was
  lossy and could create duplicates. Use `--var-name-column`/`--gene-name-column`
  if you want symbols instead.
* The Shiny loader (`app/R/module_data_loader.R`) needs a small update to read
  v1.0 (see SPEC.md, "Differences from v0.x"); nothing in that repo was modified.
