# mgif format specification — v1.0

**mgif** ("mini gene-indexed files") is a folder-based layout for single-cell
datasets that makes *one gene* cheap to fetch. Instead of loading a multi-GB
`.h5ad` / `.rds` to plot one gene, a viewer reads three small tables once
(cell metadata, gene list, manifest) and then reads a single small gzipped CSV
per gene on demand. It works from a local disk, a shared filesystem, or any
static web server (plain HTTP GET, no server-side code).

mgif v1.0 formalises the layout used by the Shiny plotter in `ocular_gene_assess`
(v0.x: flat folder, `<gene>.csv.gz` next to `obs.csv.gz`). See
[Differences from v0.x](#differences-from-v0x).

## 1. Layout

```
<name>.mgif/                  # folder; the ".mgif" suffix is a convention, not required
├── mgif.yaml                 # manifest (REQUIRED; written last — absent => incomplete)
├── obs.csv.gz                # cell metadata, one row per cell (REQUIRED)
├── var.csv.gz                # gene table, one row per gene (REQUIRED)
├── genes/                    # one file per gene (REQUIRED)
│   ├── RHO.csv.gz
│   ├── HLA-A.csv.gz
│   └── ...
└── embeddings/               # optional, all embeddings exported from the source
    ├── X_umap.csv.gz
    └── X_pca.csv.gz
```

All tables are RFC-4180 CSV, UTF-8, header row required, gzip-compressed,
`\n` line endings.

## 2. `obs.csv.gz` — cells

* First column is **`barcode`**; values are unique, non-empty strings. This is
  the join key for everything else. Row order is the canonical cell order.
* Remaining columns are the source cell metadata (`adata.obs`, Seurat
  `meta.data`, SummarizedExperiment `colData`). Non-atomic columns are dropped.
* If the source had its own column called `barcode` it is renamed
  `barcode_original`.
* If the dataset has any embedding, the first two dimensions of the *default*
  embedding are appended as columns (`embedding1`, `embedding2`, made unique if
  needed) so a viewer can draw a plot from this one file.
* A converter may instead point the `embedding1`/`embedding2` roles at two
  existing numeric columns (e.g. `umap1`, `umap2`); nothing is appended then.
  Viewers must take the column names from `obs.columns`.

## 3. `var.csv.gz` — genes

| column | meaning |
|---|---|
| `gene` | **unique** gene identifier shown to users (symbol or Ensembl id, whatever the source used as the feature name) |
| `file` | file name inside `genes/` holding that gene, e.g. `HLA-A.csv.gz` |
| `gene_original` | only present if duplicates had to be made unique; the original name |
| *…rest* | the source feature metadata (`adata.var`, `rowData`, Seurat feature meta) |

Rules:

* Viewers MUST locate a gene's data via the `file` column, never by guessing
  from `gene`. File stems are sanitised (`[^A-Za-z0-9._-]` → `_`, leading dots
  removed, ≤200 chars) and de-duplicated **case-insensitively** (`__2`, `__3`
  suffixes) so datasets copy cleanly to macOS/Windows.
* Duplicated source gene names are made unique scanpy-style (`A`, `A-1`, `A-2`).
* Every gene in `var` has a file, including genes with no expression (header
  only).

## 4. `genes/<file>.csv.gz` — expression

Exactly two columns, in this order:

```
barcode,expression
AAACCTGAGAAACCAT-1,1.26
AAACCTGCAAGTCTGC-1,0.45
```

* **Sparse**: cells with an expression value of 0 (after rounding) are
  omitted; a missing barcode means 0.
* Rows are in `obs` order; no barcode repeats; every barcode exists in `obs`.
* Values are rounded to `quant.digits` decimal places (default 2) and written
  without trailing zeros.
* The values are whatever matrix the converter was told to export
  (`quant.layer` in the manifest: normalised/log data by default, raw counts if
  requested). mgif does not transform values.

## 5. `embeddings/<key>.csv.gz`

`barcode` followed by `<key>_1 … <key>_k` (k ≥ 2, capped at 50). Contains the
same set of barcodes as `obs`. Only 2-D-or-higher numeric embeddings are
exported (`adata.obsm`, Seurat `reductions`, SCE `reducedDims`).

## 6. `mgif.yaml` — manifest

```yaml
mgif_version: "1.0"
title: "scEiaD human adult eye"
description: "..."
created: "2026-12-14T15:04:05Z"
source:
  format: "h5ad"             # h5ad | seurat | SummarizedExperiment
  file: "adult_eye.h5ad"
  layer: "X"                 # X | raw.X | <layer> | <assay>:<layer> | <assay name>
n_cells: 819327
n_genes: 36601
mgifPath: "."                # folder holding the files below; "." = this folder
var:
  file: "var.csv.gz"
  gene_column: "gene"
  file_column: "file"
  active_gene_column: "gene" # column shown in gene pickers (kept for v0.x compat)
quant:
  dir: "genes"
  barcode: "barcode"
  expression: "expression"
  digits: 2
  zeros: "omitted"
  layer: "X"
  values: "other"             # counts | other (see below)
obs:
  file: "obs.csv.gz"
  columns:                   # roles -> obs column names; only barcode is required
    barcode: "barcode"
    embedding1: "embedding1"
    embedding2: "embedding2"
    celltype: "cell_type"    # auto-detected or set by --celltype-column
    cluster: "leiden"
    total_counts: "total_counts"
embeddings:
  - key: "X_umap"
    file: "embeddings/X_umap.csv.gz"
    columns: ["X_umap_1", "X_umap_2"]
```

* All paths are relative to the manifest's folder (joined with `mgifPath`).
  Remote datasets work the same way over HTTP(S) by joining the base URL.
* `var.active_gene_column` names the `var.file` column shown to people. The
  converters use an existing `gene_label` or `id_name` column, else build
  `gene_label` as `SYMBOL (gene)` from a symbol column, else use `gene`.
  `--label-column` and `--symbol-column` override the choice.
* `quant.values` is `counts` when every exported non-zero value is a
  non-negative whole number, otherwise `other`. Readers should depth-normalize
  `counts` using `obs.columns.total_counts`; if the source has no such column,
  the converter writes per-cell sums of the exported matrix. The key is optional:
  datasets written before it was added do not have it.
* Roles without a matching obs column (e.g. no cluster) are simply omitted.
* Unknown keys must be ignored by readers (forward compatibility); a reader
  should refuse `mgif_version` with a different major number.
* The manifest is written **last**; a missing `mgif.yaml` means a conversion
  crashed or is still running.

## 7. Reading a gene (reference snippets)

R
```r
m   <- yaml::read_yaml("ds.mgif/mgif.yaml")
var <- data.table::fread(file.path("ds.mgif", m$var$file))
obs <- data.table::fread(file.path("ds.mgif", m$obs$file))
f   <- var$file[var$gene == "RHO"]
g   <- data.table::fread(file.path("ds.mgif", m$quant$dir, f))
obs$RHO <- g$expression[match(obs$barcode, g$barcode)]; obs$RHO[is.na(obs$RHO)] <- 0
```

Python
```python
import pandas as pd, yaml
d = "ds.mgif"; m = yaml.safe_load(open(f"{d}/mgif.yaml"))
var = pd.read_csv(f"{d}/{m['var']['file']}"); obs = pd.read_csv(f"{d}/{m['obs']['file']}")
g = pd.read_csv(f"{d}/{m['quant']['dir']}/" + var.loc[var.gene == "RHO", "file"].item())
obs["RHO"] = obs.barcode.map(g.set_index("barcode").expression).fillna(0)
```

## Differences from v0.x

| | v0.x (current Shiny app) | v1.0 |
|---|---|---|
| gene files | next to metadata, named from the sanitised gene id | in `genes/`, located through `var.file` |
| manifest | YAML with absolute paths (`mgifPath`, `var.file`, `obs.file`) or the 4-column `.mgif` text schema | `mgif.yaml` inside the folder, relative paths; v0.x keys (`mgifPath`, `var.file`, `var.active_gene_column`, `quant.*`, `obs.file`, `obs.columns.*`) are kept |
| gene-file naming collisions | possible (`HLA-A` and `HLA/A` both → `HLA_A`; case on macOS) | prevented and recorded in `var.file` |
| embeddings | only `obs` umap columns | also all embeddings in `embeddings/` |
| zero-expression genes | file missing (R converter) | header-only file |
| validation | none | `src/mgif_validate.py` |

Migrating the Shiny loader is a small change: resolve
`mgif.yaml`, then fetch `file.path(mgifPath, quant$dir, var$file[var$gene == g])`
instead of `paste0(mgifPath, "/", g, ".csv.gz")`.

## Design notes / limits

* One file per gene means ~20–40k small files. That is fine on local disk,
  NFS, and static hosting; it is slow to `rsync` and wasteful on filesystems
  with large block sizes. (Sharding into subfolders by first letter would be a
  backward-compatible v1.x addition via `quant.dir` templating; not defined yet.)
* Sparse CSV gene files trade a little size for zero tooling requirements.
  Binary/columnar variants (Parquet, Arrow) are possible future `quant.format`
  values; v1.0 readers only need gzip + CSV.
* Only one expression matrix is exported per dataset. To expose several
  (counts and log-normalised) write two mgif folders.
