#!/usr/bin/env Rscript
# seurat_to_mgif.R -- convert a Seurat object (.rds) to an mgif v1.0 folder.
#
# CLI:
#   Rscript seurat_to_mgif.R --input obj.rds --output out/my_dataset.mgif \
#       [--assay RNA] [--layer data] [--cores 8] [--title "..."] [--overwrite]
#
# From R:
#   source("mgif_core.R"); source("seurat_to_mgif.R")
#   seurat_to_mgif(obj, "out/my_dataset.mgif", assay = "RNA", layer = "data")
#
# Works with Seurat v4 (slot=) and v5 (layer=). Requires: Seurat/SeuratObject,
# Matrix, data.table.  (optparse only for CLI use.)

.this_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
if (!exists("mgif_write", mode = "function")) source(file.path(.this_dir(), "mgif_core.R"))

seurat_to_mgif <- function(obj, out_dir, assay = NULL, layer = "data", source_file = NULL, ...) {
  stopifnot(inherits(obj, "Seurat"))
  if (is.null(assay)) assay <- SeuratObject::DefaultAssay(obj)
  if (!assay %in% names(obj@assays)) stop("Assay '", assay, "' not found. Available: ", paste(names(obj@assays), collapse = ", "))

  # Seurat v5 may hold split layers (data.1, data.2, ...): join them first
  is_v5 <- utils::packageVersion("SeuratObject") >= "5.0.0"
  if (is_v5 && inherits(obj[[assay]], "Assay5")) {
    lyr <- SeuratObject::Layers(obj[[assay]])
    if (!layer %in% lyr && any(grepl(paste0("^", layer, "\\."), lyr))) {
      message("Joining split layers for '", layer, "' ...")
      obj <- SeuratObject::JoinLayers(obj, assay = assay)
    }
  }
  mat <- if (is_v5) SeuratObject::GetAssayData(obj, assay = assay, layer = layer)
         else       SeuratObject::GetAssayData(obj, assay = assay, slot = layer)
  if (any(dim(mat) == 0)) stop("Layer/slot '", layer, "' of assay '", assay, "' is empty")
  if (!inherits(mat, "dgCMatrix")) mat <- methods::as(methods::as(methods::as(mat, "dMatrix"), "generalMatrix"), "CsparseMatrix")

  cells <- colnames(mat)
  obs <- obj@meta.data[cells, , drop = FALSE]
  var <- tryCatch({
    mf <- obj[[assay]][[]]                      # v5 feature meta / v4 meta.features
    mf <- mf[rownames(mat), , drop = FALSE]
    if (nrow(mf) != nrow(mat)) stop("shape")
    mf
  }, error = function(e) data.frame(row.names = rownames(mat)))

  embeddings <- list()
  for (key in names(obj@reductions)) {
    e <- tryCatch(SeuratObject::Embeddings(obj, reduction = key), error = function(e) NULL)
    if (!is.null(e) && all(cells %in% rownames(e))) embeddings[[key]] <- e[cells, , drop = FALSE]
  }

  # Seurat's per-cell UMI column is named nCount_<assay>
  tc <- list(...)$total_counts_column
  if (is.null(tc) && paste0("nCount_", assay) %in% names(obs)) tc <- paste0("nCount_", assay)

  args <- list(...); args$total_counts_column <- tc
  do.call(mgif_write, c(list(out_dir = out_dir, get_chunk = function(idx) mat[idx, , drop = FALSE],
                             obs = obs, var = var, embeddings = embeddings,
                             source_format = "seurat", source_file = source_file,
                             layer = paste0(assay, ":", layer)), args))
}

if (sys.nframe() == 0 && !interactive()) {
  suppressPackageStartupMessages(library(optparse))
  o <- parse_args(OptionParser(
    usage = "%prog --input obj.rds --output out_dir [options]",
    option_list = list(
      make_option("--input", type = "character", help = "Seurat object saved with saveRDS()"),
      make_option("--output", type = "character", help = "output mgif folder"),
      make_option("--assay", type = "character", default = NULL, help = "assay (default: DefaultAssay)"),
      make_option("--layer", type = "character", default = "data", help = "layer/slot: counts|data|scale.data [data]"),
      make_option("--cores", type = "integer", default = 1L, help = "parallel workers [1]"),
      make_option("--digits", type = "integer", default = 2L, help = "decimals kept [2]"),
      make_option("--embedding", type = "character", default = NULL, help = "default reduction for plotting"),
      make_option("--label-column", dest = "label_column", type = "character", default = NULL, help = "gene metadata column shown as the gene name"),
      make_option("--symbol-column", dest = "symbol_column", type = "character", default = NULL, help = "gene symbol column, used to build 'SYMBOL (id)' labels"),
      make_option("--celltype-column", dest = "celltype_column", type = "character", default = NULL),
      make_option("--cluster-column", dest = "cluster_column", type = "character", default = NULL),
      make_option("--total-counts-column", dest = "total_counts_column", type = "character", default = NULL),
      make_option("--title", type = "character", default = NULL),
      make_option("--description", type = "character", default = NULL),
      make_option("--overwrite", action = "store_true", default = FALSE))))
  if (is.null(o$input) || is.null(o$output)) stop("--input and --output are required")
  obj <- readRDS(o$input)
  m <- seurat_to_mgif(obj, o$output, assay = o$assay, layer = o$layer, source_file = o$input,
                      cores = o$cores, digits = o$digits, embedding_key = o$embedding,
                      celltype_column = o$celltype_column, cluster_column = o$cluster_column,
                      total_counts_column = o$total_counts_column,
                      label_column = o$label_column, symbol_column = o$symbol_column,
                      title = o$title, description = o$description, overwrite = o$overwrite)
  message("Wrote mgif: ", o$output, " (", m$n_cells, " cells x ", m$n_genes, " genes)")
}
