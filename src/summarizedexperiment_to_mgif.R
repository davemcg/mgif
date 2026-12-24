#!/usr/bin/env Rscript
# summarizedexperiment_to_mgif.R -- convert a SummarizedExperiment (or
# SingleCellExperiment / HDF5-backed SE) to an mgif v1.0 folder.
#
# CLI:
#   Rscript summarizedexperiment_to_mgif.R --input sce.rds --output out/ds.mgif \
#       [--assay logcounts] [--gene-name-column Symbol] [--cores 8] [--overwrite]
#   # HDF5-backed SE saved with HDF5Array::saveHDF5SummarizedExperiment():
#   Rscript summarizedexperiment_to_mgif.R --input path/to/se_dir --output out/ds.mgif
#
# From R:
#   source("mgif_core.R"); source("summarizedexperiment_to_mgif.R")
#   se_to_mgif(sce, "out/ds.mgif", assay = "logcounts", gene_name_column = "Symbol")
#
# What is exported
#   expression : one assay (default: logcounts > normcounts > counts > first)
#   obs        : colData(se)                       (colnames(se) = barcodes)
#   var        : rowData(se)                       (rownames(se) = gene ids,
#                                                   or a rowData column via --gene-name-column)
#   embeddings : reducedDims(se)   (SingleCellExperiment only)
#
# Assays are read in gene chunks and coerced to sparse one chunk at a time, so
# DelayedArray / HDF5-backed assays are never fully realised in memory.
# Requires: SummarizedExperiment, Matrix, data.table.
# Optional: SingleCellExperiment (reducedDims), HDF5Array (HDF5-backed input), optparse (CLI).

.this_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
if (!exists("mgif_write", mode = "function")) source(file.path(.this_dir(), "mgif_core.R"))

se_to_mgif <- function(se, out_dir, assay = NULL, gene_name_column = NULL,
                       source_file = NULL, ...) {
  stopifnot(requireNamespace("SummarizedExperiment", quietly = TRUE))
  if (!methods::is(se, "SummarizedExperiment")) stop("Input is not a SummarizedExperiment")

  # ---- assay
  an <- SummarizedExperiment::assayNames(se)
  if (length(an) == 0) stop("The object has no assays")
  if (is.null(assay)) {
    assay <- intersect(c("logcounts", "normcounts", "counts"), an)[1]
    if (is.na(assay)) assay <- an[1]
    message("Using assay '", assay, "' (override with assay=/--assay). Available: ", paste(an, collapse = ", "))
  }
  if (!assay %in% an) stop("Assay '", assay, "' not found. Available: ", paste(an, collapse = ", "))
  a <- SummarizedExperiment::assay(se, assay, withDimnames = TRUE)   # may be DelayedMatrix

  # ---- cells
  cells <- colnames(se)
  if (is.null(cells)) stop("colnames(se) is NULL: mgif needs unique cell barcodes. Set colnames(se) first.")
  if (anyDuplicated(cells)) stop("colnames(se) contains duplicates; make cell barcodes unique first.")
  obs <- mgif_clean_df(SummarizedExperiment::colData(se))
  rownames(obs) <- cells

  # ---- genes
  var <- mgif_clean_df(SummarizedExperiment::rowData(se))
  gene_ids <- rownames(se)
  if (!is.null(gene_name_column)) {
    if (!gene_name_column %in% names(var)) stop("rowData has no column '", gene_name_column, "'. Columns: ", paste(names(var), collapse = ", "))
    if (!is.null(gene_ids)) var[["rownames_original"]] <- gene_ids
    gene_ids <- as.character(var[[gene_name_column]])
    var[[gene_name_column]] <- NULL
  }
  if (is.null(gene_ids)) stop("rownames(se) is NULL and no --gene-name-column given: mgif needs gene ids.")
  if (nrow(var) != nrow(se) || nrow(obs) != ncol(se))
    stop("Metadata/object shape mismatch: var ", nrow(var), " vs ", nrow(se), " genes; obs ", nrow(obs), " vs ", ncol(se), " cells")
  rownames(var) <- NULL

  # ---- embeddings (SingleCellExperiment)
  embeddings <- list()
  if (methods::is(se, "SingleCellExperiment") && requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    for (key in SingleCellExperiment::reducedDimNames(se)) {
      e <- as.matrix(SingleCellExperiment::reducedDim(se, key))
      if (is.numeric(e) && nrow(e) == length(cells)) { rownames(e) <- cells; embeddings[[key]] <- e }
    }
  }

  # gene_ids is passed explicitly (data.frame rownames can't hold duplicates);
  # mgif_write() makes ids unique and records the originals in var$gene_original.
  get_chunk <- function(idx) a[idx, , drop = FALSE]
  do.call(mgif_write, c(list(out_dir = out_dir, get_chunk = get_chunk, obs = obs, var = var,
                             gene_ids = gene_ids, embeddings = embeddings,
                             source_format = "SummarizedExperiment",
                             source_file = source_file, layer = assay), list(...)))
}

load_se_input <- function(path) {
  if (dir.exists(path)) {
    if (!requireNamespace("HDF5Array", quietly = TRUE)) stop("Install HDF5Array to read HDF5-backed SummarizedExperiment folders")
    return(HDF5Array::loadHDF5SummarizedExperiment(dir = path))
  }
  readRDS(path)
}

if (sys.nframe() == 0 && !interactive()) {
  suppressPackageStartupMessages(library(optparse))
  o <- parse_args(OptionParser(
    usage = "%prog --input obj.rds|se_dir --output out_dir [options]",
    option_list = list(
      make_option("--input", type = "character", help = ".rds of a (Single Cell)Experiment, or an HDF5-backed SE folder"),
      make_option("--output", type = "character", help = "output mgif folder"),
      make_option("--assay", type = "character", default = NULL, help = "assay name (default: logcounts>normcounts>counts>first)"),
      make_option("--gene-name-column", dest = "gene_name_column", type = "character", default = NULL, help = "rowData column to use as gene id instead of rownames"),
      make_option("--cores", type = "integer", default = 1L, help = "parallel workers [1]"),
      make_option("--digits", type = "integer", default = 2L, help = "decimals kept [2]"),
      make_option("--embedding", type = "character", default = NULL, help = "default reducedDim for plotting"),
      make_option("--label-column", dest = "label_column", type = "character", default = NULL, help = "gene metadata column shown as the gene name"),
      make_option("--symbol-column", dest = "symbol_column", type = "character", default = NULL, help = "gene symbol column, used to build 'SYMBOL (id)' labels"),
      make_option("--celltype-column", dest = "celltype_column", type = "character", default = NULL),
      make_option("--cluster-column", dest = "cluster_column", type = "character", default = NULL),
      make_option("--total-counts-column", dest = "total_counts_column", type = "character", default = NULL),
      make_option("--chunk-size", dest = "chunk_size", type = "integer", default = 250L, help = "genes per chunk [250]"),
      make_option("--title", type = "character", default = NULL),
      make_option("--description", type = "character", default = NULL),
      make_option("--overwrite", action = "store_true", default = FALSE))))
  if (is.null(o$input) || is.null(o$output)) stop("--input and --output are required")
  se <- load_se_input(o$input)
  m <- se_to_mgif(se, o$output, assay = o$assay, gene_name_column = o$gene_name_column,
                  source_file = o$input, cores = o$cores, digits = o$digits,
                  embedding_key = o$embedding, celltype_column = o$celltype_column,
                  cluster_column = o$cluster_column, total_counts_column = o$total_counts_column,
                  label_column = o$label_column, symbol_column = o$symbol_column,
                  chunk_size = o$chunk_size, title = o$title, description = o$description,
                  overwrite = o$overwrite)
  message("Wrote mgif: ", o$output, " (", m$n_cells, " cells x ", m$n_genes, " genes)")
}
