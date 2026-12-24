# mgif_core.R -- shared writer logic for the mgif (v1.0) format (R side).
#
# Used by seurat_to_mgif.R and summarizedexperiment_to_mgif.R. Converters turn
# their object into:
#   * `get_chunk(idx)` : function returning a genes x cells matrix (base, Matrix
#                        or DelayedArray) for gene indices `idx`
#   * obs  data.frame (rownames = barcodes)
#   * var  data.frame (rownames = gene ids)
#   * embeddings: named list of numeric matrices (cells x k, rownames = barcodes)
# and call mgif_write(). See SPEC.md for the on-disk layout.
#
# Depends on: data.table (>= 1.12.4, for fwrite(compress="gzip")), Matrix.
# Optional:   parallel (base R) for mclapply.

MGIF_VERSION <- "1.0"

.mgif_celltype_candidates <- c("cell_type", "celltype", "cell_ontology_class",
  "celltype_final", "cell_type_annotation", "annotation", "cell_annotation",
  "identity", "ident", "cluster_annotation")
.mgif_cluster_candidates <- c("cluster", "clusters", "seurat_clusters", "leiden",
  "louvain", "cluster_id")
.mgif_counts_candidates <- c("total_counts", "ncount_rna", "n_counts", "numi",
  "sum", "library_size")
# var columns that already hold a readable label, e.g. "PRDM16 (ENSG...)"
.mgif_label_candidates <- c("gene_label", "id_name")
.mgif_symbol_candidates <- c("symbol", "gene_symbol", "gene_symbols", "gene_name",
  "feature_name")
.mgif_embedding_pref <- c("umap", "tsne", "t-sne", "phate", "pca")

# ---- names -----------------------------------------------------------------
mgif_make_unique <- function(x, sep = "-") {
  x <- as.character(x)
  if (!anyDuplicated(x)) return(x)              # fast path
  taken <- new.env(hash = TRUE); counts <- new.env(hash = TRUE)
  for (n in unique(x)) assign(n, TRUE, envir = taken)
  out <- x
  for (i in seq_along(x)) {
    n <- x[i]
    if (is.null(counts[[n]])) { counts[[n]] <- 0L; next }   # first occurrence keeps its name
    repeat {
      counts[[n]] <- counts[[n]] + 1L
      cand <- paste0(n, sep, counts[[n]])
      if (is.null(taken[[cand]])) { assign(cand, TRUE, envir = taken); out[i] <- cand; break }
    }
  }
  out
}

# safe, unique, case-insensitively-unique file stems
mgif_sanitize_stems <- function(x, max_len = 200L) {
  out <- character(length(x)); used <- new.env(hash = TRUE)
  for (i in seq_along(x)) {
    s <- gsub("[^A-Za-z0-9._-]+", "_", as.character(x[i]))
    s <- sub("^\\.+", "", s)
    s <- substr(s, 1L, max_len)
    if (!nzchar(s)) s <- "gene"
    base <- s; k <- 1L
    while (exists(tolower(s), envir = used, inherits = FALSE)) { k <- k + 1L; s <- paste0(base, "__", k) }
    assign(tolower(s), TRUE, envir = used)
    out[i] <- s
  }
  out
}

mgif_guess_column <- function(columns, candidates) {
  low <- tolower(columns)
  for (cand in candidates) { hit <- which(low == tolower(cand)); if (length(hit)) return(columns[hit[1]]) }
  NULL
}

mgif_pick_column <- function(columns, requested, candidates) {
  if (!is.null(requested) && !is.na(requested) && nzchar(requested)) {
    if (!requested %in% columns) stop("Requested column '", requested, "' not found")
    return(requested)
  }
  mgif_guess_column(columns, candidates)
}

mgif_unique_col <- function(existing, name) {
  cand <- name; k <- 1L
  while (cand %in% existing) { k <- k + 1L; cand <- paste0(name, "_", k) }
  cand
}

# keep only plain atomic columns (drops list / nested S4 columns), factors OK
mgif_clean_df <- function(df) {
  n <- NROW(df)
  # Filter BEFORE as.data.frame(): list-like columns (CharacterList, CompressedList, ...)
  # in a DataFrame are unlisted by as.data.frame(), multiplying the number of rows.
  ok <- vapply(seq_len(NCOL(df)), function(j) {
    col <- df[[j]]
    (is.atomic(col) || is.factor(col)) && !is.list(col) && length(col) == n
  }, logical(1))
  if (any(!ok)) message("Dropping non-atomic columns: ", paste(colnames(df)[!ok], collapse = ", "))
  df <- df[, ok, drop = FALSE]
  out <- as.data.frame(df, stringsAsFactors = FALSE, optional = TRUE)
  if (nrow(out) != n) stop("Internal error: cleaned table has ", nrow(out), " rows, expected ", n)
  out
}

# ---- YAML (tiny emitter; avoids needing the yaml package to write) ----------
.mgif_scalar <- function(v) {
  if (is.null(v) || (length(v) == 1 && is.na(v))) return("null")
  if (is.logical(v)) return(if (v) "true" else "false")
  if (is.numeric(v)) return(format(v, scientific = FALSE, trim = TRUE))
  paste0('"', gsub('"', '\\\\"', gsub("\\\\", "\\\\\\\\", as.character(v))), '"')
}
mgif_yaml_lines <- function(x, indent = 0L) {
  pad <- strrep("  ", indent); out <- character()
  for (k in names(x)) {
    v <- x[[k]]
    if (is.null(v)) next
    if (is.list(v) && !is.null(names(v))) {
      out <- c(out, paste0(pad, k, ":"), mgif_yaml_lines(v, indent + 1L))
    } else if (is.list(v)) {  # list of named lists
      out <- c(out, paste0(pad, k, ":"))
      for (item in v) {
        item_lines <- mgif_yaml_lines(item, indent + 2L)
        out <- c(out, paste0(pad, "  - ", trimws(item_lines[1], which = "left")), item_lines[-1])
      }
    } else if (length(v) > 1) {
      out <- c(out, paste0(pad, k, ": [", paste(vapply(v, .mgif_scalar, ""), collapse = ", "), "]"))
    } else {
      out <- c(out, paste0(pad, k, ": ", .mgif_scalar(v)))
    }
  }
  out
}

# ---- matrix helpers ---------------------------------------------------------
# Coerce anything (dense, dgCMatrix, DelayedMatrix, ...) to dgCMatrix
.mgif_as_dgC <- function(m) {
  if (inherits(m, "dgCMatrix")) return(m)
  if (!methods::is(m, "Matrix")) {
    m <- tryCatch(methods::as(m, "CsparseMatrix"),
                  error = function(e) tryCatch(methods::as(m, "dgCMatrix"),
                                               error = function(e2) methods::as(as.matrix(m), "CsparseMatrix")))
  }
  methods::as(methods::as(methods::as(m, "dMatrix"), "generalMatrix"), "CsparseMatrix")
}

.mgif_write_one <- function(path, barcodes, cell_idx, vals, digits) {
  vals <- round(vals, digits)
  keep <- vals != 0
  cell_idx <- cell_idx[keep]; vals <- vals[keep]
  o <- order(cell_idx)
  dt <- data.table::data.table(barcode = barcodes[cell_idx[o]], expression = vals[o])
  data.table::fwrite(dt, file = path, compress = "gzip")  # 0-row => header only
}

.mgif_write_chunk <- function(idx, get_chunk, stems, barcodes, gene_dir, digits, need_totals) {
  m  <- .mgif_as_dgC(get_chunk(idx))          # genes x cells
  tm <- Matrix::t(m)                          # cells x genes  (CSC: columns = genes)
  p <- tm@p; i <- tm@i; x <- tm@x
  for (j in seq_along(idx)) {
    a <- p[j] + 1L; b <- p[j + 1L]
    if (b >= a) { ci <- i[a:b] + 1L; v <- x[a:b] } else { ci <- integer(); v <- numeric() }
    .mgif_write_one(file.path(gene_dir, paste0(stems[idx[j]], ".csv.gz")), barcodes, ci, v, digits)
  }
  list(n = length(idx),
       nonzero = any(x != 0),
       # NA/NaN count as "not counts"
       whole = isTRUE(all(x >= 0 & x == round(x))),
       totals = if (need_totals) Matrix::colSums(m) else NULL)  # per cell
}

# ---- dataset writer -----------------------------------------------------------
mgif_write <- function(out_dir, get_chunk, obs, var, embeddings = list(), gene_ids = NULL,
                       source_format = "unknown", source_file = NULL, layer = NULL,
                       title = NULL, description = NULL, digits = 2L, cores = 1L,
                       chunk_size = 250L, embedding_key = NULL, celltype_column = NULL,
                       cluster_column = NULL, total_counts_column = NULL,
                       max_embedding_dims = 50L, overwrite = FALSE,
                       label_column = NULL, symbol_column = NULL) {
  stopifnot(requireNamespace("data.table", quietly = TRUE), requireNamespace("Matrix", quietly = TRUE))
  n_cells <- nrow(obs); n_genes <- nrow(var)
  if (file.exists(file.path(out_dir, "mgif.yaml")) && !overwrite)
    stop(out_dir, " already holds an mgif dataset; use overwrite = TRUE / --overwrite")
  dir.create(file.path(out_dir, "embeddings"), recursive = TRUE, showWarnings = FALSE)
  gene_dir <- file.path(out_dir, "genes"); dir.create(gene_dir, showWarnings = FALSE)

  barcodes <- as.character(rownames(obs))
  if (anyDuplicated(barcodes)) stop("Cell barcodes are not unique")
  if (anyNA(barcodes) || any(!nzchar(barcodes))) stop("Cell barcodes contain NA/empty values")

  # ---- var
  # gene_ids (length n_genes, row order of get_chunk) defaults to rownames(var);
  # pass it explicitly when ids may contain duplicates (data.frame rownames can't)
  gene_raw <- if (is.null(gene_ids)) as.character(rownames(var)) else as.character(gene_ids)
  if (length(gene_raw) != n_genes) stop("length(gene_ids) != nrow(var)")
  if (anyNA(gene_raw) || any(!nzchar(gene_raw))) stop("Gene ids contain NA/empty values")
  gene_ids <- mgif_make_unique(gene_raw)
  stems <- mgif_sanitize_stems(gene_ids)
  var_df <- as.data.frame(var, stringsAsFactors = FALSE); rownames(var_df) <- NULL
  clash <- names(var_df) %in% c("gene", "file", "gene_original")
  names(var_df)[clash] <- paste0(names(var_df)[clash], "_var")
  first <- data.frame(gene = gene_ids, file = paste0(stems, ".csv.gz"), stringsAsFactors = FALSE)
  if (!identical(gene_ids, gene_raw)) {
    first$gene_original <- gene_raw
    message("NOTE: duplicate gene ids were made unique; originals kept in var 'gene_original'.")
  }
  # column shown to people in place of the gene id
  var_out <- cbind(first, var_df)
  has <- function(x) !is.null(x) && !is.na(x) && nzchar(x)
  label <- mgif_pick_column(names(var_out), label_column,
                            if (has(symbol_column)) character() else .mgif_label_candidates)
  if (is.null(label)) {
    symbol <- mgif_pick_column(names(var_out), symbol_column, .mgif_symbol_candidates)
    if (!is.null(symbol)) {
      s <- trimws(as.character(var_out[[symbol]]))
      # "SYMBOL (id)", or just the id when there is no separate symbol
      text <- paste0(s, " (", gene_ids, ")")
      done <- !is.na(s) & mapply(grepl, gene_ids, s, MoreArgs = list(fixed = TRUE))
      text[done] <- s[done]
      bare <- is.na(s) | !nzchar(s) | s == gene_ids
      text[bare] <- gene_ids[bare]
      label <- mgif_unique_col(names(var_out), "gene_label")
      var_out[[label]] <- text
    }
  }
  data.table::fwrite(var_out, file.path(out_dir, "var.csv.gz"), compress = "gzip")

  # ---- embeddings
  emb_entries <- list(); emb_mats <- list()
  for (key in names(embeddings)) {
    e <- as.matrix(embeddings[[key]])
    if (nrow(e) != n_cells || ncol(e) < 2 || !is.numeric(e)) next
    e <- e[, seq_len(min(ncol(e), max_embedding_dims)), drop = FALSE]
    skey <- gsub("[^A-Za-z0-9._-]+", "_", key)
    cols <- paste0(skey, "_", seq_len(ncol(e)))
    df <- data.frame(barcode = barcodes, e, check.names = FALSE); names(df) <- c("barcode", cols)
    data.table::fwrite(df, file.path(out_dir, "embeddings", paste0(skey, ".csv.gz")), compress = "gzip")
    emb_entries[[length(emb_entries) + 1]] <- list(key = key, file = paste0("embeddings/", skey, ".csv.gz"), columns = cols)
    emb_mats[[key]] <- e
  }
  default_key <- if (!is.null(embedding_key) && embedding_key %in% names(emb_mats)) embedding_key else {
    hit <- NULL
    for (pref in .mgif_embedding_pref) { h <- grep(pref, names(emb_mats), ignore.case = TRUE, value = TRUE); if (length(h)) { hit <- h[1]; break } }
    if (is.null(hit) && length(emb_mats)) hit <- names(emb_mats)[1]
    hit
  }

  # ---- obs
  obs_df <- mgif_clean_df(obs); rownames(obs_df) <- NULL
  if ("barcode" %in% names(obs_df)) names(obs_df)[names(obs_df) == "barcode"] <- "barcode_original"
  obs_cols <- list(barcode = "barcode")
  if (!is.null(default_key)) {
    e1 <- mgif_unique_col(names(obs_df), "embedding1"); obs_df[[e1]] <- emb_mats[[default_key]][, 1]
    e2 <- mgif_unique_col(names(obs_df), "embedding2"); obs_df[[e2]] <- emb_mats[[default_key]][, 2]
    obs_cols$embedding1 <- e1; obs_cols$embedding2 <- e2
  }
  obs_cols$celltype     <- mgif_pick_column(names(obs_df), celltype_column, .mgif_celltype_candidates)
  obs_cols$cluster      <- mgif_pick_column(names(obs_df), cluster_column, .mgif_cluster_candidates)
  obs_cols$total_counts <- mgif_pick_column(names(obs_df), total_counts_column, .mgif_counts_candidates)
  # ---- genes
  chunks <- split(seq_len(n_genes), ceiling(seq_len(n_genes) / chunk_size))
  need_totals <- is.null(obs_cols$total_counts)
  runner <- function(idx) .mgif_write_chunk(idx, get_chunk, stems, barcodes, gene_dir, digits, need_totals)
  whole <- TRUE; nonzero <- FALSE; totals <- if (need_totals) numeric(n_cells) else NULL
  tally <- function(r) {
    whole <<- whole && r$whole
    nonzero <<- nonzero || r$nonzero
    if (need_totals) totals <<- totals + r$totals
    r$n
  }
  t0 <- Sys.time()
  if (cores > 1L && .Platform$OS.type != "windows") {
    res <- parallel::mclapply(chunks, runner, mc.cores = cores)
    bad <- vapply(res, inherits, logical(1), what = "try-error")
    if (any(bad)) stop("Gene writing failed: ", as.character(res[[which(bad)[1]]]))
    if (!all(vapply(res, is.list, logical(1)))) stop("Gene writing failed: a worker returned no result")
    for (r in res) tally(r)
  } else {
    done <- 0L
    for (ch in chunks) {
      done <- done + tally(runner(ch))
      message(sprintf("  genes: %d/%d (%.0fs)", done, n_genes, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }

  # ---- obs file (after the genes: it may need per-cell totals)
  # viewers need to know about raw counts, and the depth to normalize them by
  values <- if (whole && nonzero) "counts" else "other"
  if (values == "counts" && need_totals) {
    tc <- mgif_unique_col(names(obs_df), "total_counts")
    obs_df[[tc]] <- unname(totals)
    obs_cols$total_counts <- tc
    message("NOTE: values are raw counts; per-cell totals written to obs '", tc, "'.")
  }
  data.table::fwrite(cbind(data.frame(barcode = barcodes), obs_df), file.path(out_dir, "obs.csv.gz"), compress = "gzip")

  # ---- manifest (written last: marks a complete dataset)
  manifest <- list(
    mgif_version = MGIF_VERSION,
    title = if (is.null(title)) basename(normalizePath(out_dir, mustWork = FALSE)) else title,
    description = description,
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    source = list(format = source_format,
                  file = if (is.null(source_file)) NULL else basename(source_file),
                  layer = layer),
    n_cells = n_cells, n_genes = n_genes, mgifPath = ".",
    var = list(file = "var.csv.gz", gene_column = "gene", file_column = "file", active_gene_column = if (is.null(label)) "gene" else label),
    quant = list(dir = "genes", barcode = "barcode", expression = "expression",
                 digits = as.integer(digits), zeros = "omitted", layer = layer,
                 values = values),
    obs = list(file = "obs.csv.gz", columns = obs_cols),
    embeddings = if (length(emb_entries)) emb_entries else NULL
  )
  writeLines(c("# mgif v1.0 manifest -- see SPEC.md", mgif_yaml_lines(manifest)), file.path(out_dir, "mgif.yaml"))
  invisible(manifest)
}

# Directory of this file, whether sourced or run via Rscript
mgif_script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) return(dirname(normalizePath(sub("^--file=", "", a[1]))))
  of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(of)) return(dirname(normalizePath(of)))
  getwd()
}
