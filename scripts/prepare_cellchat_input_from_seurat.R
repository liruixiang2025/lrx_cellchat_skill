#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(SeuratObject)
})

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  res <- list()
  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (startsWith(key, "--")) {
      val <- if (i + 1 <= length(args)) args[[i + 1]] else ""
      res[[substring(key, 3)]] <- val
      i <- i + 2
    } else {
      i <- i + 1
    }
  }
  res
}

as_int <- function(x, default) {
  if (is.null(x) || x == "") return(default)
  suppressWarnings({ y <- as.integer(x) })
  if (is.na(y)) default else y
}

pick_group_col <- function(meta, user_col) {
  if (!is.null(user_col) && user_col != "" && tolower(user_col) != "auto") {
    if (!user_col %in% colnames(meta)) {
      stop("group_col not found in metadata: ", user_col)
    }
    return(user_col)
  }
  candidates <- c(
    "gene_group", "cell_type_annot", "celltype", "cell_type", "group",
    "major_celltype", "annotation", "annot", "seurat_clusters", "leiden", "louvain"
  )
  for (cn in candidates) {
    if (cn %in% colnames(meta)) return(cn)
  }
  stop("No suitable group column found in Seurat metadata. Please set group_col explicitly.")
}

stratified_sample_index <- function(groups, max_cells, seed) {
  n <- length(groups)
  if (n <= max_cells) return(seq_len(n))
  set.seed(seed)
  dt <- data.table(group = as.character(groups), idx = seq_len(n))
  frac <- max_cells / as.numeric(n)
  sampled <- dt[, {
    n_take <- max(1L, as.integer(round(.N * frac)))
    .SD[sample(.N, n_take)]
  }, by = group]

  if (nrow(sampled) > max_cells) {
    sampled <- sampled[sample(.N, max_cells)]
  } else if (nrow(sampled) < max_cells) {
    chosen <- unique(sampled$idx)
    remain <- setdiff(seq_len(n), chosen)
    add_n <- min(max_cells - nrow(sampled), length(remain))
    if (add_n > 0) {
      sampled <- rbind(sampled, data.table(group = as.character(groups[remain[seq_len(add_n)]]), idx = remain[seq_len(add_n)]))
    }
  }
  sort(unique(sampled$idx))
}

safe_json_write <- function(path, kv) {
  # Keep dependency-light output for downstream summary capture.
  esc <- function(x) {
    x <- gsub("\\\\", "\\\\\\\\", x)
    x <- gsub("\"", "\\\\\"", x)
    x
  }
  lines <- c("{")
  keys <- names(kv)
  for (i in seq_along(keys)) {
    k <- keys[[i]]
    v <- kv[[k]]
    if (is.logical(v)) {
      vv <- ifelse(v, "true", "false")
    } else if (is.numeric(v)) {
      vv <- as.character(v)
    } else {
      vv <- paste0("\"", esc(as.character(v)), "\"")
    }
    comma <- if (i < length(keys)) "," else ""
    lines <- c(lines, paste0("  \"", k, "\": ", vv, comma))
  }
  lines <- c(lines, "}")
  writeLines(lines, con = path, useBytes = TRUE)
}

load_singlecell_obj <- function(input_path, object_name = "") {
  ext <- tolower(tools::file_ext(input_path))
  if (ext == "rds") {
    obj <- readRDS(input_path)
    return(list(obj = obj, source = "rds", object_name = "readRDS"))
  }
  if (!(ext %in% c("rdata", "rda"))) {
    stop("Unsupported file extension: ", ext, ". Supported: .rds, .RData, .rda")
  }

  e <- new.env(parent = emptyenv())
  loaded_names <- load(input_path, envir = e)
  if (length(loaded_names) == 0) {
    stop("No objects were loaded from RData file: ", input_path)
  }

  if (!is.null(object_name) && object_name != "") {
    if (!exists(object_name, envir = e, inherits = FALSE)) {
      stop("rdata_object not found in file: ", object_name)
    }
    obj <- get(object_name, envir = e, inherits = FALSE)
    if (!inherits(obj, "Seurat")) {
      stop("Specified rdata_object is not a Seurat object: ", object_name)
    }
    return(list(obj = obj, source = "rdata", object_name = object_name))
  }

  seurat_names <- loaded_names[vapply(loaded_names, function(nm) inherits(get(nm, envir = e, inherits = FALSE), "Seurat"), logical(1))]
  if (length(seurat_names) == 1) {
    nm <- seurat_names[[1]]
    return(list(obj = get(nm, envir = e, inherits = FALSE), source = "rdata", object_name = nm))
  }
  if (length(seurat_names) > 1) {
    preferred <- seurat_names[tolower(seurat_names) %in% c("seurat", "obj", "object", "sce")]
    if (length(preferred) == 1) {
      nm <- preferred[[1]]
      return(list(obj = get(nm, envir = e, inherits = FALSE), source = "rdata", object_name = nm))
    }
    stop("Multiple Seurat objects found in RData: ", paste(seurat_names, collapse = ", "), ". Please set --rdata-object.")
  }
  stop("No Seurat object found in RData. Loaded objects: ", paste(loaded_names, collapse = ", "))
}

args <- parse_args()
input_r <- ifelse(is.null(args[["input-r"]]) || args[["input-r"]] == "", args[["input-rds"]], args[["input-r"]])
output_dir <- args[["output-dir"]]
group_col_user <- ifelse(is.null(args[["group-col"]]), "auto", args[["group-col"]])
assay_user <- ifelse(is.null(args[["assay"]]), "auto", args[["assay"]])
expr_layer <- ifelse(is.null(args[["expr-layer"]]), "auto", args[["expr-layer"]])
max_cells <- as_int(args[["max-cells"]], 20000)
seed <- as_int(args[["seed"]], 123)
rdata_object <- ifelse(is.null(args[["rdata-object"]]), "", args[["rdata-object"]])

if (is.null(input_r) || input_r == "" || is.null(output_dir)) {
  stop("Usage: Rscript prepare_cellchat_input_from_seurat.R --input-r <seurat.rds|seurat.RData|seurat.rda> --output-dir <prepared_dir> [--rdata-object <object_name>] [--group-col auto|col] [--assay auto|RNA] [--expr-layer auto|data|counts] [--max-cells 20000] [--seed 123]")
}
if (!file.exists(input_r)) stop("Input file not found: ", input_r)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

loaded <- load_singlecell_obj(input_r, rdata_object)
obj <- loaded$obj
if (!inherits(obj, "Seurat")) stop("Input file does not contain a Seurat object.")

meta <- obj[[]]
group_col <- pick_group_col(meta, group_col_user)
meta[[group_col]] <- as.character(meta[[group_col]])
meta[[group_col]][is.na(meta[[group_col]]) | meta[[group_col]] == ""] <- "Unknown"

idx <- stratified_sample_index(meta[[group_col]], max_cells, seed)
cells_use <- rownames(meta)[idx]
meta_use <- meta[cells_use, , drop = FALSE]

assay_use <- if (tolower(assay_user) == "auto" || assay_user == "") DefaultAssay(obj) else assay_user
if (!assay_use %in% Assays(obj)) {
  stop("Assay not found in Seurat object: ", assay_use)
}

slot_try <- if (tolower(expr_layer) == "auto" || expr_layer == "") c("data", "counts") else c(expr_layer)
mat <- NULL
slot_used <- NULL
for (s in slot_try) {
  mat_try <- tryCatch({
    GetAssayData(obj, assay = assay_use, layer = s)
  }, error = function(e) {
    tryCatch(GetAssayData(obj, assay = assay_use, slot = s), error = function(e2) NULL)
  })
  valid_try <- !is.null(mat_try) && nrow(mat_try) > 0 && ncol(mat_try) > 0 && all(cells_use %in% colnames(mat_try))
  if (valid_try) {
    mat <- mat_try
    slot_used <- s
    break
  }
}
if (is.null(mat)) stop("Unable to get assay matrix from Seurat object (tried slots: ", paste(slot_try, collapse = ","), ").")

mat <- mat[, cells_use, drop = FALSE]
if (!inherits(mat, "dgCMatrix")) mat <- as(mat, "dgCMatrix")

# CellChat expects genes x cells
expr_gc <- mat
genes <- rownames(expr_gc)
cells <- colnames(expr_gc)

meta_out <- data.frame(
  cell_id = cells,
  cell_group = as.character(meta_use[cells, group_col]),
  group_col_source = group_col,
  stringsAsFactors = FALSE
)

writeMM(expr_gc, file.path(output_dir, "expr.mtx"))
fwrite(data.frame(V1 = genes), file.path(output_dir, "genes.tsv"), sep = "\t", col.names = FALSE)
fwrite(data.frame(V1 = cells), file.path(output_dir, "cells.tsv"), sep = "\t", col.names = FALSE)
fwrite(meta_out, file.path(output_dir, "meta.tsv"), sep = "\t")

g_all <- as.data.frame(sort(table(meta[[group_col]]), decreasing = TRUE))
colnames(g_all) <- c("cell_group", "n_cells")
g_use <- as.data.frame(sort(table(meta_out$cell_group), decreasing = TRUE))
colnames(g_use) <- c("cell_group", "n_cells")
fwrite(g_all, file.path(output_dir, "group_counts_original.tsv"), sep = "\t")
fwrite(g_use, file.path(output_dir, "group_counts_used.tsv"), sep = "\t")

summary_kv <- list(
  input_r = normalizePath(input_r, winslash = "/", mustWork = TRUE),
  input_format = loaded$source,
  loaded_object_name = loaded$object_name,
  n_cells_original = nrow(meta),
  n_genes_original = nrow(mat),
  n_cells_used = ncol(expr_gc),
  n_genes_used = nrow(expr_gc),
  sampled = nrow(meta) > length(idx),
  max_cells = max_cells,
  group_col = group_col,
  assay = assay_use,
  expr_source = paste0("assay=", assay_use, ",slot=", slot_used),
  seed = seed
)
safe_json_write(file.path(output_dir, "prep_summary.json"), summary_kv)

cat("[OK] Prepared CellChat input from Seurat object file\n")
cat(paste0("{\"n_cells_used\":", ncol(expr_gc), ",\"group_col\":\"", group_col, "\"}\n"))
