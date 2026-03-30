#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(CellChat)
  library(future)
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

read_kv <- function(path) {
  kv <- list()
  if (!file.exists(path)) return(kv)
  lines <- readLines(path, warn = FALSE)
  for (line in lines) {
    line <- sub("[[:space:]]+$", "", line)
    if (line == "" || startsWith(line, "#") || !grepl("=", line, fixed = TRUE)) next
    key <- trimws(sub("=.*$", "", line))
    val <- trimws(sub("^[^=]*=", "", line))
    val <- trimws(sub("#.*$", "", val))
    kv[[key]] <- val
  }
  kv
}

as_int <- function(x, default) {
  if (is.null(x) || x == "") return(default)
  suppressWarnings({ y <- as.integer(x) })
  if (is.na(y)) default else y
}

as_bool <- function(x, default = FALSE) {
  if (is.null(x) || x == "") return(default)
  tolower(x) %in% c("true", "1", "yes", "y")
}

choose_angle <- function(n_labels, max_len, angle_default = 45, angle_dense = 30, dense_thr = 12) {
  if (n_labels >= dense_thr || max_len >= 12) return(angle_dense)
  angle_default
}

save_plot_dual <- function(p, fig_dir, stem, width = 12, height = 8, dpi = 300) {
  ggsave(
    filename = file.path(fig_dir, paste0(stem, ".png")),
    plot = p,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  ggsave(
    filename = file.path(fig_dir, paste0(stem, ".pdf")),
    plot = p,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
}

save_base_dual <- function(fig_dir, stem, plot_fun, width = 10, height = 8, dpi = 300) {
  png(file.path(fig_dir, paste0(stem, ".png")), width = width, height = height, units = "in", res = dpi)
  tryCatch(plot_fun(), finally = dev.off())
  pdf(file.path(fig_dir, paste0(stem, ".pdf")), width = width, height = height)
  tryCatch(plot_fun(), finally = dev.off())
}

save_placeholder_plot <- function(fig_dir, stem, title_txt, body_txt) {
  p <- ggplot() +
    annotate("text", x = 0, y = 0, label = body_txt, size = 5) +
    labs(title = title_txt, x = NULL, y = NULL) +
    theme_void(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5),
      plot.background = element_rect(fill = "white", color = NA)
    )
  save_plot_dual(p, fig_dir, stem, width = 10, height = 5)
}

args <- parse_args()
input_dir <- args[["input-dir"]]
output_dir <- args[["output-dir"]]
fig_dir <- args[["fig-dir"]]
params_file <- args[["params"]]

if (is.null(input_dir) || is.null(output_dir) || is.null(fig_dir)) {
  stop("Usage: Rscript run_cellchat_analysis.R --input-dir <prepared_dir> --output-dir <output_dir> --fig-dir <fig_dir> --params <params_file>")
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- read_kv(params_file)
species <- tolower(ifelse(is.null(cfg$species), "human", cfg$species))
min_cells_per_group <- as_int(cfg$min_cells_per_group, 15)
max_groups_for_plot <- as_int(cfg$max_groups_for_plot, 12)
top_n_edges <- as_int(cfg$top_n_edges, 40)
top_n_lr <- as_int(cfg$top_n_lr, 30)
top_n_pathways <- as_int(cfg$top_n_pathways, 20)
x_angle_default <- as_int(cfg$x_angle_default, 45)
x_angle_dense <- as_int(cfg$x_angle_dense, 30)
dense_label_threshold <- as_int(cfg$dense_label_threshold, 12)
db_subset <- ifelse(is.null(cfg$db_subset) || cfg$db_subset == "", "all", cfg$db_subset)
cellchat_raw_use <- as_bool(cfg$cellchat_raw_use, default = TRUE)

expr_path <- file.path(input_dir, "expr.mtx")
genes_path <- file.path(input_dir, "genes.tsv")
cells_path <- file.path(input_dir, "cells.tsv")
meta_path <- file.path(input_dir, "meta.tsv")
prep_summary_path <- file.path(input_dir, "prep_summary.json")

if (!file.exists(expr_path) || !file.exists(genes_path) || !file.exists(cells_path) || !file.exists(meta_path)) {
  stop("Prepared input files are incomplete in: ", input_dir)
}

cat("[INFO] Loading prepared matrices\n")
expr <- readMM(expr_path)
genes <- fread(genes_path, header = FALSE)$V1
cells <- fread(cells_path, header = FALSE)$V1
meta <- as.data.frame(fread(meta_path))

rownames(expr) <- make.unique(as.character(genes))
colnames(expr) <- as.character(cells)

if (!"cell_id" %in% colnames(meta) || !"cell_group" %in% colnames(meta)) {
  stop("meta.tsv must contain columns: cell_id, cell_group")
}
rownames(meta) <- meta$cell_id
meta <- meta[cells, , drop = FALSE]
meta$cell_group <- as.character(meta$cell_group)

# Keep sufficiently represented groups only.
group_sizes_before <- sort(table(meta$cell_group), decreasing = TRUE)
keep_groups <- names(group_sizes_before[group_sizes_before >= min_cells_per_group])
if (length(keep_groups) < 2) {
  stop("Less than 2 groups with enough cells after filtering; lower min_cells_per_group.")
}

keep_cells <- meta$cell_id[meta$cell_group %in% keep_groups]
expr <- expr[, keep_cells]
meta <- meta[keep_cells, , drop = FALSE]
meta$cell_group <- factor(meta$cell_group)

group_sizes <- sort(table(meta$cell_group), decreasing = TRUE)
group_df <- data.frame(cell_group = names(group_sizes), n_cells = as.integer(group_sizes), stringsAsFactors = FALSE)
fwrite(group_df, file.path(output_dir, "group_sizes.tsv"), sep = "\t")

infer_cellchat <- function(db_key) {
  cat("[INFO] Creating CellChat object\n")
  obj <- createCellChat(object = expr, meta = meta, group.by = "cell_group")
  db <- if (species == "mouse") CellChatDB.mouse else CellChatDB.human
  if (!identical(tolower(db_key), "all")) {
    db <- subsetDB(db, search = db_key)
  }
  obj@DB <- db

  future::plan("sequential")
  cat("[INFO] Running CellChat pipeline with db_subset=", db_key, "\n", sep = "")
  obj <- subsetData(obj)
  obj <- identifyOverExpressedGenes(obj)
  obj <- identifyOverExpressedInteractions(obj)
  obj <- tryCatch({
    computeCommunProb(obj, raw.use = cellchat_raw_use)
  }, error = function(e) {
    if (!cellchat_raw_use) {
      message("[WARN] computeCommunProb failed with raw.use=FALSE, retry with raw.use=TRUE")
      return(computeCommunProb(obj, raw.use = TRUE))
    }
    stop(e)
  })
  obj <- filterCommunication(obj, min.cells = min_cells_per_group)
  obj <- computeCommunProbPathway(obj)
  obj <- aggregateNet(obj)
  obj
}

safe_subset_comm <- function(obj) {
  tryCatch({
    subsetCommunication(obj)
  }, error = function(e) {
    message("[WARN] subsetCommunication returned no significant interactions: ", conditionMessage(e))
    data.frame(source = character(), target = character(), interaction_name = character(), prob = numeric(), stringsAsFactors = FALSE)
  })
}

cellchat <- infer_cellchat(db_subset)
db_subset_used <- db_subset
comm_all <- safe_subset_comm(cellchat)
if (sum(cellchat@net$weight, na.rm = TRUE) <= 0 && tolower(db_subset) != "all") {
  message("[WARN] No communication edges under db_subset='", db_subset, "'. Fallback to db_subset='all'.")
  cellchat <- infer_cellchat("all")
  db_subset_used <- paste0("all (fallback from ", db_subset, ")")
  comm_all <- safe_subset_comm(cellchat)
}

saveRDS(cellchat, file.path(output_dir, "cellchat_result.rds"))

if (is.null(comm_all) || nrow(comm_all) == 0) {
  comm_all <- data.frame(source = character(), target = character(), interaction_name = character(), prob = numeric(), stringsAsFactors = FALSE)
}
fwrite(comm_all, file.path(output_dir, "communication_all.tsv"), sep = "\t")

if (nrow(comm_all) > 0) {
  comm_top <- comm_all %>% arrange(desc(prob)) %>% head(top_n_lr)
} else {
  comm_top <- data.frame(source = character(), target = character(), interaction_name = character(), prob = numeric(), stringsAsFactors = FALSE)
}
fwrite(comm_top, file.path(output_dir, "communication_top.tsv"), sep = "\t")

net_count <- cellchat@net$count
net_weight <- cellchat@net$weight

net_weight_df <- as.data.frame(as.table(net_weight))
colnames(net_weight_df) <- c("source", "target", "weight")
net_weight_df$weight <- as.numeric(net_weight_df$weight)
fwrite(net_weight_df, file.path(output_dir, "network_weight_matrix.tsv"), sep = "\t")

plot_groups <- group_df %>% arrange(desc(n_cells)) %>% head(max_groups_for_plot) %>% pull(cell_group)
plot_groups <- as.character(plot_groups)
plot_net <- net_weight_df %>% filter(source %in% plot_groups, target %in% plot_groups)

angle_main <- choose_angle(
  n_labels = length(plot_groups),
  max_len = ifelse(length(plot_groups) == 0, 0, max(nchar(plot_groups))),
  angle_default = x_angle_default,
  angle_dense = x_angle_dense,
  dense_thr = dense_label_threshold
)

# Figure 1: heatmap (top groups only)
p_heat <- ggplot(plot_net, aes(x = target, y = source, fill = weight)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_gradient(low = "#f7fbff", high = "#08519c") +
  labs(
    title = "CellChat Aggregated Communication Strength (Top Groups)",
    x = "Target Group",
    y = "Source Group",
    fill = "Weight"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = angle_main, hjust = 1, vjust = 1),
    panel.grid = element_blank()
  )
save_plot_dual(p_heat, fig_dir, "network_heatmap_top", width = 10, height = 8)

# Figure 2/3: native CellChat circle plots (as in your reference workflow)
count_mat_plot <- net_count[plot_groups, plot_groups, drop = FALSE]
weight_mat_plot <- net_weight[plot_groups, plot_groups, drop = FALSE]
vertex_w <- as.numeric(group_sizes[plot_groups])

save_base_dual(
  fig_dir = fig_dir,
  stem = "network_circle_count",
  width = 9,
  height = 9,
  plot_fun = function() {
    netVisual_circle(
      count_mat_plot,
      vertex.weight = vertex_w,
      weight.scale = TRUE,
      label.edge = FALSE,
      title.name = "Number of Interactions"
    )
  }
)

save_base_dual(
  fig_dir = fig_dir,
  stem = "network_circle_weight",
  width = 9,
  height = 9,
  plot_fun = function() {
    netVisual_circle(
      weight_mat_plot,
      vertex.weight = vertex_w,
      weight.scale = TRUE,
      label.edge = FALSE,
      title.name = "Interaction Strength"
    )
  }
)

edge_top <- plot_net %>%
  filter(weight > 0) %>%
  arrange(desc(weight)) %>%
  mutate(edge = paste(source, "->", target)) %>%
  head(top_n_edges)
if (nrow(edge_top) == 0) {
  edge_top <- data.frame(source = character(), target = character(), weight = numeric(), edge = character(), stringsAsFactors = FALSE)
}
fwrite(edge_top, file.path(output_dir, "top_edges.tsv"), sep = "\t")

if (nrow(edge_top) > 0) {
  p_edge <- ggplot(edge_top, aes(x = reorder(edge, weight), y = weight)) +
    geom_col(fill = "#1f77b4") +
    labs(
      title = "Top Cell-Cell Communication Edges",
      x = "Cell-Group Pair",
      y = "Communication Weight"
    ) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = angle_main, hjust = 1, vjust = 1))
  save_plot_dual(p_edge, fig_dir, "top_edges_bar", width = 12, height = 6)
} else {
  save_placeholder_plot(fig_dir, "top_edges_bar", "Top Cell-Cell Communication Edges", "No significant communication edges detected")
}

pathway_top <- data.frame(pathway = character(), strength = numeric(), stringsAsFactors = FALSE)
if (!is.null(cellchat@netP$prob) && length(dim(cellchat@netP$prob)) == 3) {
  pw <- apply(cellchat@netP$prob, 3, sum, na.rm = TRUE)
  pathway_top <- data.frame(
    pathway = names(sort(pw, decreasing = TRUE)),
    strength = as.numeric(sort(pw, decreasing = TRUE)),
    stringsAsFactors = FALSE
  ) %>% head(top_n_pathways)
} else if (nrow(comm_all) > 0 && "pathway_name" %in% colnames(comm_all)) {
  pathway_top <- comm_all %>%
    mutate(pathway_name = as.character(pathway_name)) %>%
    filter(!is.na(pathway_name), pathway_name != "") %>%
    group_by(pathway_name) %>%
    summarise(strength = sum(prob, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(strength)) %>%
    transmute(pathway = pathway_name, strength = as.numeric(strength)) %>%
    head(top_n_pathways)
}
fwrite(pathway_top, file.path(output_dir, "pathway_strength_top.tsv"), sep = "\t")

if (nrow(pathway_top) > 0) {
  angle_pw <- choose_angle(
    n_labels = nrow(pathway_top),
    max_len = max(nchar(pathway_top$pathway)),
    angle_default = x_angle_default,
    angle_dense = x_angle_dense,
    dense_thr = dense_label_threshold
  )
  p_pw <- ggplot(pathway_top, aes(x = reorder(pathway, strength), y = strength)) +
    geom_col(fill = "#2ca25f") +
    labs(
      title = "Top Signaling Pathway Strength",
      x = "Pathway",
      y = "Total Strength"
    ) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = angle_pw, hjust = 1, vjust = 1))
  save_plot_dual(p_pw, fig_dir, "top_pathways_bar", width = 12, height = 6)
} else {
  save_placeholder_plot(fig_dir, "top_pathways_bar", "Top Signaling Pathway Strength", "No significant pathways detected")
}

# Figure 4: use native CellChat bubble style when significant LR pairs exist.
if (nrow(comm_top) > 0) {
  source_candidates <- plot_groups[seq_len(min(3, length(plot_groups)))]
  target_candidates <- plot_groups
  bubble_obj <- tryCatch({
    netVisual_bubble(
      cellchat,
      sources.use = source_candidates,
      targets.use = target_candidates,
      remove.isolate = FALSE,
      angle.x = angle_main
    )
  }, error = function(e) {
    message("[WARN] netVisual_bubble failed: ", conditionMessage(e))
    NULL
  })

  if (!is.null(bubble_obj) && inherits(bubble_obj, "ggplot")) {
    bubble_obj <- bubble_obj + labs(title = "Top Ligand-Receptor Communication")
    ok_bubble <- tryCatch({
      save_plot_dual(bubble_obj, fig_dir, "top_lr_bubble", width = 13, height = 7)
      TRUE
    }, error = function(e) {
      message("[WARN] Saving bubble plot failed: ", conditionMessage(e))
      FALSE
    })
    if (!ok_bubble) {
      x_col <- if ("interaction_name_2" %in% colnames(comm_top)) "interaction_name_2" else if ("interaction_name" %in% colnames(comm_top)) "interaction_name" else "pathway_name"
      if (!x_col %in% colnames(comm_top)) {
        comm_top[[x_col]] <- "NA"
      }
      comm_top <- comm_top %>% mutate(pair = paste(source, "->", target))
      angle_lr <- choose_angle(
        n_labels = length(unique(comm_top[[x_col]])),
        max_len = max(nchar(as.character(comm_top[[x_col]]))),
        angle_default = x_angle_default,
        angle_dense = x_angle_dense,
        dense_thr = dense_label_threshold
      )
      p_lr <- ggplot(comm_top, aes_string(x = x_col, y = "pair", size = "prob", color = "prob")) +
        geom_point(alpha = 0.9) +
        scale_color_gradient(low = "#9ecae1", high = "#de2d26") +
        labs(
          title = "Top Ligand-Receptor Communication",
          x = "Ligand-Receptor Pair",
          y = "Cell-Group Pair",
          size = "Probability",
          color = "Probability"
        ) +
        theme_minimal(base_size = 12) +
        theme(axis.text.x = element_text(angle = angle_lr, hjust = 1, vjust = 1))
      save_plot_dual(p_lr, fig_dir, "top_lr_bubble", width = 13, height = 7)
    }
  } else {
    save_placeholder_plot(fig_dir, "top_lr_bubble", "Top Ligand-Receptor Communication", "Bubble plot was not available for current data")
  }
} else {
  save_placeholder_plot(fig_dir, "top_lr_bubble", "Top Ligand-Receptor Communication", "No significant ligand-receptor communication detected")
}

# Chinese summary text (requested by skill requirement).
sent_strength <- sort(rowSums(net_weight), decreasing = TRUE)
recv_strength <- sort(colSums(net_weight), decreasing = TRUE)
top_sender <- if (length(sent_strength) > 0) names(sent_strength)[1] else "NA"
top_receiver <- if (length(recv_strength) > 0) names(recv_strength)[1] else "NA"

prep_note <- ""
if (file.exists(prep_summary_path)) {
  prep_note <- paste(readLines(prep_summary_path, warn = FALSE), collapse = "")
}

summary_lines <- c(
  "CellChat结果说明",
  paste0("分析时间: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("物种数据库: ", ifelse(species == "mouse", "CellChatDB.mouse", "CellChatDB.human")),
  paste0("数据库子集参数: ", db_subset_used),
  paste0("用于分析的细胞总数: ", ncol(expr)),
  paste0("用于分析的细胞群数量: ", length(unique(meta$cell_group))),
  paste0("最强发送细胞群: ", top_sender),
  paste0("最强接收细胞群: ", top_receiver),
  paste0("关键边保留数量(top_n_edges): ", top_n_edges),
  paste0("关键LR保留数量(top_n_lr): ", top_n_lr),
  paste0("关键通路保留数量(top_n_pathways): ", top_n_pathways),
  paste0("X轴标签角度: 常规=", x_angle_default, "度, 密集=", x_angle_dense, "度"),
  "绘图策略: 当信息量较大时仅保留关键通信关系进行展示，图中标签统一为英文。",
  paste0("显著通讯记录数: ", nrow(comm_all)),
  paste0("预处理摘要(JSON): ", prep_note)
)

summary_txt_path <- file.path(output_dir, "result_summary_zh.txt")
writeLines(iconv(summary_lines, from = "UTF-8", to = "UTF-8"), con = summary_txt_path, useBytes = FALSE)

cat("[OK] CellChat analysis completed\n")

