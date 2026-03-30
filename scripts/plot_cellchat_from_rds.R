#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(CellChat)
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
  if (is.null(path) || path == "" || !file.exists(path)) return(kv)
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

safe_subset_comm <- function(obj) {
  tryCatch({
    subsetCommunication(obj)
  }, error = function(e) {
    message("[WARN] subsetCommunication returned no significant interactions: ", conditionMessage(e))
    data.frame(source = character(), target = character(), interaction_name = character(), prob = numeric(), stringsAsFactors = FALSE)
  })
}

args <- parse_args()
cellchat_rds <- args[["cellchat-rds"]]
output_dir <- args[["output-dir"]]
fig_dir <- args[["fig-dir"]]
params_file <- args[["params"]]

if (is.null(cellchat_rds) || is.null(output_dir) || is.null(fig_dir)) {
  stop("Usage: Rscript plot_cellchat_from_rds.R --cellchat-rds <cellchat_object.rds> --output-dir <output_dir> --fig-dir <fig_dir> --params <params_file>")
}
if (!file.exists(cellchat_rds)) {
  stop("CellChat rds not found: ", cellchat_rds)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- read_kv(params_file)
max_groups_for_plot <- as_int(cfg$max_groups_for_plot, 12)
top_n_edges <- as_int(cfg$top_n_edges, 40)
top_n_lr <- as_int(cfg$top_n_lr, 30)
top_n_pathways <- as_int(cfg$top_n_pathways, 20)
x_angle_default <- as_int(cfg$x_angle_default, 45)
x_angle_dense <- as_int(cfg$x_angle_dense, 30)
dense_label_threshold <- as_int(cfg$dense_label_threshold, 12)
db_subset <- ifelse(is.null(cfg$db_subset) || cfg$db_subset == "", "unknown", cfg$db_subset)

cat("[INFO] Loading CellChat object from rds\n")
cellchat <- readRDS(cellchat_rds)
if (!inherits(cellchat, "CellChat")) {
  stop("Input rds is not a CellChat object.")
}

idents <- as.character(cellchat@idents)
if (is.null(names(cellchat@idents))) {
  cell_ids <- paste0("cell_", seq_along(idents))
} else {
  cell_ids <- names(cellchat@idents)
}
meta <- data.frame(cell_id = cell_ids, cell_group = idents, stringsAsFactors = FALSE)

group_sizes <- sort(table(meta$cell_group), decreasing = TRUE)
group_df <- data.frame(cell_group = names(group_sizes), n_cells = as.integer(group_sizes), stringsAsFactors = FALSE)
fwrite(group_df, file.path(output_dir, "group_sizes.tsv"), sep = "\t")

saveRDS(cellchat, file.path(output_dir, "cellchat_result.rds"))

comm_all <- safe_subset_comm(cellchat)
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

if (is.null(cellchat@net$count) || is.null(cellchat@net$weight)) {
  stop("CellChat object does not contain net$count/net$weight. Please rerun inference first.")
}
net_count <- cellchat@net$count
net_weight <- cellchat@net$weight

net_weight_df <- as.data.frame(as.table(net_weight))
colnames(net_weight_df) <- c("source", "target", "weight")
net_weight_df$weight <- as.numeric(net_weight_df$weight)
fwrite(net_weight_df, file.path(output_dir, "network_weight_matrix.tsv"), sep = "\t")

plot_groups <- group_df %>% arrange(desc(n_cells)) %>% head(max_groups_for_plot) %>% pull(cell_group)
plot_groups <- as.character(plot_groups)
if (length(plot_groups) < 2) {
  stop("Less than 2 cell groups found in CellChat object.")
}

plot_net <- net_weight_df %>% filter(source %in% plot_groups, target %in% plot_groups)
if (nrow(plot_net) == 0) {
  plot_net <- expand.grid(source = plot_groups, target = plot_groups, stringsAsFactors = FALSE)
  plot_net$weight <- 0
}

angle_main <- choose_angle(
  n_labels = length(plot_groups),
  max_len = ifelse(length(plot_groups) == 0, 0, max(nchar(plot_groups))),
  angle_default = x_angle_default,
  angle_dense = x_angle_dense,
  dense_thr = dense_label_threshold
)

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

sent_strength <- sort(rowSums(net_weight), decreasing = TRUE)
recv_strength <- sort(colSums(net_weight), decreasing = TRUE)
top_sender <- if (length(sent_strength) > 0) names(sent_strength)[1] else "NA"
top_receiver <- if (length(recv_strength) > 0) names(recv_strength)[1] else "NA"

summary_lines <- c(
  "CellChat结果说明",
  paste0("分析时间: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("输入对象: ", basename(cellchat_rds)),
  paste0("细胞总数: ", nrow(meta)),
  paste0("细胞群数量: ", length(unique(meta$cell_group))),
  paste0("数据库子集参数: ", db_subset),
  paste0("显著通讯记录数: ", nrow(comm_all)),
  paste0("非零通路数量: ", nrow(pathway_top)),
  paste0("最强发送群: ", top_sender),
  paste0("最强接收群: ", top_receiver),
  paste0("关键边保留数量(top_n_edges): ", top_n_edges),
  paste0("关键LR保留数量(top_n_lr): ", top_n_lr),
  paste0("关键通路保留数量(top_n_pathways): ", top_n_pathways),
  paste0("X轴标签角度: 常规=", x_angle_default, "度, 密集=", x_angle_dense, "度"),
  "图形策略: 当信息量大时仅保留关键结果绘图, 图中标签统一英文."
)
writeLines(iconv(summary_lines, from = "UTF-8", to = "UTF-8"), con = file.path(output_dir, "result_summary_zh.txt"), useBytes = FALSE)

cat("[OK] Plotting from CellChat rds completed\n")
