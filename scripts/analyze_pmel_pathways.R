#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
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
  ggsave(file.path(fig_dir, paste0(stem, ".png")), p, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(file.path(fig_dir, paste0(stem, ".pdf")), p, width = width, height = height, dpi = dpi, bg = "white")
}

args <- parse_args()
cellchat_rds <- args[["cellchat-rds"]]
output_dir <- args[["output-dir"]]
fig_dir <- args[["fig-dir"]]
focus_group <- ifelse(is.null(args[["focus-group"]]) || args[["focus-group"]] == "", "PMEL_high", args[["focus-group"]])
pmel_regex <- ifelse(is.null(args[["pmel-regex"]]) || args[["pmel-regex"]] == "", "^PMEL_", args[["pmel-regex"]])
top_n <- as_int(args[["top-n"]], 20)
x_angle_default <- as_int(args[["x-angle-default"]], 45)
x_angle_dense <- as_int(args[["x-angle-dense"]], 30)
dense_label_threshold <- as_int(args[["dense-label-threshold"]], 12)

if (is.null(cellchat_rds) || is.null(output_dir) || is.null(fig_dir)) {
  stop("Usage: Rscript analyze_pmel_pathways.R --cellchat-rds <cellchat_result.rds> --output-dir <output_dir> --fig-dir <fig_dir> [--focus-group PMEL_high] [--pmel-regex ^PMEL_]")
}
if (!file.exists(cellchat_rds)) stop("CellChat rds not found: ", cellchat_rds)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cellchat <- readRDS(cellchat_rds)
comm_all <- tryCatch(subsetCommunication(cellchat), error = function(e) data.frame())
if (nrow(comm_all) == 0) {
  writeLines("No significant communication records found in CellChat object.", file.path(output_dir, "pmel_focus_summary_zh.txt"))
  quit(status = 0)
}

groups <- unique(c(as.character(comm_all$source), as.character(comm_all$target)))
pmel_groups <- groups[grepl(pmel_regex, groups)]
pmel_groups <- sort(unique(pmel_groups))
if (!(focus_group %in% pmel_groups)) {
  writeLines(
    c(
      paste0("未找到焦点分组: ", focus_group),
      paste0("可用PMEL分组: ", paste(pmel_groups, collapse = ", "))
    ),
    file.path(output_dir, "pmel_focus_summary_zh.txt")
  )
  quit(status = 0)
}
other_pmel <- setdiff(pmel_groups, focus_group)
if (length(other_pmel) < 1) {
  writeLines("PMEL分组不足，无法进行PMEL_high与其他PMEL组比较。", file.path(output_dir, "pmel_focus_summary_zh.txt"))
  quit(status = 0)
}

if (!"pathway_name" %in% colnames(comm_all)) {
  comm_all$pathway_name <- NA_character_
}
comm_all$pathway_name <- as.character(comm_all$pathway_name)
comm_all$interaction_label <- if ("interaction_name_2" %in% colnames(comm_all)) as.character(comm_all$interaction_name_2) else as.character(comm_all$interaction_name)

pmel_comm <- comm_all %>%
  filter(source %in% pmel_groups, target %in% pmel_groups) %>%
  filter(!is.na(pathway_name), pathway_name != "")

focus_involved <- pmel_comm %>%
  filter((source == focus_group & target %in% other_pmel) | (target == focus_group & source %in% other_pmel)) %>%
  group_by(pathway_name) %>%
  summarise(focus_prob = sum(prob, na.rm = TRUE), focus_n = n(), .groups = "drop")

other_only <- pmel_comm %>%
  filter(source %in% other_pmel, target %in% other_pmel) %>%
  group_by(pathway_name) %>%
  summarise(other_prob = sum(prob, na.rm = TRUE), other_n = n(), .groups = "drop")

pathway_cmp <- full_join(focus_involved, other_only, by = "pathway_name") %>%
  mutate(
    focus_prob = ifelse(is.na(focus_prob), 0, focus_prob),
    other_prob = ifelse(is.na(other_prob), 0, other_prob),
    focus_n = ifelse(is.na(focus_n), 0, focus_n),
    other_n = ifelse(is.na(other_n), 0, other_n),
    delta_prob = focus_prob - other_prob,
    ratio_focus_other = ifelse(other_prob > 0, focus_prob / other_prob, Inf)
  ) %>%
  arrange(desc(delta_prob), desc(focus_prob))

fwrite(pathway_cmp, file.path(output_dir, "pmel_pathway_focus_vs_other.tsv"), sep = "\t")

oncogenic_patterns <- c(
  "COLLAGEN", "LAMININ", "FN1", "MIF", "CXCL", "CCL", "TGFB", "VEGF", "WNT",
  "NOTCH", "EGF", "FGF", "IL6", "IGF", "PDGF", "MK", "GALECTIN", "SPP1", "APP", "CD99"
)
is_oncogenic <- function(x) {
  xx <- toupper(x)
  any(vapply(oncogenic_patterns, function(p) grepl(p, xx, fixed = TRUE), logical(1)))
}

pathway_cmp$oncogenic_candidate <- vapply(pathway_cmp$pathway_name, is_oncogenic, logical(1))
top_focus <- pathway_cmp %>% filter(focus_prob > 0) %>% arrange(desc(delta_prob), desc(focus_prob))
fwrite(top_focus %>% head(top_n), file.path(output_dir, "pmel_focus_top_candidates.tsv"), sep = "\t")

priority_onco <- top_focus %>% filter(oncogenic_candidate)
selected_pathway <- if (nrow(priority_onco) > 0) as.character(priority_onco$pathway_name[1]) else if (nrow(top_focus) > 0) as.character(top_focus$pathway_name[1]) else ""

plot_cmp <- top_focus %>% head(top_n)
if (nrow(plot_cmp) > 0) {
  angle_pw <- choose_angle(
    n_labels = nrow(plot_cmp),
    max_len = max(nchar(plot_cmp$pathway_name)),
    angle_default = x_angle_default,
    angle_dense = x_angle_dense,
    dense_thr = dense_label_threshold
  )
  p <- ggplot(plot_cmp, aes(x = reorder(pathway_name, delta_prob), y = delta_prob, fill = oncogenic_candidate)) +
    geom_col() +
    coord_flip() +
    scale_fill_manual(values = c("FALSE" = "#6baed6", "TRUE" = "#de2d26"), labels = c("Other", "Pro-cancer/metastasis candidate")) +
    labs(
      title = paste0("PMEL_high vs Other PMEL Groups: Pathway Delta"),
      x = "Pathway",
      y = "Delta Communication Probability (focus - others)",
      fill = "Category"
    ) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = angle_pw, hjust = 1, vjust = 1))
  save_plot_dual(p, fig_dir, "pmel_high_pathway_delta_top", width = 12, height = 8)
}

if (selected_pathway != "") {
  sel_df <- pmel_comm %>%
    filter(pathway_name == selected_pathway) %>%
    mutate(
      pair = paste(source, "->", target),
      lr = ifelse(is.na(interaction_label) | interaction_label == "", pathway_name, interaction_label)
    ) %>%
    arrange(desc(prob))
  fwrite(sel_df, file.path(output_dir, paste0("pmel_selected_pathway_", selected_pathway, "_records.tsv")), sep = "\t")

  if (nrow(sel_df) > 0) {
    angle_lr <- choose_angle(
      n_labels = length(unique(sel_df$lr)),
      max_len = max(nchar(sel_df$lr)),
      angle_default = x_angle_default,
      angle_dense = x_angle_dense,
      dense_thr = dense_label_threshold
    )
    p_bubble <- ggplot(sel_df, aes(x = lr, y = pair, size = prob, color = prob)) +
      geom_point(alpha = 0.9) +
      scale_color_gradient(low = "#9ecae1", high = "#de2d26") +
      labs(
        title = paste0("Selected Pathway in PMEL Groups: ", selected_pathway),
        x = "Ligand-Receptor Pair",
        y = "Cell-Group Pair",
        size = "Probability",
        color = "Probability"
      ) +
      theme_minimal(base_size = 12) +
      theme(axis.text.x = element_text(angle = angle_lr, hjust = 1, vjust = 1))
    save_plot_dual(p_bubble, fig_dir, "pmel_selected_pathway_bubble", width = 13, height = 8)

    heat_df <- sel_df %>%
      group_by(source, target) %>%
      summarise(weight = sum(prob, na.rm = TRUE), .groups = "drop")
    p_heat <- ggplot(heat_df, aes(x = target, y = source, fill = weight)) +
      geom_tile(color = "white", linewidth = 0.2) +
      scale_fill_gradient(low = "#f7fbff", high = "#08519c") +
      labs(
        title = paste0("Selected Pathway Aggregated Strength: ", selected_pathway),
        x = "Target Group",
        y = "Source Group",
        fill = "Weight"
      ) +
      theme_minimal(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), panel.grid = element_blank())
    save_plot_dual(p_heat, fig_dir, "pmel_selected_pathway_heatmap", width = 10, height = 8)
  }
}

summary_lines <- c(
  "PMEL_high通路差异分析结果说明",
  paste0("分析时间: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("焦点分组: ", focus_group),
  paste0("比较分组: ", paste(other_pmel, collapse = ", ")),
  paste0("PMEL组内显著通讯记录数: ", nrow(pmel_comm)),
  paste0("候选通路数: ", nrow(top_focus)),
  paste0("优先促癌/促转移候选通路: ", ifelse(selected_pathway == "", "未检出", selected_pathway)),
  paste0("判定规则: 优先选择PMEL_high相对其它PMEL组delta_prob更高，且属于促癌/促转移候选关键词集合。")
)
writeLines(summary_lines, con = file.path(output_dir, "pmel_focus_summary_zh.txt"), useBytes = TRUE)

cat("[OK] PMEL pathway focus analysis completed\n")
