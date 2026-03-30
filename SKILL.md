---
name: cellchat
description: Run single-cell CellChat communication analysis and focused visualization from h5ad data, Seurat .rds/.RData/.rda single-cell objects, or an existing CellChat .rds object in an isolated Linux (WSL) environment. Use when Codex needs to infer cell-cell communication, automatically downsample large datasets (for example above 20000 cells), render key communication plots with tilted x-axis labels (30 or 45 degrees), and export a Chinese txt summary plus reproducible outputs.
---

# CellChat

## Overview

Execute a reproducible CellChat workflow for scRNA-seq `h5ad` input, `Seurat .rds/.RData/.rda` single-cell object input, or render focused plots directly from an existing CellChat `.rds` object.
Use Linux/WSL. By default, this skill keeps its runtime under `<skill_root>/_runtime/`, so it can be cloned and used from any path. Override the runtime paths in the params file only when you need a shared cache or a different disk.

## Required Inputs

- `input_h5ad`: Input `.h5ad` file for full analysis mode.
- `input_seurat_rds`: Input Seurat `.rds` object for full analysis mode.
- `input_seurat_rdata`: Input `.RData/.rda` file containing a Seurat object for full analysis mode.
- `cellchat_rds`: Existing CellChat object `.rds` for plot-only mode.
- `output_dir`: Directory for intermediate and tabular outputs.
- `fig_dir`: Directory for figures.
- `params_txt` (recommended): Parameter file based on `references/cellchat_params.txt`.
- Provide exactly one input mode: `input_h5ad` or `input_seurat_rds` or `input_seurat_rdata` or `cellchat_rds`.

## Runtime Environment Declaration

- Always run inside the env declared by `runtime_env_prefix` in `params_txt`.
- Default env:
`<skill_root>/_runtime/skill-envs/cellchat`
- Do not run this skill from base/global env.

## First-Use Setup Option

This skill provides setup choice through `--setup yes|no|auto` in `scripts/run_cellchat_in_env.sh`.

- `yes`: Force setup/update env and packages.
- `no`: Skip setup and require existing valid env.
- `auto` (default): Detect env + required packages; setup only if missing.

If env and required packages (`CellChat`, `anndata`, etc.) are already available, setup is skipped.

## Run Workflow

1. Define the skill root in WSL:
```bash
SKILL_ROOT=/absolute/path/to/cellchat-skill
```
2. (Optional) first-time one-click preparation:
```bash
wsl -e bash -lc "bash '${SKILL_ROOT}/scripts/setup_linux_env.sh' --params '${SKILL_ROOT}/references/linux_env_params.txt'"
```
3. Copy and edit params:
`references/cellchat_params.txt`
4. Run full pipeline:
```bash
wsl -e bash -lc "bash '${SKILL_ROOT}/scripts/run_cellchat_in_env.sh' \
  --input /mnt/d/xunicpan/skll1test/data/processed_annotated.h5ad \
  --output /mnt/d/xunicpan/skll1test/output \
  --fig /mnt/d/xunicpan/skll1test/fig \
  --params '${SKILL_ROOT}/references/cellchat_params.txt' \
  --setup auto"
```
5. Run full pipeline from Seurat object:
```bash
wsl -e bash -lc "bash '${SKILL_ROOT}/scripts/run_cellchat_in_env.sh' \
  --input-seurat-rds /mnt/d/xunicpan/xls副本/xlscc/sc/v5PMEL分组.RDS \
  --output /mnt/d/xunicpan/xls副本/xlscc/process \
  --fig /mnt/d/xunicpan/xls副本/xlscc/fig \
  --params '${SKILL_ROOT}/references/cellchat_params.txt' \
  --setup auto"
```
6. Run full pipeline from `.RData/.rda` Seurat object file:
```bash
wsl -e bash -lc "bash '${SKILL_ROOT}/scripts/run_cellchat_in_env.sh' \
  --input-seurat-rdata /mnt/d/xunicpan/project/sc/seurat_objects.RData \
  --output /mnt/d/xunicpan/project/output \
  --fig /mnt/d/xunicpan/project/fig \
  --params '${SKILL_ROOT}/references/cellchat_params.txt' \
  --setup auto"
```
If `.RData/.rda` contains multiple Seurat objects, set `seurat_rdata_object` in params to choose one.
7. Plot only from an existing CellChat object:
```bash
wsl -e bash -lc "bash '${SKILL_ROOT}/scripts/run_cellchat_in_env.sh' \
  --cellchat-rds /mnt/d/xunicpan/skll1test/data/cellchat_object.rds \
  --output /mnt/d/xunicpan/skll1test/output \
  --fig /mnt/d/xunicpan/skll1test/fig \
  --params '${SKILL_ROOT}/references/cellchat_params.txt' \
  --setup auto"
```

## Analysis Behavior

1. If `cellchat_rds` is provided, skip inference and render focused plots directly from the existing CellChat object.
2. Otherwise, load `h5ad` or `Seurat .rds/.RData/.rda`, detect annotation column (or use configured group column), and prepare matrix/metadata.
3. If cells > `max_cells` (default `20000`), perform reproducible stratified downsampling.
4. Export prepared matrix/metadata into `output/prepared/`.
5. Run CellChat communication inference by species database.
6. Keep only key information for heavy plots:
- Top groups by cell count for plotting (`max_groups_for_plot`)
- Top communication edges (`top_n_edges`)
- Top ligand-receptor records (`top_n_lr`)
- Top pathways (`top_n_pathways`)
7. Use CellChat-native plot styles (for example circle and bubble) when available.
8. Use English titles and axis labels in all figures for SCI manuscript usage.
9. Use x-axis tilted labels at `45` or `30` degrees (auto selection).
10. Write Chinese summary txt after run.
11. If any processed object is saved as `.h5ad`, always save a companion `.rds` with the same base name in the same folder.
12. If PMEL focus analysis is enabled, compare `PMEL_high` with other PMEL groups and generate focused pathway outputs.

## Outputs

- `output/prepared/*`: Prepared matrix/metadata and sampling report.
- `output/cellchat_result.rds`: Full CellChat object.
- `output/communication_all.tsv`: All inferred communications.
- `output/communication_top.tsv`: Key communication subset.
- `output/network_weight_matrix.tsv`: Aggregated communication matrix.
- `output/group_sizes.tsv`: Cell counts per group used in analysis.
- `output/pathway_strength_top.tsv`: Top pathway strengths.
- `output/result_summary_zh.txt`: Chinese summary text.
- `output/pmel_pathway_focus_vs_other.tsv`: PMEL_high vs other PMEL groups pathway delta table.
- `output/pmel_focus_top_candidates.tsv`: Top PMEL-focused pathway candidates.
- `output/pmel_focus_summary_zh.txt`: Chinese summary for PMEL focus.
- Any `.h5ad` output must include a paired `.rds` file with the same base name in the same directory.
- `fig/network_circle_count.png|pdf`
- `fig/network_circle_weight.png|pdf`
- `fig/network_heatmap_top.png|pdf`
- `fig/top_edges_bar.png|pdf`
- `fig/top_lr_bubble.png|pdf`
- `fig/top_pathways_bar.png|pdf`
- `fig/pmel_high_pathway_delta_top.png|pdf`
- `fig/pmel_selected_pathway_bubble.png|pdf`
- `fig/pmel_selected_pathway_heatmap.png|pdf`

## Key Parameters

Adjust these in `references/cellchat_params.txt`:
- Runtime env paths: `runtime_*`
- Sampling: `max_cells`, `random_seed`
- Group selection: `group_col`, `min_cells_per_group`
- Seurat input: `seurat_assay`, `expr_layer`, `seurat_rdata_object`
- Communication probability mode: `cellchat_raw_use` (default `true`)
- Database scope: `db_subset` (default `all`; if a restricted subset yields zero network, script auto-fallbacks to `all`)
- Visualization focus: `max_groups_for_plot`, `top_n_edges`, `top_n_lr`, `top_n_pathways`
- Axis angle controls: `x_angle_default`, `x_angle_dense`, `dense_label_threshold`
- PMEL focus: `pmel_focus_analysis`, `pmel_focus_group`, `pmel_group_regex`

## Dependencies

- Python: `anndata`, `numpy`, `pandas`, `scipy`.
- R: `CellChat`, `Matrix`, `data.table`, `ggplot2`, `dplyr`, `future`, `future.apply`, `NMF`, `circlize`, `ComplexHeatmap`, `ggalluvial`.
- For Seurat object input: `SeuratObject`.

## Resource Files

- `scripts/setup_linux_env.sh`: Create/update an isolated Linux env under the skill runtime directory by default.
- `scripts/install_r_packages.R`: Install/check required R packages including CellChat.
- `scripts/prepare_cellchat_input.py`: Read h5ad and prepare matrix/metadata, with downsampling.
- `scripts/prepare_cellchat_input_from_seurat.R`: Read Seurat `.rds` or `.RData/.rda` and prepare matrix/metadata, with downsampling.
- `scripts/run_cellchat_analysis.R`: Run CellChat inference and generate focused figures.
- `scripts/plot_cellchat_from_rds.R`: Generate focused figures directly from an existing CellChat `.rds`.
- `scripts/analyze_pmel_pathways.R`: PMEL_high vs other PMEL groups pathway-difference analysis and focused plotting.
- `scripts/run_cellchat_in_env.sh`: One entrypoint for setup check + full run.
- `references/environment-linux.yml`: Conda env spec.
- `references/r_packages.txt`: R package checklist.
- `references/linux_env_params.txt`: Environment path config.
- `references/cellchat_params.txt`: Main analysis/plot parameter template.
- `references/firstnote.txt`: First-use command checklist.


