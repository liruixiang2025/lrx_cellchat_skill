#!/usr/bin/env python
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite


GROUP_COL_CANDIDATES = [
    "cell_type_annot",
    "celltype",
    "cell_type",
    "major_celltype",
    "celltype_major",
    "annotation",
    "annot",
    "seurat_clusters",
    "leiden",
    "louvain",
]


def parse_args():
    p = argparse.ArgumentParser(description="Prepare CellChat input from h5ad")
    p.add_argument("--input-h5ad", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--group-col", default="auto")
    p.add_argument("--expr-layer", default="auto")
    p.add_argument("--max-cells", type=int, default=20000)
    p.add_argument("--seed", type=int, default=123)
    return p.parse_args()


def pick_group_col(obs: pd.DataFrame, user_group_col: str) -> str:
    if user_group_col != "auto":
        if user_group_col not in obs.columns:
            raise ValueError(f"group_col not found in obs: {user_group_col}")
        return user_group_col
    for col in GROUP_COL_CANDIDATES:
        if col in obs.columns:
            return col
    raise ValueError(
        "No suitable group column found. Please set --group-col explicitly."
    )


def pick_matrix(adata: ad.AnnData, expr_layer: str):
    if expr_layer != "auto":
        if expr_layer == "X":
            return adata.X, "X"
        if expr_layer == "raw" and adata.raw is not None:
            return adata.raw.X, "raw.X"
        if expr_layer in adata.layers:
            return adata.layers[expr_layer], f"layers.{expr_layer}"
        raise ValueError(f"expr_layer not found: {expr_layer}")

    # Keep default behavior simple and deterministic: prefer X.
    return adata.X, "X"


def stratified_sample_index(groups: pd.Series, max_cells: int, seed: int) -> np.ndarray:
    n = len(groups)
    if n <= max_cells:
        return np.arange(n)

    rng = np.random.default_rng(seed)
    tmp = pd.DataFrame({"group": groups.astype(str).values, "idx": np.arange(n)})
    frac = max_cells / float(n)
    sampled_parts = []
    for _, df in tmp.groupby("group", sort=False):
        n_take = max(1, int(round(len(df) * frac)))
        sampled_parts.append(df.sample(n=n_take, random_state=seed))
    sampled = pd.concat(sampled_parts, axis=0, ignore_index=True)

    if len(sampled) > max_cells:
        sampled = sampled.sample(n=max_cells, random_state=seed)
    elif len(sampled) < max_cells:
        chosen = set(sampled["idx"].tolist())
        remaining = np.array([i for i in range(n) if i not in chosen], dtype=int)
        add_n = min(max_cells - len(sampled), len(remaining))
        if add_n > 0:
            add_idx = rng.choice(remaining, size=add_n, replace=False)
            sampled = pd.concat([sampled, tmp[tmp["idx"].isin(add_idx)]], axis=0, ignore_index=True)

    sampled = sampled.drop_duplicates(subset=["idx"])
    if len(sampled) > max_cells:
        sampled = sampled.sample(n=max_cells, random_state=seed)
    return np.sort(sampled["idx"].to_numpy(dtype=int))


def main():
    args = parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.input_h5ad)
    adata.var_names_make_unique()

    group_col = pick_group_col(adata.obs, args.group_col)
    meta_all = adata.obs.copy()
    meta_all[group_col] = meta_all[group_col].astype(str).fillna("Unknown")

    sample_idx = stratified_sample_index(meta_all[group_col], args.max_cells, args.seed)
    sampled = len(sample_idx) < adata.n_obs
    adata_sub = adata[sample_idx].copy()
    meta = adata_sub.obs.copy()
    meta[group_col] = meta[group_col].astype(str).fillna("Unknown")

    expr, expr_source = pick_matrix(adata_sub, args.expr_layer)
    if sparse.issparse(expr):
        expr = expr.tocsr()
    else:
        expr = sparse.csr_matrix(np.asarray(expr))

    # CellChat expects genes x cells.
    expr_gc = expr.transpose().tocsr()

    genes = pd.Series(adata_sub.var_names.astype(str))
    cells = pd.Series(adata_sub.obs_names.astype(str))

    meta_out = pd.DataFrame(
        {
            "cell_id": cells.values,
            "cell_group": meta[group_col].values,
            "group_col_source": group_col,
        }
    )

    mmwrite(str(outdir / "expr.mtx"), expr_gc)
    genes.to_csv(outdir / "genes.tsv", sep="\t", index=False, header=False)
    cells.to_csv(outdir / "cells.tsv", sep="\t", index=False, header=False)
    meta_out.to_csv(outdir / "meta.tsv", sep="\t", index=False)

    g_all = (
        meta_all[group_col]
        .astype(str)
        .value_counts(dropna=False)
        .rename_axis("cell_group")
        .reset_index(name="n_cells")
    )
    g_use = (
        meta_out["cell_group"]
        .astype(str)
        .value_counts(dropna=False)
        .rename_axis("cell_group")
        .reset_index(name="n_cells")
    )
    g_all.to_csv(outdir / "group_counts_original.tsv", sep="\t", index=False)
    g_use.to_csv(outdir / "group_counts_used.tsv", sep="\t", index=False)

    summary = {
        "input_h5ad": str(Path(args.input_h5ad).resolve()),
        "n_cells_original": int(adata.n_obs),
        "n_genes_original": int(adata.n_vars),
        "n_cells_used": int(adata_sub.n_obs),
        "n_genes_used": int(adata_sub.n_vars),
        "sampled": bool(sampled),
        "max_cells": int(args.max_cells),
        "group_col": group_col,
        "expr_source": expr_source,
        "seed": int(args.seed),
    }
    with open(outdir / "prep_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    print("[OK] Prepared CellChat input")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
