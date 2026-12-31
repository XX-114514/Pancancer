"""Compute sample-level pseudobulk and decoupler activity scores (PROGENy, CytoSig, DoRothEA)
for Atlas31 L4 v1.4 (1,084 units, 16,048 HGNC identity-layer genes).
Respects G-20 (single-thread BLAS), G-32/G-33 (HGNC identity space + measurement mask), G-05 (string IDs).
"""
import gzip
import io
import json
import os
from pathlib import Path

import decoupler as dc
import numpy as np
import pandas as pd
import requests

BASE = Path("/data4/01.projects/USER002/01.xiongxin/atlas31_v14_downstream_20261222")
OUT = Path("/data4/01.projects/USER002/01.xiongxin/Pan-cancer/python/PanCancer/Project_v5/runs/20261231_atlas31_13cm_fig4_panels_v1")
OUT.mkdir(parents=True, exist_ok=True)

print("1. Loading mofa_input pseudobulk (16,048 HGNC genes)...", flush=True)
coldata = pd.read_csv(BASE / "mofa_input/coldata.tsv", sep="\t", dtype={"donor_id": str, "col": str})
genes = pd.read_csv(BASE / "mofa_input/genes.tsv", sep="\t", header=None)[0].astype(str).values
npz = np.load(BASE / "mofa_input/aggregate.npz", allow_pickle=True)
counts = npz["counts"]  # (6620, 16048) int32
mask = npz["mask"]      # (6620, 16048) bool
assert counts.shape == (len(coldata), len(genes)), f"Shape mismatch: {counts.shape}"

unit_meta = pd.read_csv(BASE / "cluster/unit_meta.tsv", sep="\t", dtype=str)
target_units = unit_meta["unit"].tolist()
print(f"   Coldata cols={len(coldata)}, unique donor_ids={coldata['donor_id'].nunique()}, target_units={len(target_units)}", flush=True)

# Aggregate raw UMI counts per unit across all lineage views
unit_to_idx = {u: i for i, u in enumerate(target_units)}
unit_counts = np.zeros((len(target_units), len(genes)), dtype=np.float64)
unit_measured = np.zeros((len(target_units), len(genes)), dtype=bool)
unit_cells = np.zeros(len(target_units), dtype=np.int64)

for row_i, (u, n_cells) in enumerate(zip(coldata["donor_id"].values, coldata["cell_counts"].values)):
    ui = unit_to_idx.get(u)
    if ui is not None:
        unit_counts[ui] += counts[row_i]
        unit_measured[ui] |= mask[row_i]
        unit_cells[ui] += int(n_cells)

has_counts = unit_counts.sum(axis=1) > 0
print(f"   Units with pseudobulk counts: {has_counts.sum()} / {len(target_units)}, min UMI={unit_counts[has_counts].sum(1).min():.0f}", flush=True)

# Normalize to log1p(CP10K) per unit (using only measured genes for library size)
lib_size = (unit_counts * unit_measured).sum(axis=1, keepdims=True)
cp10k = np.divide(unit_counts, lib_size, out=np.zeros_like(unit_counts), where=lib_size > 0) * 1e4
log_expr = np.log1p(cp10k)

# Mask unmeasured genes as NaN (G-33), then z-score per gene across measured units, fill unmeasured NaN with 0 for linear model
log_expr_masked = np.where(unit_measured, log_expr, np.nan)
gene_mean = np.nanmean(log_expr_masked[has_counts], axis=0, keepdims=True)
gene_std = np.nanstd(log_expr_masked[has_counts], axis=0, keepdims=True)
valid_gene = (np.isfinite(gene_std[0])) & (gene_std[0] > 1e-8) & (unit_measured[has_counts].mean(axis=0) >= 0.80)
print(f"   Valid genes (>=80% measured & nonzero std): {valid_gene.sum()} / {len(genes)}", flush=True)

z_expr = (log_expr_masked[has_counts][:, valid_gene] - gene_mean[:, valid_gene]) / gene_std[:, valid_gene]
z_expr = np.nan_to_num(z_expr, nan=0.0)
valid_units = [u for u, ok in zip(target_units, has_counts) if ok]
valid_genes = genes[valid_gene]

mat = pd.DataFrame(z_expr, index=valid_units, columns=valid_genes)
print(f"   Prepared expression matrix for decoupler: {mat.shape}", flush=True)

summary = {
    "n_units": int(mat.shape[0]),
    "n_genes": int(mat.shape[1]),
    "min_unit_cells": int(unit_cells[has_counts].min()),
    "median_unit_cells": float(np.median(unit_cells[has_counts])),
}

# Helper to download CytoSig from GitHub (official data2intelligence/CytoSig signature.centroid)
def load_cytosig():
    # First check OmniPath resources just in case
    try:
        res_df = dc.op.show_resources()
        cyto_matches = [n for n in res_df["name"].astype(str) if "cytosig" in n.lower()]
        print(f"   OmniPath CytoSig matches: {cyto_matches}", flush=True)
        if cyto_matches:
            net = dc.op.resource(cyto_matches[0], organism="human")
            print(f"   Loaded from OmniPath {cyto_matches[0]}: {net.shape}, cols={net.columns.tolist()}", flush=True)
            return net, f"OmniPath:{cyto_matches[0]}"
    except Exception as e:
        print(f"   OmniPath resource check note: {e}", flush=True)

    # Fallback: official CytoSig signature matrix (Jiang et al., Nature Methods 2021)
    urls = [
        "https://raw.githubusercontent.com/data2intelligence/CytoSig/master/CytoSig/signature.centroid",
        "https://raw.githubusercontent.com/data2intelligence/CytoSig/main/CytoSig/signature.centroid",
    ]
    for url in urls:
        try:
            print(f"   Downloading CytoSig signature.centroid from {url}...", flush=True)
            r = requests.get(url, timeout=30)
            r.raise_for_status()
            sig = pd.read_csv(io.BytesIO(r.content), sep="\t", index_col=0)
            print(f"   Downloaded CytoSig centroid: {sig.shape}", flush=True)
            # Convert wide (genes x cytokines) to long (source, target, weight)
            # Keep top 500 |weight| targets per cytokine or all non-zero
            long_parts = []
            for cyto in sig.columns:
                s = sig[cyto].dropna()
                s = s[s != 0]
                # Keep top 500 by |weight| for clean, fast, comparable ULM/MLM
                top_s = s.reindex(s.abs().sort_values(ascending=False).index[:500])
                long_parts.append(pd.DataFrame({
                    "source": cyto,
                    "target": top_s.index.astype(str),
                    "weight": top_s.values.astype(float),
                }))
            net = pd.concat(long_parts, ignore_index=True)
            return net, url
        except Exception as e:
            print(f"   Failed {url}: {e}", flush=True)
    raise RuntimeError("Could not download CytoSig signature matrix")

# 2. PROGENy (14 pathways) via MLM (reuse if already computed)
prog_out = OUT / "progeny_activity.tsv"
if prog_out.exists() and (OUT / "prior_progeny.tsv").exists():
    print("2. Reusing existing PROGENy activity matrix...", flush=True)
    prog_act = pd.read_csv(prog_out, sep="\t", index_col=0)
    progeny_net = pd.read_csv(OUT / "prior_progeny.tsv", sep="\t")
else:
    print("2. Fetching PROGENy (top 500 per pathway) and running MLM...", flush=True)
    progeny_net = dc.op.progeny(organism="human", top=500)
    progeny_net.to_csv(OUT / "prior_progeny.tsv", sep="\t", index=False)
    prog_act, prog_pval = dc.mt.mlm(data=mat, net=progeny_net, tmin=5, verbose=True)
    prog_act.to_csv(prog_out, sep="\t", index_label="unit")
summary["progeny"] = {
    "n_features": int(prog_act.shape[1]),
    "n_net_edges": int(len(progeny_net)),
    "n_overlap_genes": int(progeny_net["target"].isin(mat.columns).sum()),
    "method": "mlm",
}
print(f"   PROGENy ready: {prog_act.shape}", flush=True)

# 3. CytoSig via ULM (reuse downloaded OmniPath CytoSig file & map columns properly)
print("3. Formatting OmniPath CytoSig and running ULM...", flush=True)
cyto_raw_path = OUT / "prior_cytosig.tsv"
if cyto_raw_path.exists():
    cyto_raw = pd.read_csv(cyto_raw_path, sep="\t")
    cyto_src = "OmniPath:CytoSig (cached)"
else:
    cyto_raw, cyto_src = load_cytosig()
    cyto_raw.to_csv(cyto_raw_path, sep="\t", index=False)

if {"cytokine_genesymbol", "target_genesymbol", "score"}.issubset(cyto_raw.columns):
    cytosig_net = cyto_raw[["cytokine_genesymbol", "target_genesymbol", "score"]].rename(
        columns={"cytokine_genesymbol": "source", "target_genesymbol": "target", "score": "weight"}
    )
elif {"source", "target", "weight"}.issubset(cyto_raw.columns):
    cytosig_net = cyto_raw[["source", "target", "weight"]].copy()
else:
    raise ValueError(f"Unexpected CytoSig columns: {cyto_raw.columns.tolist()}")

cytosig_net["source"] = cytosig_net["source"].astype(str)
cytosig_net["target"] = cytosig_net["target"].astype(str)
cytosig_net["weight"] = pd.to_numeric(cytosig_net["weight"], errors="coerce")
cytosig_net = cytosig_net.dropna(subset=["source", "target", "weight"])
cytosig_net = cytosig_net.groupby(["source", "target"], as_index=False)["weight"].mean()
cytosig_net.to_csv(OUT / "prior_cytosig_clean.tsv", sep="\t", index=False)
print(f"   Clean CytoSig net: {cytosig_net.shape}, cytokines={cytosig_net['source'].nunique()}", flush=True)

cyto_act, cyto_pval = dc.mt.ulm(data=mat, net=cytosig_net, tmin=5, verbose=True)
cyto_act.to_csv(OUT / "cytosig_activity.tsv", sep="\t", index_label="unit")
summary["cytosig"] = {
    "source": cyto_src,
    "n_features": int(cyto_act.shape[1]),
    "n_net_edges": int(len(cytosig_net)),
    "n_overlap_genes": int(cytosig_net["target"].isin(mat.columns).sum()),
    "method": "ulm",
}
print(f"   CytoSig done: {cyto_act.shape}", flush=True)

# 4. DoRothEA (levels A, B, C) via ULM
print("4. Fetching DoRothEA (levels A, B, C) and running ULM...", flush=True)
dorothea_net = dc.op.dorothea(organism="human", levels=["A", "B", "C"])
dorothea_net.to_csv(OUT / "prior_dorothea.tsv", sep="\t", index=False)
dor_act, dor_pval = dc.mt.ulm(data=mat, net=dorothea_net, tmin=5, verbose=True)
dor_act.to_csv(OUT / "dorothea_activity.tsv", sep="\t", index_label="unit")
summary["dorothea"] = {
    "levels": ["A", "B", "C"],
    "n_features": int(dor_act.shape[1]),
    "n_net_edges": int(len(dorothea_net)),
    "n_overlap_genes": int(dorothea_net["target"].isin(mat.columns).sum()),
    "method": "ulm",
}
print(f"   DoRothEA done: {dor_act.shape}", flush=True)

(OUT / "activity_summary.json").write_text(json.dumps(summary, indent=2))
print("ALL DONE!", json.dumps(summary, indent=2), flush=True)
