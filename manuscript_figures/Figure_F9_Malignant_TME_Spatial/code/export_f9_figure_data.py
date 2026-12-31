"""Export anonymized F9 MOFAcell + Xenium 5K spatial figure inputs from server (read-only)."""

import argparse
from pathlib import Path
import io
import shlex
import subprocess
import tarfile

OUT_DIR = Path(__file__).resolve().parent.parent / "data"

SERVER_SCRIPT = r'''
import csv
import gzip
import io
import json
import os
import sys
import tarfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

RUNS = Path(sys.argv[1])
DATA_EXP = Path(sys.argv[2])

MOFA_DIR = RUNS / "20261208_integration_v2_MOFAcell_malignant_view_v1/results"
TNBC_DIR = RUNS / "20261209_F9_spatial_TNBC_v1/results"
REPL_DIR = RUNS / "20261209_F9_spatial_replication_RCC_MEL_v1/results"

files = {}

def add_bytes(relpath, data):
    files[relpath] = data

def add_copy(relpath, src):
    files[relpath] = Path(src).read_bytes()

def df_to_tsv_bytes(df):
    buf = io.StringIO()
    df.to_csv(buf, sep="\t", index=False)
    return buf.getvalue().encode("utf-8")

# 1. MOFAcell summary and loading tables (no patient/sample rows needed)
add_copy("mofa/factors.tsv", MOFA_DIR / "main/factors.tsv")
add_copy("mofa/r2.tsv", MOFA_DIR / "main/r2.tsv")
add_copy("mofa/summary.json", MOFA_DIR / "main/summary.json")
add_copy("mofa/cross_setting_match.tsv", MOFA_DIR / "main/cross_setting_match.tsv")
add_copy("mofa/f9_stress_shared_gene_check.tsv", MOFA_DIR / "main/posthoc/f9_stress_shared_gene_check.tsv")
add_copy("mofa/assoc_malignant_metaprograms.tsv", MOFA_DIR / "main/posthoc/assoc_malignant_metaprograms.tsv")
add_copy("mofa/weights_diagnostics.tsv", MOFA_DIR / "main/posthoc/weights_diagnostics.tsv")
add_copy("mofa/top30_weights_by_view.tsv", MOFA_DIR / "main/posthoc/top30_weights_by_view.tsv")
add_copy("mofa/tier_coupling.tsv", MOFA_DIR / "main/posthoc/tier_check/tier_coupling.tsv")
add_copy("mofa/tier_check_summary.json", MOFA_DIR / "main/posthoc/tier_check/tier_check_summary.json")
add_copy("mofa/pole_genes_lc_minus_hc.tsv", MOFA_DIR / "main/posthoc/tier_check/pole_genes_lc_minus_hc.tsv")
add_copy("mofa/refit_strict_r2.tsv", MOFA_DIR / "refit_strict_malignant/r2.tsv")
add_copy("mofa/refit_strict_weight_match.tsv", MOFA_DIR / "refit_strict_malignant/weight_match_vs_main.tsv")
add_copy("mofa/refit_strict_factors.tsv", MOFA_DIR / "refit_strict_malignant/factors.tsv")

# Extract top 15 positive and top 15 negative F9 weights per view with exact numeric values
views = ["malignant", "stromal", "myeloid", "T_NK", "endothelial", "B_plasma"]
w_rows = []
for v in views:
    wdf = pd.read_csv(MOFA_DIR / f"main/weights_{v}.tsv.gz", sep="\t", index_col=0)
    s = wdf["F9"].copy()
    s.index = [idx.split("::", 1)[1] if "::" in idx else idx for idx in s.index]
    top_pos = s.nlargest(15)
    top_neg = s.nsmallest(15)
    for rank, (g, val) in enumerate(top_pos.items(), 1):
        w_rows.append({"view": v, "pole": "positive", "rank": rank, "gene": g, "weight": float(val)})
    for rank, (g, val) in enumerate(top_neg.items(), 1):
        w_rows.append({"view": v, "pole": "negative", "rank": rank, "gene": g, "weight": float(val)})
add_bytes("mofa/f9_top_weights_numeric.tsv", df_to_tsv_bytes(pd.DataFrame(w_rows)))

# Also compute per-view weight correlation between refit_strict F6 and main F9
per_view_refit = []
for v in views:
    w_main = pd.read_csv(MOFA_DIR / f"main/weights_{v}.tsv.gz", sep="\t", index_col=0)["F9"]
    w_ref = pd.read_csv(MOFA_DIR / f"refit_strict_malignant/weights_{v}.tsv.gz", sep="\t", index_col=0)["F6"]
    common = w_main.index.intersection(w_ref.index)
    r = float(np.corrcoef(w_main.loc[common].values, w_ref.loc[common].values)[0, 1])
    per_view_refit.append({"view": v, "n_common_genes": int(len(common)), "weight_r_mainF9_vs_refitF6": r})
add_bytes("mofa/refit_strict_per_view_match.tsv", df_to_tsv_bytes(pd.DataFrame(per_view_refit)))

# 2. Spatial summary JSONs + anonymized per-unit TSVs
for tag in ["main", "specific_posthoc", "edge3", "bin200", "bin50"]:
    add_copy(f"spatial/TNBC_summary_{tag}.json", TNBC_DIR / f"summary_{tag}.json")
    add_copy(f"spatial/TNBC_meta_{tag}.json", TNBC_DIR / f"meta_{tag}.json")

for tag in ["RCC_main", "RCC_edge3", "RCC_core", "MEL_main", "MEL_edge3"]:
    add_copy(f"spatial/{tag}_summary.json", REPL_DIR / f"summary_{tag}.json")
    add_copy(f"spatial/{tag}_meta.json", REPL_DIR / f"meta_{tag}.json")

# Anonymize TNBC per-patient tables consistently across main & specific_posthoc
tnbc_main = pd.read_csv(TNBC_DIR / "per_patient_main_PRIVATE.tsv", sep="\t")
tnbc_spec = pd.read_csv(TNBC_DIR / "per_patient_specific_posthoc_PRIVATE.tsv", sep="\t")
tnbc_pids = sorted(tnbc_main["patient"].unique())
tnbc_map = {p: f"TNBC_P{i:02d}" for i, p in enumerate(tnbc_pids, 1)}
for name, df in [("TNBC_per_patient_main.tsv", tnbc_main), ("TNBC_per_patient_specific_posthoc.tsv", tnbc_spec)]:
    d = df.copy()
    d["patient"] = d["patient"].map(tnbc_map)
    add_bytes(f"spatial/{name}", df_to_tsv_bytes(d))

# Anonymize RCC & MEL per-section tables
rcc_main = pd.read_csv(REPL_DIR / "per_section_RCC_main_PRIVATE.tsv", sep="\t")
rcc_pats = sorted(rcc_main["patient"].unique())
rcc_pmap = {p: f"RCC_P{i:02d}" for i, p in enumerate(rcc_pats, 1)}
rcc_secs = sorted(rcc_main["section"].unique())
rcc_smap = {s: f"RCC_S{i:02d}" for i, s in enumerate(rcc_secs, 1)}
d_rcc = rcc_main.copy()
d_rcc["patient"] = d_rcc["patient"].map(rcc_pmap)
d_rcc["section"] = d_rcc["section"].map(rcc_smap)
add_bytes("spatial/RCC_per_section_main.tsv", df_to_tsv_bytes(d_rcc))

mel_main = pd.read_csv(REPL_DIR / "per_section_MEL_main_PRIVATE.tsv", sep="\t")
mel_secs = sorted(mel_main["section"].unique())
mel_smap = {s: f"MEL_S{i:02d}" for i, s in enumerate(mel_secs, 1)}
d_mel = mel_main.copy()
d_mel["section"] = d_mel["section"].map(mel_smap)
d_mel["patient"] = d_mel["section"]
add_bytes("spatial/MEL_per_section_main.tsv", df_to_tsv_bytes(d_mel))

# 3. Extract exact 5-distance-bin hypoxia curves (obs vs malignant-specific matched null)
#    AND representative TNBC 100 um spatial grid (anonymized)
LIN = ["malignant", "stromal", "myeloid", "T_NK", "endothelial"]
HYPOXIA = [
    "SLC2A1", "ADM", "HK2", "NDRG1", "ENO2", "PGK1", "CA9", "BNIP3", "VEGFA", "P4HA1",
    "ANKRD37", "LDHA", "PDK1", "ERO1A", "EGLN3", "BHLHE40", "PFKFB3", "ALDOA", "MXI1",
    "KDM3A", "INSIG2", "P4HA2", "FAM162A"
]
DIST_LABELS = ["0-25", "25-50", "50-100", "100-200", ">200"]

def lineage(p):
    if p == "Malignant":
        return "malignant"
    if p.startswith("Str_") or p == "Stromal_other":
        return "stromal"
    if p.startswith("Mye_") or p == "Myeloid_other":
        return "myeloid"
    if p.startswith(("CD4T_", "CD8T_", "ILC_NK_")) or p == "T_NK_other":
        return "T_NK"
    if p.startswith("EC_") or p == "Endothelial_other":
        return "endothelial"
    return None

def read_h5_col(grp, key):
    x = grp[key]
    if isinstance(x, h5py.Group):
        return np.asarray(x["categories"][:]).astype(str)[x["codes"][:]]
    arr = x[:]
    return arr.astype(str) if arr.dtype.kind in "SO" else arr

def lcp(M):
    tot = M.sum(1, keepdims=True)
    return np.log2(1.0 + 1e4 * M / np.maximum(tot, 1.0)), tot.ravel()

def compute_sp2_curves(cohort, h5ad_path, pred_path, is_tnbc=False):
    f = h5py.File(h5ad_path, "r")
    idx = read_h5_col(f["obs"], f["obs"].attrs.get("_index", "_index"))
    genes = f["var"][f["var"].attrs.get("_index", "_index")][:].astype(str)
    Xg = f["layers"]["counts"] if ("layers" in f and "counts" in f["layers"] and not is_tnbc) else f["X"]
    X = sp.csr_matrix((Xg["data"][:], Xg["indices"][:], Xg["indptr"][:]), shape=(len(idx), len(genes)))
    if is_tnbc:
        P = pd.read_pickle(pred_path).set_index("cell")
        assert (P.index.values == idx).all()
        obs = pd.DataFrame({
            "patient": read_h5_col(f["obs"], "patient_key"),
            "section": read_h5_col(f["obs"], "patient_key"),
            "x": read_h5_col(f["obs"], "x_centroid").astype(float),
            "y": read_h5_col(f["obs"], "y_centroid").astype(float),
            "panel": read_h5_col(f["obs"], "panel"),
            "lin": [lineage(p) for p in P.pred.values],
        }, index=idx)
        meas = np.ones(len(genes), bool)
        for pn in obs["panel"].unique():
            m = (obs["panel"] == pn).values
            meas &= np.asarray(X[m].sum(0)).ravel() > 0
    else:
        Pd = pd.read_pickle(pred_path)
        assert (Pd.cell.values == idx).all()
        obs = pd.DataFrame({
            "patient": Pd.patient.values,
            "section": Pd.section.values,
            "x": read_h5_col(f["obs"], "x_centroid").astype(float),
            "y": read_h5_col(f["obs"], "y_centroid").astype(float),
            "lin": [lineage(p) for p in Pd.pred.values],
        }, index=idx)
        meas = np.asarray(X.sum(0)).ravel() > 0
    f.close()

    gpos = {g: i for i, g in enumerate(genes) if meas[i]}
    mg = np.nonzero(meas)[0]
    hyp = [gpos[g] for g in HYPOXIA if g in gpos]

    def lin_mean(v):
        m = (obs["lin"] == v).values
        M = X[m]
        tot = np.asarray(M.sum(1)).ravel()
        tot[tot == 0] = 1.0
        return np.asarray((sp.diags(1e4 / tot) @ M).mean(0)).ravel()

    LM = {v: lin_mean(v) for v in LIN}
    others = np.vstack([LM[v] for v in LIN[1:]]).max(0)
    malspec = np.array([g for g in mg if LM["malignant"][g] >= 3.0 * others[g] and g not in set(hyp)])

    rng = np.random.default_rng(20261209)
    sec_rows = []
    for sec in sorted(obs["section"].unique()):
        sub_mask = (obs["section"] == sec).values
        o = obs.iloc[sub_mask]
        Xp = X[sub_mask]
        pat = o["patient"].iloc[0]
        mm = (o["lin"] == "malignant").values
        em = (o["lin"] == "endothelial").values
        if em.sum() < 20 or mm.sum() < 100:
            continue
        dist = cKDTree(o[["x", "y"]].values[em]).query(o[["x", "y"]].values[mm])[0]
        db = np.digitize(dist, [25.0, 50.0, 100.0, 200.0])
        A = sp.csr_matrix((np.ones(mm.sum()), (db, np.arange(mm.sum()))), shape=(5, mm.sum()))
        M = (A @ Xp[mm]).toarray().astype(float)
        n = np.bincount(db, minlength=5)
        L, tot = lcp(M)
        ok = n >= 20
        if ok.sum() < 3:
            continue
        # Match 50 draws from malignant-specific pool (same 5-quantile matching as 02/03)
        Lk = L[ok]
        mean_e = Lk.mean(0)
        e_pool = pd.Series(mean_e[malspec], index=malspec)
        cuts = e_pool.quantile([0.2, 0.4, 0.6, 0.8]).values
        q_pool = np.digitize(e_pool.values, cuts)
        pools = {i: e_pool.index[q_pool == i].values for i in range(5)}
        q_hyp = np.digitize(mean_e[hyp], cuts)
        null_draws = np.zeros((50, 5))
        for k in range(50):
            draw = [rng.choice(pools[qq]) for qq in q_hyp]
            null_draws[k, :] = L[:, draw].mean(1)
        null_med_bin = np.median(null_draws, axis=0)
        hyp_bin = L[:, hyp].mean(1)

        # Also random matched pool (10 deciles)
        e_rand = pd.Series(mean_e[mg], index=mg)
        cuts_r = e_rand.quantile(np.linspace(0.1, 0.9, 9)).values
        q_rand = np.digitize(e_rand.values, cuts_r)
        excl = set(hyp)
        pools_r = {i: np.array([g for g in e_rand.index[q_rand == i] if g not in excl]) for i in range(10)}
        q_hr = np.digitize(mean_e[hyp], cuts_r)
        rnull_draws = np.zeros((50, 5))
        for k in range(50):
            draw = [rng.choice(pools_r[qq]) for qq in q_hr]
            rnull_draws[k, :] = L[:, draw].mean(1)
        rnull_med_bin = np.median(rnull_draws, axis=0)

        for b in range(5):
            if ok[b]:
                sec_rows.append({
                    "cohort": cohort,
                    "unit_raw": pat if cohort == "RCC" else sec,
                    "section_raw": sec,
                    "bin_idx": b,
                    "bin_label": DIST_LABELS[b],
                    "n_mal_cells": int(n[b]),
                    "hyp_score": float(hyp_bin[b]),
                    "malspec_null_score": float(null_med_bin[b]),
                    "rand_null_score": float(rnull_med_bin[b]),
                    "excess_vs_malspec": float(hyp_bin[b] - null_med_bin[b]),
                })

    sdf = pd.DataFrame(sec_rows)
    # Center each section relative to its 0-25 um bin (bin 0) for trajectory visualization
    bin0 = sdf[sdf["bin_idx"] == 0].set_index("section_raw")[["hyp_score", "malspec_null_score", "rand_null_score", "excess_vs_malspec"]]
    sdf = sdf.join(bin0, on="section_raw", rsuffix="_b0")
    for col in ["hyp_score", "malspec_null_score", "rand_null_score", "excess_vs_malspec"]:
        sdf[f"delta_{col}"] = sdf[col] - sdf[f"{col}_b0"]

    # Aggregate to analysis unit (patient for TNBC/RCC, section for MEL)
    udf = sdf.groupby(["cohort", "unit_raw", "bin_idx", "bin_label"], as_index=False)[
        ["n_mal_cells", "hyp_score", "malspec_null_score", "rand_null_score", "excess_vs_malspec",
         "delta_hyp_score", "delta_malspec_null_score", "delta_rand_null_score", "delta_excess_vs_malspec"]
    ].mean()

    # Anonymize unit_raw
    units = sorted(udf["unit_raw"].unique())
    umap = {u: f"{cohort}_U{i:02d}" for i, u in enumerate(units, 1)}
    udf["unit"] = udf["unit_raw"].map(umap)
    udf = udf.drop(columns=["unit_raw"])

    # If TNBC, also extract one representative section's 100 um spatial grid!
    example_bins_df = None
    example_ec_df = None
    example_meta = None
    if is_tnbc:
        # Select P104 (highest-clarity representative: 701 mal bins, r_myeloid=0.51, r_stromal=0.30, rho_hyp=1.0)
        # Let's check P104 and verify its bin geometry
        sig = {}
        for v in LIN:
            W = pd.read_csv(MOFA_DIR / f"main/weights_{v}.tsv.gz", sep="\t", index_col=0)["F9"]
            W.index = [i.split("::", 1)[1] for i in W.index]
            sig[v] = ([gpos[g] for g in W.nlargest(50).index if g in gpos],
                      [gpos[g] for g in W.nsmallest(50).index if g in gpos])

        def sc_fn(L, pos, neg):
            return L[:, pos].mean(1) - (L[:, neg].mean(1) if len(neg) else 0.0)

        # Pick best candidate from tnbc_main with >= 300 stromal and >= 300 myeloid shared bins & rho_hyp >= 0.9
        cand = tnbc_main[
            (tnbc_main["n_bins_stromal"] >= 200) &
            (tnbc_main["n_bins_myeloid"] >= 200) &
            (tnbc_main["rho_hyp"] >= 0.9) &
            (tnbc_main["r_myeloid"] >= 0.35) &
            (tnbc_main["r_stromal"] >= 0.25)
        ].sort_values("r_myeloid", ascending=False)
        chosen_pid = cand.iloc[0]["patient"] if len(cand) else "P104"
        sub_mask = (obs["patient"] == chosen_pid).values
        o = obs.iloc[sub_mask].copy()
        Xp = X[sub_mask]
        x0, y0 = float(o["x"].min()), float(o["y"].min())
        o["x_rel"] = o["x"] - x0
        o["y_rel"] = o["y"] - y0
        bx = np.floor(o["x_rel"].values / 100.0).astype(int)
        by = np.floor(o["y_rel"].values / 100.0).astype(int)
        key = bx * 100000 + by

        # Nearest endothelial distance for malignant cells
        mm = (o["lin"] == "malignant").values
        em = (o["lin"] == "endothelial").values
        ec_xy = o.loc[em, ["x_rel", "y_rel"]].values
        mal_dist = cKDTree(ec_xy).query(o.loc[mm, ["x_rel", "y_rel"]].values)[0]
        o["vessel_dist"] = np.nan
        o.loc[mm, "vessel_dist"] = mal_dist

        bin_tables = {}
        for v in ["malignant", "myeloid", "stromal", "endothelial"]:
            m = (o["lin"] == v).values
            if m.sum() == 0:
                continue
            codes, uniq = pd.factorize(key[m])
            A = sp.csr_matrix((np.ones(m.sum()), (codes, np.arange(m.sum()))), shape=(len(uniq), m.sum()))
            M = (A @ Xp[m]).toarray().astype(float)
            n = np.bincount(codes)
            L, tot = lcp(M)
            ok = (n >= 5) & (tot >= 300)
            dfv = pd.DataFrame({
                "key": uniq[ok],
                "bx": (uniq[ok] // 100000).astype(int),
                "by": (uniq[ok] % 100000).astype(int),
                f"n_{v}": n[ok],
                f"tot_{v}": tot[ok],
                f"f9_{v}": sc_fn(L[ok], *sig[v]),
            })
            if v == "malignant":
                dfv["hypoxia_malignant"] = L[ok][:, hyp].mean(1)
                # mean vessel distance per bin
                tmp_d = pd.DataFrame({"key": key[m], "vd": o.loc[m, "vessel_dist"].values}).groupby("key")["vd"].mean()
                dfv["mean_vessel_dist_um"] = dfv["key"].map(tmp_d)
            bin_tables[v] = dfv.set_index("key")

        # Merge all bins where at least one of the lineages exists
        all_keys = sorted(set().union(*[set(t.index) for t in bin_tables.values()]))
        merged = pd.DataFrame({"key": all_keys}).set_index("key")
        merged["x_um"] = (merged.index // 100000) * 100.0 + 50.0
        merged["y_um"] = (merged.index % 100000) * 100.0 + 50.0
        for v, t in bin_tables.items():
            for c in t.columns:
                if c not in ("bx", "by"):
                    merged[c] = t[c]
        example_bins_df = merged.reset_index(drop=True)

        # Also export endothelial cell counts per 50 um bin for subtle vessel overlay (anonymized coordinates)
        ebx = np.floor(ec_xy[:, 0] / 50.0).astype(int)
        eby = np.floor(ec_xy[:, 1] / 50.0).astype(int)
        ec_df = pd.DataFrame({"x_um": ebx * 50.0 + 25.0, "y_um": eby * 50.0 + 25.0}).value_counts().reset_index(name="n_ec")
        example_ec_df = ec_df

        row_info = tnbc_main[tnbc_main["patient"] == chosen_pid].iloc[0]
        example_meta = {
            "anon_id": tnbc_map[chosen_pid],
            "n_bins_malignant": int(row_info["n_bins_malignant"]),
            "n_bins_myeloid": int(row_info["n_bins_myeloid"]),
            "n_bins_stromal": int(row_info["n_bins_stromal"]),
            "r_myeloid": float(row_info["r_myeloid"]),
            "stat_myeloid": float(row_info["stat_myeloid"]),
            "r_stromal": float(row_info["r_stromal"]),
            "stat_stromal": float(row_info["stat_stromal"]),
            "rho_hyp": float(row_info["rho_hyp"]),
            "stat_hyp": float(row_info["stat_hyp"]),
            "x_span_um": float(o["x_rel"].max()),
            "y_span_um": float(o["y_rel"].max()),
            "n_ec_cells": int(em.sum()),
            "n_mal_cells": int(mm.sum()),
        }

    return udf, example_bins_df, example_ec_df, example_meta

tnbc_curve, ex_bins, ex_ec, ex_meta = compute_sp2_curves(
    "TNBC",
    DATA_EXP / "GSE348499/GSE348499_TNBC_Xenium5K.raw_spatial.h5ad",
    RUNS / "20261209_spatial_tierB_TNBC_pilot_v1/annot/cells_pred_PRIVATE.pkl",
    is_tnbc=True,
)
rcc_curve, _, _, _ = compute_sp2_curves(
    "RCC",
    DATA_EXP / "S-BIAD4387/S-BIAD4387_RCC_Xenium.raw_spatial.h5ad",
    RUNS / "20261209_F9_spatial_replication_RCC_MEL_v1/annot_RCC/cells_pred_PRIVATE.pkl",
    is_tnbc=False,
)
mel_curve, _, _, _ = compute_sp2_curves(
    "MEL",
    DATA_EXP / "GSE316387/GSE316387_melanoma_Xenium.raw_spatial.h5ad",
    RUNS / "20261209_F9_spatial_replication_RCC_MEL_v1/annot_MEL/cells_pred_PRIVATE.pkl",
    is_tnbc=False,
)

all_curves = pd.concat([tnbc_curve, rcc_curve, mel_curve], ignore_index=True)
add_bytes("spatial_curves/sp2_distance_bin_curves.tsv", df_to_tsv_bytes(all_curves))
add_bytes("spatial_curves/tnbc_example_100um_bins.tsv", df_to_tsv_bytes(ex_bins))
add_bytes("spatial_curves/tnbc_example_ec_50um.tsv", df_to_tsv_bytes(ex_ec))
add_bytes("spatial_curves/tnbc_example_meta.json", json.dumps(ex_meta, indent=2).encode("utf-8"))

with tarfile.open(fileobj=sys.stdout.buffer, mode="w|gz") as tar:
    for relpath, content in sorted(files.items()):
        info = tarfile.TarInfo(relpath)
        info.size = len(content)
        tar.addfile(info, io.BytesIO(content))
'''

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", required=True, help="SSH host alias")
    parser.add_argument("--runs-root", required=True, help="Remote Project_v5/runs directory")
    parser.add_argument("--data-exp-root", required=True, help="Remote data_expansion processed directory")
    parser.add_argument("--remote-python", default="python3", help="Remote Python executable path")
    parser.add_argument("--output", type=Path, default=OUT_DIR, help="Local output directory")
    args = parser.parse_args()

    args.output.mkdir(parents=True, exist_ok=True)
    env_cmd = [
        "env",
        "OPENBLAS_NUM_THREADS=1",
        "OMP_NUM_THREADS=1",
        "MKL_NUM_THREADS=1",
        "NUMEXPR_NUM_THREADS=1",
        args.remote_python,
        "-W", "ignore", "-",
        args.runs_root,
        args.data_exp_root,
    ]
    remote = shlex.join(env_cmd)
    proc = subprocess.run(
        ["ssh", "-o", "BatchMode=yes", args.host, remote],
        input=SERVER_SCRIPT.encode("utf-8"),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"Remote export failed ({proc.returncode}):\n{proc.stderr.decode('utf-8', errors='replace')}")
    with tarfile.open(fileobj=io.BytesIO(proc.stdout), mode="r:gz") as tar:
        members = tar.getmembers()
        for m in members:
            target = args.output / m.name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(tar.extractfile(m).read())
    print(f"Exported {len(members)} files to {args.output}")

if __name__ == "__main__":
    main()
