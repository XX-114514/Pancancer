"""Generate publication-grade multi-panel Figure for F9 Malignant-TME Coupling & Spatial Validation.

Reads strictly from the anonymized local data/ directory exported from:
  - 20261208_integration_v2_MOFAcell_malignant_view_v1
  - 20261209_F9_spatial_TNBC_v1
  - 20261209_F9_spatial_replication_RCC_MEL_v1

Outputs:
  - Figure_F9_Malignant_TME_Spatial.pdf (editable vector PDF)
  - Figure_F9_Malignant_TME_Spatial.png (600 dpi raster)
  - Figure_F9_Malignant_TME_Spatial_with_caption.pdf (figure + manuscript caption)
  - panels/Panel_{A..F}_*.pdf and .png (individual high-res panels)
"""

from pathlib import Path
import json
import textwrap
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as patches
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

# ---------------------------------------------------------------------------
# Global Nature / Cancer Cell styling (pure Arial incl. mathtext subscripts)
# ---------------------------------------------------------------------------
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.default": "regular",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.7,
    "axes.labelcolor": "#1A1A1A",
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "text.color": "#1A1A1A",
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.major.size": 2.8,
    "ytick.major.size": 2.8,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
PANELS_DIR = ROOT / "panels"
PANELS_DIR.mkdir(parents=True, exist_ok=True)

COL_POS = "#B2182B"       # Deep crimson (F9 positive / hypoxia-inflammatory)
COL_NEG = "#2166AC"       # Steel blue (F9 negative / differentiated-homeostatic)
COL_PASS = "#1B7837"      # Forest green (passes gate)

VIEW_COLORS = {
    "malignant": "#B2182B",
    "stromal": "#7570B3",
    "myeloid": "#1B9E77",
    "endothelial": "#D95F02",
    "T_NK": "#2166AC",
    "B_plasma": "#8C6D31",
}
VIEW_LABELS = {
    "malignant": "Malignant",
    "stromal": "Stromal",
    "myeloid": "Myeloid",
    "endothelial": "Endothelial",
    "T_NK": "T/NK",
    "B_plasma": "B/Plasma",
}
COHORT_COLORS = {
    "TNBC": "#B2182B",
    "RCC": "#2166AC",
    "MEL": "#D95F02",
}

R2_CMAP = LinearSegmentedColormap.from_list(
    "r2_warm", ["#FFFFFF", "#FEE5D9", "#FCAE91", "#FB6A4A", "#CB181D", "#7F0000"]
)


def bootstrap_ci95(values, n_boot=4000, seed=20261209):
    vals = np.asarray(values, dtype=float)
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return np.nan, np.nan, np.nan
    mean = float(vals.mean())
    if len(vals) == 1:
        return mean, mean, mean
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(vals), size=(n_boot, len(vals)))
    means = vals[idx].mean(axis=1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    return mean, float(lo), float(hi)


def sig_stars(p_sf, p_gn):
    """Dual significance marker requiring BOTH sign-flip and matched gene-null p."""
    if not (np.isfinite(p_sf) and np.isfinite(p_gn)):
        return ""
    if p_sf < 0.01 and p_gn < 0.01:
        return "**"
    if p_sf < 0.05 and p_gn < 0.05:
        return "*"
    return "ns"


def add_aligned_header(fig, x0, y_base, letter, title):
    fig.text(x0, y_base, letter, fontsize=13.8, fontweight="bold",
             va="bottom", ha="left", color="#111111")
    fig.text(x0 + 0.017, y_base + 0.001, title, fontsize=9.8, fontweight="bold",
             va="bottom", ha="left", color="#111111")


def load_all_data():
    d = {}
    d["r2"] = pd.read_csv(DATA / "mofa/r2.tsv", sep="\t", index_col=0)
    d["factors"] = pd.read_csv(DATA / "mofa/factors.tsv", sep="\t", index_col=0)
    d["weights_top"] = pd.read_csv(DATA / "mofa/f9_top_weights_numeric.tsv", sep="\t")
    d["mp"] = pd.read_csv(DATA / "mofa/assoc_malignant_metaprograms.tsv", sep="\t")
    d["stress"] = pd.read_csv(DATA / "mofa/f9_stress_shared_gene_check.tsv", sep="\t")
    d["tier"] = pd.read_csv(DATA / "mofa/tier_coupling.tsv", sep="\t")
    d["cross"] = pd.read_csv(DATA / "mofa/cross_setting_match.tsv", sep="\t")
    d["refit_match"] = pd.read_csv(DATA / "mofa/refit_strict_weight_match.tsv", sep="\t", index_col=0)
    d["refit_per_view"] = pd.read_csv(DATA / "mofa/refit_strict_per_view_match.tsv", sep="\t")

    d["tnbc_pat_main"] = pd.read_csv(DATA / "spatial/TNBC_per_patient_main.tsv", sep="\t")
    d["tnbc_pat_spec"] = pd.read_csv(DATA / "spatial/TNBC_per_patient_specific_posthoc.tsv", sep="\t")
    d["rcc_sec_main"] = pd.read_csv(DATA / "spatial/RCC_per_section_main.tsv", sep="\t")
    d["mel_sec_main"] = pd.read_csv(DATA / "spatial/MEL_per_section_main.tsv", sep="\t")

    for name, fname in [
        ("tnbc_main", "TNBC_summary_main.json"),
        ("tnbc_spec", "TNBC_summary_specific_posthoc.json"),
        ("tnbc_edge3", "TNBC_summary_edge3.json"),
        ("tnbc_bin200", "TNBC_summary_bin200.json"),
        ("tnbc_bin50", "TNBC_summary_bin50.json"),
        ("rcc_main", "RCC_main_summary.json"),
        ("rcc_edge3", "RCC_edge3_summary.json"),
        ("rcc_core", "RCC_core_summary.json"),
        ("mel_main", "MEL_main_summary.json"),
        ("mel_edge3", "MEL_edge3_summary.json"),
    ]:
        d[f"sum_{name}"] = json.loads((DATA / "spatial" / fname).read_text(encoding="utf-8"))

    d["curves"] = pd.read_csv(DATA / "spatial_curves/sp2_distance_bin_curves.tsv", sep="\t")
    d["ex_bins"] = pd.read_csv(DATA / "spatial_curves/tnbc_example_100um_bins.tsv", sep="\t")
    d["ex_ec"] = pd.read_csv(DATA / "spatial_curves/tnbc_example_ec_50um.tsv", sep="\t")
    d["ex_meta"] = json.loads((DATA / "spatial_curves/tnbc_example_meta.json").read_text(encoding="utf-8"))
    return d


# ---------------------------------------------------------------------------
# Panel A: MOFAcell multi-view R2 (%) + pre-registered gates
# ---------------------------------------------------------------------------
def draw_panel_A(fig, subspec, d):
    gs = gridspec.GridSpecFromSubplotSpec(
        2, 2, subplot_spec=subspec, height_ratios=[1.52, 1.08], width_ratios=[1.0, 0.045],
        hspace=0.13, wspace=0.05
    )
    ax_hm = fig.add_subplot(gs[0, 0])
    ax_cb = fig.add_subplot(gs[0, 1])
    ax_gt = fig.add_subplot(gs[1, 0])

    view_order = ["malignant", "endothelial", "stromal", "myeloid", "T_NK", "B_plasma"]
    fac_order = [f"F{i}" for i in range(1, 11)]
    mat = d["r2"].loc[view_order, fac_order].values * 100.0

    im = ax_hm.imshow(mat, cmap=R2_CMAP, vmin=0, vmax=14.0, aspect="auto")
    for r in range(mat.shape[0]):
        for c in range(mat.shape[1]):
            val = mat[r, c]
            txt_col = "white" if val >= 6.8 else ("#111111" if val >= 1.0 else "#777777")
            fw = "bold" if val >= 1.0 else "normal"
            ax_hm.text(c, r, f"{val:.1f}", ha="center", va="center",
                       fontsize=6.6, color=txt_col, fontweight=fw)

    ax_hm.set_xticks(np.arange(len(fac_order)))
    ax_hm.set_xticklabels([])
    ax_hm.set_yticks(np.arange(len(view_order)))
    ax_hm.set_yticklabels([VIEW_LABELS[v] for v in view_order], fontsize=7.8)
    ax_hm.tick_params(axis="x", length=0)
    ax_hm.set_xticks(np.arange(-0.5, len(fac_order), 1), minor=True)
    ax_hm.set_yticks(np.arange(-0.5, len(view_order), 1), minor=True)
    ax_hm.grid(which="minor", color="#EAEAEA", linewidth=0.55)
    ax_hm.tick_params(which="minor", length=0)

    ax_hm.add_patch(patches.Rectangle((6 - 0.5, -0.5), 1, len(view_order),
                                      fill=False, edgecolor="#444444", linewidth=1.15, linestyle="--", zorder=4))
    ax_hm.add_patch(patches.Rectangle((8 - 0.5, -0.5), 1, len(view_order),
                                      fill=False, edgecolor=COL_POS, linewidth=2.0, zorder=5))

    cb = plt.colorbar(im, cax=ax_cb)
    cb.set_label("Variance explained (%)", fontsize=7.2, labelpad=3)
    cb.ax.tick_params(labelsize=6.6, length=2)
    cb.outline.set_linewidth(0.6)

    # Pre-registered gate matrix aligned with F1..F10
    fac = d["factors"].loc[fac_order]
    r2_mal = d["r2"].loc["malignant", fac_order].values >= 0.01
    r2_tme = (d["r2"].loc[["endothelial", "stromal", "myeloid", "T_NK", "B_plasma"], fac_order].values >= 0.01).sum(axis=0) >= 1

    g_rows = [
        ("≥2 views R²≥1%", (fac["n_views_r2_ge_0.01"].values >= 2)),
        ("Perm maxT p<0.05", (fac["p_perm_maxT"].values < 0.05)),
        ("Seed stable (≥3/4)", fac["seed_stable"].values.astype(bool)),
        ("LOSO match ≥0.9", (fac["loso_fraction_matched"].values >= 0.9)),
        ("Tech |ρ|<0.5", (~fac["technical_flag"].values.astype(bool))),
        ("Malignant + TME", (r2_mal & r2_tme & fac["passes"].values.astype(bool))),
    ]

    ax_gt.set_xlim(-0.5, len(fac_order) - 0.5)
    ax_gt.set_ylim(len(g_rows) - 0.5, -0.5)
    ax_gt.axvspan(6 - 0.5, 6 + 0.5, color="#F3F3F3", zorder=0)
    ax_gt.axvspan(8 - 0.5, 8 + 0.5, color="#FDF0F1", zorder=0)
    for r, (_, arr) in enumerate(g_rows):
        for c, ok in enumerate(arr):
            if r == len(g_rows) - 1:
                if ok:
                    ax_gt.scatter(c, r, s=64, marker="D", color=COL_POS, edgecolor="white", linewidth=0.6, zorder=4)
                else:
                    ax_gt.scatter(c, r, s=22, marker="o", facecolor="#F0F0F0", edgecolor="#CCCCCC", linewidth=0.5, zorder=3)
            else:
                if ok:
                    col = COL_PASS if c in (6, 8) else "#5A8F69"
                    ax_gt.scatter(c, r, s=40, marker="s", color=col, edgecolor="none", zorder=3)
                else:
                    ax_gt.scatter(c, r, s=36, marker="s", facecolor="#F5F5F5", edgecolor="#CCCCCC", linewidth=0.6, zorder=3)

    ax_gt.add_patch(patches.Rectangle((8 - 0.5, -0.5), 1, len(g_rows),
                                      fill=False, edgecolor=COL_POS, linewidth=1.6, zorder=5))

    ax_gt.set_xticks(np.arange(len(fac_order)))
    ax_gt.set_xticklabels(fac_order, fontsize=7.6)
    for idx_tick, lbl in enumerate(ax_gt.get_xticklabels()):
        if idx_tick == 8:
            lbl.set_fontweight("bold")
            lbl.set_color(COL_POS)
        elif idx_tick == 6:
            lbl.set_fontweight("bold")
            lbl.set_color("#333333")
    ax_gt.set_yticks(np.arange(len(g_rows)))
    ax_gt.set_yticklabels([g[0] for g in g_rows], fontsize=7.3)
    ax_gt.get_yticklabels()[-1].set_fontweight("bold")
    ax_gt.get_yticklabels()[-1].set_color(COL_POS)
    ax_gt.spines["top"].set_visible(False)
    ax_gt.spines["right"].set_visible(False)
    ax_gt.set_xlabel("MOFAcell factors (integration_v2; n = 1,150 units, 65 sources)", fontsize=7.3, labelpad=3)

    # Compact annotation of perm p for F7 and F9 with clean breathing room below Panel A header
    ax_hm.text(6, -0.66, "TME-only\np=0.005", ha="center", va="bottom", fontsize=6.2, color="#444444", linespacing=1.05)
    ax_hm.text(8, -0.66, "F9 PASS\np=0.025", ha="center", va="bottom", fontsize=6.4,
               fontweight="bold", color=COL_POS, linespacing=1.05)
    return ax_hm


# ---------------------------------------------------------------------------
# Panel B: F9 cross-lineage signed loadings (top 9 pos / top 4 neg) + metaprograms
# ---------------------------------------------------------------------------
def draw_panel_B(fig, subspec, d):
    gs = gridspec.GridSpecFromSubplotSpec(3, 2, subplot_spec=subspec, hspace=0.45, wspace=0.54)

    view_specs = [
        ("malignant", "Malignant (R² = 1.4%)"),
        ("stromal", "Stromal / iCAF (R² = 2.1%)"),
        ("myeloid", "Myeloid (R² = 2.4%)"),
        ("endothelial", "Endothelial (R² = 1.8%)"),
        ("T_NK", "T/NK (R² = 1.0%)"),
    ]
    hallmarks = {
        "KRT17", "FOSL1", "SLC2A1", "CXCL1", "TNFRSF12A", "SELENBP1",
        "MMP1", "IL11", "IL6", "WNT5A", "MYH11",
        "CXCL3", "CXCL2", "SPP1", "CX3CR1",
        "PGF", "COL15A1", "BTNL9", "CD36",
        "TNFRSF4", "IL2RA", "FOXP3", "CXCL13", "CD160",
    }

    wdf = d["weights_top"]
    top_ax = None
    for i, (view, title) in enumerate(view_specs):
        ax = fig.add_subplot(gs[i // 2, i % 2])
        if i == 0:
            top_ax = ax
        sub_pos = wdf[(wdf["view"] == view) & (wdf["pole"] == "positive")].nsmallest(9, "rank")
        sub_neg = wdf[(wdf["view"] == view) & (wdf["pole"] == "negative")].nsmallest(4, "rank")
        comb = pd.concat([sub_neg.iloc[::-1], sub_pos.iloc[::-1]], ignore_index=True)
        y = np.arange(len(comb))
        vals = comb["weight"].values
        cols = [COL_POS if v > 0 else COL_NEG for v in vals]

        ax.barh(y, vals, height=0.72, color=cols, edgecolor="none", alpha=0.92)
        ax.axvline(0, color="#333333", linewidth=0.7)
        ax.set_yticks(y)
        ax.set_yticklabels(comb["gene"].values, fontsize=6.15)
        for tick_lbl in ax.get_yticklabels():
            if tick_lbl.get_text() in hallmarks:
                tick_lbl.set_fontweight("bold")
        max_abs = max(abs(vals.min()), abs(vals.max())) * 1.15
        ax.set_xlim(-max_abs * 0.88, max_abs)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4, symmetric=False))
        ax.set_title(title, fontsize=7.5, fontweight="bold", color=VIEW_COLORS[view], pad=2.5, loc="left")
        ax.tick_params(axis="x", labelsize=6.2, pad=1.5)
        ax.tick_params(axis="y", length=2.0, pad=2.0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if i >= 3:
            ax.set_xlabel("MOFAcell F9 weight", fontsize=6.8, labelpad=2)

    # 6th tile: Malignant metaprogram correlations with F9 (Gavish 2023; n = 994 units)
    ax_mp = fig.add_subplot(gs[2, 1])
    mp_f9 = d["mp"][d["mp"]["factor"] == "F9"].copy()
    mp_f9["label"] = mp_f9["mp"].str.replace("Mal_", "", regex=False).replace({"pEMT": "p-EMT", "MHCII": "MHC-II"})
    mp_f9 = mp_f9.sort_values("r_source_centred", ascending=True)
    y = np.arange(len(mp_f9))
    rvals = mp_f9["r_source_centred"].values
    qvals = mp_f9["q_BH"].values
    cols = [COL_POS if (r > 0 and q < 0.05) else (COL_NEG if (r < 0 and q < 0.05) else "#BDBDBD")
            for r, q in zip(rvals, qvals)]
    ax_mp.barh(y, rvals, height=0.68, color=cols, alpha=0.92)
    ax_mp.axvline(0, color="#333333", linewidth=0.7)
    for yi, rv, qv in zip(y, rvals, qvals):
        star = "*" if qv < 0.05 else ""
        ha = "left" if rv >= 0 else "right"
        dx = 0.014 if rv >= 0 else -0.014
        ax_mp.text(rv + dx, yi, f"{rv:+.2f}{star}", va="center", ha=ha, fontsize=6.1,
                   color="#1A1A1A" if qv < 0.05 else "#666666")
    ax_mp.set_yticks(y)
    ax_mp.set_yticklabels(mp_f9["label"].values, fontsize=6.7)
    ax_mp.set_xlim(-0.21, 0.47)
    ax_mp.set_xticks([-0.1, 0.0, 0.1, 0.2, 0.3, 0.4])
    ax_mp.set_title("Malignant programs (n = 994)", fontsize=7.5, fontweight="bold", color="#222222", pad=2.5, loc="left")
    ax_mp.set_xlabel("Source-centered r (BH q < 0.05*)", fontsize=6.8, labelpad=2)
    ax_mp.tick_params(axis="x", labelsize=6.2, pad=1.5)
    ax_mp.spines["top"].set_visible(False)
    ax_mp.spines["right"].set_visible(False)
    return top_ax


# ---------------------------------------------------------------------------
# Panel C: Stress/shared-gene ablation, CNV confidence tiers & cross-setting refit
# ---------------------------------------------------------------------------
def draw_panel_C(fig, subspec, d):
    gs = gridspec.GridSpecFromSubplotSpec(
        3, 1, subplot_spec=subspec, height_ratios=[1.15, 1.15, 0.95], hspace=0.45
    )
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])
    ax3 = fig.add_subplot(gs[2])

    tme_order = ["endothelial", "stromal", "T_NK", "myeloid", "B_plasma"]
    y_pos = np.arange(len(tme_order))[::-1]

    # C1: Stress & shared-gene ablation
    st = d["stress"]
    variants = [
        ("all_features", "All features", "#B2182B", "o", 38),
        ("drop_shared_top_genes", "Drop 50 shared", "#EF8A62", "s", 32),
        ("drop_shared_adj_stress", "Adj. stress + drop shared", "#2166AC", "D", 32),
    ]
    for yi, v in zip(y_pos, tme_order):
        sub = st[st["tme_view"] == v].set_index("variant")
        r_all = sub.loc["all_features", "r"]
        r_both = sub.loc["drop_shared_adj_stress", "r"]
        ax1.plot([r_both, r_all], [yi, yi], color="#BBBBBB", linewidth=1.6, zorder=1)
        pct = 100.0 * r_both / r_all
        ax1.text(r_all + 0.018, yi, f"{pct:.0f}%", va="center", ha="left", fontsize=6.5, color="#333333")

    for var_key, lbl, col, mk, sz in variants:
        vals = [st[(st["tme_view"] == v) & (st["variant"] == var_key)]["r"].iloc[0] for v in tme_order]
        ax1.scatter(vals, y_pos, s=sz, color=col, marker=mk, edgecolor="white", linewidth=0.5, label=lbl, zorder=3)

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([VIEW_LABELS[v] for v in tme_order], fontsize=7.4)
    ax1.set_xlim(0.0, 0.74)
    ax1.set_xticks([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
    ax1.set_title("Stress & shared-gene ablation (all perm p ≤ 0.0004)", fontsize=7.5, fontweight="bold", loc="left", pad=2.5)
    ax1.set_xlabel("Malignant–TME F9 projection r (retained %)", fontsize=6.9, labelpad=1.5)
    ax1.tick_params(axis="x", labelsize=6.7)
    ax1.grid(axis="x", color="#EFEFEF", linewidth=0.6)
    ax1.set_axisbelow(True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(frameon=False, fontsize=6.0, loc="lower right", handletextpad=0.25, borderpad=0.05)

    # C2: CNV confidence tiers (698 common units)
    tr = d["tier"]
    tiers = [
        ("all", "All malignant (1.21M)", "#B2182B", "o", 46, 2),
        ("hc", "CNV-hc (1.10M)", "#F4A582", "s", 26, 3),
        ("strict", "CNV-strict (0.55M)", "#1B7837", "^", 38, 4),
    ]
    for yi, v in zip(y_pos, tme_order):
        sub = tr[tr["tme_view"] == v].set_index("tier")
        r_all = sub.loc["all", "r"]
        r_str = sub.loc["strict", "r"]
        ret = sub.loc["strict", "retention_vs_all"] * 100.0
        ax2.plot([r_str, r_all], [yi, yi], color="#BBBBBB", linewidth=1.6, zorder=1)
        ax2.text(r_all + 0.020, yi, f"{ret:.0f}%", va="center", ha="left", fontsize=6.5, color="#1B7837", fontweight="bold")

    for tkey, lbl, col, mk, sz, zo in tiers:
        vals = [tr[(tr["tme_view"] == v) & (tr["tier"] == tkey)]["r"].iloc[0] for v in tme_order]
        ax2.scatter(vals, y_pos, s=sz, color=col, marker=mk, edgecolor="white", linewidth=0.45, label=lbl, zorder=zo)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([VIEW_LABELS[v] for v in tme_order], fontsize=7.4)
    ax2.set_xlim(0.0, 0.74)
    ax2.set_xticks([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
    ax2.set_title("CNV confidence tiers (n = 698 units; all perm p ≤ 0.001)", fontsize=7.5, fontweight="bold", loc="left", pad=2.5)
    ax2.set_xlabel("Malignant–TME F9 projection r (strict retention %)", fontsize=6.9, labelpad=1.5)
    ax2.tick_params(axis="x", labelsize=6.7)
    ax2.grid(axis="x", color="#EFEFEF", linewidth=0.6)
    ax2.set_axisbelow(True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(frameon=False, fontsize=6.0, loc="lower right", handletextpad=0.25, borderpad=0.05)

    # C3: Sensitivity fits & CNV-strict full refit reproducibility (exact 3-decimal match)
    cross_f9 = d["cross"][d["cross"]["factor_main"] == "F9"].set_index("setting")
    refit_r = abs(float(d["refit_match"].loc["F9", "F6"]))
    items = [
        ("Raw counts layer (sens2)", float(cross_f9.loc["sens2", "abs_r"]), "Pass", COL_PASS),
        ("Patient-level units (sens3)", float(cross_f9.loc["sens3", "abs_r"]), "Pass", COL_PASS),
        ("CNV-strict full refit (F6↔F9)", refit_r, "Seed-stable*", "#2166AC"),
        ("≥50 cells/view (sens1)", float(cross_f9.loc["sens1", "abs_r"]), "Fail", "#999999"),
    ]
    y3 = np.arange(len(items))[::-1]
    ax3.axvline(0.80, color="#888888", linestyle="--", linewidth=0.75, zorder=1)
    ax3.barh(y3, [it[1] for it in items], height=0.60, color=[it[3] for it in items], alpha=0.88, zorder=2)
    for yi, (_, val, status, _) in zip(y3, items):
        ax3.text(val + 0.018, yi, f"{val:.3f} ({status})", va="center", ha="left",
                 fontsize=6.5, fontweight="bold" if status == "Pass" else "normal", color="#222222",
                 bbox=dict(facecolor="white", edgecolor="none", pad=0.7, alpha=0.88), zorder=4)
    ax3.set_yticks(y3)
    ax3.set_yticklabels([it[0] for it in items], fontsize=7.1)
    ax3.set_xlim(0.0, 1.38)
    ax3.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax3.set_title("Cross-setting & CNV-strict refit weight match", fontsize=7.5, fontweight="bold", loc="left", pad=2.5)
    ax3.set_xlabel("Stacked loading |r| vs main F9 (*refit descriptive)", fontsize=6.9, labelpad=1.5)
    ax3.tick_params(axis="x", labelsize=6.7)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)
    return ax1


# ---------------------------------------------------------------------------
# Panel D: Representative TNBC Xenium 5K tumor section (100 um spatial grid)
# ---------------------------------------------------------------------------
def draw_panel_D(fig, subspec, d):
    bins = d["ex_bins"]
    ec = d["ex_ec"]
    meta = d["ex_meta"]

    gs = gridspec.GridSpecFromSubplotSpec(
        4, 1, subplot_spec=subspec, height_ratios=[1.0, 1.0, 1.0, 0.85], hspace=0.46
    )

    xmin, xmax = bins["x_um"].min() - 160, bins["x_um"].max() + 160
    ymin, ymax = bins["y_um"].min() - 160, bins["y_um"].max() + 160

    strips = [
        ("f9_malignant", f"Malignant F9 score (n = {meta['n_bins_malignant']} bins; green = EC vessels)", True),
        ("f9_myeloid", f"Myeloid F9 score (r = {meta['r_myeloid']:.2f}, Δr = +{meta['stat_myeloid']:.2f}, n = {meta['n_bins_myeloid']} shared)", False),
        ("f9_stromal", f"Stromal F9 score (r = {meta['r_stromal']:.2f}, Δr = +{meta['stat_stromal']:.2f}, n = {meta['n_bins_stromal']} shared)", False),
    ]

    top_ax = None
    for idx, (col_name, title, show_ec) in enumerate(strips):
        ax = fig.add_subplot(gs[idx])
        if idx == 0:
            top_ax = ax

        # Tissue footprint
        ax.scatter(bins["x_um"], bins["y_um"], s=9.0, marker="s", color="#EEEEEE", edgecolor="none", zorder=1)

        sub = bins.dropna(subset=[col_name])
        vals = sub[col_name].values
        med = np.median(vals)
        mad = np.median(np.abs(vals - med)) * 1.4826
        z = np.clip((vals - med) / max(mad, 1e-6), -2.2, 2.2)

        sc = ax.scatter(sub["x_um"], sub["y_um"], c=z, cmap="RdBu_r", vmin=-2.2, vmax=2.2,
                        s=9.5, marker="s", edgecolor="none", zorder=2)

        if show_ec:
            ec_hi = ec[ec["n_ec"] >= 3]
            ax.scatter(ec_hi["x_um"], ec_hi["y_um"], s=2.6, color="#006D2C", alpha=0.62,
                       marker="o", edgecolor="none", zorder=3)
            sb_x1 = xmax - 280
            sb_x0 = sb_x1 - 1000.0
            sb_y = ymin + 185
            ax.plot([sb_x0, sb_x1], [sb_y, sb_y], color="#111111", linewidth=2.0, zorder=5)
            ax.text((sb_x0 + sb_x1) / 2, sb_y + 95, "1 mm", ha="center", va="bottom",
                    fontsize=6.5, fontweight="bold", color="#111111", zorder=5)

        ax.set_xlim(xmin, xmax)
        ax.set_ylim(ymin, ymax)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp_name in ["top", "right", "bottom", "left"]:
            ax.spines[sp_name].set_color("#CCCCCC")
            ax.spines[sp_name].set_linewidth(0.6)
        ax.set_title(title, fontsize=7.25, fontweight="bold", loc="left", pad=2.5, color="#1A1A1A")

        # Inset colorbar tightly locked to exact height of the aspect-equal tissue strip!
        cax = ax.inset_axes([1.015, 0.0, 0.022, 1.0])
        cb = plt.colorbar(sc, cax=cax)
        cb.set_ticks([-2, 0, 2])
        cb.ax.tick_params(labelsize=6.0, length=1.8, pad=1.5)
        cb.outline.set_linewidth(0.5)
        if idx == 1:
            cb.set_label("Within-section z", fontsize=6.4, labelpad=2.5)

    # Bottom scatter: 100 um bin Malignant F9 vs Myeloid F9 in example section
    ax_sc = fig.add_subplot(gs[3])
    both = bins.dropna(subset=["f9_malignant", "f9_myeloid"])
    ax_sc.scatter(both["f9_malignant"], both["f9_myeloid"], s=8.0, alpha=0.52,
                  color=COL_POS, edgecolor="none", zorder=2)
    m_slope, b_int = np.polyfit(both["f9_malignant"], both["f9_myeloid"], 1)
    xs = np.linspace(both["f9_malignant"].min(), both["f9_malignant"].max(), 50)
    ax_sc.plot(xs, m_slope * xs + b_int, color="#222222", linewidth=1.15, zorder=3)
    ymin_s, ymax_s = both["f9_myeloid"].min(), both["f9_myeloid"].max()
    ax_sc.set_ylim(ymin_s - 0.15, ymax_s + 0.55)
    ax_sc.text(0.025, 0.94,
               f"Example {meta['anon_id']}: partial r = {meta['r_myeloid']:.2f} (n = {meta['n_bins_myeloid']} bins) | SP2 hypoxia ρ = {meta['rho_hyp']:.2f}",
               transform=ax_sc.transAxes, fontsize=6.5, fontweight="bold", color="#222222", va="top",
               bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.0))
    ax_sc.set_xlabel("100 µm bin Malignant F9 score", fontsize=7.0, labelpad=2)
    ax_sc.set_ylabel("Myeloid F9 score", fontsize=7.0, labelpad=2)
    ax_sc.tick_params(labelsize=6.5)
    ax_sc.spines["top"].set_visible(False)
    ax_sc.spines["right"].set_visible(False)
    return top_ax


# ---------------------------------------------------------------------------
# Panel E: SP1 Within-section 100 um local covariation across TNBC, RCC, MEL
# ---------------------------------------------------------------------------
def draw_panel_E(fig, subspec, d):
    gs = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=subspec, height_ratios=[2.22, 1.08], hspace=0.42
    )
    ax = fig.add_subplot(gs[0])
    ax_sens = fig.add_subplot(gs[1])

    lineages = ["stromal", "myeloid", "endothelial", "T_NK"]
    lin_labels = ["Stromal\n(iCAF)", "Myeloid\n(SPP1/CXCL)", "Endothelial\n(PGF EC)", "T/NK\n(Treg/CXCL13)"]

    rcc_pat = d["rcc_sec_main"].groupby("patient", as_index=False).mean(numeric_only=True)
    tnbc_m = d["tnbc_pat_main"]
    tnbc_s = d["tnbc_pat_spec"]
    mel_m = d["mel_sec_main"]

    cohort_specs = [
        ("TNBC", -0.27, COHORT_COLORS["TNBC"]),
        ("RCC", 0.00, COHORT_COLORS["RCC"]),
        ("MEL", 0.27, COHORT_COLORS["MEL"]),
    ]

    ax.axhline(0, color="#666666", linestyle="--", linewidth=0.75, zorder=1)
    rng = np.random.default_rng(42)

    for li, lin in enumerate(lineages):
        for cohort, dx, col in cohort_specs:
            cx_main = li + dx - 0.052
            cx_spec = li + dx + 0.052

            if cohort == "TNBC":
                vals_m = tnbc_m[f"stat_{lin}"].dropna().values
                vals_s = tnbc_s[f"stat_{lin}"].dropna().values
                sm_m = d["sum_tnbc_main"][f"SP1_{lin}"]
                sm_s = d["sum_tnbc_spec"][f"SP1_{lin}"]
            elif cohort == "RCC":
                vals_m = rcc_pat[f"stat_{lin}"].dropna().values
                vals_s = rcc_pat[f"spec_stat_{lin}"].dropna().values
                sm_m = d["sum_rcc_main"][f"SP1_{lin}"]
                sm_s = d["sum_rcc_main"][f"SP1_spec_{lin}"]
            else:
                vals_m = mel_m[f"stat_{lin}"].dropna().values
                vals_s = mel_m[f"spec_stat_{lin}"].dropna().values
                sm_m = d["sum_mel_main"][f"SP1_{lin}"]
                sm_s = d["sum_mel_main"][f"SP1_spec_{lin}"]

            if "note" in sm_m:
                ax.text(li + dx, 0.03, "n=9\n(<10)", ha="center", va="bottom",
                        fontsize=5.8, color="#888888", style="italic")
                continue

            jit = rng.uniform(-0.022, 0.022, size=len(vals_m))
            ax.scatter(cx_main + jit, vals_m, s=7.0, color=col, alpha=0.22, edgecolor="none", zorder=2)

            mean_m, lo_m, hi_m = bootstrap_ci95(vals_m)
            ax.plot([cx_main, cx_main], [lo_m, hi_m], color=col, linewidth=1.35, zorder=4)
            ax.scatter(cx_main, mean_m, s=36, marker="o", color=col, edgecolor="white", linewidth=0.5, zorder=5)

            mean_s, lo_s, hi_s = bootstrap_ci95(vals_s)
            ax.plot([cx_spec, cx_spec], [lo_s, hi_s], color=col, linewidth=1.0, alpha=0.85, zorder=4)
            ax.scatter(cx_spec, mean_s, s=28, marker="D", facecolor="white", edgecolor=col, linewidth=1.05, zorder=5)

            st_m = sig_stars(sm_m["p_signflip"], sm_m["p_gene_null"])
            st_s = sig_stars(sm_s["p_signflip"], sm_s["p_gene_null"])

            # Place significance cleanly above each individual error bar without collision
            if st_m != "ns":
                ax.text(cx_main, hi_m + 0.018, st_m, ha="center", va="bottom", fontsize=6.8,
                        fontweight="bold", color=col)
            else:
                ax.text(cx_main, hi_m + 0.018, "ns", ha="center", va="bottom", fontsize=5.6, color="#777777")
            if st_s == "ns" and st_m != "ns":
                # Only label lineage-specific drop to ns (TNBC T/NK) slightly below main star height
                ax.text(cx_spec + 0.02, hi_s + 0.014, "ns", ha="center", va="bottom", fontsize=5.4, color="#777777")

    for sep in [0.5, 1.5, 2.5]:
        ax.axvline(sep, color="#EFEFEF", linewidth=0.75, zorder=0)

    ax.set_xticks(np.arange(len(lineages)))
    ax.set_xticklabels(lin_labels, fontsize=7.4)
    ax.set_xlim(-0.54, 3.54)
    ax.set_ylim(-0.22, 0.59)
    ax.set_ylabel("Gene-null-adjusted local\ncovariation Δr (100 µm bins)", fontsize=7.4)
    ax.tick_params(axis="y", labelsize=6.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Compact, strictly inside-axes 2-row legend
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COHORT_COLORS["TNBC"], markersize=5.2, label="TNBC (n=44 pts)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COHORT_COLORS["RCC"], markersize=5.2, label="RCC (n=10 pts)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COHORT_COLORS["MEL"], markersize=5.2, label="MEL (n=15 secs)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#444444", markersize=5.0, label="Full F9 sig."),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="white", markeredgecolor="#444444", markersize=4.6, label="Lineage-specific*"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=6.0, ncol=2, loc="upper right",
              columnspacing=0.9, handletextpad=0.25, borderpad=0.05)
    ax.text(0.015, 0.03,
            r"Dual gate: $p_{\mathrm{sf}}$ & $p_{\mathrm{null}}$ both <0.05 (*), <0.01 (**); *post hoc in TNBC",
            transform=ax.transAxes, fontsize=5.8, color="#555555")

    # Lower compact sensitivity matrix
    sens_rows = [
        ("TNBC: No edge (3 bins)", d["sum_tnbc_edge3"], "SP1_"),
        ("TNBC: 200 µm grid", d["sum_tnbc_bin200"], "SP1_"),
        ("TNBC: 50 µm grid", d["sum_tnbc_bin50"], "SP1_"),
        ("RCC: No edge (3 bins)", d["sum_rcc_edge3"], "SP1_"),
        ("RCC: Tumor core only", d["sum_rcc_core"], "SP1_"),
        ("MEL: No edge (3 bins)", d["sum_mel_edge3"], "SP1_"),
    ]
    smat = np.full((len(sens_rows), 4), np.nan)
    stxt = []
    gates = []
    for ri, (_, sdict, pref) in enumerate(sens_rows):
        row_t = []
        gates.append(bool(sdict.get("SP1_supported", False)))
        for ci, lin in enumerate(lineages):
            entry = sdict.get(f"{pref}{lin}", {})
            if "mean_stat" in entry:
                smat[ri, ci] = entry["mean_stat"]
                st = sig_stars(entry["p_signflip"], entry["p_gene_null"])
                row_t.append(f"{entry['mean_stat']:+.2f}{'' if st == 'ns' else st}")
            else:
                row_t.append(f"n={entry.get('n', '?')}")
        stxt.append(row_t)

    cmap_s = LinearSegmentedColormap.from_list("sp1_sens", ["#F7F7F7", "#FDDBC7", "#EF8A62", "#B2182B"])
    cmap_s.set_bad("#EFEFEF")
    ax_sens.imshow(smat, cmap=cmap_s, vmin=0.0, vmax=0.30, aspect="auto")
    # Subtle white cell grid
    ax_sens.set_xticks(np.arange(-0.5, 4, 1), minor=True)
    ax_sens.set_yticks(np.arange(-0.5, len(sens_rows), 1), minor=True)
    ax_sens.grid(which="minor", color="white", linewidth=0.9)
    ax_sens.tick_params(which="minor", length=0)

    for ri in range(len(sens_rows)):
        for ci in range(4):
            val = smat[ri, ci]
            t = stxt[ri][ci]
            tcol = "white" if (np.isfinite(val) and val >= 0.21) else ("#111111" if np.isfinite(val) else "#888888")
            ax_sens.text(ci, ri, t, ha="center", va="center", fontsize=6.4,
                         color=tcol, fontweight="bold" if "*" in t else "normal")
        g_ok = gates[ri]
        ax_sens.text(3.62, ri, "PASS" if g_ok else "FAIL", ha="left", va="center",
                     fontsize=6.2, fontweight="bold", color=COL_PASS if g_ok else "#999999")

    ax_sens.set_xlim(-0.5, 4.35)
    ax_sens.set_xticks(np.arange(4))
    ax_sens.set_xticklabels(["Stromal", "Myeloid", "Endo.", "T/NK"], fontsize=6.9)
    ax_sens.set_yticks(np.arange(len(sens_rows)))
    ax_sens.set_yticklabels([r[0] for r in sens_rows], fontsize=6.7)
    ax_sens.tick_params(length=0)
    ax_sens.set_title("SP1 spatial sensitivity checks (Δr & pre-specified gate)", fontsize=7.5,
                      fontweight="bold", loc="left", pad=2.5)
    for sp_name in ["top", "right", "bottom", "left"]:
        ax_sens.spines[sp_name].set_visible(False)
    return ax


# ---------------------------------------------------------------------------
# Panel F: SP2 Malignant hypoxia gradient vs distance to nearest blood vessel
# ---------------------------------------------------------------------------
def draw_panel_F(fig, subspec, d):
    gs = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=subspec, height_ratios=[1.35, 1.0], hspace=0.45
    )
    ax_tr = fig.add_subplot(gs[0])
    ax_sp = fig.add_subplot(gs[1])

    curves = d["curves"]
    bin_labels = ["0–25", "25–50", "50–100", "100–200", ">200"]
    x = np.arange(5)

    ax_tr.axhline(0, color="#888888", linestyle=":", linewidth=0.7, zorder=1)
    for cohort in ["TNBC", "MEL", "RCC"]:
        sub = curves[curves["cohort"] == cohort]
        g_hyp = sub.groupby("bin_idx")["delta_hyp_score"].agg(["mean", "sem"])
        g_nul = sub.groupby("bin_idx")["delta_malspec_null_score"].agg(["mean", "sem"])
        col = COHORT_COLORS[cohort]

        ax_tr.fill_between(x, g_hyp["mean"] - g_hyp["sem"], g_hyp["mean"] + g_hyp["sem"],
                           color=col, alpha=0.14, linewidth=0, zorder=2)
        ax_tr.plot(x, g_hyp["mean"], color=col, linewidth=1.85, marker="o", markersize=4.3,
                   markeredgecolor="white", markeredgewidth=0.5, zorder=4)
        ax_tr.plot(x, g_nul["mean"], color=col, linewidth=1.0, linestyle="--", alpha=0.60, zorder=3)

    ax_tr.set_xticks(x)
    ax_tr.set_xticklabels(bin_labels, fontsize=7.3)
    ax_tr.set_xlabel("Distance to nearest endothelial cell (µm)", fontsize=7.3, labelpad=2)
    ax_tr.set_ylabel(r"$\Delta$ Hypoxia score" + "\n" + r"($\mathrm{log}_2$ CP10k vs 0–25 µm)", fontsize=7.3)
    ax_tr.set_ylim(-0.14, 0.74)
    ax_tr.tick_params(axis="y", labelsize=6.8)
    ax_tr.spines["top"].set_visible(False)
    ax_tr.spines["right"].set_visible(False)
    ax_tr.grid(axis="y", color="#F2F2F2", linewidth=0.6)
    ax_tr.set_axisbelow(True)

    h_tr = [
        Line2D([0], [0], color=COHORT_COLORS["TNBC"], lw=1.85, marker="o", ms=4, label="TNBC hypoxia (n=44)"),
        Line2D([0], [0], color=COHORT_COLORS["MEL"], lw=1.85, marker="o", ms=4, label="MEL hypoxia (n=15)"),
        Line2D([0], [0], color=COHORT_COLORS["RCC"], lw=1.85, marker="o", ms=4, label="RCC hypoxia (n=10)"),
        Line2D([0], [0], color="#555555", lw=1.1, ls="--", label="Mal.-specific gene null"),
    ]
    ax_tr.legend(handles=h_tr, frameon=False, fontsize=6.4, loc="upper left", handlelength=1.8, borderpad=0.1)
    ax_tr.set_title("Hypoxia trajectory vs malignant-specific spillover null", fontsize=7.5, fontweight="bold", loc="left", pad=2.5)

    # Bottom: Cohort-level SP2 malignant-specific-null-adjusted Spearman gradient (Δρ)
    tnbc_stat = d["tnbc_pat_spec"]["stat_hyp"].dropna().values
    mel_stat = d["mel_sec_main"]["stat_hyp_spec"].dropna().values
    rcc_stat = d["rcc_sec_main"].groupby("patient")["stat_hyp_spec"].mean().dropna().values

    cohorts_sp2 = [
        ("TNBC\n(n=44 pts)", tnbc_stat, COHORT_COLORS["TNBC"], True,
         r"$\rho$=0.67, $\Delta\rho$=+0.46" + "\n" + r"$p_{\mathrm{sf}}$=0.0002, $p_{\mathrm{null}}$=0.005 (PASS)"),
        ("MEL\n(n=15 secs)", mel_stat, COHORT_COLORS["MEL"], True,
         r"$\rho$=0.73, $\Delta\rho$=+0.60" + "\n" + r"$p_{\mathrm{sf}}$=0.041, $p_{\mathrm{null}}$=0.005 (PASS)"),
        ("RCC\n(n=10 pts)", rcc_stat, COHORT_COLORS["RCC"], False,
         r"$\rho$=0.29, $\Delta\rho$=+0.14" + "\n" + r"$p_{\mathrm{sf}}$=0.28, $p_{\mathrm{null}}$=0.10 (NS; VHL*)"),
    ]

    ax_sp.axvline(0, color="#666666", linestyle="--", linewidth=0.75, zorder=1)
    ax_sp.axvline(1.72, color="#E5E5E5", linestyle="-", linewidth=0.7, zorder=0)
    y_c = np.arange(len(cohorts_sp2))[::-1]
    rng = np.random.default_rng(7)
    for yi, (_, vals, col, passed, note) in zip(y_c, cohorts_sp2):
        jit = rng.uniform(-0.14, 0.14, size=len(vals))
        ax_sp.scatter(vals, yi + jit, s=11, color=col, alpha=0.28, edgecolor="none", zorder=2)
        mean_v, lo_v, hi_v = bootstrap_ci95(vals)
        ax_sp.plot([lo_v, hi_v], [yi, yi], color=col, linewidth=1.8, zorder=4)
        ax_sp.scatter(mean_v, yi, s=46, marker="D" if passed else "o",
                      facecolor=col if passed else "white", edgecolor=col if not passed else "white",
                      linewidth=1.1 if not passed else 0.6, zorder=5)
        ax_sp.text(1.82, yi, note, va="center", ha="left", fontsize=6.15,
                   color="#111111" if passed else "#666666",
                   fontweight="bold" if passed else "normal", linespacing=1.15)

    ax_sp.set_yticks(y_c)
    ax_sp.set_yticklabels([c[0] for c in cohorts_sp2], fontsize=7.2)
    ax_sp.set_xlim(-1.15, 3.85)
    ax_sp.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0, 1.5])
    ax_sp.spines["bottom"].set_bounds(-1.10, 1.62)
    ax_sp.set_xlabel(r"Mal.-specific-null-adjusted gradient $\Delta\rho$ (Spearman)", fontsize=7.0, labelpad=2, x=0.31)
    ax_sp.set_title("SP2 cohort summary (vs malignant-specific gene null)", fontsize=7.5, fontweight="bold", loc="left", pad=2.5)
    ax_sp.tick_params(axis="x", labelsize=6.8)
    ax_sp.spines["top"].set_visible(False)
    ax_sp.spines["right"].set_visible(False)
    return ax_tr


# ---------------------------------------------------------------------------
# Assemble full publication figure, captioned PDF & standalone panels
# ---------------------------------------------------------------------------
def build_figure(d, with_caption_text=None):
    if with_caption_text:
        fig = plt.figure(figsize=(16.8, 14.3), dpi=150)
        y_shift = 0.145
        y_scale = 0.855
    else:
        fig = plt.figure(figsize=(16.8, 12.2), dpi=150)
        y_shift = 0.0
        y_scale = 1.0

    def ym(val):
        return y_shift + val * y_scale

    # Row banners
    fig.text(0.032, ym(0.980), "Pan-cancer scRNA MOFAcell Discovery & Robustness (integration_v2; 4.72M cells, 1,150 units, 65 sources)",
             fontsize=10.5, fontweight="bold", color="#2B2B2B", va="top")
    fig.add_artist(Line2D([0.032, 0.975], [ym(0.960), ym(0.960)], color="#D8D8D8", linewidth=0.8, transform=fig.transFigure))

    fig.text(0.032, ym(0.494), "Independent Spatial Validation on Xenium 5K (TNBC n = 44 pts · RCC n = 10 pts / 42 secs · MEL n = 15 secs)",
             fontsize=10.5, fontweight="bold", color="#2B2B2B", va="top")
    fig.add_artist(Line2D([0.032, 0.975], [ym(0.474), ym(0.474)], color="#D8D8D8", linewidth=0.8, transform=fig.transFigure))

    gs_top = gridspec.GridSpec(
        1, 3, figure=fig, left=0.058, right=0.972, top=ym(0.902), bottom=ym(0.535),
        width_ratios=[1.02, 1.24, 0.98], wspace=0.27
    )
    gs_bot = gridspec.GridSpec(
        1, 3, figure=fig, left=0.048, right=0.972, top=ym(0.424), bottom=ym(0.068),
        width_ratios=[1.08, 1.15, 1.05], wspace=0.26
    )

    axA = draw_panel_A(fig, gs_top[0], d)
    axB = draw_panel_B(fig, gs_top[1], d)
    axC = draw_panel_C(fig, gs_top[2], d)
    axD = draw_panel_D(fig, gs_bot[0], d)
    axE = draw_panel_E(fig, gs_bot[1], d)
    axF = draw_panel_F(fig, gs_bot[2], d)

    # Strictly horizontally aligned headers per row
    y_hdr_top = ym(0.931)
    y_hdr_bot = ym(0.443)
    add_aligned_header(fig, axA.get_position().x0 - 0.018, y_hdr_top, "A", "Multi-view variance (R²) & pre-registered gates")
    add_aligned_header(fig, axB.get_position().x0 - 0.018, y_hdr_top, "B", "F9 cross-lineage program & malignant states")
    add_aligned_header(fig, axC.get_position().x0 - 0.018, y_hdr_top, "C", "Stress ablation, CNV tiers & refit robustness")
    add_aligned_header(fig, axD.get_position().x0 - 0.016, y_hdr_bot, "D", "Representative TNBC Xenium 5K section (100 µm grid)")
    add_aligned_header(fig, axE.get_position().x0 - 0.018, y_hdr_bot, "E", "SP1: Within-section local covariation (100 µm)")
    add_aligned_header(fig, axF.get_position().x0 - 0.018, y_hdr_bot, "F", "SP2: Malignant hypoxia vs distance to blood vessels")

    footer = (
        "Scope & limitations: F9 was discovered in integration_v2 (decontX, 6 views incl. malignant); Atlas31 L4 v1.4 MOFAcell (10 TME views) has not yet incorporated a malignant view. "
        "Panel C projection r uses main-fit weights (interpret relative retention across variants). "
        "Spatial SP1+SP2 both hold in TNBC; RCC replicates SP1 only (*VHL/HIF constitutive hypoxia & high vascular density, post-hoc context); MEL replicates SP2 plus myeloid/endothelial SP1."
    )
    fig.text(0.032, ym(0.014), footer, fontsize=6.7, color="#555555", style="italic", va="bottom", ha="left")

    if with_caption_text:
        fig.add_artist(Line2D([0.032, 0.975], [0.140, 0.140], color="#CCCCCC", linewidth=0.7, transform=fig.transFigure))
        wrapped = "\n".join(textwrap.fill(p.strip(), width=178) for p in with_caption_text.strip().split("\n\n"))
        fig.text(0.032, 0.130, wrapped, fontsize=7.6, color="#1A1A1A", va="top", ha="left", linespacing=1.32)

    return fig


def render_individual_panels(d):
    specs = [
        ("Panel_A_MOFAcell_R2_gates", (6.2, 5.4), draw_panel_A, "A", "Multi-view variance (R²) & pre-registered gates"),
        ("Panel_B_F9_cross_lineage_loadings", (7.6, 5.9), draw_panel_B, "B", "F9 cross-lineage program & malignant states"),
        ("Panel_C_F9_stress_CNV_robustness", (6.0, 5.8), draw_panel_C, "C", "Stress ablation, CNV tiers & refit robustness"),
        ("Panel_D_TNBC_Xenium_example_section", (6.5, 5.3), draw_panel_D, "D", "Representative TNBC Xenium 5K section (100 µm grid)"),
        ("Panel_E_SP1_local_covariation", (6.9, 5.7), draw_panel_E, "E", "SP1: Within-section local covariation (100 µm)"),
        ("Panel_F_SP2_vessel_distance_hypoxia", (6.9, 5.7), draw_panel_F, "F", "SP2: Malignant hypoxia vs distance to blood vessels"),
    ]
    for stem, figsize, fn, letter, title in specs:
        fig = plt.figure(figsize=figsize, dpi=150)
        gs = gridspec.GridSpec(1, 1, figure=fig, left=0.14, right=0.94, top=0.87, bottom=0.11)
        ax = fn(fig, gs[0], d)
        add_aligned_header(fig, 0.04, 0.935, letter, title)
        fig.savefig(PANELS_DIR / f"{stem}.pdf", bbox_inches="tight", pad_inches=0.12)
        fig.savefig(PANELS_DIR / f"{stem}.png", dpi=400, bbox_inches="tight", pad_inches=0.12)
        plt.close(fig)
    print(f"Saved {len(specs)} standalone panels in {PANELS_DIR}")


if __name__ == "__main__":
    data = load_all_data()
    fig = build_figure(data)
    out_pdf = ROOT / "Figure_F9_Malignant_TME_Spatial.pdf"
    out_png = ROOT / "Figure_F9_Malignant_TME_Spatial.png"
    fig.savefig(out_pdf, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(out_png, dpi=600, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"Saved assembled figure: {out_pdf} and {out_png}")

    caption_path = ROOT / "Figure_F9_Malignant_TME_Spatial_caption.md"
    if caption_path.is_file():
        plain_cap = caption_path.read_text(encoding="utf-8").replace("**", "").replace("*", "")
        fig_cap = build_figure(data, with_caption_text=plain_cap)
        out_cap_pdf = ROOT / "Figure_F9_Malignant_TME_Spatial_with_caption.pdf"
        fig_cap.savefig(out_cap_pdf, bbox_inches="tight", pad_inches=0.14)
        plt.close(fig_cap)
        print(f"Saved captioned figure: {out_cap_pdf}")

    render_individual_panels(data)
