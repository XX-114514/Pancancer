"""Render CoVarNet discovery outputs and paper-style plates from the saved Atlas31 fit."""

import argparse
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, patches
from matplotlib.lines import Line2D
from matplotlib.collections import LineCollection
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import cophenet, dendrogram, leaves_list, linkage
from scipy.spatial.distance import squareform
from scipy.special import xlogy


HERE = Path(__file__).resolve().parents[1]
LINEAGES = {
    "B": "#4F82AC", "CD4T": "#DF9147", "CD8T": "#4A9D75", "DC": "#B176A6",
    "EC": "#C65455", "FibMural": "#A49B36", "Gran": "#657787", "MonoMac": "#CF7896",
    "NKILC": "#916952", "Plasma": "#60AAB4",
}
PREFIX = {"B": "B", "CD4T": "4T", "CD8T": "8T", "DC": "D", "EC": "E",
          "FibMural": "F", "Gran": "G", "MonoMac": "M", "NKILC": "I", "Plasma": "P"}
EDGE = colors.LinearSegmentedColormap.from_list("edge", ["#dce0e2", "#405059"])
PREVALENCE = colors.LinearSegmentedColormap.from_list(
    "prevalence", ["#f3f2f0", "#f4cbb6", "#d97860", "#982f45"])
INK = "#25313B"
CM_COLORS = ["#407da2", "#b48044", "#589878", "#ab6c91", "#8070b1", "#be675a",
             "#82a04c", "#5a93a2", "#975938", "#5c66a0", "#bd8c8d", "#548f9b",
             "#9e7f38"]
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "text.color": INK,
    "axes.labelcolor": INK, "axes.edgecolor": "#7a8791", "axes.linewidth": .6,
    "xtick.color": INK, "ytick.color": INK, "pdf.fonttype": 42, "savefig.facecolor": "white",
})


class Run:
    def __init__(self, folder):
        def read(name, index=None):
            return pd.read_csv(folder / (name + ".tsv"), sep="\t", index_col=index,
                               float_precision="round_trip")

        self.info = json.loads((folder / "complete.json").read_text())
        self.sensitivity_info = json.loads((folder / "corr05_complete.json").read_text())
        self.weights = read("W", 0)
        self.modules = list(self.weights)
        self.colors = dict(zip(self.modules, CM_COLORS, strict=True))
        self.samples = read("sample_activity", "unit")
        self.ranks = read("rank_survey_and_paper_selection")
        self.gate = read("gate", "cm").loc[self.modules]
        self.top15 = read("factor_top15_candidates")
        self.global_edges = read("global_edge")
        self.global_nodes = read("global_node", "subCluster")
        self.nodes = read("each_node")
        self.edges = read("each_edge")
        self.strict_nodes = read("corr05_each_node")
        self.strict_edges = read("corr05_each_edge")
        self.strict_global = read("corr05_global_edge")
        self.topology = read("CM_network_topology_and_permutation", "cm").loc[self.modules]
        self.null_boxplot = read("connectivity_null_boxplot", "cm").loc[self.modules]
        counts = gzip.decompress((folder / "consensus_K13_counts.bin.gz").read_bytes())
        self.starts = int(self.ranks.loc[self.ranks["rank"].eq(self.info["selected_rank"]), "starts"].item())
        self.consensus = np.frombuffer(counts, dtype="uint8").reshape(len(self.samples), -1) / self.starts
        distances = squareform(1 - self.consensus)
        self.consensus_tree = read("consensus_tree").to_numpy(dtype=float)
        self.consensus_tracks = read("consensus_tracks")
        expected_ccc = self.ranks.loc[self.ranks["rank"].eq(self.info["selected_rank"]), "cophenetic"].item()
        np.testing.assert_allclose(cophenet(self.consensus_tree, distances)[0], expected_ccc, rtol=1e-9)
        self.parents = read("node_parent", "node").majorCluster.reindex(self.weights.index)
        assert self.parents.notna().all() and set(self.parents).issubset(LINEAGES)
        self.codes = {
            node: f"{PREFIX[parent]}{idx:02d}" for parent in self.parents.unique()
            for idx, node in enumerate(sorted(self.parents.index[self.parents.eq(parent)]), 1)
        }
        self.overlap = self.nodes.groupby("subCluster").size().gt(1)
        self.spec = colors.Normalize(self.info["specificity_cutoff"], 1)
        self.ordered = self.samples.sort_values(["CMT", "oncotree"], kind="stable")
        self.cancer_counts = pd.crosstab(self.samples.CMT, self.samples.oncotree).loc[self.modules]
        expected = np.outer(self.cancer_counts.sum(axis=1), self.cancer_counts.sum(axis=0)) / len(self.samples)
        self.prevalence = self.cancer_counts / expected
        proportions = self.cancer_counts.div(self.cancer_counts.sum(axis=1), axis=0)
        self.equitability = -xlogy(proportions, proportions).sum(axis=1) / np.log(proportions.shape[1])
        self.validate()

    def validate(self):
        assert self.weights.shape == (self.info["n_nodes"], self.info["n_factors"])
        assert len(self.samples) == self.info["n_samples"] and self.samples.index.is_unique
        np.testing.assert_allclose(self.samples[self.modules].sum(axis=1), 1, rtol=1e-12)
        assert self.samples[self.modules].idxmax(axis=1).eq(self.samples.CMT).all()
        assert self.samples.index.str.fullmatch(r"S\d{4}").all()
        assert self.topology.n_network_nodes.eq(self.nodes.groupby("cm").size()).all()
        assert self.topology.n_network_edges.eq(self.edges.groupby("cm").size()).all()
        assert self.nodes.subCluster.map(self.parents).eq(self.nodes.majorCluster).all()
        assert self.global_nodes.majorCluster.eq(self.parents.reindex(self.global_nodes.index)).all()
        assert self.gate.net_edges_r05.eq(self.strict_edges.groupby("cm").size().reindex(self.modules, fill_value=0)).all()
        assert self.gate.net_nodes_r05.eq(self.strict_nodes.groupby("cm").size().reindex(self.modules, fill_value=0)).all()
        assert self.global_edges.correlation.gt(self.info["corr_cutoff"]).all()
        assert self.strict_global.correlation.gt(self.sensitivity_info["corr_cutoff"]).all()
        assert self.global_edges.spe.ge(self.info["specificity_cutoff"] - 1e-12).all()
        assert self.global_edges.pval_fdr.le(self.info["fdr"]).all()
        assert (self.cancer_counts.sum(axis=0) > 0).all()
        assert self.null_boxplot.nperm.eq(self.info["permutations"]).all()
        np.testing.assert_allclose(self.null_boxplot["mean"], self.topology.null_mean, rtol=1e-12)
        assert self.consensus_tracks.consensus_cluster.nunique() == len(self.modules)


def frame(size, title, subtitle=None):
    fig = plt.figure(figsize=size)
    fig.text(.041, .972, title, ha="left", va="top", fontsize=19, weight="semibold",
             gid="figure_title")
    if subtitle:
        fig.text(.042, .941, subtitle, ha="left", va="top", fontsize=9, color="#53636F")
    return fig


def region(fig, box, letter=None, title=None):
    if letter or title:
        x, y, w, h = box
        if letter:
            fig.text(x, y + h, letter, ha="left", va="bottom", size=14, weight="bold")
        if title:
            fig.text(x + (.022 if letter else 0), y + h + .001, title,
                     ha="left", va="bottom", size=11, weight="semibold")
    return fig.add_axes(box)


def inner(box, x, y, w, h):
    left, bottom, width, height = box
    return [left + x * width, bottom + y * height, w * width, h * height]


def tiny_axis(ax):
    ax.tick_params(length=0, labelsize=7)
    for spine in ax.spines.values():
        spine.set_visible(False)


def save(fig, out, name):
    fig.savefig(out / f"{name}.pdf", dpi=350)
    fig.savefig(out / f"{name}.png", dpi=300)
    plt.close(fig)


def flow(fig, box, run, letter=None):
    ax = region(fig, box, letter, "CoVarNet workflow")
    ax.set_axis_off()
    style = {"boxstyle": "round,pad=0.012,rounding_size=0.018", "linewidth": .7}
    blocks = [
        (.00, .20, .22, .64, "Input", f"{len(run.weights)} subsets × {len(run.samples):,} samples\nWithin-parent frequencies"),
        (.27, .54, .42, .39, "Nodes  |  nsNMF", "Min–max frequencies → rank 13 → top 15 loadings"),
        (.27, .03, .42, .39, "Edges  |  pairwise Pearson", "r > 0.2, author FDR ≤ 0.05, specificity ≥ 0.897"),
        (.74, .20, .25, .64, "Output", "13 module networks\nSample activity and dominant CM"),
    ]
    for x, y, w, h, heading, detail in blocks:
        ax.add_patch(patches.FancyBboxPatch((x + .012, y), w - .024, h, **style,
                                          edgecolor="#B4C2CA", facecolor="#F1F5F6"))
        ax.text(x + w / 2, y + .65 * h, heading, weight="semibold", ha="center", va="center")
        ax.text(x + w / 2, y + .32 * h, detail, ha="center", va="center", size=8)
    for start, end in [((.221, .51), (.271, .73)), ((.221, .51), (.271, .22)),
                       ((.689, .73), (.74, .51)), ((.689, .22), (.74, .51))]:
        ax.annotate("", end, start, arrowprops={"arrowstyle": "->", "color": "#7A8991", "lw": 1})


def edges_and_nodes(ax, run, node_list, edges, positions, label_size, marker_size, global_view=False):
    segments = [[positions[a], positions[b]]
                for a, b in zip(edges.subCluster1, edges.subCluster2)]
    ax.add_collection(LineCollection(segments, colors=EDGE(run.spec(edges.spe)),
                                    linewidths=.55 if global_view else 1.1, alpha=.86))
    for node in node_list:
        x, y = positions[node]
        hue = LINEAGES[run.parents[node]]
        ax.scatter(x, y, s=marker_size, c=hue, edgecolor="white", linewidth=.65, zorder=3)
        shared = run.overlap.get(node, False) and not global_view
        ax.text(x, y, run.codes[node] + ("*" if shared else ""), ha="center", va="center",
                size=label_size, color="#16232a", zorder=4)
    ax.set_axis_off()
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.margins(.18)


def network_grid(fig, box, run, letter=None, strict=False):
    region(fig, box, letter, "Cell-subset networks" if not strict else "Networks at Pearson r > 0.5").set_axis_off()
    node_table = run.strict_nodes if strict else run.nodes
    edge_table = run.strict_edges if strict else run.edges
    main_members = run.nodes.groupby("cm")["subCluster"].apply(list)
    ncols = 7
    for idx, cm in enumerate(run.modules):
        row, col = divmod(idx, ncols)
        ax = fig.add_axes(inner(box, col / ncols, .08 + (1 - row) * .43, 1/ncols, .40))
        ax.set_title(cm, size=9, weight="semibold", pad=3)
        node_list = sorted(node_table.loc[node_table.cm.eq(cm), "subCluster"], key=run.codes.get)
        if not node_list:
            ax.set_axis_off()
            ax.text(.5, .48, "No retained edges", ha="center", va="center",
                    transform=ax.transAxes, size=7, color="#687781")
            continue
        base = sorted(main_members[cm], key=run.codes.get)
        angle = np.pi / 2 - np.arange(len(base)) * 2 * np.pi / len(base)
        positions = dict(zip(base, np.column_stack((np.cos(angle), np.sin(angle)))))
        edges_and_nodes(ax, run, node_list, edge_table.loc[edge_table.cm.eq(cm)],
                        positions, 6.0, 199)
        ax.set(xlim=(-1.31, 1.31), ylim=(-1.26, 1.26))
    legend_ax = fig.add_axes(inner(box, 0, .014, .79, .085))
    legend_ax.set_axis_off()
    handles = [Line2D([], [], marker="o", ls="", ms=6, mfc=c, mec="white", label=name)
               for name, c in LINEAGES.items()]
    legend_ax.legend(handles=handles, loc="center left", ncol=10, frameon=False,
                     fontsize=7, columnspacing=.95, handletextpad=.3, borderpad=0)
    cax = fig.add_axes(inner(box, .828, .032, .155, .028))
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=run.spec, cmap=EDGE), cax=cax,
                       orientation="horizontal", ticks=[.90, .95, 1])
    bar.ax.tick_params(labelsize=6.5, length=2)
    cax.set_title("Edge specificity", size=7, pad=2)
    fig.text(box[0], box[1] - .006, "* Subset appears in multiple modules in the primary network.",
             fontsize=7, color="#5f6c75", va="top")


def prevalence_heatmap(fig, box, run, letter=None):
    region(fig, box, letter, "Cancer-type prevalence of dominant modules").set_axis_off()
    data = run.prevalence
    row_tree = linkage(data.to_numpy(), method="average")
    col_tree = linkage(data.to_numpy().T, method="average")
    cols, rows = leaves_list(col_tree), leaves_list(row_tree)
    top = fig.add_axes(inner(box, .14, .79, .71, .14))
    left = fig.add_axes(inner(box, .01, .24, .12, .51))
    dendrogram(col_tree, ax=top, no_labels=True, link_color_func=lambda _: "#596976")
    dendrogram(row_tree, ax=left, orientation="left", no_labels=True,
               link_color_func=lambda _: "#596976")
    top.set_axis_off()
    left.set_axis_off()
    left.invert_yaxis()
    ax = fig.add_axes(inner(box, .14, .24, .71, .51))
    image = ax.imshow(data.to_numpy()[np.ix_(rows, cols)], cmap=PREVALENCE,
                      vmin=0, vmax=4, aspect="auto", interpolation="nearest")
    ax.set(xticks=np.arange(len(cols)), xticklabels=data.columns[cols],
           yticks=np.arange(len(rows)), yticklabels=data.index[rows])
    ax.yaxis.tick_right()
    ax.tick_params(axis="x", rotation=55)
    tiny_axis(ax)
    cax = fig.add_axes(inner(box, .955, .29, .018, .40))
    cb = fig.colorbar(image, cax=cax, ticks=[0, 1, 2, 3, 4], extend="max")
    cb.ax.tick_params(labelsize=7, length=2)
    cax.set_title("O/E", size=8)
    fig.text(box[0], box[1], "O/E uses sample-unit counts. Color saturates above 4.",
             size=7.5, color="#5F6C75")


def summary(fig, box, run, letter):
    ax = region(fig, box, letter, "Module composition")
    ax.set_axis_off()
    frequency = run.nodes.groupby(["cm", "majorCluster"]).size()
    table_rows = []
    for cm in run.modules:
        leaders = frequency.loc[cm]
        leaders = leaders[leaders.eq(leaders.max())]
        table_rows.append([cm, str(run.topology.at[cm, "n_network_nodes"]),
                           str(int(run.cancer_counts.loc[cm].sum())),
                           " / ".join(leaders.index), "Yes" if run.gate.at[cm, "pass_all"] else "—"])
    t = ax.table(cellText=table_rows, colLabels=["CM", "Nodes", "Units", "Most represented", "Gate pass"],
                 cellLoc="left", colLoc="left", colWidths=[.15, .12, .12, .40, .21],
                 bbox=(0, .08, 1, .84))
    t.auto_set_font_size(False)
    t.set_fontsize(7.5)
    for (r, c), cell in t.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_facecolor("#DFE9ED" if r == 0 else ("#F3F6F7" if r % 2 else "#FFFFFF"))
        if r == 0:
            cell.get_text().set_weight("semibold")
        elif c == 0:
            cell.get_text().set_color(run.colors[run.modules[r-1]])
    ax.text(0, .015, "Units are assigned by maximum sample activity.\nGate status uses archived Atlas31 diagnostics.",
            size=7.5, color="#5f6c75", va="bottom")


def rank_plot(fig, box, run, letter=None, rss=False):
    ax = region(fig, box, letter, "Rank selection")
    ax.spines[["top", "right"]].set_visible(False)
    d = run.ranks
    ax.plot(d["rank"], d.cophenetic, "o-", lw=1., ms=3.5, color="#558392")
    selected = d[d["rank"].eq(run.info["selected_rank"])]
    ax.scatter(selected["rank"], selected.cophenetic, s=48, color="#BD654D", zorder=3)
    ax.annotate(f"K = 13  |  CCC = {selected.cophenetic.item():.3f}",
                (13, selected.cophenetic.item()), (13.6, selected.cophenetic.item() - .013),
                size=8)
    ax.set(xlabel="nsNMF rank", ylabel="Cophenetic correlation (CCC)", xticks=np.arange(2, 21, 2))
    if rss:
        aux = ax.twinx()
        aux.plot(d["rank"], d.RSS, ".--", color="#a08055", lw=.8)
        aux.set_ylabel("Residual sum of squares", color="#a08055")
        aux.spines["top"].set_visible(False)


def consensus(fig, box, run, letter):
    region(fig, box, letter, "Rank-13 consensus").set_axis_off()
    _, _, w, h = box
    box_width = min(.61, h * .68 * fig.get_figheight() / (w * fig.get_figwidth()))
    heat = fig.add_axes(inner(box, .17, .08, box_width, .68))
    top = fig.add_axes(inner(box, .17, .88, box_width, .10))
    tree_side = fig.add_axes(inner(box, .02, .08, .14, .68))
    tree = dendrogram(run.consensus_tree, ax=top, no_labels=True, above_threshold_color=INK,
                      color_threshold=0)
    dendrogram(run.consensus_tree, ax=tree_side, no_labels=True, above_threshold_color=INK,
               color_threshold=0, orientation="left")
    tree_side.invert_yaxis()
    tree_side.set_axis_off()
    top.set_axis_off()
    order = tree["leaves"]
    im = heat.imshow(run.consensus[np.ix_(order, order)], cmap="RdYlBu_r", aspect="auto",
                     vmin=0, vmax=1, interpolation="nearest")
    heat.set(xticks=[], yticks=[], xlabel="Sample units", ylabel="Sample units")
    heat.set_ylabel("")
    tracks = fig.add_axes(inner(box, .17, .77, box_width, .10))
    cmt = [colors.to_rgb(run.colors[cm]) for cm in run.samples.CMT.iloc[order]]
    assigned = [colors.to_rgb(CM_COLORS[i-1]) for i in run.consensus_tracks.consensus_cluster.iloc[order]]
    silhouette = plt.colormaps["BrBG"]((run.consensus_tracks.silhouette.iloc[order] + 1) / 2)[:, :3]
    tracks.imshow(np.stack([cmt, assigned, silhouette]), aspect="auto", interpolation="nearest")
    tracks.set(xticks=[], yticks=[0, 1, 2], yticklabels=["Dominant CM", "Consensus", "Silhouette"])
    tracks.yaxis.tick_right()
    tiny_axis(tracks)
    cax = fig.add_axes(inner(box, .28 + box_width, .18, .025, .46))
    cb = fig.colorbar(im, cax=cax, ticks=[0, .5, 1])
    cb.ax.tick_params(labelsize=7)
    cax.set_title("Co-assignment\nfrequency", size=7)


def loadings_top(fig, box, run, count, letter=None):
    region(fig, box, letter, f"Top {count} cell subsets per factor").set_axis_off()
    ncols = 7
    maximum = run.weights.max().max()
    for i, cm in enumerate(run.modules):
        r, c = divmod(i, ncols)
        ax = fig.add_axes(inner(box, .035 + c / ncols, .08 + (1-r)*.47, .092, .37))
        archived = run.top15.loc[run.top15.cm.eq(cm)].sort_values("rank_in_factor").set_index("subCluster")
        weight = archived.weight
        if count > len(archived):
            remaining = run.weights.loc[~run.weights.index.isin(archived.index), cm]
            weight = pd.concat([weight, remaining.sort_index().sort_values(ascending=False, kind="stable")
                                .iloc[:count-len(archived)]])
        ax.barh(np.arange(len(weight)), weight, color=run.colors[cm],
                height=.84)
        ax.invert_yaxis()
        ax.set_title(cm, size=8, pad=3, weight="semibold")
        ax.set(xlim=(0, maximum * 1.03), yticks=np.arange(len(weight)),
               yticklabels=[run.codes[node] for node in weight.index])
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0, pad=2, labelsize=5.6)
        ax.tick_params(axis="x", length=2, pad=2, labelsize=6.5)
        ax.set_xticks([0, .1, .2] if maximum >= .2 else [0, .05, .1])
    fig.text(box[0] + box[2]/2, box[1], "nsNMF basis weight", ha="center", size=8)


def connectivity(fig, box, run, letter=None):
    title = "Network connectivity"
    ax = region(fig, box, letter, title)
    observed = run.topology.connectivity
    pos = np.arange(len(observed))
    boxes = [{"med": row.median, "q1": row.q1, "q3": row.q3,
              "whislo": row.low, "whishi": row.high} for row in run.null_boxplot.itertuples()]
    bp = ax.bxp(boxes, positions=pos, widths=.51, showfliers=False, patch_artist=True,
                boxprops={"facecolor": "#E1E6E8", "edgecolor": "#87949B", "linewidth": .8},
                medianprops={"color": "#405059", "linewidth": 1},
                capprops={"color": "#7E8B92"}, whiskerprops={"color": "#7E8B92"})
    observed_artist = ax.scatter(pos, observed, marker="D", s=22,
                                 c=[run.colors[cm] for cm in observed.index], zorder=3)
    ax.set(ylabel="Edge density", xticks=pos, xticklabels=observed.index,
           ylim=(0, max(.60, float(observed.max()) + .08)))
    ax.tick_params(axis="x", rotation=60, labelsize=6.5, length=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend([observed_artist, bp["boxes"][0]], ["Observed", "10,000 permutations"],
              loc="upper right", fontsize=7, frameon=False)
    ax.grid(axis="y", color="#e9edf0", linewidth=.5)


def sample_activity(fig, box, run, letter=None):
    region(fig, box, letter, "Relative module activity by sample unit").set_axis_off()
    data = run.ordered
    heat = fig.add_axes(inner(box, .075, .20, .78, .56))
    im = heat.imshow(data[run.modules].to_numpy().T, cmap="viridis", vmin=0, vmax=1,
                     interpolation="nearest", aspect="auto")
    heat.set(yticks=np.arange(len(run.modules)), yticklabels=run.modules, xticks=[])
    tiny_axis(heat)
    count = data.CMT.value_counts(sort=False).reindex(run.modules).to_numpy()
    starts = np.r_[0, np.cumsum(count)[:-1]]
    for i, (start, width) in enumerate(zip(starts, count)):
        heat.add_patch(patches.Rectangle((start-.5, i-.5), width, 1, color="white",
                                         fill=False, linewidth=.8))
    lines = fig.add_axes(inner(box, .075, .79, .78, .10))
    cmap = plt.colormaps["tab20"].colors + plt.colormaps["Dark2"].colors + plt.colormaps["Set3"].colors
    cancers = dict(zip(run.cancer_counts.columns, cmap))
    tracks = [[run.colors[value] for value in data.CMT], [cancers[value] for value in data.oncotree]]
    lines.imshow([[colors.to_rgb(c) for c in track] for track in tracks],
                 aspect="auto", interpolation="nearest")
    lines.set(yticks=[0, 1], yticklabels=["Dominant CM", "Cancer type"], xticks=[])
    lines.yaxis.tick_right()
    tiny_axis(lines)
    cax = fig.add_axes(inner(box, .87, .24, .024, .45))
    cb = fig.colorbar(im, cax=cax, ticks=[0, .5, 1])
    cb.ax.tick_params(labelsize=6.5)
    cax.set_title("H / ΣH", size=7)
    axis = heat.secondary_xaxis("bottom")
    tick_count = np.asarray(count)
    axis.set_xticks(starts + (tick_count-1)/2, [str(n) for n in tick_count])
    axis.tick_params(labelsize=6.5, length=0, pad=2)
    axis.spines["bottom"].set_visible(False)
    heat.set_xlabel("Sample count by dominant CM block", labelpad=13, fontsize=7)
    return cancers


def cancer_legend(fig, palette, anchor, columns, title=None):
    handles = [patches.Patch(facecolor=color, label=cancer) for cancer, color in palette.items()]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=anchor,
               ncol=columns, frameon=False, fontsize=7, columnspacing=1,
               handlelength=1, title=title, title_fontsize=8, alignment="left")


def equitability(fig, box, run, letter):
    ax = region(fig, box, letter, "Cancer-type diversity")
    d = run.equitability.sort_values()
    ax.barh(d.index, d, color=[run.colors[cm] for cm in d.index], height=.72)
    ax.set(xlim=(0, 1), xlabel="Shannon equitability")
    ax.tick_params(axis="y", labelsize=6.5, length=0)
    ax.spines[["right", "top", "left"]].set_visible(False)
    ax.grid(axis="x", color="#e9edf0", linewidth=.5)
    ax.set_axisbelow(True)


def full_weight_heatmap(fig, box, run):
    ax = region(fig, box, None, "All 133 cell-subset loadings")
    data = run.weights
    order = leaves_list(linkage(data, method="ward"))
    im = ax.imshow(data.to_numpy()[order], cmap="viridis",
                   aspect="auto", interpolation="nearest", vmin=0)
    ax.set(xticks=np.arange(len(run.modules)), xticklabels=run.modules, yticks=np.arange(len(data)),
           yticklabels=[run.codes[node] for node in data.index[order]])
    tiny_axis(ax)
    ax.tick_params(axis="y", labelsize=4)
    ax.tick_params(axis="x", rotation=55)
    cb = fig.colorbar(im, ax=ax, fraction=.038, pad=.035)
    cb.set_label("nsNMF basis weight")


def global_network(fig, box, run):
    ax = region(fig, box)
    import networkx as nx
    graph = nx.from_pandas_edgelist(run.global_edges, "subCluster1", "subCluster2")
    assert set(graph) == set(run.global_nodes.index)
    # Pack connected components so that small disconnected groups remain legible.
    components = sorted(nx.connected_components(graph), key=lambda group: (-len(group), sorted(group)))
    positions = {}
    if len(components) == 1:
        positions = nx.spring_layout(graph, seed=31, iterations=180)
    else:
        main = nx.spring_layout(graph.subgraph(sorted(components[0])), seed=31, iterations=180)
        positions.update({name: pos * .78 + np.array([-.22, 0]) for name, pos in main.items()})
        small_count = len(components) - 1
        for i, nodes in enumerate(components[1:]):
            macro = np.array([.94 + .23*(i // 9), .94 - 1.88*(i % 9) / max(1, min(small_count, 9)-1)])
            local = nx.circular_layout(sorted(nodes), scale=.07)
            positions.update({name: pos + macro for name, pos in local.items()})
    edges_and_nodes(ax, run, list(run.global_nodes.index), run.global_edges, positions, 4.5, 82,
                    global_view=True)
    cax = fig.add_axes(inner(box, .69, .035, .25, .024))
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=run.spec, cmap=EDGE),
                       cax=cax, orientation="horizontal", ticks=[.90, .95, 1])
    bar.ax.tick_params(labelsize=7, length=2)
    cax.set_title("Edge specificity", size=8)
    handles = [Line2D([], [], marker="o", ls="", mfc=c, mec="white", label=name) for name, c in LINEAGES.items()]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(.06, .053), ncol=5,
               fontsize=8, frameon=False)


def export_tables(run, out):
    node_key = pd.DataFrame({"code": run.codes, "parent": run.parents,
                             "number_of_modules": run.nodes.groupby("subCluster").size().reindex(run.weights.index, fill_value=0)})
    node_key.to_csv(out / "Node_label_key.tsv", sep="\t", index_label="atlas31_node")
    run.prevalence.to_csv(out / "Cancer_type_prevalence_OE.tsv", sep="\t")
    run.cancer_counts.to_csv(out / "Cancer_type_dominant_CM_counts.tsv", sep="\t")
    run.equitability.to_csv(out / "Shannon_equitability.tsv", sep="\t", header=["equitability"])
    columns = run.gate[["max_abs_cov_rho", "g2_coverage", "pass_all", "net_nodes",
                        "net_edges", "net_nodes_r05", "net_edges_r05"]]
    columns.to_csv(out / "Coverage_and_network_thresholds.tsv", sep="\t")


def draw_all(run, out):
    subtitle = "Atlas31 L4 v1.4 cluster view  |  1,084 sample units · 133 cell subsets · 13 factors"
    fig = frame((17, 14.5), "Atlas31 CoVarNet module networks", subtitle)
    flow(fig, [.045, .778, .91, .116], run, "a")
    network_grid(fig, [.045, .383, .91, .343], run, "b")
    prevalence_heatmap(fig, [.044, .049, .63, .280], run, "c")
    summary(fig, [.70, .049, .265, .280], run, "d")
    save(fig, out, "Main_Fig2_Atlas31_CoVarNet")

    fig = frame((17, 18), "Rank selection, cell-subset weights and sample activity", subtitle)
    rank_plot(fig, [.070, .739, .243, .158], run, "a")
    consensus(fig, [.362, .699, .295, .198], run, "b")
    connectivity(fig, [.712, .741, .246, .156], run, "d")
    loadings_top(fig, [.047, .353, .91, .294], run, 15, "c")
    palette = sample_activity(fig, [.048, .068, .647, .210], run, "e")
    cancer_legend(fig, palette, (.07, .021), 12)
    equitability(fig, [.75, .099, .195, .179], run, "f")
    save(fig, out, "Extended_Data_Fig3_Atlas31_NMF")

    fig = frame((17, 19.4), "Atlas31 pan-cancer module topology and distribution", subtitle)
    connectivity(fig, [.082, .798, .51, .10], run, "b")
    loadings_top(fig, [.047, .491, .91, .258], run, 20, "c")
    network_grid(fig, [.045, .204, .91, .243], run, "d")
    palette = sample_activity(fig, [.064, .035, .48, .127], run, "e")
    cancer_legend(fig, palette, (.638, .800), 5, "Cancer types in panel e")
    prevalence_heatmap(fig, [.566, .035, .386, .127], run, "f")
    save(fig, out, "Extended_Data_Fig11_12_Atlas31_PanCancer")

    fig = frame((17, 8), "Network sensitivity to the correlation threshold",
                "The stricter cutoff retains 9 nonempty networks, including 5 with cross-lineage edges.")
    network_grid(fig, [.055, .13, .89, .72], run, strict=True)
    save(fig, out, "Sensitivity_r05_Atlas31")

    fig = frame((9, 5), "Rank survey", "nsNMF across ranks 2–20 with 30 starts at each rank")
    rank_plot(fig, [.12, .16, .73, .66], run, rss=True)
    save(fig, out, "Tutorial_01_rank_survey")
    fig = frame((8, 13), "Full basis matrix", "Cell subsets are clustered by their loadings across all factors.")
    full_weight_heatmap(fig, [.14, .065, .76, .83], run)
    save(fig, out, "Tutorial_02_weight_all")
    fig = frame((17, 8.5), "Highest-weight subsets in each module", "Subset codes are listed in Node_label_key.tsv.")
    loadings_top(fig, [.055, .08, .89, .79], run, 15)
    save(fig, out, "Tutorial_03_weight_top")
    fig = frame((13, 5.5), "Module activity across Atlas31")
    palette = sample_activity(fig, [.083, .245, .88, .61], run)
    cancer_legend(fig, palette, (.095, .028), 11)
    save(fig, out, "Tutorial_04_distribution")
    fig = frame((17, 8), "The 13 CoVarNet networks", "Consistent cell-lineage colors across modules.")
    network_grid(fig, [.055, .13, .89, .72], run)
    save(fig, out, "Tutorial_05_network_each")
    fig = frame((12, 10), "Global CoVarNet network",
                f"{len(run.global_nodes)} subsets linked by {len(run.global_edges)} edges. "
                "Subset codes are listed in Node_label_key.tsv.")
    global_network(fig, [.065, .115, .87, .75], run)
    save(fig, out, "Tutorial_06_network_global")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "data" / "inputs")
    parser.add_argument("--output", type=Path, default=HERE / "figures")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    run = Run(args.data)
    export_tables(run, args.output)
    draw_all(run, args.output)
    print(f"Rendered Atlas31 CoVarNet outputs to {args.output}")


if __name__ == "__main__":
    main()
