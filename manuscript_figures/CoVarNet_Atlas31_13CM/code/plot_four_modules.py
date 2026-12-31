"""Plot all gate-passing Atlas31 networks with exact cluster-node identifiers."""
from collections import Counter

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from plot_covarnet import EDGE, HERE, INK, LINEAGES, Run, plt


def panel(ax, run, cm, letter):
    members = run.nodes.loc[run.nodes.cm.eq(cm), "subCluster"]
    names = sorted(members, key=run.codes.get)
    edges = run.edges.loc[run.edges.cm.eq(cm)]
    gate = run.gate.loc[cm]
    assert len(set(names)) == len(names) == gate.net_nodes
    assert len(edges) == gate.net_edges
    assert set(names) == set(edges.subCluster1) | set(edges.subCluster2)
    angles = np.pi / 2 - (np.arange(len(names)) + .25) * 2 * np.pi / len(names)
    xy = dict(zip(names, np.column_stack([np.cos(angles), np.sin(angles)])))
    ax.set(xlim=(-3.10, 3.10), ylim=(-1.25, 1.25), aspect="equal")
    ax.set_axis_off()
    segments = [[xy[e.subCluster1], xy[e.subCluster2]] for e in edges.itertuples()]
    ax.add_collection(LineCollection(segments, colors=EDGE(run.spec(edges.spe)), linewidths=1.1))
    ax.text(.01, 1.04, letter, transform=ax.transAxes, fontsize=16, weight="bold")
    ax.text(.5, 1.04, cm, transform=ax.transAxes, fontsize=16, weight="bold", ha="center")
    ax.text(.5, .98, f"{len(names)} nodes  ·  {len(edges)} edges", transform=ax.transAxes,
            fontsize=10, color="#53636F", ha="center")
    labels = []
    for side in [-1, 1]:
        nodes = sorted([n for n in names if xy[n][0] * side > 0], key=lambda n: xy[n][1])
        for node, end_y in zip(nodes, np.linspace(-1.04, 1.04, len(nodes))):
            x, y = xy[node]
            hue = LINEAGES[run.parents[node]]
            ax.plot([x, side*1.12, side*1.19], [y, end_y, end_y], color="#87959F", lw=.8)
            ax.scatter(x, y, s=245, color=hue, ec="white", lw=1, zorder=4)
            labels.append(ax.text(side*1.23, end_y, node, va="center",
                                  ha="left" if side == 1 else "right", fontsize=9.4))
    return labels


def main():
    run = Run(HERE / "data" / "inputs")
    criteria = ["g1_seed", "g2_coverage", "g3_loso", "g4_perm"]
    assert run.gate[criteria].all(axis=1).equals(run.gate.pass_all)
    modules = run.gate.index[run.gate.pass_all].tolist()
    assert modules == ["CM01", "CM05", "CM09", "CM10"]
    fig, axes = plt.subplots(2, 2, figsize=(22, 11.4))
    fig.subplots_adjust(left=.012, right=.988, top=.866, bottom=.108, wspace=.025, hspace=.245)
    fig.text(.5, .952, "Atlas31 CoVarNet modules passing all four criteria",
             fontsize=21, weight="semibold", ha="center")
    fig.text(.5, .922, "L4 v1.4 cluster view   ·   1,084 sample units   ·   Pearson r > 0.2",
             fontsize=11, ha="center", color="#53636F")
    labels = []
    for ax, cm, letter in zip(axes.flat, modules, "abcd", strict=True):
        labels.extend(panel(ax, run, cm, letter))
    for x, y, w, h in [(.5, .122, 0, .766), (.035, .505, .93, 0)]:
        fig.add_artist(Line2D([x, x+w], [y, y+h], transform=fig.transFigure, lw=.8, color="#DFE6EA"))
    included = run.nodes.loc[run.nodes.cm.isin(modules)]
    assert Counter(t.get_text() for t in labels) == Counter(included.subCluster)
    handles = [Line2D([], [], marker="o", ms=10, color=hue, ls="", label=name)
               for name, hue in LINEAGES.items() if name in set(included.majorCluster)]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(.405, .058),
               ncol=len(handles), frameon=False, fontsize=11, handletextpad=.35)
    bar_ax = fig.add_axes([.747, .052, .138, .011])
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=run.spec, cmap=EDGE), cax=bar_ax,
                       orientation="horizontal", ticks=[.90, .95, 1])
    bar.ax.tick_params(labelsize=9, length=2)
    bar_ax.set_title("Edge specificity", size=10, pad=5, color=INK)
    fig.canvas.draw()
    boxes = [t.get_window_extent() for t in labels]
    assert all(t.axes.bbox.contains(b.x0, b.y0) and t.axes.bbox.contains(b.x1, b.y1)
               for t, b in zip(labels, boxes))
    assert not any(a.overlaps(b) for i, a in enumerate(boxes) for b in boxes[:i])
    target = HERE / "figures" / "Atlas31_four_modules_full_names"
    fig.savefig(target.with_suffix(".pdf"))
    fig.savefig(target.with_suffix(".png"), dpi=300)
    print(len(labels), "labels,", included.subCluster.nunique(), "distinct subsets")


if __name__ == "__main__":
    main()
