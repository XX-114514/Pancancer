"""Rebuild named networks, single panels and the captioned PDF."""
import pandas as pd
import pymupdf
from plot_four_modules import panel
from plot_covarnet import HERE, Run, plt, LINEAGES, EDGE
from matplotlib.lines import Line2D

names = {
    "CM01": "Memory-like T cells and FOXP3 Tregs",
    "CM05": "Multilineage stress and immediate-early response",
    "CM09": "Cycling and exhaustion-like T cells with TNFRSF9 Tregs",
    "CM10": "CD16 NK cells, monocytes and TEMRA-like CD8 T cells",
}


def draw(ax, run, cm, letter):
    labels = panel(ax, run, cm, letter)
    title = next(t for t in ax.texts if t.get_text() == cm)
    title.set_text(f"{cm}   |   {names[cm]}")
    title.set_fontsize(13)
    return labels


def legend(fig, run, modules):
    groups = set(run.nodes.loc[run.nodes.cm.isin(modules), "majorCluster"])
    handles = [Line2D([], [], marker="o", ms=9, color=color, ls="", label=name)
               for name, color in LINEAGES.items() if name in groups]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(.39, .059),
               ncol=len(handles), frameon=False, fontsize=10, columnspacing=1, handletextpad=.3)
    axis = fig.add_axes([.76, .053, .14, .011])
    fig.colorbar(plt.cm.ScalarMappable(norm=run.spec, cmap=EDGE), cax=axis,
                 orientation="horizontal", ticks=[.90, .95, 1])
    axis.set_title("Edge specificity", size=9)


def save(fig, target, labels):
    fig.canvas.draw()
    boxes = [label.get_window_extent() for label in labels]
    assert all(t.axes.bbox.contains(b.x0, b.y0) and t.axes.bbox.contains(b.x1, b.y1)
               for t, b in zip(labels, boxes))
    assert not any(a.overlaps(b) for i, a in enumerate(boxes) for b in boxes[:i])
    fig.savefig(target.with_suffix(".pdf"))
    fig.savefig(target.with_suffix(".png"), dpi=300)
    plt.close(fig)


def main():
    run = Run(HERE / "data" / "inputs")
    assert list(names) == list(run.gate.index[run.gate.pass_all])
    fig, axes = plt.subplots(2, 2, figsize=(22, 11.4))
    fig.subplots_adjust(left=.012, right=.988, top=.866, bottom=.108, wspace=.025, hspace=.245)
    fig.text(.5, .952, "Four cell-subset modules in the Atlas31 pan-cancer atlas",
             fontsize=21, weight="semibold", ha="center")
    fig.text(.5, .922, "L4 v1.4 cluster view   ·   1,084 sample units   ·   Pearson r > 0.2",
             fontsize=11, ha="center", color="#53636F")
    labels = []
    for ax, cm, letter in zip(axes.flat, names, "abcd", strict=True):
        labels.extend(draw(ax, run, cm, letter))
        single, single_ax = plt.subplots(figsize=(11, 5.8))
        single.subplots_adjust(left=.01, right=.99, top=.87, bottom=.14)
        single_labels = draw(single_ax, run, cm, letter)
        legend(single, run, [cm])
        save(single, HERE / "panels" / f"Panel_{letter}_{cm}", single_labels)
    legend(fig, run, names)
    target = HERE / "Atlas31_four_modules"
    save(fig, target, labels)
    with pymupdf.open(target.with_suffix(".pdf")) as source, pymupdf.open() as doc:
        rect = source[0].rect
        page = doc.new_page(width=rect.width, height=rect.height + 172)
        page.show_pdf_page(rect, source, 0)
        caption = (HERE / "Atlas31_four_modules_caption.md").read_text(encoding="utf8")
        free = page.insert_textbox((60, rect.height, rect.width-60, page.rect.height-12),
                                   caption, fontsize=14, fontname="helv")
        assert free >= 0
        doc.save(HERE / "Atlas31_four_modules_with_caption.pdf", deflate=True)
    members = run.top15.loc[run.top15.cm.isin(names)].copy()
    members["module_name"] = members.cm.map(names)
    assert len(members.merge(run.nodes, validate="1:1")) == len(labels) == 60
    members.to_csv(HERE / "data/results/four_modules.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
