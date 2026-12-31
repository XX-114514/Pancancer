import argparse
from collections import Counter
from contextlib import ExitStack
from html import escape
import math
import os
from pathlib import Path
import re

from PIL import Image, ImageChops
import pymupdf as pdf


FIGURE = "Figure_4_Atlas31_13CM"
PACKAGE = Path(__file__).resolve().parent.parent
WIDTH = 320 * 72 / 25.4
MARGIN = 14
GAP = 17
PANELS = (
    ("A", "Panel_A_CM_correlation", "Cell-subset correlations"),
    ("B", "Panel_B_Patient_CM_subtype", "Cell-subset abundance by dominant CM"),
    ("C", "Panel_C_PROGENy_pathways", "Differential pathways (PROGENy)"),
    ("D", "Panel_D_CytoSig_cytokines", "Differential cytokine activity (CytoSig)"),
    ("E", "Panel_E_DoRothEA_TFs", "Differential TF activity (DoRothEA A-C, top 45)"),
)


def visible_bounds(page):
    pixels = page.get_pixmap(matrix=pdf.Matrix(2, 2), alpha=False)
    rendered = Image.frombytes("RGB", (pixels.width, pixels.height), pixels.samples)
    white = Image.new("RGB", rendered.size, "white")
    bounds = ImageChops.difference(rendered, white).getbbox()
    if bounds is None:
        raise ValueError("Source panel is blank")
    bounds = [value / 2 + padding for value, padding in zip(bounds, (-3, -3, 3, 3))]
    return pdf.Rect(bounds) & page.rect


def panel_regions(page, name):
    crop = visible_bounds(page)
    if name in "AB":
        tiles = [pdf.Rect(tile["bbox"]) for tile in page.get_image_info()]
        body = pdf.Rect(tiles[0])
        for tile in tiles[1:]:
            body.include_rect(tile)
    else:
        # The original C-E heading is replaced with the shared A-E heading style.
        crop.y0 = 18.5
        body = max(
            (draw["rect"] for draw in page.get_drawings()
             if draw["rect"].width > 100 and 50 < draw["rect"].height < page.rect.height - 5),
            key=lambda rect: rect.get_area(),
        )
    return crop, body


def arrange_row(panels, baseline):
    available = WIDTH - 2 * MARGIN - (len(panels) - 1) * GAP
    matrix_height = available / sum(panel["crop"].width / panel["body"].height for panel in panels)
    scales = [matrix_height / panel["body"].height for panel in panels]
    matrix_top = baseline + 9 + max(
        (panel["body"].y0 - panel["crop"].y0) * scale
        for panel, scale in zip(panels, scales)
    )
    left = MARGIN
    for panel, scale in zip(panels, scales):
        crop = panel["crop"]
        top = matrix_top - (panel["body"].y0 - crop.y0) * scale
        target = pdf.Rect(left, top, left + crop.width * scale, top + crop.height * scale)
        panel.update(target=target, baseline=baseline)
        left = target.x1 + GAP
    return max(panel["target"].y1 for panel in panels)


def panel_words(page, clip):
    return Counter(item[4] for item in page.get_text("words", clip=clip))


def assemble(panel_dir, output_dir, font_path):
    with ExitStack() as stack:
        panels = []
        for name, stem, title in PANELS:
            source = stack.enter_context(pdf.open(panel_dir / f"{stem}.pdf"))
            crop, body = panel_regions(source[0], name)
            panels.append(dict(name=name, title=title, source=source, crop=crop, body=body))

        top_bottom = arrange_row(panels[:2], 25)
        bottom = arrange_row(panels[2:], top_bottom + 25)
        result = stack.enter_context(pdf.open())
        sheet = result.new_page(width=WIDTH, height=math.ceil(bottom + MARGIN))
        if font_path is not None:
            font = "ArialBold"
            sheet.insert_font(fontname=font, fontfile=str(font_path), set_simple=True)
            metrics = pdf.Font(fontfile=str(font_path))
        else:
            font = "hebo"
            metrics = pdf.Font(fontname=font)
        for panel in panels:
            target = panel["target"]
            title_x = target.x0 + 20
            if title_x + metrics.text_length(panel["title"], fontsize=10.3) > target.x1:
                raise ValueError(f"Panel {panel['name']} title exceeds column width")
            sheet.show_pdf_page(target, panel["source"], 0, clip=panel["crop"])
            sheet.insert_text((target.x0, panel["baseline"]), panel["name"], fontname=font, fontsize=14)
            sheet.insert_text((title_x, panel["baseline"] - 0.3), panel["title"], fontname=font, fontsize=10.3)

        result.set_metadata({"title": "Figure 4 | Pan-cancer atlas of 13 CMs"})
        figure = output_dir / f"{FIGURE}.pdf"
        result.save(figure, garbage=4, deflate=True)
        with pdf.open(figure) as verified:
            sheet = verified[0]
            for panel in panels:
                target = panel["target"] + (-0.5, -0.5, 0.5, 0.5)
                expected = panel_words(panel["source"][0], panel["crop"])
                if panel_words(sheet, target) != expected or not sheet.search_for(panel["title"]):
                    raise ValueError(f"Panel {panel['name']} text differs from its source")
            tile_count = sum(len(panel["source"][0].get_image_info()) for panel in panels)
            if len(sheet.get_image_info()) != tile_count:
                raise ValueError("The source heatmap tiles were not all retained")
            sheet.get_pixmap(dpi=600, alpha=False).save(output_dir / f"{FIGURE}.png")
    return figure


def append_caption(figure_file, caption_file, output):
    caption = caption_file.read_text(encoding="utf-8").strip()
    paragraphs = []
    for paragraph in caption.split("\n\n"):
        markup = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", escape(paragraph))
        markup = re.sub(r"(?<!\*)\*([^*]+)\*", r"<em>\1</em>", markup)
        paragraphs.append(f"<p>{markup}</p>")
    html = "\n".join(paragraphs)
    css = """
body { font-family: sans-serif; font-size: 10.5pt; line-height: 1.35; color: #151515; }
p { margin: 0 0 5pt; }
"""
    with pdf.open(figure_file) as original, pdf.open() as assembled, pdf.open() as measuring:
        figure = original[0]
        body_top = figure.rect.height + 7
        measure_height = 195
        scratch = measuring.new_page(width=figure.rect.width - 2 * MARGIN, height=measure_height)
        free, scale = scratch.insert_htmlbox(scratch.rect, html, css=css, scale_low=1)
        if free < 0 or scale != 1:
            raise ValueError("Caption exceeds the available space")
        body_bottom = body_top + measure_height - free + 3
        sheet = assembled.new_page(width=figure.rect.width, height=body_bottom + 12)
        sheet.show_pdf_page(figure.rect, original, 0)
        box = pdf.Rect(MARGIN, body_top, sheet.rect.width - MARGIN, body_bottom)
        if sheet.insert_htmlbox(box, html, css=css, scale_low=1)[0] < 0:
            raise ValueError("Caption did not fit its measured bounds")
        assembled.set_metadata({"title": "Figure 4 | Pan-cancer atlas of 13 CMs with manuscript caption"})
        assembled.subset_fonts()
        assembled.save(output, garbage=4, deflate=True)
        with pdf.open(output) as verified:
            sheet = verified[0]
            clip = pdf.Rect(0, body_top, sheet.rect.width, sheet.rect.height)
            text = sheet.get_text(clip=clip, flags=pdf.TEXTFLAGS_TEXT & ~pdf.TEXT_PRESERVE_LIGATURES)
            if text.split() != caption.replace("*", "").split():
                raise ValueError("The PDF caption differs from the Markdown caption")
            if sheet.get_pixmap(clip=figure.rect).samples != figure.get_pixmap().samples:
                raise ValueError("The figure and captioned PDF render differently in the panel area")


def main():
    parser = argparse.ArgumentParser(description="Reassemble Figure 4 from the five original panel PDFs.")
    parser.add_argument("--panels", type=Path, default=PACKAGE / "panels")
    parser.add_argument("--caption", type=Path, default=PACKAGE / f"{FIGURE}_caption.md")
    parser.add_argument("--output", type=Path, required=True, help="A new output directory.")
    parser.add_argument("--font", type=Path, help="Arial Bold font file. Defaults to Arial on Windows, Helvetica elsewhere.")
    args = parser.parse_args()
    font_path = args.font
    if font_path is None and "WINDIR" in os.environ:
        windows_font = Path(os.environ["WINDIR"]) / "Fonts" / "arialbd.ttf"
        if windows_font.is_file():
            font_path = windows_font
    args.output.mkdir(parents=True, exist_ok=False)
    figure = assemble(args.panels, args.output, font_path)
    append_caption(figure, args.caption, args.output / f"{FIGURE}_with_caption.pdf")


if __name__ == "__main__":
    main()
