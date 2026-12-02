# Tile panel PDFs (each saved at final size) into one figure page, row by row.
# Panels keep their native size; letters are drawn at the top-left of each panel, and a
# margin around the tiles keeps the letters off the page edge.
import io
import os
import sys

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib.units import cm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

if "snakemake" in locals():
    panels = {key: snakemake.input[key] for key in snakemake.input.keys()}
    rows = snakemake.params["rows"]
    letters = snakemake.params.get("letters", {})
    out_path = snakemake.output["plot"]
else:
    panels = {"a": "plots/figures/RebuttalLRViews/a_factor1_egfr.pdf", "b": "plots/figures/RebuttalLRViews/b_factor1_scores.pdf",
              "c": "plots/figures/RebuttalLRViews/c_view_loadings.pdf", "d": "plots/figures/RebuttalLRViews/d_loading_r_per_view.pdf"}
    rows = [["a", "b"], ["c", "d"]]
    letters = {}
    out_path = "plots/figures/RebuttalLRViews/RebuttalLRViews.pdf"

PAGE_WIDTH = 17 * cm
MAX_HEIGHT = 25.7 * cm
GAP = 0.2 * cm
MARGIN = 0.3 * cm
LETTER_SIZE = 8
LETTER_ROOM = 0.35 * cm  # space above each row for its panel letters
# Arial Bold from the conda mscorefonts package
pdfmetrics.registerFont(TTFont("Arial-Bold", os.path.join(sys.prefix, "fonts", "arialbd.ttf")))

pages = {key: PdfReader(path).pages[0] for key, path in panels.items()}


def size(page):
    box = page.mediabox
    return float(box.width), float(box.height)


# Layout tree: a figure is a list of rows; a row is a list of entries placed side by side; an entry is a panel
# key, or a list stacked top to bottom whose items are panel keys or (nested) rows. Every panel reserves
# LETTER_ROOM above itself for its letter.
def box(node, horizontal):
    """Width and height of a node, including the letter room of its panels."""
    if isinstance(node, str):
        w, h = size(pages[node])
        return w, h + LETTER_ROOM
    sizes = [box(child, not horizontal) for child in node]
    if horizontal:
        return sum(w for w, _ in sizes) + GAP * (len(sizes) - 1), max(h for _, h in sizes)
    return max(w for w, _ in sizes), sum(h for _, h in sizes) + GAP * (len(sizes) - 1)


def place(node, x, top, horizontal, placements, letter_canvas):
    if isinstance(node, str):
        h = size(pages[node])[1]
        placements.append((node, x, top - LETTER_ROOM - h))
        letter_canvas.drawString(x, top - LETTER_SIZE, letters.get(node, node))
        return
    for child in node:
        w, h = box(child, not horizontal)
        place(child, x, top, not horizontal, placements, letter_canvas)
        if horizontal:
            x += w + GAP
        else:
            top -= h + GAP


def describe(node, horizontal):
    if isinstance(node, str):
        return node
    joined = ("+" if horizontal else "/").join(describe(child, not horizontal) for child in node)
    return joined if horizontal else "(" + joined + ")"


row_boxes = [box(row, True) for row in rows]
content_width = max([PAGE_WIDTH] + [w for w, _ in row_boxes])
content_height = sum(h for _, h in row_boxes) + GAP * (len(rows) - 1)
page_width = content_width + 2 * MARGIN
page_height = content_height + 2 * MARGIN

for row, (width, height) in zip(rows, row_boxes):
    print(f"row {describe(row, True)}: {width / cm:.1f} x {(height - LETTER_ROOM) / cm:.1f} cm")
print(f"figure: {content_width / cm:.1f} x {content_height / cm:.1f} cm, page with margin: "
      f"{page_width / cm:.1f} x {page_height / cm:.1f} cm")
if max(w for w, _ in row_boxes) > PAGE_WIDTH + 0.01:
    print(f"WARNING: wider than {PAGE_WIDTH / cm:.1f} cm")
if content_height > MAX_HEIGHT:
    print(f"WARNING: taller than {MAX_HEIGHT / cm:.1f} cm")

# Letters on a blank page of the final size, then panels merged on top
buffer = io.BytesIO()
letter_canvas = canvas.Canvas(buffer, pagesize=(page_width, page_height))
letter_canvas.setFont("Arial-Bold", LETTER_SIZE)
placements = []
top = page_height - MARGIN
for row, (_, height) in zip(rows, row_boxes):
    place(row, MARGIN, top, True, placements, letter_canvas)
    top -= height + GAP
letter_canvas.save()
buffer.seek(0)

writer = PdfWriter()
figure = writer.add_page(PdfReader(buffer).pages[0])
for key, x, y in placements:
    box = pages[key].mediabox
    transform = Transformation().translate(x - float(box.left), y - float(box.bottom))
    figure.merge_transformed_page(pages[key], transform)
# Merging leaves the page content uncompressed and the panels' old streams orphaned
figure.compress_content_streams()
writer.compress_identical_objects(remove_identicals=True, remove_orphans=True)
with open(out_path, "wb") as handle:
    writer.write(handle)
