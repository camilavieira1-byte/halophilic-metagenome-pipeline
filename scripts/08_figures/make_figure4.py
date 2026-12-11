#!/usr/bin/env python3
"""Assemble Figure 4 of the global saline microbiome BGC paper.

Panels
  A  bacterial phylogeny (1,802 MAGs, GTDB-Tk r232 bac120), iTOL SVG export
  B  archaeal phylogeny (227 MAGs, ar53), iTOL SVG export
  C  Fritz & Purvis D per BGC class        ) both already drawn by
  D  Firth odds ratios, Archaea vs Bacteria ) scripts/08_figures/figure_phylosignal.R

The two tree panels are placed at the SAME magnification - their widths are set
in proportion to their export widths - so that the outer BGC-region bar rings,
which iTOL already normalises to one scale (WIDTH 150 bacterial / 30 archaeal),
are also comparable on the printed page.

The key is redrawn here at 7 pt from legend_panel.svg's own colours rather than
scaled down from that file, where it printed at under 3 pt at page width.

Usage
  python3 make_figure4.py BAC120.svg AR53.svg legend_panel.svg \
                          figure_phylosignal.png Figure4.png

Requires: matplotlib, numpy, Pillow, and rsvg-convert on PATH.
"""
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "text.hinting": "no_hinting",   # glyph positions as in the submitted figure
    "pdf.fonttype": 42,             # embed TrueType, not Type 3
    "ps.fonttype": 42,
    "savefig.bbox": "standard",     # keep the page exactly PAGE_W wide
})
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Rectangle
from PIL import Image

Image.MAX_IMAGE_PIXELS = None

PAGE_W = 7.2          # inches, journal double-column width
DPI = 400
ZOOM = 3.0            # rsvg-convert zoom for the tree exports
LETTER_STRIP = 0.24   # inches reserved above the trees for the A/B letters
GAP = 0.14            # trees -> legend
LEGEND_H = 1.22
GAP2 = 0.20           # legend -> panels C/D
PANEL_CD_W = 6.90
BAR_MAX = 45          # largest antiSMASH region count (bacterial panel)
BAR_TICKS = (0, 10, 20, 30, 40)   # same grid lines as the iTOL bar rings

FONT_ENTRY, FONT_HEADER, FONT_LETTER = 7, 8, 11
ROW_H, SWATCH = 0.1235, 0.080


# --------------------------------------------------------------------------
# 1. the key, read out of legend_panel.svg so its colours cannot drift from
#    the ones the iTOL dataset files render
# --------------------------------------------------------------------------
def parse_legend(svg_path):
    """-> {header: [(hex colour, label), ...]} in document order."""
    root = ET.parse(svg_path).getroot()
    nodes = []
    for el in root.iter():
        tag = el.tag.split("}")[-1]
        a = el.attrib
        if tag == "rect" and "x" in a:                      # skip the backdrop
            nodes.append(("swatch", float(a["x"]), float(a["y"]) + float(a["height"]) / 2,
                          a.get("fill", ""), "rect"))
        elif tag == "circle":
            nodes.append(("swatch", float(a["cx"]) - float(a["r"]), float(a["cy"]),
                          a.get("fill", ""), "circle"))
        elif tag == "text":
            nodes.append(("text", float(a.get("x", 0)), float(a.get("y", 0)),
                          "".join(el.itertext()).strip(), None))

    swatches = [n for n in nodes if n[0] == "swatch"]
    texts = [n for n in nodes if n[0] == "text"]

    # a swatch's label is the first text to its right on the same row
    used, pairs = set(), []
    for _, sx, sy, colour, _shape in swatches:
        cands = [(tx - sx, i) for i, (_, tx, ty, _t, _) in enumerate(texts)
                 if tx > sx and abs(ty - sy) < 9 and i not in used]
        if not cands:
            continue
        _, i = min(cands)
        used.add(i)
        pairs.append((sx, sy, colour, texts[i][3]))

    # whatever is left is a header; a swatch belongs to the lowest header that
    # sits above it and starts at or left of its own column
    headers = [(ty, tx, t) for i, (_, tx, ty, t, _) in enumerate(texts)
               if i not in used]
    groups, order = {}, []
    for sx, sy, colour, label in pairs:
        above = [(ty, tx, t) for ty, tx, t in headers if ty <= sy and tx <= sx + 1]
        head = max(above)[2] if above else "other"
        if head not in groups:
            groups[head] = []
            order.append(head)
        groups[head].append((colour, label))
    return {h: groups[h] for h in order}


# --------------------------------------------------------------------------
# 2. the tree exports
# --------------------------------------------------------------------------
def render_svg(svg_path, zoom=ZOOM):
    """Rasterise an iTOL SVG export and trim its white margin."""
    with tempfile.TemporaryDirectory() as tmp:
        png = str(Path(tmp) / "t.png")
        subprocess.run(["rsvg-convert", "-z", str(zoom), "-b", "white",
                        "-o", png, str(svg_path)], check=True)
        im = Image.open(png).convert("RGB")
        a = np.asarray(im)
        nz = np.where((a < 250).any(axis=2))
        box = (max(0, nz[1].min() - 8), max(0, nz[0].min() - 8),
               min(a.shape[1], nz[1].max() + 9), min(a.shape[0], nz[0].max() + 9))
        return np.asarray(im.crop(box))


def strip_baked_letters(png_path):
    """figure_phylosignal.png carries its own A/B glyphs; paint them out and
    return the image plus the boxes, so C and D can be drawn in their place."""
    img = np.asarray(Image.open(png_path).convert("RGB"))

    def glyph_box(r0, r1, c0, c1):
        ys, xs = np.where((img[r0:r1, c0:c1] < 120).any(axis=2))
        return (c0 + xs.min(), r0 + ys.min(), c0 + xs.max(), r0 + ys.max())

    boxes = [glyph_box(20, 180, 20, 220), glyph_box(20, 180, 1860, 2080)]
    out = img.copy()
    for b in boxes:
        out[max(0, b[1] - 10):b[3] + 11, max(0, b[0] - 10):b[2] + 11] = 255
    return out, boxes


# --------------------------------------------------------------------------
# 3. compose
# --------------------------------------------------------------------------
def build(bac_svg, arc_svg, legend_svg, phylo_png, out_png):
    groups = parse_legend(legend_svg)
    bac, arc = render_svg(bac_svg), render_svg(arc_svg)
    phy, boxes = strip_baked_letters(phylo_png)

    avail = PAGE_W - 0.10 - 0.12
    span = bac.shape[1] + arc.shape[1]
    wA = avail * bac.shape[1] / span
    hA = wA * bac.shape[0] / bac.shape[1]
    wB = avail * arc.shape[1] / span
    hB = wB * arc.shape[0] / arc.shape[1]
    assert abs(wA / bac.shape[1] - wB / arc.shape[1]) < 1e-9, "panels differ in scale"
    tree_h = max(hA, hB)

    hP = PANEL_CD_W * phy.shape[0] / phy.shape[1]
    xP = (PAGE_W - PANEL_CD_W) / 2
    H = LETTER_STRIP + tree_h + GAP + LEGEND_H + GAP2 + hP + 0.05

    fig = plt.figure(figsize=(PAGE_W, H))

    def place(img, x, y, w, h):
        ax = fig.add_axes([x / PAGE_W, 1 - (y + h) / H, w / PAGE_W, h / H])
        ax.imshow(img, interpolation="lanczos")
        ax.axis("off")

    xB = 0.05 + wA + 0.12
    place(bac, 0.05, LETTER_STRIP, wA, hA)
    place(arc, xB, LETTER_STRIP, wB, hB)
    y_cd = LETTER_STRIP + tree_h + GAP + LEGEND_H + GAP2
    place(phy, xP, y_cd, PANEL_CD_W, hP)

    # ---- key ----
    y_leg = LETTER_STRIP + tree_h + GAP
    lax = fig.add_axes([0.0, 1 - (y_leg + LEGEND_H) / H, 1.0, LEGEND_H / H])
    lax.set_xlim(0, PAGE_W)
    lax.set_ylim(LEGEND_H, 0)
    lax.axis("off")

    def entry(x, y, colour, label, shape="rect"):
        if shape == "rect":
            lax.add_patch(Rectangle((x, y - SWATCH * 0.78), SWATCH, SWATCH,
                                    facecolor=colour, edgecolor="#555",
                                    linewidth=0.3, clip_on=False))
        else:
            lax.add_patch(Circle((x + SWATCH / 2, y - SWATCH * 0.28), SWATCH * 0.52,
                                 facecolor=colour, edgecolor="none", clip_on=False))
        lax.text(x + SWATCH + 0.035, y, label, fontsize=FONT_ENTRY,
                 va="center", ha="left")

    def header(x, y, text):
        lax.text(x, y, text, fontsize=FONT_HEADER, fontweight="bold",
                 va="center", ha="left")

    y0, drop = 0.13, 0.17
    bacterial = groups["Bacterial phyla (GTDB r232)"]
    archaeal = groups["Archaeal phyla (GTDB r232)"]
    classes = groups["BGC class present in genome"]

    header(0.05, y0, "Bacterial phyla (GTDB r232)")
    for i, (c, t) in enumerate(bacterial):           # 3 sub-columns of 8
        entry(0.05 + (i // 8) * 1.05, y0 + drop + (i % 8) * ROW_H, c, t)
    header(3.32, y0, "Archaeal phyla")
    for i, (c, t) in enumerate(archaeal):
        entry(3.32, y0 + drop + i * ROW_H, c, t)
    header(4.62, y0, "BGC class")
    for i, (c, t) in enumerate(classes):
        entry(4.62, y0 + drop + i * ROW_H, c, t, shape="circle")
    header(5.90, y0, "Virus-host link")
    entry(5.90, y0 + drop, "#000000", "≥1 vOTU linked")

    header(5.90, y0 + drop + 2 * ROW_H, "BGC regions")
    bx, bw, by = 5.90, 1.12, y0 + drop + 3 * ROW_H
    lax.add_patch(Rectangle((bx, by - 0.042), bw, 0.072,
                            facecolor="#4575b4", edgecolor="none", clip_on=False))
    for v in BAR_TICKS:
        xx = bx + bw * v / BAR_MAX
        if v:
            lax.plot([xx, xx], [by - 0.042, by + 0.030], color="white", lw=0.7)
        lax.text(xx, by + 0.105, str(v), fontsize=FONT_ENTRY, ha="center", va="center")

    # ---- panel letters ----
    style = dict(fontsize=FONT_LETTER, fontweight="bold", va="top", ha="left")
    fig.text(0.05 / PAGE_W, 1 - 0.035 / H, "A", **style)
    fig.text(xB / PAGE_W, 1 - 0.035 / H, "B", **style)
    for letter, b in zip("CD", boxes):
        fig.text((xP + PANEL_CD_W * (b[0] - 6) / phy.shape[1]) / PAGE_W,
                 1 - (y_cd + hP * (b[1] - 6) / phy.shape[0]) / H, letter, **style)

    fig.savefig(out_png, dpi=DPI)
    plt.close(fig)
    print(f"{out_png}: {PAGE_W} x {H:.2f} in at {DPI} dpi; "
          f"magnification {wA / bac.shape[1]:.6f} in/px in both tree panels")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    build(*sys.argv[1:])
