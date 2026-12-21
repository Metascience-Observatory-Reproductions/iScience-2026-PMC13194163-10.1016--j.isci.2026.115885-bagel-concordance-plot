"""Read the plotted points of Figure S2 (page 3 of the supplementary Document S1, mmc1.pdf).

The figure is vector graphics. Each dot is one filled and stroked circle (8 Bezier segments):
2,000 grey dots (the "genomic background"), then 10 red dots (the labelled hits), drawn in
that order. A dot's position is the centre of its bounding box, in PDF points.

Axis calibration: the tick labels are drawn as glyph outlines, not text, so their values are
read off the page (x: 0 to 6; y: -15 to 25 in steps of 5). Each labelled tick has a grid line,
and the grid lines are vector strokes, so the calibration uses the grid lines' exact positions.

Writes:
  <NAME>.csv  one row per dot: dot number in drawing order, colour, gene label (red dots),
              x_pt, y_pt and the axis values (MAGeCK -log10 p, BAGEL BF)
  axes.csv    the grid lines used for the calibration, and the two dashed reference lines

Run:  python extract_figure_points.py   (needs sources/mmc1.pdf; the CSVs are committed)
"""

import csv
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
NAME = "iScience-2026-PMC13194163-10.1016--j.isci.2026.115885-bagel-concordance-plot"
PDF = HERE / "sources" / "mmc1.pdf"
PAGE = 3

X_TICKS = [0, 1, 2, 3, 4, 5, 6]                       # labels under the vertical grid lines, left to right
Y_TICKS = [25, 20, 15, 10, 5, 0, -5, -10, -15]        # labels beside the horizontal grid lines, top to bottom
GRID = (0.80, 0.80, 0.80)                             # grid line colour (rounded)
GREY = (0.49, 0.49, 0.49)                             # background dot fill (rounded)
RED = (0.99, 0.09, 0.06)                              # hit dot fill (rounded)
# Gene labels next to the 10 red dots, in the order the red dots are drawn (read from the page;
# the labels are glyph outlines). Same order as the x axis of Figure S3B.
GENES = ["Ube2f", "Crebbp", "Plcb3", "Sav1", "Nfkb2", "Kmt2d", "Eif4g2", "Pex2", "Mlxipl", "Cbl"]


def rnd(c):
    return tuple(round(v, 2) for v in c) if c else None


def main():
    page = fitz.open(str(PDF))[PAGE - 1]
    drawings = page.get_drawings()

    # grid lines: full-width / full-height strokes in the grid colour, inside the plot frame
    vert = sorted(d["rect"].x0 for d in drawings if d["type"] == "s" and rnd(d.get("color")) == GRID
                  and d["rect"].width == 0 and d["rect"].height > 200)
    horiz = sorted(d["rect"].y0 for d in drawings if d["type"] == "s" and rnd(d.get("color")) == GRID
                   and d["rect"].height == 0 and d["rect"].width > 300)
    frame_x = (vert[0], vert[-1])                 # the plot frame's left and right edges
    frame_y = (horiz[0], horiz[-1])               # the frame's top and bottom edges
    xgrid = [v for v in vert if v not in frame_x]
    ygrid = [h for h in horiz if h not in frame_y]
    assert len(xgrid) == len(X_TICKS) and len(ygrid) == len(Y_TICKS), (len(xgrid), len(ygrid))
    bx, ax_ = np.polyfit(xgrid, X_TICKS, 1)       # value = ax_ + bx * x_pt
    by, ay = np.polyfit(ygrid, Y_TICKS, 1)
    dashed = [d for d in drawings if d["type"] == "s" and d.get("dashes", "[] 0") != "[] 0"
              and (d["rect"].height > 200 or d["rect"].width > 300)]

    with open(HERE / "axes.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["axis", "what", "pt", "value"])
        for pt, v in zip(xgrid, X_TICKS):
            w.writerow(["x", "grid line at tick", repr(pt), v])
        for pt, v in zip(ygrid, Y_TICKS):
            w.writerow(["y", "grid line at tick", repr(pt), v])
        for d in dashed:
            if d["rect"].height > 200:
                w.writerow(["x", "dashed line (legend: p=0.05)", repr(d["rect"].x0), repr(float(ax_ + bx * d["rect"].x0))])
            else:
                w.writerow(["y", "dashed line (legend: BF threshold)", repr(d["rect"].y0), repr(float(ay + by * d["rect"].y0))])

    rows = []
    for colour, fill in (("grey", GREY), ("red", RED)):
        dots = [d for d in drawings if rnd(d.get("fill")) == fill and len(d["items"]) == 8
                and all(it[0] == "c" for it in d["items"]) and d["rect"].width < 6]
        for k, d in enumerate(dots):
            x = (d["rect"].x0 + d["rect"].x1) / 2
            y = (d["rect"].y0 + d["rect"].y1) / 2
            rows.append({"colour": colour, "dot": k + 1, "gene": GENES[k] if colour == "red" else "",
                         "x_pt": repr(x), "y_pt": repr(y),
                         "mageck_neg_log10_p": repr(float(ax_ + bx * x)), "bagel_bf": repr(float(ay + by * y))})
    assert sum(r["colour"] == "grey" for r in rows) == 2000 and sum(r["colour"] == "red" for r in rows) == 10
    with open(HERE / f"{NAME}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"x: {bx:.6f} units/pt (grid lines {xgrid[0]:.3f}-{xgrid[-1]:.3f} pt); "
          f"y: {by:.6f} units/pt (grid lines {ygrid[0]:.3f}-{ygrid[-1]:.3f} pt)")
    print(f"wrote {NAME}.csv ({len(rows)} dots) and axes.csv")


if __name__ == "__main__":
    main()
