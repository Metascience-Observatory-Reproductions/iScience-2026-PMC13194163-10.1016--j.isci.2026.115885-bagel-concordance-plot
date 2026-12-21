"""Draw which plotted dots of Figure S2 the generator reproduces.

Reads <NAME>.csv and axes.csv (extract_figure_points.py) and compare.csv (replay.py). The
article is CC BY-NC-ND, so the committed image contains no pixels of the published figure:
overlays/figure_S2_overlay.png redraws the panel from the coordinates read out of the PDF
(grid lines, dashed reference lines, grey and red dots, gene labels), in PDF points.
  left:  the panel redrawn as read from the PDF, nothing added;
  right: the same, with a red ring around every dot replay.py reproduces, a black + at the
         generated (x, y), a grey ring around any dot not reproduced, and the recipe of each
         group of dots.
If sources/mmc1.pdf is present, the same markers are also drawn on the published page crop, for
local checking only, in sources/overlays_local/figure_S2_published_overlay.png (not committed).

Run:  python make_overlays.py   (after python replay.py)
"""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
NAME = "iScience-2026-PMC13194163-10.1016--j.isci.2026.115885-bagel-concordance-plot"
PDF = HERE / "sources" / "mmc1.pdf"
PAGE = 3
PX_PER_PT = 6
CROP = (90, 72, 545, 372)          # x0, y0, x1, y1 in pt: the plot with its axes
GREY = "#7d7d7e"
RED = "#fc170f"


def read():
    dots = list(csv.DictReader(open(HERE / f"{NAME}.csv", encoding="utf-8")))
    comp = {(r["colour"], r["dot"]): r for r in csv.DictReader(open(HERE / "compare.csv", encoding="utf-8"))}
    axes = list(csv.DictReader(open(HERE / "axes.csv", encoding="utf-8")))
    cal = {}
    for a in ("x", "y"):
        pts = [(float(r["pt"]), float(r["value"])) for r in axes if r["axis"] == a and r["what"] == "grid line at tick"]
        b, c = np.polyfit([p[1] for p in pts], [p[0] for p in pts], 1)        # pt = c + b * value
        cal[a] = (c, b, pts)
    return dots, comp, axes, cal


def redraw(ax, dots, axes, cal):
    """The panel as read from the PDF: grid lines with their tick values, dashed lines, dots, labels."""
    xpts, ypts = cal["x"][2], cal["y"][2]
    xlo, xhi = xpts[0][0] - 17.3, 505.2          # the frame's edges, as in the PDF
    ylo, yhi = ypts[0][0] - 9.8, 349.5
    for pt, v in xpts:
        ax.plot([pt, pt], [ylo, yhi], color="#cccccc", lw=0.4, zorder=0)
        ax.text(pt, yhi + 7, f"{v:g}", ha="center", va="center", fontsize=5)
    for pt, v in ypts:
        ax.plot([xlo, xhi], [pt, pt], color="#cccccc", lw=0.4, zorder=0)
        ax.text(xlo - 4, pt, f"{v:g}", ha="right", va="center", fontsize=5)
    ax.plot([xlo, xhi, xhi, xlo, xlo], [ylo, ylo, yhi, yhi, ylo], color="#cccccc", lw=0.4, zorder=0)
    for a in axes:
        if a["what"].startswith("dashed"):
            pt = float(a["pt"])
            if a["axis"] == "x":
                ax.plot([pt, pt], [ylo, yhi], "--", color="#2516fe", lw=0.4, zorder=0)
            else:
                ax.plot([xlo, xhi], [pt, pt], "--", color="#267d0f", lw=0.4, zorder=0)
    ax.text((xlo + xhi) / 2, yhi + 16, "MAGeCK Significance [-log10(p-value)]", ha="center", fontsize=5.5)
    ax.text(xlo - 20, (ylo + yhi) / 2, "BAGEL Bayes Factor (Essentiality Score)", rotation=90, ha="center",
            va="center", fontsize=5.5)
    # text printed in the figure itself (read from the page; glyph outlines, not PDF text)
    ax.text(175, 93, "Spearman \u03c1 = -0.002", fontsize=5.5, fontweight="bold",
            bbox=dict(boxstyle="square,pad=0.3", fc="white", ec="#555555", lw=0.4))
    ax.plot([446, 457], [332, 332], "--", color="#2516fe", lw=0.4)
    ax.text(460, 332, "p=0.05", fontsize=4.5, va="center")
    ax.plot([446, 457], [341, 341], "--", color="#267d0f", lw=0.4)
    ax.text(460, 341, "BF threshold", fontsize=4.5, va="center")
    for d in dots:
        x, y = float(d["x_pt"]), float(d["y_pt"])
        if d["colour"] == "grey":
            ax.plot(x, y, "o", ms=1.5, color=GREY, alpha=0.4, mec="none")
        else:
            ax.plot(x, y, "o", ms=2.6, color=RED, mec="black", mew=0.3)
            ax.text(x + 4, y - 3, d["gene"], fontsize=4.5, fontweight="bold")


def markers(ax, dots, comp, cal):
    n_ok = n = 0
    worst = 0.0
    for d in dots:
        c = comp[d["colour"], d["dot"]]
        ok = all(abs(float(c[f"{a}_published"]) - float(c[f"{a}_generated"])) <= 0.01 * abs(1 / cal[a][1])
                 for a in ("x", "y"))
        worst = max(worst, abs(float(c["x_diff"])), abs(float(c["y_diff"])))
        n += 1
        n_ok += ok
        x, y = float(d["x_pt"]), float(d["y_pt"])
        big = d["colour"] == "red"
        ax.plot(x, y, "o", ms=4.2 if big else 2.2, mfc="none", mec="red" if ok else "grey", mew=0.5 if big else 0.18)
        if ok:
            gx = cal["x"][0] + cal["x"][1] * float(c["x_generated"])
            gy = cal["y"][0] + cal["y"][1] * float(c["y_generated"])
            ax.plot(gx, gy, "+", ms=2.6 if big else 1.2, color="black", mew=0.4 if big else 0.15)
    ax.text(330, 290, "1,990 grey dots: draws 0-1999 (uniform)\nx = -log10(u)\n"
            "BF = 5 z, normal draws 1552-3551", fontsize=4.5, color="darkred", va="top")
    ax.text(360, 180, "10 red dots (rows from choice):\nx = 4 + 3 u, BF = 15 + 10 u\n"
            "(uniform draws after choice;\ngrey dot of the same row underneath)", fontsize=4.5, color="darkred", va="top")
    return n_ok, n, worst


def legend(ax, worst):
    ax.plot([], [], "o", mfc="none", mec="red", ms=4, label="dot reproduced by the generator")
    ax.plot([], [], "+", color="black", ms=4, label="generated value")
    ax.plot([], [], "o", mfc="none", mec="grey", ms=4, label="dot not reproduced")
    ax.legend(loc="center right", bbox_to_anchor=(0.97, 0.42), fontsize=4.5, frameon=True,
              title=f"largest |published - generated| = {worst:.1e} axis units", title_fontsize=4.5)


def main():
    dots, comp, axes, cal = read()
    (HERE / "overlays").mkdir(exist_ok=True)
    x0, y0, x1, y1 = CROP
    for local in (False, True):
        if local and not PDF.exists():
            continue
        w, h = (x1 - x0) / 72, (y1 - y0) / 72
        f, axs = plt.subplots(1, 2, figsize=(2 * w, h + 0.4), dpi=PX_PER_PT * 72 / 2)
        for ax in axs:
            if local:
                import fitz
                pix = fitz.open(str(PDF))[PAGE - 1].get_pixmap(dpi=PX_PER_PT * 72, clip=fitz.Rect(*CROP))
                img = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)
                ax.imshow(img[:, :, :3], extent=(x0, x1, y1, y0))
            else:
                redraw(ax, dots, axes, cal)
            ax.set_xlim(x0, x1)
            ax.set_ylim(y1, y0)
            ax.set_aspect("equal")
            ax.axis("off")
        n_ok, n, worst = markers(axs[1], dots, comp, cal)
        legend(axs[1], worst)
        what = "published page crop" if local else "redrawn from the dot coordinates in the PDF"
        axs[0].set_title(f"Figure S2, {what}", fontsize=6)
        axs[1].set_title(f"Figure S2: {n_ok} of {n} dots reproduced by np.random.seed(42); uniform, normal, choice",
                         fontsize=6)
        f.tight_layout()
        if local:
            out = HERE / "sources" / "overlays_local" / "figure_S2_published_overlay.png"
            out.parent.mkdir(exist_ok=True)
        else:
            out = HERE / "overlays" / "figure_S2_overlay.png"
        f.savefig(out)
        plt.close(f)
        print(f"wrote {out.relative_to(HERE)}: {n_ok} of {n} dots reproduced")


if __name__ == "__main__":
    main()
