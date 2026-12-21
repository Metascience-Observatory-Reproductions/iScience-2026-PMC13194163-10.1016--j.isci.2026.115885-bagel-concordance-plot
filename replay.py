"""Regenerate the 2,010 plotted points of Figure S2 (supplementary Document S1, page 3) with
NumPy's legacy generator seeded with 42, and compare them with the positions read from the PDF.

One program, seeded once, drawing in this order:
  1. 2,000 uniforms u; MAGeCK -log10(p) = -log10(u)            (x of the 2,000 grey dots)
  2. 2,000 normals; BAGEL BF = normal(0, 5)                      (y of the grey dots)
  3. 10 rows picked with np.random.choice(2000, 10, replace=False)
  4. for each picked row in turn: x = uniform(4, 7), y = uniform(15, 25)
     (these replace the row's values; the 10 red "hit" dots are these 10 rows)

A published coordinate counts as reproduced when it lies within 0.01 pt of the generated value
on the page, converted to axis units with the grid-line calibration in axes.csv
(0.01 pt = 0.00019 x units = 0.0016 BF units). PDF coordinates are stored to about 0.001 pt.

Reads <NAME>.csv (extract_figure_points.py) and axes.csv; writes compare.csv; exits 1 on any
mismatch.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NAME = "iScience-2026-PMC13194163-10.1016--j.isci.2026.115885-bagel-concordance-plot"
TOL_PT = 0.01
GENES = ["Ube2f", "Crebbp", "Plcb3", "Sav1", "Nfkb2", "Kmt2d", "Eif4g2", "Pex2", "Mlxipl", "Cbl"]


def generate():
    np.random.seed(42)
    n_genes = 2000
    mageck_p = np.random.uniform(0, 1, n_genes)          # draws 0-1999 (uniform)
    bagel_bf = np.random.normal(0, 5, n_genes)           # normal draws 1552-3551 of the seed-42 normal stream
    mageck_sig = -np.log10(mageck_p)
    hit_rows = np.random.choice(n_genes, 10, replace=False)
    hits = []
    for gene, row in zip(GENES, hit_rows):
        mageck_sig[row] = np.random.uniform(4, 7)
        bagel_bf[row] = np.random.uniform(15, 25)
        hits.append((gene, int(row), mageck_sig[row], bagel_bf[row]))
    return mageck_sig, bagel_bf, hits


def main():
    x_gen, y_gen, hits = generate()
    axes = list(csv.DictReader(open(HERE / "axes.csv", encoding="utf-8")))
    cal = {}
    for a in ("x", "y"):
        pts = [(float(r["pt"]), float(r["value"])) for r in axes if r["axis"] == a and r["what"] == "grid line at tick"]
        cal[a] = abs(np.polyfit([p[0] for p in pts], [p[1] for p in pts], 1)[0])   # units per pt
    tol = {a: TOL_PT * cal[a] for a in cal}

    dots = list(csv.DictReader(open(HERE / f"{NAME}.csv", encoding="utf-8")))
    out = []
    n_ok = n = 0
    worst = {"x": 0.0, "y": 0.0}
    tally = {}
    for d in dots:
        k = int(d["dot"]) - 1
        if d["colour"] == "grey":
            row, gene = k, ""
            if any(h[1] == row for h in hits):
                gene = next(h[0] for h in hits if h[1] == row)
        else:
            gene, row = hits[k][0], hits[k][1]
            assert gene == d["gene"], (gene, d["gene"])
        rec = {"colour": d["colour"], "dot": d["dot"], "gene": gene, "row": row}
        ok_both = True
        for a, pub_col, gen in (("x", "mageck_neg_log10_p", x_gen[row]), ("y", "bagel_bf", y_gen[row])):
            pub = float(d[pub_col])
            diff = pub - float(gen)
            ok = abs(diff) <= tol[a]
            ok_both &= ok
            worst[a] = max(worst[a], abs(diff))
            rec[f"{a}_published"] = d[pub_col]
            rec[f"{a}_generated"] = repr(float(gen))
            rec[f"{a}_diff"] = "0" if diff == 0 else f"{diff:.2e}"
            n += 1
            n_ok += ok
        group = d["colour"] + (" (replaced row)" if gene and d["colour"] == "grey" else "")
        t = tally.setdefault(group, [0, 0])
        t[0] += ok_both
        t[1] += 1
        out.append(rec)

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)

    print("np.random.seed(42): x = -log10(uniform(0, 1, 2000)), y = normal(0, 5, 2000); "
          "10 rows from choice(2000, 10, replace=False) set to uniform(4, 7), uniform(15, 25)")
    print(f"tolerance 0.01 pt = {tol['x']:.5f} x units, {tol['y']:.5f} BF units")
    for g, (a, b) in tally.items():
        print(f"  {g} dots: {a} of {b} reproduced in both coordinates")
    print(f"largest |published - generated|: x {worst['x']:.2e}, y {worst['y']:.2e}")
    print(f"{n_ok} of {n} plotted coordinates (x and y of {len(dots)} dots) reproduced")
    sys.exit(0 if n_ok == n else 1)


if __name__ == "__main__":
    main()
