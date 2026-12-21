"""Checks on Figure S2 that need no generator: statistics of the plotted points, the reference
lines, the stream positions of the replaced rows, and the gene order. Observations 6 and 7 read
sources/ (the supplement and the bioRxiv preprint) and are skipped if those files are absent.

Run:  python checks.py   (reads <NAME>.csv, axes.csv and compare.csv)
"""

import csv
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
NAME = "iScience-2026-PMC13194163-10.1016--j.isci.2026.115885-bagel-concordance-plot"

dots = list(csv.DictReader(open(HERE / f"{NAME}.csv", encoding="utf-8")))
comp = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
axes = list(csv.DictReader(open(HERE / "axes.csv", encoding="utf-8")))
grey = [d for d in dots if d["colour"] == "grey"]
red = [d for d in dots if d["colour"] == "red"]
gx = np.array([float(d["mageck_neg_log10_p"]) for d in grey])
gy = np.array([float(d["bagel_bf"]) for d in grey])
replaced = sorted(int(c["row"]) for c in comp if c["colour"] == "grey" and c["gene"])
bg = np.ones(len(grey), bool)
bg[replaced] = False

print("1. Spearman's rank correlation of the plotted points (caption: 'Spearman's rank correlation equaling -0.002')")
r_all = spearmanr(gx, gy).statistic
r_bg = spearmanr(gx[bg], gy[bg]).statistic
rx = np.r_[gx, [float(d["mageck_neg_log10_p"]) for d in red]]
ry = np.r_[gy, [float(d["bagel_bf"]) for d in red]]
print(f"   all 2,000 grey dots (10 of them under the red hits): rho = {r_all:.5f} -> {r_all:.3f}")
print(f"   the 1,990 background dots only:                      rho = {r_bg:.5f} -> {r_bg:.3f}")
print(f"   2,000 grey + 10 red dots (hits counted twice):       rho = {spearmanr(rx, ry).statistic:.5f}")

print("2. Reference lines (dashed, from axes.csv)")
for a in axes:
    if a["what"].startswith("dashed"):
        print(f"   {a['what']}: at {float(a['value']):.5f} on the {a['axis']} axis")
print(f"   -log10(0.05) = {-np.log10(0.05):.5f}")

print("3. The 1,990 background dots")
print(f"   x = MAGeCK -log10(p): min {gx[bg].min():.5f}, max {gx[bg].max():.3f}; "
      f"{(gx[bg] > -np.log10(0.05)).sum()} of 1,990 beyond the p = 0.05 line ({(gx[bg] > -np.log10(0.05)).mean():.1%})")
print(f"   y = BAGEL BF: mean {gy[bg].mean():.3f}, SD {gy[bg].std(ddof=1):.3f}, min {gy[bg].min():.2f}, max {gy[bg].max():.2f}")
print(f"   BF above the threshold line (6): {(gy[bg] > 6).sum()}; above 5: {(gy[bg] > 5).sum()}; "
      f"above 6 and beyond p = 0.05: {((gy[bg] > 6) & (gx[bg] > -np.log10(0.05))).sum()}")
print(f"   number of grey dots: {len(grey)}; the Methods give 19,648 genes after filtering")

print("4. The 10 red hits")
for d in red:
    c = next(c for c in comp if c["colour"] == "red" and c["dot"] == d["dot"])
    g = grey[int(c["row"])]
    dist = np.hypot(float(d["x_pt"]) - float(g["x_pt"]), float(d["y_pt"]) - float(g["y_pt"]))
    print(f"   {d['gene']:7s} row {int(c['row']):4d}: x {float(d['mageck_neg_log10_p']):.3f}, BF {float(d['bagel_bf']):.3f}; "
          f"grey dot {int(c['row']) + 1} lies {dist:.4f} pt from it")
hx = np.array([float(d["mageck_neg_log10_p"]) for d in red])
hy = np.array([float(d["bagel_bf"]) for d in red])
print(f"   x range {hx.min():.3f}-{hx.max():.3f} (generator: uniform 4 to 7); BF range {hy.min():.3f}-{hy.max():.3f} (uniform 15 to 25)")

print("5. Stream positions of the replaced rows")
pos = [1552 + r for r in replaced]
print(f"   rows {replaced} hold normal draws {pos} of the seed-42 normal stream;")
print("   these are the positions missing between the screen's 9 blocks (1552-3551), plus 1879, set aside inside block 1676-2056")

print("6. Gene order (supplement page 4, Figure S3B x axis)")
pdf = HERE / "sources" / "mmc1.pdf"
if pdf.exists():
    import fitz
    words = [w[4] for w in fitz.open(str(pdf))[3].get_text("words")]
    s3b = words[words.index("Ube2f"):words.index("Ube2f") + 10]
    print(f"   first 10 genes of Figure S3B: {s3b}")
    print(f"   red dots of Figure S2 in drawing order: {[d['gene'] for d in red]}")
    print(f"   same order: {s3b == [d['gene'] for d in red]}")
else:
    print("   skipped: sources/mmc1.pdf not present")

print("7. bioRxiv preprint 10.1101/2025.08.26.672429 v1")
pre = HERE / "sources" / "preprint" / "preprint_v1.pdf"
if pre.exists():
    import fitz
    doc = fitz.open(str(pre))
    text = " ".join(p.get_text() for p in doc)
    print(f"   {len(doc)} pages; occurrences: 'BAGEL' {text.count('BAGEL')}, 'Bayes' {text.count('Bayes')}, "
          f"'Concordance' {text.lower().count('concordance')}, 'housekeeping' {text.lower().count('housekeeping')}")
else:
    print("   skipped: sources/preprint/preprint_v1.pdf not present")
sup = HERE / "sources" / "preprint" / "media-1.pdf"
if sup.exists():
    import re
    import fitz
    doc = fitz.open(str(sup))
    text = " ".join(p.get_text() for p in doc)
    print(f"   supplementary file media-1.pdf: {len(doc)} pages; 'BAGEL' {text.count('BAGEL')}, 'Bayes' {text.count('Bayes')}, "
          f"'Spearman' {text.count('Spearman')}; figure captions:")
    for m in re.finditer(r"Supplemental Figure (S\d)[.:]\s*([^.]{0,70})", text):
        print(f"     {m.group(1)}: {' '.join(m.group(2).split())}")
else:
    print("   skipped: sources/preprint/media-1.pdf not present")
