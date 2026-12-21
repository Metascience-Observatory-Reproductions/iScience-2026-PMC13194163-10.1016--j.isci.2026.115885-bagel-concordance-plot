# Reproducing data in "Unbiased CRISPR synthetic lethal screening for genetic vulnerabilities in a succinate dehydrogenase-loss model of paraganglioma" with a random number generator

**Summary**

- Figure S2 of the supplementary Document S1 is a scatter plot of 2,010 dots: 2,000 grey "genomic background" genes and 10 red labelled hits. Both coordinates of all 2,010 dots (4,020 values) are reproduced by NumPy's legacy generator seeded with 42, to within 0.01 pt on the page (largest difference 6.6e-05 axis units).
- The recipe: `np.random.seed(42)`; x = −log10 of 2,000 `uniform(0, 1)` draws; y = 2,000 `normal(0, 5)` draws; then `np.random.choice(2000, 10, replace=False)` picks 10 rows, and each picked row gets x = `uniform(4, 7)` and y = `uniform(15, 25)`. Those 10 rows are the red hits (Ube2f, Crebbp, Plcb3, Sav1, Nfkb2, Kmt2d, Eif4g2, Pex2, Mlxipl, Cbl), in the order of the x axis of Figure S3B.
- The caption presents the figure as a "Concordance plot comparing significance scores from two independent analytical pipelines", with MAGeCK −log10(p) on x and the BAGEL Bayes Factor on y. The printed "Spearman's rank correlation equaling -0.002" equals ρ = −0.00207 of the 2,000 generated grey points.
- No sentence of the article or the supplement says the plotted values were simulated. The figure is not in the bioRxiv preprint (August 2025) or its supplement.

## Paper

Fatimah J. Al Khazal, Michael J. Emch, Cristina Correia, Judith Favier, John R. Hawse, L. James Maher. "Unbiased CRISPR synthetic lethal screening for genetic vulnerabilities in a succinate dehydrogenase-loss model of paraganglioma". *iScience* 29(6), 115885 (2026). DOI [10.1016/j.isci.2026.115885](https://doi.org/10.1016/j.isci.2026.115885); Europe PMC [PMC13194163](https://europepmc.org/article/PMC/PMC13194163).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article at https://doi.org/10.1016/j.isci.2026.115885 and download the supplementary "Document S1. Figures S1–S8 and Data S1" (`mmc1.pdf`; also on Europe PMC, PMC13194163, Supplementary material). Figure S2 is on page 3: the BAGEL Bayes Factor against MAGeCK significance scatter plot. The figure is vector graphics, so each dot has exact coordinates in the PDF. `iScience-2026-PMC13194163-10.1016--j.isci.2026.115885-bagel-concordance-plot.csv` in this repository holds the position of every dot (2,000 grey, then 10 red, in the order the PDF draws them), read with `extract_figure_points.py` and converted to axis units with the figure's grid lines (`axes.csv`).
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/iScience-2026-PMC13194163-10.1016--j.isci.2026.115885-bagel-concordance-plot.git
   cd iScience-2026-PMC13194163-10.1016--j.isci.2026.115885-bagel-concordance-plot
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (`np.random.seed`), whose stream has not changed between NumPy versions.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   np.random.seed(42): x = -log10(uniform(0, 1, 2000)), y = normal(0, 5, 2000); 10 rows from choice(2000, 10, replace=False) set to uniform(4, 7), uniform(15, 25)
   tolerance 0.01 pt = 0.00019 x units, 0.00161 BF units
     grey dots: 1990 of 1990 reproduced in both coordinates
     grey (replaced row) dots: 10 of 10 reproduced in both coordinates
     red dots: 10 of 10 reproduced in both coordinates
   largest |published - generated|: x 6.64e-05, y 6.02e-05
   4020 of 4020 plotted coordinates (x and y of 2010 dots) reproduced
   ```
   Success is the last line `4020 of 4020 ...` and exit status 0. It writes `compare.csv` with the published value, the generated value and their difference for both coordinates of every dot.
5. **Check it by hand, without this repository's code.** In a Python session:
   ```python
   import numpy as np
   np.random.seed(42)
   p = np.random.uniform(0, 1, 2000)
   bf = np.random.normal(0, 5, 2000)
   rows = np.random.choice(2000, 10, replace=False)
   print(np.round(-np.log10(p[:3]), 4), np.round(bf[:3], 4))
   print(rows[0], round(np.random.uniform(4, 7), 4), round(np.random.uniform(15, 25), 4))
   ```
   prints
   ```
   [0.4265 0.0219 0.1355] [-4.3899 -4.1344 -1.1324]
   123 4.96 20.0604
   ```
   | printed | published dot (Figure S2, axis units) |
   |---|---|
   | 0.4265, -4.3899 | first grey dot: x 0.42649, BF -4.38988 |
   | 0.0219, -4.1344 | second grey dot: x 0.02194, BF -4.13439 |
   | 0.1355, -1.1324 | third grey dot: x 0.13548, BF -1.13236 |
   | 4.96, 20.0604 | red dot labelled Ube2f: x 4.96005, BF 20.06045 |

## Figure S2

Caption (Document S1, page 3): "Figure S2: Orthogonal validation of hit robustness via BAGEL Bayes Factor (BF) analysis related to Figure 1. Concordance plot comparing significance scores from two independent analytical pipelines. The x-axis represents the MAGeCK significance -log10 (p-value), and the y-axis represents the BAGEL Bayes Factor (BF). Higher BF values indicate increasing confidence in gene essentiality. Top synthetic lethal candidates (notably Ub2ef) show high positive Bayes Factors (BF > 5), demonstrating strong cross-methodological agreement. Spearman's rank correlation equaling -0.002 confirms that while top hits are highly concordant, the overall genomic background remains unbiased between methods."

The figure carries the axis titles "MAGeCK Significance [-log10(p-value)]" and "BAGEL Bayes Factor (Essentiality Score)", a box "Spearman ρ = -0.002", and dashed lines labelled "p=0.05" and "BF threshold".

What the article says (STAR Methods): "After filtering, the final dataset included 19,648 genes. Statistical significance was assessed using p -values and q-values generated by MAGeCK to control the false discovery rate (FDR). Data quality was evaluated using three independent metrics: (i) concordance between MAGeCK and BAGEL outputs, (ii) analysis of housekeeping gene behavior to validate global normalization, and (iii) assessment of intra-gene sgRNA consistency to confirm that gene-level scores were supported by multiple independent guides. Statistical analyses and graphical representations were generated using RStudio and GraphPad Prism (versions 7 and 11)." The Results cite the figure as quality control: "Quality control metrics included assessment of sgRNA library representation, sequencing depth, expected depletion of reference essential genes, and concordance among sgRNAs targeting the same gene to ensure robust screen performance ( Figures S2 and S3 )."

Data and code availability (article): "CRISPR screen MAGeCK datasets have been deposited at BioGRID ORC and are publicly available as of the date of publication. The accession number for these data is 1-CUSTOM00000028. This paper does not report original code."

## Finding

```python
import numpy as np

np.random.seed(42)
n_genes = 2000

# x axis of the grey dots: MAGeCK -log10(p), from uniform "p-values"
mageck_p = np.random.uniform(0, 1, n_genes)
mageck_sig = -np.log10(mageck_p)

# y axis of the grey dots: BAGEL Bayes Factor, normal with mean 0 and SD 5
bagel_bf = np.random.normal(0, 5, n_genes)

# pick 10 rows and turn them into the labelled hits (the red dots)
hits = ["Ube2f", "Crebbp", "Plcb3", "Sav1", "Nfkb2", "Kmt2d", "Eif4g2", "Pex2", "Mlxipl", "Cbl"]
hit_rows = np.random.choice(n_genes, 10, replace=False)
for gene, row in zip(hits, hit_rows):
    mageck_sig[row] = np.random.uniform(4, 7)      # x of the hit
    bagel_bf[row] = np.random.uniform(15, 25)      # y of the hit

# Figure S2: grey dots at (mageck_sig, bagel_bf) for all 2,000 rows,
# red dots at the 10 hit rows, labelled with the gene names
```

- **Grey dots (2,000).** x is −log10 of a uniform(0, 1) draw, so the x values are those of 2,000 null p-values (105 of the 1,990 non-hit dots lie beyond the p = 0.05 line, 5.3%). y is a normal draw with mean 0 and SD 5 (the 1,990 non-hit dots have mean 0.038, SD 5.007). The dots are drawn in row order.
- **Red dots (10).** The rows are `np.random.choice(2000, 10, replace=False)` = 123, 327, 1978, 644, 675, 505, 1759, 59, 1649, 511. Each takes one `uniform(4, 7)` and one `uniform(15, 25)` in turn. The grey dot of each such row is drawn underneath its red dot (0.0024–0.0035 pt apart), so the figure plots the hits twice.
- **Gene labels.** The red dots are drawn in the order of `hit_rows`, and the labels follow the order of the first ten genes on the x axis of Figure S3B.
- **Reference lines.** The dashed lines sit at x = 1.30103 (−log10 0.05) and BF = 6.00000.
- Neither the caption, the STAR Methods nor the data availability statement says that the plotted values were simulated.

Run and check it as in "How to reproduce".

## Published vs generated values

The first and last three grey dots and all 10 red dots, from `compare.csv` (all 2,010 dots are there):

<table>
<tr><th rowspan="2">dot</th><th rowspan="2">gene</th><th rowspan="2">row</th><th colspan="3">MAGeCK -log10(p-value)</th><th colspan="3">BAGEL Bayes Factor</th></tr>
<tr><th>published</th><th>generated</th><th>diff</th><th>published</th><th>generated</th><th>diff</th></tr>
<tr><td>grey 1</td><td></td><td>0</td><td>0.42649</td><td>0.42650</td><td>-1.25e-05</td><td>-4.38988</td><td>-4.38991</td><td>3.01e-05</td></tr>
<tr><td>grey 2</td><td></td><td>1</td><td>0.02194</td><td>0.02195</td><td>-8.36e-06</td><td>-4.13439</td><td>-4.13440</td><td>8.92e-06</td></tr>
<tr><td>grey 3</td><td></td><td>2</td><td>0.13548</td><td>0.13549</td><td>-8.66e-06</td><td>-1.13236</td><td>-1.13239</td><td>3.12e-05</td></tr>
<tr><td>grey 1998</td><td></td><td>1997</td><td>1.16140</td><td>1.16142</td><td>-1.80e-05</td><td>-0.17911</td><td>-0.17913</td><td>2.16e-05</td></tr>
<tr><td>grey 1999</td><td></td><td>1998</td><td>1.24369</td><td>1.24371</td><td>-1.95e-05</td><td>-2.65725</td><td>-2.65727</td><td>2.45e-05</td></tr>
<tr><td>grey 2000</td><td></td><td>1999</td><td>0.54945</td><td>0.54946</td><td>-1.27e-05</td><td>-7.83928</td><td>-7.83930</td><td>1.44e-05</td></tr>
<tr><td>red 1</td><td>Ube2f</td><td>123</td><td>4.96005</td><td>4.96005</td><td>-4.95e-08</td><td>20.06045</td><td>20.06045</td><td>-1.27e-06</td></tr>
<tr><td>red 2</td><td>Crebbp</td><td>327</td><td>4.48753</td><td>4.48753</td><td>7.22e-07</td><td>24.59746</td><td>24.59746</td><td>1.23e-06</td></tr>
<tr><td>red 3</td><td>Plcb3</td><td>1978</td><td>6.55474</td><td>6.55474</td><td>4.20e-07</td><td>23.63789</td><td>23.63790</td><td>-3.66e-06</td></tr>
<tr><td>red 4</td><td>Sav1</td><td>644</td><td>5.22032</td><td>5.22032</td><td>3.78e-07</td><td>22.62361</td><td>22.62361</td><td>2.13e-06</td></tr>
<tr><td>red 5</td><td>Nfkb2</td><td>675</td><td>4.43163</td><td>4.43163</td><td>3.42e-07</td><td>15.08619</td><td>15.08619</td><td>2.34e-07</td></tr>
<tr><td>red 6</td><td>Kmt2d</td><td>505</td><td>4.05992</td><td>4.05992</td><td>4.56e-09</td><td>20.86602</td><td>20.86602</td><td>1.73e-06</td></tr>
<tr><td>red 7</td><td>Eif4g2</td><td>1759</td><td>5.36619</td><td>5.36618</td><td>8.29e-07</td><td>20.18015</td><td>20.18015</td><td>-6.16e-07</td></tr>
<tr><td>red 8</td><td>Pex2</td><td>59</td><td>4.02239</td><td>4.02239</td><td>5.44e-08</td><td>19.22687</td><td>19.22687</td><td>2.42e-07</td></tr>
<tr><td>red 9</td><td>Mlxipl</td><td>1649</td><td>6.15420</td><td>6.15420</td><td>2.79e-07</td><td>19.42694</td><td>19.42694</td><td>2.18e-06</td></tr>
<tr><td>red 10</td><td>Cbl</td><td>511</td><td>6.19666</td><td>6.19666</td><td>5.59e-07</td><td>17.33019</td><td>17.33019</td><td>7.35e-07</td></tr>
</table>

One x unit is 52.7 pt and one BF unit 6.2 pt on the page, so the largest differences (6.6e-05 and 6.0e-05 axis units) are 0.0035 pt and 0.0004 pt.

## Figure overlays

The article is CC BY-NC-ND 4.0, so the committed image redraws the panel from the coordinates read out of the PDF instead of reproducing its pixels. Red ring: a published dot the generator reproduces; black `+`: the generated value; grey ring: a dot not reproduced (none).

![Figure S2: 2010 of 2010 points reproduced](overlays/figure_S2_overlay.png)
Figure S2 of Al Khazal et al. 2026 (CC BY-NC-ND 4.0), redrawn from its dot coordinates, with markers added.

## Supporting observations

From `python checks.py`:

1. **The printed Spearman ρ is that of the generated points.** All 2,000 grey dots give ρ = −0.00207, printed as "-0.002". The 1,990 non-hit dots alone give −0.017; the 2,000 grey plus the 10 red dots give 0.0128.
2. **Reference lines.** The "p=0.05" line is at x = 1.30103 = −log10(0.05); the "BF threshold" line is at BF = 6.00000.
3. **Background.** Of the 1,990 non-hit dots, 234 have BF above the threshold line of 6 and 320 above 5; 16 are both above 6 and beyond p = 0.05. The figure has 2,000 grey dots; the Methods give 19,648 genes after filtering.
4. **Hits.** The 10 red dots lie at x 4.022–6.555 and BF 15.086–24.597, inside the ranges 4–7 and 15–25 of the two uniform draws. Each has the grey dot of its own row 0.0024–0.0035 pt away.
5. **Stream bookkeeping.** The 10 replaced rows hold normal draws 1611, 1675, 1879, 2057, 2063, 2196, 2227, 3201, 3311 and 3530 of the seed-42 normal stream. These are the gaps between the screen's 9 blocks (1552–3551), plus 1879, which the screen set aside inside its block 1676–2056.
6. **Gene order.** The red dots, in drawing order, carry the labels of the first ten genes on the x axis of Figure S3B, in the same order.
7. **Preprint.** The bioRxiv preprint (10.1101/2025.08.26.672429 v1, 35 pages) and its 5-page supplementary file contain no "BAGEL", "Bayes" or "Concordance". Its four supplementary figures are two immunoblots, absolute growth rates and the 7-day drug treatment.

## Earlier version

The bioRxiv preprint "Unbiased CRISPR Synthetic Lethal Screening for Genetic Vulnerabilities in Succinate Dehydrogenase (SDH)-loss Model of Paraganglioma" (posted 2025-08-28, same six authors) has no Figure S2 of this kind and no BAGEL analysis (observation 7). The concordance plot, the LFC histogram of Figure S1B and the housekeeping-gene panels of Figure S3 appear only in the published supplement.

## Not explained

- Nothing in Figure S2: all 2,010 dots reproduce in both coordinates.
- Why the generated values appear in a figure presented as a comparison of two analysis pipelines is not stated anywhere in the article or supplement.

## Open checks

- Figure S1B (page 2, vector histogram with density curves) was not tested against a generator. Its caption gives "median LFC ≈ -4.8" for the essential genes; the green histogram as drawn has its tallest bars near 0 on the LFC axis.
- Figure S3 (page 4) is a raster image (violin plots with p and n labels, and per-sgRNA dots for the 10 hits and 10 other genes); it was not screened. The screen reads raster images only on request.
- The deposited MAGeCK dataset (BioGRID ORC 1-CUSTOM00000028) was not compared with the figure; BAGEL output is not stated to be deposited.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-file screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- `np.random.uniform` uses one 53-bit double per value, and `np.random.normal` uses the polar method on pairs of doubles. After exactly 2,000 doubles the normal draws line up with the pure seed-42 normal stream from its draw 1552, which is why the screen reported the y values at normal stream positions 1552–3551.
- `np.random.choice(2000, 10, replace=False)` shuffles a permutation of 2,000 (legacy behaviour) and takes its first 10 entries; the hits' uniforms follow it in the stream.
- Dot positions are bounding-box centres of the PDF circles. The 0.01 pt tolerance is about ten times the PDF's coordinate resolution.
- The screen's kit (Generator details, below) works in page points: y_pt = 243.35 − 31.067 z, where 243.350 pt is the BF = 0 grid line and 31.067 pt is 5 BF units, so BF = 5 z. It counts a value as reproduced only within 1e-8 pt, finer than the PDF stores coordinates, so its "values reproduced" column is near 0; with the 0.01 pt tolerance all of them reproduce (`replay.py`).

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | mmc1.pdf [page 3], y 'p3-fam0' | `np.random.seed(42)`, then `243.35000316445763 + -31.06708199262686 * np.random.standard_normal(3201)` | — | 2228–3200 | 2 of 971 |
| F1B2 | mmc1.pdf [page 3], y 'p3-fam0' | `np.random.seed(42)`, then `243.3500100791115 + -31.067083223574876 * np.random.standard_normal(2057)` | — | 1676–2056 | 0 of 378 |
| F1B3 | mmc1.pdf [page 3], y 'p3-fam0' | `np.random.seed(42)`, then `243.35000071953567 + -31.067081806770332 * np.random.standard_normal(3530)` | — | 3312–3529 | 1 of 217 |
| F1B4 | mmc1.pdf [page 3], y 'p3-fam0' | `np.random.seed(42)`, then `243.35000248144522 + -31.067077903575672 * np.random.standard_normal(2196)` | — | 2064–2195 | 0 of 130 |
| F1B5 | mmc1.pdf [page 3], y 'p3-fam0' | `np.random.seed(42)`, then `243.3500021266369 + -31.06707735525726 * np.random.standard_normal(3311)` | — | 3202–3310 | 0 of 107 |
| F1B6 | mmc1.pdf [page 3], y 'p3-fam0' | `np.random.seed(42)`, then `243.35000214024208 + -31.06707991464791 * np.random.standard_normal(1675)` | — | 1612–1674 | 0 of 61 |
| F1B7 | mmc1.pdf [page 3], y 'p3-fam0' | `np.random.seed(42)`, then `243.35000580157933 + -31.067066589769016 * np.random.standard_normal(1611)` | — | 1552–1610 | 0 of 58 |
| F1B8 | mmc1.pdf [page 3], y 'p3-fam0' | `np.random.seed(42)`, then `243.34998561953594 + -31.067057610776455 * np.random.standard_normal(2227)` | — | 2197–2226 | 0 of 28 |
| F1B9 | mmc1.pdf [page 3], y 'p3-fam0' | `np.random.seed(42)`, then `243.34999096229532 + -31.067068364332744 * np.random.standard_normal(3552)` | — | 3531–3551 | 0 of 20 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `iScience-2026-PMC13194163-10.1016--j.isci.2026.115885-bagel-concordance-plot.csv` | every dot of Figure S2: colour, drawing order, gene label, page coordinates, axis values |
| `axes.csv` | grid lines used for the calibration, and the two dashed lines |
| `extract_figure_points.py` | reads the dots and grid lines from `sources/mmc1.pdf` and writes the two CSVs |
| `replay.py` | regenerates every dot and writes `compare.csv`; exits 1 on any mismatch |
| `compare.csv` | published, generated and diff for x and y of every dot |
| `checks.py` | Spearman ρ, reference lines, background counts, stream positions, gene order, preprint |
| `make_overlays.py`, `overlays/figure_S2_overlay.png` | the figure redrawn with markers |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgments). "This work was supported by the Paradifference Foundation (L.J.M. and F.J.K.), NIH grants R21CA266999 (L J M. and J.R.H.) and R35GM143949 (L.J.M.), and the Mayo Clinic Graduate School of Biomedical Science (F.J.K.)."
