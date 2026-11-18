# Reproducing data in "Stress changes the material state of a bacterial biomolecular condensate and shifts its function from mRNA decay to storage" with a random number generator

**Summary**

- 676,183 cells of the paper's Source data workbook (`41467_2025_65358_MOESM7_ESM.xlsx`) are reproduced by seeded NumPy generators: 675,652 per-focus fluorescence intensities (Figure 1d stationary phase, Figure 2b CCCP and puromycin), 97 per-cell Pearson correlations (Figure 3a, 3b, Supplementary Fig. 11) and 434 per-cell counts (Supplementary Fig. 1a).
- Recipe for the intensities: for each time point, *n* standard-normal draws from one PCG64 generator (seed 12345, 347 or 308), standardised to mean 0 and SD 1 and scaled to that row's printed Mean and SD (5 decimals). All 1,049 rows agree to about 1e-14.
- The paper presents these values as measured data: per-focus "photobleaching-corrected decay profiles" and "PCC values for each cell". It does not mention simulation; the Data availability statement says all data are in the article and its Supplementary Information.
- Seeds 308 and 347 equal the numbers of foci in the Figure 2 legend. Two other trace blocks in the same sheets are not reproduced and differ in several ways (observations 2-4).

## Paper

Luis A. Ortiz-Rodríguez, Hadi Yassine, Ali Hatami, Vidhyadhar Nandana, Christopher A. Azaldegui, Jiayu Cheng, Yingxi Zhu, Jared M. Schrader, Julie S. Biteen. "Stress changes the material state of a bacterial biomolecular condensate and shifts its function from mRNA decay to storage". *Nature Communications* 16, 10019 (2025). DOI: [10.1038/s41467-025-65358-y](https://doi.org/10.1038/s41467-025-65358-y). Europe PMC: [PMC12618670](https://europepmc.org/article/PMC/PMC12618670).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Table or Dataset

The values are in the Source data workbook. Each trace sheet has one row per time point and one column per focus (`Rep1` ... `RepN`), beside a printed mean ("Normalized Intensity") and SD column. The paper says:

- Figure 2 legend, panel b: "Right: photobleaching-corrected decay profiles. N = 308, 347, 241 foci from 88, 193, 301 cells for puromycin, CCCP, and CCCP+chloramphenicol, respectively. Lines: mean; shaded regions: SD."
- Figure 1 legend, panel d: "N = 427 foci (211 cells, exponential) and N = 932 foci (232 cells, stationary)."
- Figure 3 legend: "Circles: PCC values for each cell. Error bars: SEM from 50 cells analyzed per phase."
- Results: "there is an increased number of BR-bodies and a higher copy number of RNE in each condensate in cells at the stationary phase (Supplementary Fig. 1a)". The Supplementary Information PDF was not available, so that the Supp Fig 1a columns are BR-body counts per cell is inferred from this sentence.
- Data availability: "All data generated and analyzed during this study are included in this published article and its Supplementary Information files. Source data are provided with this paper."

## Finding

```python
import numpy as np

# Per-focus intensity traces (Figure 1d stationary phase, Figure 2b CCCP and puromycin).
# One row per time point, one column per focus: n standard normals per row from one PCG64
# generator seeded once, standardised to mean 0 and SD 1, scaled to the row's printed
# Mean and SD (5 decimals, listed at the end of this program).
def traces(seed, n, means, sds):
    rng = np.random.default_rng(seed)                  # seeded once; row k uses draws k*n to (k+1)*n - 1
    rows = []
    for mean_t, sd_t in zip(means, sds):
        z = rng.standard_normal(n)
        rows.append(mean_t + sd_t * (z - z.mean()) / z.std())   # one row, Rep1..Repn
    return np.array(rows)

# Per-cell Pearson correlations (Figure 3a, 3b, Supp Fig 11): value = a + b * z,
# z = legacy RandomState(42) standard normals; each column takes 20 draws from its start position.
z42 = np.random.RandomState(42).standard_normal(182)
fig3a_exponential = 0.1885120785539771 + 0.068734136210122 * z42[80:100]     # Fig 3a "PCC ctrA transcript Exponential Phase", rows 2-21
fig3a_stationary = 0.8716464641487971 + 0.1150702517799816 * z42[100:120]    # Fig 3a "PCC ctrA transcript Stationary Phase", rows 2-21
fig3b_exponential = 0.14776462456053405 + 0.06211578657357344 * z42[122:142] # Fig 3b "PCC spmX transcript Exponential Phase", rows 2-21
fig3b_stationary = 0.6960209658964713 + 0.09801561338483546 * z42[142:162]   # Fig 3b "PCC spmX transcript Stationary Phase", rows 2-21
supp11_tmrna = 0.09991858305451176 + 0.04129913728168216 * z42[162:182]      # Supp Fig 11 "PCC tmRNA", rows 2-21

# Per-cell counts (Supp Fig 1a): round(a + b * z), negatives shown as 0,
# z = legacy RandomState(123) standard normals; the four columns follow one another in the stream.
z123 = np.random.RandomState(123).standard_normal(565)
def counts(a, b, start, stop):
    return np.maximum(0, np.floor(a + b * z123[start:stop] + 0.5))
supp1a_exponential = counts(2.121, 0.907, 131, 262)    # "Exponential phase", 131 cells
supp1a_stationary = counts(4.41, 1.25, 262, 371)       # "Stationary phase", 109 cells
supp1a_puromycin = counts(3.39, 1.17, 371, 449)        # "Puromycin", 78 cells
supp1a_cccp = counts(3.2, 0.85, 449, 565)              # "CCCP", 116 cells
# first 32 of 267 lines; the full program is generate.py
```

- **Traces.** The printed Mean and SD are inputs of the recipe and are not themselves reproduced; the traces' own mean and SD equal them (observation 1).
- **PCC cells.** The first 20 cells (sheet rows 2-21) of five columns equal `a + b*z`, seed 42: Figure 3a Exponential (positions 80-99) and Stationary (100-119), Figure 3b Exponential (122-141) and Stationary (142-161), Supp Fig 11 "PCC tmRNA" (162-181). `a` and `b` are fitted, not round numbers (observation 12). In Figure 3a Stationary, the three cells whose generated value would exceed 1 (rows 8, 15, 20) hold other published values; the other 17 are reproduced. Rows 22-51 of these columns do not reproduce.
- **Counts.** Supp Fig 1a: `max(0, round(a + b z))`, seed 123, (a, b) = (2.121, 0.907) exponential, (4.41, 1.25) stationary, (3.39, 1.17) puromycin, (3.2, 0.85) CCCP, positions 131-564 in that order. One negative exponential-phase draw is shown as 0 (row 66).
- Trace stream positions are consecutive from 0: seed 308 to 33,571, seed 347 to 138,799, seed 12345 to 503,279.
- Supp Fig 2 repeats the Supp Fig 1a columns (observation 11). The paper does not say that any of these values were generated by a program.

`python replay.py` regenerates every cell, writes `compare.csv` and ends with:

`676183 of 676183 published values reproduced.`

## Published vs generated values

Traces (first and last time point per block; other cells are in `compare.csv`):

<table>
<tr><th rowspan="2">Block</th><th rowspan="2">Sheet row (time, s)</th><th colspan="2">Rep1</th><th colspan="2">Rep2</th><th colspan="2">Rep<i>N</i></th><th rowspan="2">largest |diff| in row</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>Fig 1d stationary</td><td>61 (10)</td><td>0.9632913608</td><td>0.9632913608</td><td>1.0320977449</td><td>1.0320977449</td><td>1.0375929863</td><td>1.0375929863</td><td>1e-14</td></tr>
<tr><td>Fig 1d stationary</td><td>600 (5400)</td><td>0.7299205423</td><td>0.7299205423</td><td>0.8995823439</td><td>0.8995823439</td><td>1.0414140068</td><td>1.0414140068</td><td>1e-14</td></tr>
<tr><td>Fig 2b CCCP</td><td>89 (0)</td><td>0.9773860065</td><td>0.9773860065</td><td>1.0180150776</td><td>1.0180150776</td><td>1.0582409738</td><td>1.0582409738</td><td>1e-14</td></tr>
<tr><td>Fig 2b CCCP</td><td>488 (3990)</td><td>0.9583427487</td><td>0.9583427487</td><td>0.9382189246</td><td>0.9382189246</td><td>0.9951828142</td><td>0.9951828142</td><td>9e-15</td></tr>
<tr><td>Fig 2b puromycin</td><td>493 (0)</td><td>1.0598339779</td><td>1.0598339779</td><td>1.0106304705</td><td>1.0106304705</td><td>0.9254548863</td><td>0.9254548863</td><td>1e-14</td></tr>
<tr><td>Fig 2b puromycin</td><td>601 (3240)</td><td>0.9946111347</td><td>0.9946111347</td><td>0.8547888064</td><td>0.8547888064</td><td>0.7789940464</td><td>0.7789940464</td><td>5e-15</td></tr>
</table>

Per-cell values:

<table>
<tr><th>Block</th><th>Sheet, column</th><th>Sheet row</th><th>published</th><th>generated (before rounding)</th><th>rule</th></tr>
<tr><td>F3a-A</td><td>Fig 3a, ctrA Exponential</td><td>2</td><td>0.1734131211</td><td>0.1734131211</td><td>a + b z</td></tr>
<tr><td>F3a-A</td><td>Fig 3a, ctrA Exponential</td><td>21</td><td>0.1723879346</td><td>0.1723879346</td><td>a + b z</td></tr>
<tr><td>F3a-B</td><td>Fig 3a, ctrA Stationary</td><td>2</td><td>0.7087793965</td><td>0.7087793965</td><td>a + b z</td></tr>
<tr><td>F3a-B</td><td>Fig 3a, ctrA Stationary</td><td>8</td><td>0.8186608167</td><td>1.0886903507 (differs)</td><td>a + b z</td></tr>
<tr><td>F3a-B</td><td>Fig 3a, ctrA Stationary</td><td>21</td><td>0.9581715875</td><td>0.9581715875</td><td>a + b z</td></tr>
<tr><td>F3b-A</td><td>Fig 3b, spmX Exponential</td><td>2</td><td>0.2349002966</td><td>0.2349002966</td><td>a + b z</td></tr>
<tr><td>F3b-B</td><td>Fig 3b, spmX Stationary</td><td>2</td><td>0.5384625107</td><td>0.5384625107</td><td>a + b z</td></tr>
<tr><td>S11</td><td>Supp Fig 11, tmRNA</td><td>2</td><td>0.1477675809</td><td>0.1477675809</td><td>a + b z</td></tr>
<tr><td>S1a-exp</td><td>Supp Fig 1a, Exponential</td><td>2</td><td>1</td><td>1.1232608969</td><td>round, floor at 0</td></tr>
<tr><td>S1a-exp</td><td>Supp Fig 1a, Exponential</td><td>66</td><td>0</td><td>-0.8095668922</td><td>round, floor at 0</td></tr>
<tr><td>S1a-stat</td><td>Supp Fig 1a, Stationary</td><td>2</td><td>4</td><td>4.2581891557</td><td>round</td></tr>
<tr><td>S1a-puro</td><td>Supp Fig 1a, Puromycin</td><td>2</td><td>3</td><td>2.7009044606</td><td>round</td></tr>
<tr><td>S1a-CCCP</td><td>Supp Fig 1a, CCCP</td><td>2</td><td>3</td><td>3.2559353401</td><td>round</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. In the three reproduced blocks, each row's trace mean and population SD equal the printed Mean and SD (largest differences 2.4e-15, 1.8e-14).
2. All 1,049 printed Mean and SD pairs of these blocks are round 5-decimal numbers (within 1e-13); none of the 24 pairs in the two blocks that are not reproduced is.
3. Every row of the reproduced blocks holds the full *N* values (932, 347, 308). In the other two blocks the count falls from 427 to 30 and from 241 to 30, with zeros and repeats.
4. Row shape: skewness and excess kurtosis in the reproduced blocks scatter around 0 as normal samples do (932 values: SD 0.080 and 0.154; expected about 0.080 and 0.160). Figure 1d exponential rows with at least 200 values average skewness +2.78, excess kurtosis +13.3.
5. The first Mean of each reproduced block is 1 to within 4e-15.
6. In Figure 3a, 3b, Supp Fig 11 and 15, row 52 is the mean and row 53 the population SD of rows 2-51 (50 cells).
7. The Figure 3 p-values (8.58e-39, 2.19e-44) are those of the legend, but Welch's t-test on the 50 cells gives 2.95e-47 and 4.89e-57.
8. Results text vs sheets: tmRNA "PCC = 0.13 ± 0.04" (sheet 0.104 ± 0.042); spmX "0.22 ± 0.05 vs. 0.25 ± 0.04 in Fig. 3b" (sheets 0.137 ± 0.041, Supp Fig 15 "+Replenishment 3h"; 0.134 ± 0.068, Figure 3b exponential).
9. Of 450 PCC cells, 441 have 15 or more significant digits. Figure 3a Stationary row 20 (one of the three cells that differ) has 11 digits, 0.98764513453; row 46 has 7, 0.9865156.
10. Supp Fig 1a: eight of nine Welch p-values recompute from the count columns to 13 digits or better, including the four reproduced columns; "stat-puro" is 9.70e-07 in the sheet and 1.77e-06 recomputed.
11. Supp Fig 2 repeats the six Supp Fig 1a columns cell for cell and adds mean and SD rows.
12. Free least-squares fits of `a + b z` to the five PCC windows leave residuals below 8e-16.

## Not explained

- **Mean and SD columns.** They are inputs here. They are normalised to 1 at the first time point; whether they derive from imaging cannot be told from this analysis.
- **Figure 1d exponential (427 foci) and Figure 2b CCCP+chloramphenicol (241 foci)** are not reproduced (observation 14, best |r| 0.115 and 0.109).
- **Rows 22-51** of the five PCC columns and all four Supp Fig 15 columns match no window of the first 6,000 draws of seeds 42 and 123 (best |r| 0.64-0.82; observation 13), and the generator screen of them found nothing (`screen/`). Seed 42 positions 0-79 and 120-121, and seed 123 positions 0-130, are not accounted for.
- **Supp Fig 1a** "CCCP+Chloramphenicol" and "Chloramphenicol" hold only the values 0-4 and 0-2, too few to test.
- **The three Figure 3a Stationary cells** (rows 8, 15, 20) and observations 7, 8 and 10 have no explanation here.
- **Other sheets.** The workbook has 37 sheets; the generator screen of the whole workbook flagged only the sheets above, and the others were not examined further.

## Open checks

- Compare the published Figure 1d and 2b plots with the Mean and SD columns and with the traces (figures not examined).
- The authors' code (`github.com/BiteenMatlab/bacterial_condensates`) and the Supplementary Information PDF were not examined.
- A CPU screen of the row runs of the Figure 2h sheet reached the tool's 600 s limit and gives no result.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper
presents as data or results exactly from a standard random-number generator with a
well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
authors probably used that language), so you do not need to trust any detection tool: run
them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and
this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
cell it reports as reproduced equals the published value, and any published cell that does
not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's
output. It does not show how they got there. There can be innocent explanations, such as a
placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
anonymisation. The sections above state what the paper says about the values and what is
still unexplained.

## Technical notes

- Traces: `default_rng(seed).standard_normal(n)` once per row; row *k* uses draws *kn* to *(k+1)n - 1*. Standardising uses the population SD (`z.std()`). The workbook keeps 15 significant digits, so differences of 1e-14 remain.
- Legacy streams: `RandomState(seed).standard_normal(size)` counted from the first draw.
- `compare.csv` (44 MB) lists every cell; for counts, `generated` is the value before rounding. The three unclaimed Figure 3a cells are in it with non-zero `diff`.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '180' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9813311354086871, 0.05503142000349243, 2157)` | — | 1848–2156 | 308 of 309 |
| F1B2 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '240' | `rng = np.random.default_rng(308)`, then `rng.normal(0.982950535448634, 0.0634384702179786, 2773)` | — | 2464–2772 | 308 of 309 |
| F1B3 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '300' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9680861862035524, 0.06554548658242665, 3389)` | — | 3080–3388 | 308 of 309 |
| F1B4 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '330' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9736803368973126, 0.06365812373989597, 3697)` | — | 3388–3696 | 308 of 309 |
| F1B5 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '360' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9591683385147892, 0.06672081215527145, 4005)` | — | 3696–4004 | 308 of 309 |
| F1B6 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '450' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9533059652266817, 0.05926283558108122, 4929)` | — | 4620–4928 | 308 of 309 |
| F1B7 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '510' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9487015894023406, 0.06283343799655991, 5545)` | — | 5236–5544 | 308 of 309 |
| F1B8 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '540' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9453540058854016, 0.06955677770544419, 5853)` | — | 5544–5852 | 308 of 309 |
| F1B9 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '570' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9353220228840924, 0.06847462700775513, 6161)` | — | 5852–6160 | 308 of 309 |
| F1B10 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '600' | `rng = np.random.default_rng(308)`, then `rng.normal(0.945087341423399, 0.07413123789395074, 6469)` | — | 6160–6468 | 308 of 309 |
| F1B11 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '630' | `rng = np.random.default_rng(308)`, then `rng.normal(0.940443305361538, 0.07581519090805773, 6777)` | — | 6468–6776 | 308 of 309 |
| F1B12 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '690' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9365696575209487, 0.07261856403907004, 7393)` | — | 7084–7392 | 308 of 309 |
| F1B13 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '720' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9275667494949181, 0.07140958117391377, 7701)` | — | 7392–7700 | 308 of 309 |
| F1B14 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '750' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9336625684253345, 0.0692534709045305, 8009)` | — | 7700–8008 | 308 of 309 |
| F1B15 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '780' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9344685321466484, 0.07785664135067437, 8317)` | — | 8008–8316 | 308 of 309 |
| F1B16 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '0' | `rng = np.random.default_rng(308)`, then `rng.normal(0.99661872753, 0.05343243467, 308)` | — | 0–307 | 308 of 308 |
| F1B17 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '30' | `rng = np.random.default_rng(308)`, then `rng.normal(1.00152257398, 0.04783296897, 616)` | — | 308–615 | 308 of 308 |
| F1B18 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '60' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9914939485, 0.0526803037, 924)` | — | 616–923 | 308 of 308 |
| F1B19 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '90' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9910694927, 0.05771082574, 1232)` | — | 924–1231 | 308 of 308 |
| F1B20 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '120' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9841324057, 0.0553137484, 1540)` | — | 1232–1539 | 308 of 308 |
| F1B21 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '150' | `rng = np.random.default_rng(308)`, then `rng.normal(0.98713605498, 0.05553548705, 1848)` | — | 1540–1847 | 308 of 308 |
| F1B22 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '210' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9842725336, 0.0654365245, 2464)` | — | 2156–2463 | 308 of 308 |
| F1B23 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '270' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9815104117, 0.0633796902, 3080)` | — | 2772–3079 | 308 of 308 |
| F1B24 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '390' | `rng = np.random.default_rng(308)`, then `rng.normal(0.96260567309, 0.06176374044, 4312)` | — | 4004–4311 | 308 of 308 |
| F1B25 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '420' | `rng = np.random.default_rng(308)`, then `rng.normal(0.9652133741, 0.0654222527, 4620)` | — | 4312–4619 | 308 of 308 |
| F1B26 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '480' | `rng = np.random.default_rng(308)`, then `rng.normal(0.94493729025, 0.06111243072, 5236)` | — | 4928–5235 | 308 of 308 |
| F1B27 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 2b], row '660' | `rng = np.random.default_rng(308)`, then `rng.normal(0.93705112, 0.0758904324, 7084)` | — | 6776–7083 | 308 of 308 |
| F2B1 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 3a], column 'PCC ctrA transcript Exponential Phase' | `np.random.seed(42)`, then `np.random.normal(0.1885120786, 0.0687341362, 100)` | — | 80–99 | 20 of 20 |
| F3B1 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 3b], column 'PCC spmX transcript Exponential Phase' | `np.random.seed(42)`, then `np.random.normal(0.1477646246, 0.0621157866, 142)` | — | 122–141 | 20 of 20 |
| F3B2 | 41467_2025_65358_MOESM7_ESM.xlsx [Figure 3b], column 'PCC spmX transcript Stationary Phase' | `np.random.seed(42)`, then `np.random.normal(0.6960209659, 0.0980156134, 162)` | — | 142–161 | 20 of 20 |
| F4B1 | 41467_2025_65358_MOESM7_ESM.xlsx [Supp Fig 11], column 'PCC tmRNA' | `np.random.seed(42)`, then `np.random.normal(0.0999185831, 0.0412991373, 182)` | — | 162–181 | 20 of 20 |
| F5B1 | 41467_2025_65358_MOESM7_ESM.xlsx [Supp Fig 1a], column 'Exponential phase' | `np.random.seed(123)`, then `np.random.normal(2.121, 0.907, 262)` | — | 131–261 | 130 of 130 |
| F5B2 | 41467_2025_65358_MOESM7_ESM.xlsx [Supp Fig 1a], column 'CCCP' | `np.random.seed(123)`, then `np.random.normal(3.2, 0.85, 565)` | — | 449–564 | 116 of 116 |
| F5B3 | 41467_2025_65358_MOESM7_ESM.xlsx [Supp Fig 1a], column 'Stationary phase' | `np.random.seed(123)`, then `np.random.normal(4.41, 1.25, 371)` | — | 262–370 | 109 of 109 |
| F5B4 | 41467_2025_65358_MOESM7_ESM.xlsx [Supp Fig 1a], column 'Puromycin' | `np.random.seed(123)`, then `np.random.normal(3.39, 1.17, 449)` | — | 371–448 | 78 of 78 |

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
| `replay.py` | regenerates every value with NumPy, compares, writes `compare.csv` |
| `compare.csv` | published, generated and difference for every cell |
| `checks.py` | supporting observations and negative results (needs scipy) |
| `Nature-Communications-2025-PMC12618670-10.1038--s41467-025-65358-y-br-body-source-data.csv` | the small sheets (Figure 3a, 3b, Supp Fig 11, 15, 1a, 2) in long form |
| `traces_fig1d_stationary.csv`, `traces_fig2b_cccp.csv`, `traces_fig2b_puromycin.csv` | the three reproduced trace blocks |
| `traces_fig1d_exponential.csv`, `traces_fig2b_cccp_chlor.csv` | the two trace blocks not reproduced |
| `extract_csv.py` | rebuilds the CSV files from the workbook (needs openpyxl and `sources/`) |
| `screen/` | input and output of the generator screen on the unreproduced columns |
| `requirements.txt`, `.gitignore` | numpy and scipy; `sources/` (the workbook) is not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgements). "The authors acknowledge the support of NIH grant R35GM124733 to J.M.S., NIH T32GM142519-03 to HY., and NIH grants R01GM143182 and R01GM144731 to J.S.B."
