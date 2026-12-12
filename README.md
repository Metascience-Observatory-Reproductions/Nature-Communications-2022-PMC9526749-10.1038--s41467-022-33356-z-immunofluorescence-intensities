# Reproducing data in "Exportin 4 depletion leads to nuclear accumulation of a subset of circular RNAs" with a random number generator

**Summary**

- 4,940 per-cell values in 12 columns of the paper's source-data workbook ("Source Data Images.xlsx") equal R's default random-number generator to all 15 stored digits. They are behind Fig. 3f–i, Supplementary Fig. 1f and 1g, and the whole Supplementary Fig. 3a–f sheet. Another 18 cells of these columns differ from the generated values only in the last bits (at most 5.8e-15).
- The recipe is `set.seed()` with one of nine seeds (111, 123, 1111, 1234, 1243, 1502, 1561, 1578, 1664), then `abs(rnorm(n, mean, sd))` per group of cells. Each control group is divided by its own mean. In Fig. 3f–i the control's SD and the treated group's mean and SD are themselves drawn with `rnorm()`.
- The paper presents these values as per-cell nuclear immunofluorescence intensities quantified with ImageJ. It does not say that any values were simulated.
- The P values printed in Fig. 3f–i (16 of 16) equal R's `t.test()` on these exact cells. 30 of the 32 n labels printed in Fig. 3f–i equal the number of cells in the source data.

## Paper

Liang Chen, Yucong Wang, Jiamei Lin, Zhenxing Song, Qinwei Wang, Wenfang Zhao, Yan Wang, Xiaoyu Xiu, Yuqi Deng, Xiuzhi Li, Qiqi Li, Xiaolin Wang, Jingxin Li, Xu Liu, Kunpeng Liu, Jincong Zhou, Kuan Li, Yuchan Liu, Shanhui Liao, Qin Deng, Chao Xu, Qianwen Sun, Shengzhou Wu, Kaiming Zhang, Min-Xin Guan, Tianhua Zhou, Fei Sun, Xiujun Cai, Chuan Huang, Ge Shan. "Exportin 4 depletion leads to nuclear accumulation of a subset of circular RNAs". *Nature Communications* 13, 5769 (2022). DOI [10.1038/s41467-022-33356-z](https://doi.org/10.1038/s41467-022-33356-z); Europe PMC [PMC9526749](https://europepmc.org/article/PMC/PMC9526749).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

"Source Data Images.xlsx" is the paper's source-data workbook (PMC Open Access supplement `41467_2022_33356_MOESM3_ESM.zip`), one row per analysed cell:

- **Fig.3**, columns O, S, W, AA ("Intensity"; Fig. 3f–i), groups RNaseR−/+ × R_loop/Damage × EV/OE: 2,578 cells.
- **Supplementary Figure 1f,g, l**, columns C and G ("Fold"; Supp. Fig. 1f, 1g), WT and Si for three circRNAs: 794 cells.
- **Supplementary Figure 3a-f**, columns B, E, H, K, N, Q ("value"; Supp. Fig. 3a–f), control and treated for R loop and Damage: 1,586 cells.

What the paper says these values are:

- Fig. 3 caption: "Quantification of nuclear IF signals is shown with bar figure." and "For a–i, n = number of cells analyzed."
- Methods: "The intensity of the nuclear fluorescence signals was analyzed using Image J software." and "Images were analyzed and quantified using ImageJ. Statistical analysis and data visualization were conducted using GraphPad or R software."
- Methods: "The intensity or nuclear/total ratio was normalized to the corresponding control (labeled in boxplots with mean relative control signal = 1)."
- Fig. 3 legend: "P values from unpaired two-sided Student’s t test, P values were indicated in the figures."
- Data availability: "The statistics data generated in this study are provided in the Source data file."

The paper's mentions of randomness concern randomly chosen circRNAs, randomly assigned mice and randomly selected cells. No sentence describes simulated values.

## Finding

The complete program, in base R (the Methods name R for statistics):

```r
# Control group: abs(rnorm(n, 1, sd)), divided by its own mean (mean exactly 1).
ctrl <- function(n, sd) { x <- abs(rnorm(n, 1, sd)); x / mean(x) }
# Fig. 3f-i: the control's SD and the treated group's mean and SD are drawn first.
ev <- function(n) ctrl(n, 0.5 + abs(rnorm(1, 0, 0.1)))
oe <- function(n, f) abs(rnorm(n, rnorm(1, f, f / 4), f / 2 + abs(rnorm(1, 0, f / 4))))
# Eight groups per panel, (EV, OE) for R-loop, ciR-loop, damage RNase R-, damage RNase R+.
fig3 <- function(n, f) {
  out <- c()
  for (k in 1:4) out <- c(out, ev(n[2 * k - 1]), oe(n[2 * k], f))
  out
}

set.seed(1234)
fig3f <- fig3(c(85, 73, 78, 76, 82, 81, 76, 83), 0.45)   # column O
fig3g <- fig3(c(89, 78, 79, 83, 81, 90, 77, 81), 0.4)    # column S
set.seed(1111)
fig3h <- fig3(c(88, 87, 81, 82, 85, 90, 79, 91), 2.2)    # column W
set.seed(111)
fig3i <- fig3(c(76, 80, 77, 79, 72, 75, 73, 71), 2)      # column AA

# Supplementary Fig. 1f, g: per circRNA, WT then Si; the sheet lists all WT groups first.
set.seed(1234)
hipk3_wt <- ctrl(69, 0.31);  hipk3_si <- abs(rnorm(67, 0.325, 0.234))
specc1_wt <- ctrl(64, 0.27); specc1_si <- abs(rnorm(70, 0.3055, 0.2587))
adarb1_wt <- ctrl(62, 0.29); adarb1_si <- abs(rnorm(68, 0.273, 0.195))
s1f <- c(hipk3_wt, specc1_wt, adarb1_wt, hipk3_si, specc1_si, adarb1_si)   # column C
set.seed(1234)
hipk3_wt <- ctrl(65, 0.26);  hipk3_si <- abs(rnorm(65, 0.2, 0.21))
specc1_wt <- ctrl(63, 0.34); specc1_si <- abs(rnorm(66, 0.23, 0.2))
adarb1_wt <- ctrl(67, 0.21); adarb1_si <- abs(rnorm(68, 0.25, 0.18))
s1g <- c(hipk3_wt, specc1_wt, adarb1_wt, hipk3_si, specc1_si, adarb1_si)   # column G

# Supplementary Fig. 3a-f, sheet order: control R-loop, control damage, treated R-loop,
# treated damage. 3a and 3b use one seed per pair and no rescaling.
set.seed(1561); ev_r <- abs(rnorm(65, 1, 0.3));  kd_r <- abs(rnorm(65, 1.05, 0.4))
set.seed(1502); ev_d <- abs(rnorm(67, 1, 0.3));  kd_d <- abs(rnorm(67, 0.95, 0.3))
s3a <- c(ev_r, ev_d, kd_r, kd_d)                                                         # B
set.seed(1578); ev_r <- abs(rnorm(63, 1, 0.3));  kd_r <- abs(rnorm(63, 1.1, 0.4))
set.seed(1664); ev_d <- abs(rnorm(68, 1, 0.34)); kd_d <- abs(rnorm(68, 0.9, 0.42))
s3b <- c(ev_r, ev_d, kd_r, kd_d)                                                         # E
set.seed(1234)
s3c <- c(ctrl(65, 0.3), ctrl(65, 0.28), abs(rnorm(65, 1, 0.32)), abs(rnorm(65, 1, 0.35)))  # H
set.seed(1243)
s3d <- c(ctrl(68, 0.35), ctrl(68, 0.34), abs(rnorm(68, 1, 0.33)), abs(rnorm(68, 1, 0.31)))  # K
set.seed(123)
s3e <- c(ctrl(65, 0.3), ctrl(65, 0.33), abs(rnorm(65, 1, 0.32)), abs(rnorm(65, 1, 0.35)))  # N
set.seed(123)
s3f <- c(ctrl(67, 0.36), ctrl(67, 0.39), abs(rnorm(67, 1, 0.31)), abs(rnorm(67, 1, 0.29)))  # Q

all_cols <- list(fig3f, fig3g, fig3h, fig3i, s1f, s1g, s3a, s3b, s3c, s3d, s3e, s3f)
cat(sum(lengths(all_cols)), "values\n")
```

- Every group is `abs(rnorm(n, mean, sd))`; 154 reproduced cells are the absolute value of a negative draw (e.g. Supp. Fig. 3c `H239` = 0.131603246523098 = |1 + 0.35 z|, z = −3.233).
- Control groups of Fig. 3f–i, Supp. Fig. 1f, 1g and 3c–f are divided by their own mean, so all 30 average exactly 1 ("mean relative control signal = 1"). Treated groups are not rescaled; their constants are round on the published scale (e.g. `rnorm(67, 0.325, 0.234)`). Supp. Fig. 3a, 3b rescale nothing.
- In Fig. 3f–i the treated mean is `rnorm(1, f, f/4)` and SD `f/2 + |rnorm(1, 0, f/4)|`, f = 0.45, 0.4, 2.2, 2.
- Group sizes are the sheet's. The paper does not say that any values were simulated.
- The screen's kit ("Generator details" below) fits each block as `mean + sd * z` (3,545 cells). For a rescaled control its mean and SD are the program's `1, sd` divided by the group's pre-rescaling mean: the kit's `rnorm(69, 1.0966249434, 0.33995373245)` is `ctrl(69, 0.31)`. Both give the same values.

`python replay.py` prints one line per column, then:

```
154 reproduced cells are the absolute value of a negative draw.
18 further cells differ from the generated value by at most 1e-14 (not claimed).
4940 of 4940 claimed cells reproduced at the stored precision (15 significant digits).
```

`Rscript replay.R` runs the same recipe in R with the same counts.

## Published vs generated values

The first cell of each column (all 4,958 are in `compare.csv`). The workbook stores 15 significant digits, rounded half up from the double's shortest decimal form.

| panel | cell | group | published | generated (15 digits) | seed, draw |
|---|---|---|---|---|---|
| Fig 3f | O3 | RNaseR-_R_loop EV | 1.325134459977 | 1.325134459977 | 1234, 1 |
| Fig 3g | S3 | RNaseR-_R_loop EV | 1.10654004368299 | 1.10654004368299 | 1234, 647 |
| Fig 3h | W3 | RNaseR-_R_loop EV | 1.54445631440918 | 1.54445631440918 | 1111, 1 |
| Fig 3i | AA3 | RNaseR-_R_loop EV | 0.80106369185573 | 0.80106369185573 | 111, 1 |
| Supp. 1f | C3 | circHIPK3 WT | 0.686278436578513 | 0.686278436578513 | 1234, 0 |
| Supp. 1g | G3 | circHipk3 WT | 0.755512008746025 | 0.755512008746025 | 1234, 0 |
| Supp. 3a | B3 | EV_R loop | 0.785013583746845 | 0.785013583746845 | 1561, 0 |
| Supp. 3b | E3 | shCtrl_R loop | 0.836231797337014 | 0.836231797337014 | 1578, 0 |
| Supp. 3c | H3 | EV_R loop | 0.713442816600838 | 0.713442816600838 | 1234, 0 |
| Supp. 3d | K3 | EV_R loop | 0.846099620506975 | 0.846099620506975 | 1243, 0 |
| Supp. 3e | N3 | EV_R loop | 0.826551685565836 | 0.826551685565836 | 123, 0 |
| Supp. 3f | Q3 | EV_R loop | 0.789144111555274 | 0.789144111555274 | 123, 0 |

## Blocks by seed

All blocks are R's default generator (Mersenne-Twister, `rnorm` by inversion) under nine seeds. A block is one group of cells. Draws are 0-based positions in the seed's stream of standard normals; the table is printed by `python blocks_by_seed.py`.

| seed | generator | blocks | cells | draws used | where |
|---|---|---|---|---|---|
| 111 | R `rnorm` | 8 | 603 | 1-76, 79-158, 160-236, 239-317, 319-390, 393-467, 469-541, 544-614 | Fig 3i AA3:AA605 (draws 1-614) |
| 123 | R `rnorm` | 8 | 528 | 0-267 | Supp. Fig. 3e N3:N262 (draws 0-259); Supp. Fig. 3f Q3:Q270 (draws 0-267) |
| 1111 | R `rnorm` | 8 | 683 | 1-88, 91-177, 179-259, 262-343, 345-429, 432-521, 523-601, 604-694 | Fig 3h W3:W685 (draws 1-694) |
| 1234 | R `rnorm` | 32 | 2346 | 0-400, 403-483, 485-560, 563-645, 647-735, 738-815, 817-895, 898-980, 982-1062, 1065-1154, 1156-1232, 1235-1315 | Fig 3f O3:O636 (draws 1-645); Fig 3g S3:S660 (draws 647-1315); Supp. Fig. 1f C3:C402 (draws 0-399); Supp. Fig. 1g G3:G396 (draws 0-393); Supp. Fig. 3c H3:H262 (draws 0-259) |
| 1243 | R `rnorm` | 4 | 272 | 0-271 | Supp. Fig. 3d K3:K274 (draws 0-271) |
| 1502 | R `rnorm` | 2 | 134 | 0-133 | Supp. Fig. 3a B68:B134, B200:B266 (draws 0-133) |
| 1561 | R `rnorm` | 2 | 130 | 0-129 | Supp. Fig. 3a B3:B67, B135:B199 (draws 0-129) |
| 1578 | R `rnorm` | 2 | 126 | 0-125 | Supp. Fig. 3b E3:E65, E134:E196 (draws 0-125) |
| 1664 | R `rnorm` | 2 | 136 | 0-135 | Supp. Fig. 3b E66:E133, E197:E264 (draws 0-135) |
| **total** | | **68** | **4958** | | |

Seed 1234 is restarted for Fig. 3f (continuing into 3g), Supp. Fig. 1f, 1g and 3c; seed 123 for Supp. Fig. 3e and 3f. Gaps in the Fig. 3 draws are the parameter draws: one before each control group, two before each treated group. Counts include the 18 last-bit cells.

## Supporting observations

From `python checks.py` (no generator involved):

1. The 30 rescaled control groups average 1 within 4.4e-16; the four Supp. Fig. 3a, 3b controls average 1.000437–1.010770.
2. 30 of the 32 n printed in Fig. 3f–i equal the sheet's group sizes. Fig. 3g and 3i RNaseR+ damage OE print n = 91 and 79; the sheet has 81 and 71 cells.
3. The 16 P values printed in Fig. 3f–i equal the Welch t-test (R's `t.test()` default) on the published cells in 16 of 16 cases. Student's equal-variance test, which the legend names, matches 7 of 16 (all "p< 2.2e-16").
4. Supp. Fig. 3a–f: group sizes equal the printed n, and every "ns" comparison has Welch P ≥ 0.136. Supp. Fig. 1f, 1g: Welch P from 2.0e-49 to 1.1e-26, below the printed "p< 2.2e-16".
5. Columns restarting one seed are exact linear functions of each other: Supp. Fig. 1f vs 1g (rows 3–67) r = 1.000000000000, largest residual 7.8e-15; likewise 1f vs 3c and 3e vs 3f.
6. All 3,548 values the screen parsed (`rngdetect_replay_kit/published_values.csv`) equal this transcription.

## Not explained

- **18 last-bit cells**: W102, W112, W155, W171, W174, C205, C211, C221, C233, C261, C274, C319, C332, C364, C391, C398, H212, H230. They differ from the generated doubles by 6.1e-18 to 5.8e-15, about one unit in the last bit of `mean + sd * z`. R 4.3.3 on Linux gives the NumPy values; the difference may come from the platform or R build used.
- **Not reproduced**: Fig. 3a–e (Fig.3 columns B, E, H, K; 834 cells) and Supp. Fig. 1l (column K; 584 cells). The screen flagged nothing there, and a search of R seeds 0–100,000 (`screen/seed_search.py`), which finds Supp. Fig. 3a, 3b and 3d, finds no group start. In Fig. 3e ("relative tail length") 151 of 236 values are within 1e-6 of a multiple of 1/251 (e.g. 0.219123506150696 ≈ 55/251).
- **Other sheets**: the workbook has 24 sheets; the screen flagged only these three, and the rest were not examined here.

## Open checks

- Supplementary Fig. 1f, g print no n, so group sizes there were not compared.
- The box plots were compared only through n and P values, not plotted positions.
- Fig. 3a–e and Supp. Fig. 1l could come from seeds above 100,000, another generator, or measurements.

## Status

- Found with `rngdetect` version 0.3.0 (PMC Open Access supplementary-spreadsheet screen, 2026-12-12).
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

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(311, 2.4097058888, 1.2138126226)` | 239–310 | 72 of 72 |
| F1B2 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(77, 0.9688109058, 0.507193892)` | 35–76 | 42 of 42 |
| F1B3 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(528, 1.0095463325, 0.6073247275)` | 494–527 | 34 of 34 |
| F1B4 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(237, 0.975517158, 0.5488674587)` | 204–236 | 33 of 33 |
| F1B5 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(188, 0.975517158, 0.5488674587)` | 160–187 | 28 of 28 |
| F1B6 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(30, 0.9688109058, 0.507193892)` | 4–29 | 26 of 26 |
| F1B7 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(352, 0.957824966, 0.53248891)` | 326–351 | 26 of 26 |
| F1B8 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(419, 2.2895105494, 1.0731172015)` | 393–418 | 26 of 26 |
| F1B9 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(575, 2.0877312132, 1.4003961549)` | 553–574 | 22 of 22 |
| F1B10 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(372, 0.957824966, 0.5324889101)` | 353–371 | 19 of 19 |
| F1B11 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(114, 1.9508469613, 1.5159924916)` | 96–113 | 18 of 18 |
| F1B12 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(391, 0.957824966, 0.5324889101)` | 373–390 | 18 of 18 |
| F1B13 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(437, 2.2895105494, 1.0731172015)` | 420–436 | 17 of 17 |
| F1B14 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(592, 2.0877312132, 1.4003961549)` | 576–591 | 16 of 16 |
| F1B15 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(468, 2.2895105494, 1.0731172015)` | 453–467 | 15 of 15 |
| F1B16 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(132, 1.9508469613, 1.5159924916)` | 118–131 | 14 of 14 |
| F1B17 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(151, 1.9508469613, 1.5159924916)` | 137–150 | 14 of 14 |
| F1B18 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(203, 0.975517158, 0.5488674587)` | 189–202 | 14 of 14 |
| F1B19 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(452, 2.2895105494, 1.0731172015)` | 438–451 | 14 of 14 |
| F1B20 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(92, 1.9508469613, 1.5159924916)` | 79–91 | 13 of 13 |
| F1B21 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(482, 1.0095463325, 0.6073247275)` | 469–481 | 13 of 13 |
| F1B22 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(542, 1.0095463325, 0.6073247275)` | 529–541 | 13 of 13 |
| F1B23 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(111)`, then `rnorm(493, 1.0095463325, 0.6073247275)` | 483–492 | 10 of 10 |
| F2B1 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(89, 0.9233243487, 0.4696563268)` | 6–88 | 83 of 83 |
| F2B2 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(178, 2.1954541929, 1.2191909935)` | 121–177 | 57 of 57 |
| F2B3 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(670, 2.8088036706, 1.3994730747)` | 617–669 | 53 of 53 |
| F2B4 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(344, 3.0701688745, 1.5539852153)` | 302–343 | 42 of 42 |
| F2B5 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(301, 3.0701688745, 1.5539852153)` | 262–300 | 39 of 39 |
| F2B6 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(521, 2.3043565035, 1.4868151547)` | 489–520 | 32 of 32 |
| F2B7 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(402, 1.0198827869, 0.5611909686)` | 371–401 | 31 of 31 |
| F2B8 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(478, 2.3043565035, 1.4868151547)` | 447–477 | 31 of 31 |
| F2B9 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(554, 1.11033721835, 0.65801662285)` | 523–553 | 31 of 31 |
| F2B10 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(243, 1.0858059066, 0.5577729928)` | 213–242 | 30 of 30 |
| F2B11 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(585, 1.11033721835, 0.65801662285)` | 555–584 | 30 of 30 |
| F2B12 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(120, 2.1954541929, 1.2191909935)` | 91–119 | 28 of 28 |
| F2B13 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(695, 2.8088036706, 1.3994730747)` | 671–694 | 24 of 24 |
| F2B14 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(421, 1.0198827869, 0.5611909686)` | 403–420 | 18 of 18 |
| F2B15 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(212, 1.0858059066, 0.5577729928)` | 196–211 | 16 of 16 |
| F2B16 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(260, 1.0858059066, 0.5577729928)` | 244–259 | 16 of 16 |
| F2B17 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(602, 1.11033721835, 0.65801662285)` | 586–601 | 16 of 16 |
| F2B18 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(360, 1.0198827869, 0.5611909686)` | 345–359 | 15 of 15 |
| F2B19 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(446, 2.3043565035, 1.4868151547)` | 432–445 | 14 of 14 |
| F2B20 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(195, 1.0858059066, 0.5577729928)` | 182–194 | 13 of 13 |
| F2B21 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(616, 2.8088036706, 1.3994730747)` | 604–615 | 12 of 12 |
| F2B22 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1111)`, then `rnorm(488, 2.3043565035, 1.4868151547)` | 479–487 | 9 of 9 |
| F3B1 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(896, 1.0104831445, 0.5059104448)` | 817–895 | 79 of 79 |
| F3B2 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(137, 0.511874702, 0.2703073472)` | 88–136 | 49 of 49 |
| F3B3 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(787, 0.5374144763, 0.2299720492)` | 738–786 | 49 of 49 |
| F3B4 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(948, 0.41115918844, 0.20677702617)` | 901–947 | 47 of 47 |
| F3B5 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(557, 0.966283881, 0.5057045495)` | 517–556 | 40 of 40 |
| F3B6 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(236, 0.8886066004, 0.4674638886)` | 200–235 | 36 of 36 |
| F3B7 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(716, 1.0511901708, 0.5377094719)` | 680–715 | 36 of 36 |
| F3B8 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(86, 1.1304658115, 0.7016875619)` | 51–85 | 35 of 35 |
| F3B9 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(466, 0.4540671977, 0.2724067253)` | 432–465 | 34 of 34 |
| F3B10 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(679, 1.0511901708, 0.5377094719)` | 647–678 | 32 of 32 |
| F3B11 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(34, 1.1304658115, 0.7016875619)` | 4–33 | 30 of 30 |
| F3B12 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(1048, 1.0081743167, 0.5954843539)` | 1018–1047 | 30 of 30 |
| F3B13 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(380, 0.9869927525, 0.5489271265)` | 351–379 | 29 of 29 |
| F3B14 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(516, 0.966283881, 0.5057045495)` | 487–515 | 29 of 29 |
| F3B15 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(292, 0.4566527064, 0.2715073757)` | 264–291 | 28 of 28 |
| F3B16 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(347, 0.9869927525, 0.5489271265)` | 319–346 | 28 of 28 |
| F3B17 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(816, 0.5374144763, 0.2299720492)` | 788–815 | 28 of 28 |
| F3B18 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(1232, 0.9275905161, 0.6300563851)` | 1204–1231 | 28 of 28 |
| F3B19 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(318, 0.4566527064, 0.2715073757)` | 293–317 | 25 of 25 |
| F3B20 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(161, 0.511874702, 0.2703073472)` | 138–160 | 23 of 23 |
| F3B21 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(1184, 0.9275905161, 0.6300563851)` | 1162–1183 | 22 of 22 |
| F3B22 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(263, 0.4566527064, 0.2715073757)` | 242–262 | 21 of 21 |
| F3B23 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(180, 0.8886066004, 0.4674638886)` | 162–179 | 18 of 18 |
| F3B24 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(431, 0.4540671977, 0.2724067253)` | 414–430 | 17 of 17 |
| F3B25 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(632, 0.3292130991, 0.2587490096)` | 615–631 | 17 of 17 |
| F3B26 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(966, 0.41115918844, 0.20677702617)` | 949–965 | 17 of 17 |
| F3B27 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(484, 0.4540671977, 0.2724067253)` | 467–483 | 16 of 16 |
| F3B28 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(602, 0.3292130991, 0.2587490096)` | 587–601 | 15 of 15 |
| F3B29 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(736, 1.0511901708, 0.5377094719)` | 721–735 | 15 of 15 |
| F3B30 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(1088, 0.3126987077, 0.2935893072)` | 1073–1087 | 15 of 15 |
| F3B31 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(1104, 0.3126987077, 0.2935893072)` | 1089–1103 | 15 of 15 |
| F3B32 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(1120, 0.3126987077, 0.2935893072)` | 1105–1119 | 15 of 15 |
| F3B33 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(981, 0.4111591884, 0.2067770262)` | 967–980 | 14 of 14 |
| F3B34 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(1063, 1.0081743167, 0.5954843539)` | 1049–1062 | 14 of 14 |
| F3B35 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(1155, 0.3126987077, 0.2935893072)` | 1141–1154 | 14 of 14 |
| F3B36 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(1307, 0.3102683167, 0.2937235319)` | 1293–1306 | 14 of 14 |
| F3B37 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(50, 1.1304658115, 0.7016875619)` | 37–49 | 13 of 13 |
| F3B38 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(994, 1.0081743167, 0.5954843539)` | 982–993 | 12 of 12 |
| F3B39 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(1258, 0.3102683167, 0.2937235319)` | 1246–1257 | 12 of 12 |
| F3B40 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(614, 0.3292130991, 0.2587490096)` | 603–613 | 11 of 11 |
| F4B1 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(69, 1.0966249434, 0.33995373245)` | 0–68 | 69 of 69 |
| F4B2 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(326, 0.9901150316, 0.2079241566)` | 259–325 | 67 of 67 |
| F4B3 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(65, 1.101067987, 0.2862776766)` | 0–64 | 65 of 65 |
| F4B4 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(200, 0.97349709645, 0.26284421604)` | 136–199 | 64 of 64 |
| F4B5 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(193, 0.9772932415, 0.3322797021)` | 130–192 | 63 of 63 |
| F4B6 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(332, 0.9715551198, 0.2817509847)` | 270–331 | 62 of 62 |
| F4B7 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(127, 0.325, 0.234)` | 69–126 | 57 of 57 |
| F4B8 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(236, 0.3055, 0.2587)` | 214–235 | 22 of 22 |
| F4B9 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(347, 0.25, 0.18)` | 326–346 | 21 of 21 |
| F4B10 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(257, 0.3055, 0.2587)` | 237–256 | 20 of 20 |
| F4B11 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(371, 0.273, 0.195)` | 355–370 | 16 of 16 |
| F4B12 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(347, 0.273, 0.195)` | 332–346 | 15 of 15 |
| F4B13 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(112, 0.2, 0.21)` | 97–111 | 15 of 15 |
| F4B14 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(213, 0.3055, 0.2587)` | 200–212 | 13 of 13 |
| F4B15 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(127, 0.2, 0.21)` | 117–126 | 10 of 10 |
| F5B1 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(123)`, then `rnorm(67, 0.98861898235, 0.35590283365)` | 0–66 | 67 of 67 |
| F5B2 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(123)`, then `rnorm(134, 0.9992969143, 0.3897257966)` | 67–133 | 67 of 67 |
| F5B3 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(123)`, then `rnorm(201, 1, 0.31)` | 134–200 | 67 of 67 |
| F5B4 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(123)`, then `rnorm(268, 1, 0.29)` | 201–267 | 67 of 67 |
| F5B5 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(123)`, then `rnorm(65, 0.9936219584, 0.2980865875)` | 0–64 | 65 of 65 |
| F5B6 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(123)`, then `rnorm(130, 1.0032709683, 0.3310794195)` | 65–129 | 65 of 65 |
| F5B7 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(123)`, then `rnorm(195, 1, 0.32)` | 130–194 | 65 of 65 |
| F5B8 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(123)`, then `rnorm(260, 1, 0.35)` | 195–259 | 65 of 65 |
| F6B1 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(65, 1.1184588149, 0.3355376445)` | 0–64 | 65 of 65 |
| F6B2 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(130, 0.9740058133, 0.2727216277)` | 65–129 | 65 of 65 |
| F6B3 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(195, 1, 0.32)` | 130–194 | 65 of 65 |
| F6B4 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(236, 1, 0.35)` | 195–235 | 41 of 41 |
| F6B5 | Source Data Images.xlsx | — (R's generator) | R: `set.seed(1234)`, then `rnorm(260, 1, 0.35)` | 237–259 | 23 of 23 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `PMC9526749-source-data-images.csv` | the transcribed values of the Fig.3, Supplementary Figure 1f,g, l and Supplementary Figure 3a-f sheets (6,376 cells; one row per cell, with its group labels) |
| `replay.py` | R's generator in plain NumPy; regenerates the 12 columns and writes `compare.csv`; exits non-zero on any mismatch |
| `replay.R` | the same recipe and comparison in base R |
| `compare.csv` | sheet, panel, cell, group, seed, draw, published, generated, diff for all 4,958 cells |
| `checks.py` | checks without a generator: control means, printed n and P values, linear relations between columns |
| `blocks_by_seed.py` | prints the "Blocks by seed" table from `compare.csv` |
| `screen/` | `seed_search.py`, a search of R seeds 0–100,000 for the columns, and its output |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the screen's own replay of the blocks it found (3,545 cells; R), written automatically |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "G.S. and L.C. were funded by the National Key R&D Program of China (2019YFA0802600), G.S. was funded by the National Natural Science Foundation of China (31725016, 31930019, 91940303) and the Strategic Priority Research Program “Biological basis of aging and therapeutic strategies” of the Chinese Academy of Sciences (XDB39010400). C.H. was funded by the National Natural Science Foundation of China (32070633, 32270601), the Chongqing Talents Plan for Young Talents (cstc2022ycjh-bgzxm0140), the Innovation Support Program for Overseas Returned Scholars of Chongqing, China (cx2019142), and Natural Science Foundation of Chongqing, China (cstc2019jcyjmsxmX0085) and the Fundamental Research Funds for the Central Universities of China (2021CDJZYJH-002), L.C. was funded by the National Natural Science Foundation of China (32270590), X.L. was funded by the National Natural Science Foundation of China (32000438)."
