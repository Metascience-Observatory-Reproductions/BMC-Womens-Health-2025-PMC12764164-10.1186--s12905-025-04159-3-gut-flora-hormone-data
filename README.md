# Reproducing data in "Correlation between intestinal flora and glucuronidase indexes and sex hormone levels and their diagnostic efficacy evaluation for premature ovarian failure" with a random number generator

**Summary**

- All **1,026 cells** of Supplementary Table S7 ("Anonymized Numeric Data": 9 variables for 62
  POF patients and 52 controls) equal NumPy's legacy generator with seed 42.
- The recipe is `np.random.seed(42)`, then `np.random.normal(mean, sd, 62)` for the POF rows and
  `np.random.normal(mean, sd, 52)` for the control rows of each variable in column order, rounded
  to 2 decimals. It is one unbroken stream, draws 0–1025.
- The paper describes the values as measurements of "Sixty-two women with clinically confirmed
  POF and 52 healthy controls" (Abstract, Methods). It does not say Table S7 was generated.
- The 18 (mean, SD) constants are the paper's Table 2–3 summaries rounded to 1 decimal (gmGUS to
  an integer), except two means that are 0.1 lower: Bifidobacterium in controls (10.1 for 10.17)
  and Enterococcus in POF (9.1 for 9.15). The printed summaries themselves cannot produce the cells, and none of the 18 group
  means in Tables 2–3 equals the mean of the Table S7 rows.

**Paper.** Yun Zhang, Jialin Su, Tong Mei, Xiangpeng Xiong, Siming Xin, Shuqin Xie, Xiaoyan Ai.
"Correlation between intestinal flora and glucuronidase indexes and sex hormone levels and their
diagnostic efficacy evaluation for premature ovarian failure." *BMC Women's Health* 2025; 26.
[doi:10.1186/s12905-025-04159-3](https://doi.org/10.1186/s12905-025-04159-3) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC12764164).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article at
   <https://doi.org/10.1186/s12905-025-04159-3> and download "Supplementary Material 1" under
   *Supplementary Information*: the Word file `12905_2025_4159_MOESM1_ESM.docx`. Its last table,
   headed "Table S7: Anonymized Numeric Data", has a header row and 114 data rows (62 rows `POF`,
   then 52 rows `Control`) with the columns Lactobacillus, Bifidobacterium, Enterococcus,
   Escherichia coli (all log CFU/g), gmGUS activity (U/mL), AMH (ng/mL), FSH (U/mL), LH (U/L) and
   E2 (pmol/L). `table_s7.csv` in this repository is a transcription of those 114 rows, with a
   `row` number (1–114) added.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/BMC-Womens-Health-2025-PMC12764164-10.1186--s12905-025-04159-3-gut-flora-hormone-data.git
   cd BMC-Womens-Health-2025-PMC12764164-10.1186--s12905-025-04159-3-gut-flora-hormone-data
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (`np.random.seed`, `np.random.normal`), whose
   stream has not changed between NumPy versions. `scipy` is needed only for `checks.py`.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Lactobacillus (log CFU/g)      POF     draws    0-  61  normal(8.3, 0.9)  62 of 62
   Lactobacillus (log CFU/g)      Control draws   62- 113  normal(10.2, 1.2)  52 of 52
   Bifidobacterium (log CFU/g)    POF     draws  114- 175  normal(8.2, 0.9)  62 of 62
   Bifidobacterium (log CFU/g)    Control draws  176- 227  normal(10.1, 1.2)  52 of 52
   Enterococcus (log CFU/g)       POF     draws  228- 289  normal(9.1, 1.1)  62 of 62
   Enterococcus (log CFU/g)       Control draws  290- 341  normal(8.8, 1.0)  52 of 52
   Escherichia coli (log CFU/g)   POF     draws  342- 403  normal(10.3, 1.6)  62 of 62
   Escherichia coli (log CFU/g)   Control draws  404- 455  normal(9.8, 1.3)  52 of 52
   gmGUS activity (U/mL)          POF     draws  456- 517  normal(482, 35)  62 of 62
   gmGUS activity (U/mL)          Control draws  518- 569  normal(1742, 142)  52 of 52
   AMH (ng/mL)                    POF     draws  570- 631  normal(2.4, 0.4)  62 of 62
   AMH (ng/mL)                    Control draws  632- 683  normal(12.7, 2.9)  52 of 52
   FSH (U/mL)                     POF     draws  684- 745  normal(73.7, 10.3)  62 of 62
   FSH (U/mL)                     Control draws  746- 797  normal(6.3, 1.2)  52 of 52
   LH (U/L)                       POF     draws  798- 859  normal(42.8, 5.4)  62 of 62
   LH (U/L)                       Control draws  860- 911  normal(4.2, 0.9)  52 of 52
   E2 (pmol/L)                    POF     draws  912- 973  normal(45.3, 6.3)  62 of 62
   E2 (pmol/L)                    Control draws  974-1025  normal(179.1, 28.6)  52 of 52
   stream: numpy RandomState seed 42, 1026 normal draws
   1026 of 1026 Table S7 cells reproduced (generated value rounded to 2 decimals)
   ```
   Success is the last line `1026 of 1026 ...` and exit status 0. The script also writes
   `compare.csv`: published, generated (unrounded) and diff for every cell.
5. **Check it by hand, without this repository's code.** In a plain Python session:
   ```python
   import numpy as np
   np.random.seed(42)
   lacto_pof = np.round(np.random.normal(8.3, 0.9, 62), 2)
   lacto_ctl = np.round(np.random.normal(10.2, 1.2, 52), 2)
   print(lacto_pof[:3], lacto_ctl[:2])
   ```
   prints `[8.75 8.18 8.88] [8.87 8.76]`. These are Table S7's Lactobacillus cells in the first
   three POF rows (8.75, 8.18, 8.88) and the first two Control rows (8.87, 8.76).

## Dataset

Table S7 is the last item of the supplementary Word file, titled "Table S7: Anonymized Numeric
Data". It has one row per participant and no IDs: 62 rows labelled `POF` followed by 52 labelled
`Control`, matching the study's two groups.

What the paper says the values are:

- Abstract and Methods: "Sixty-two women with clinically confirmed POF and 52 healthy controls were
  recruited. Fecal and serum samples were analyzed for IF composition (Lactobacillus,
  Bifidobacterium, Enterococcus, Escherichia coli), gmGUS activity, and sex hormone levels
  including anti-Müllerian hormone (AMH), follicle-stimulating hormone (FSH), luteinizing hormone
  (LH), and estradiol (E2)."
- Methods: "Quantitative real-time PCR (qPCR) was performed to determine bacterial copy numbers
  for Lactobacillus, Bifidobacterium, Enterococcus, and Escherichia coli", and "Ct values were
  converted to log CFU/g based on these standard curves". gmGUS activity "was measured using a
  colorimetric enzyme activity assay kit (Sigma-Aldrich, Catalog No. MAK174)". "AMH was found
  using an enzyme-linked immunosorbent test" and "Chemiluminescence was used to quantify LH, FSH,
  and E2."
- Methods: "All statistical analyses were performed using SPSS version 26.0".
- Data availability: "The simulation experiment data used to support the findings of this study
  are available from the corresponding author upon request." This is the only place the article
  uses the word "simulation"; it does not name Table S7, and the Methods describe recruited women
  and analysed samples.

## Finding

```python
import numpy as np

N_POF = 62        # rows 1-62 of Table S7, Group "POF"
N_CONTROL = 52    # rows 63-114 of Table S7, Group "Control"

np.random.seed(42)    # one seed for the whole table

# Each variable: POF rows first, then control rows, normal(mean, sd), rounded to 2 decimals
lacto_pof   = np.round(np.random.normal(8.3, 0.9, N_POF), 2)         # Lactobacillus (log CFU/g)
lacto_ctl   = np.round(np.random.normal(10.2, 1.2, N_CONTROL), 2)
bifido_pof  = np.round(np.random.normal(8.2, 0.9, N_POF), 2)         # Bifidobacterium (log CFU/g)
bifido_ctl  = np.round(np.random.normal(10.1, 1.2, N_CONTROL), 2)
entero_pof  = np.round(np.random.normal(9.1, 1.1, N_POF), 2)         # Enterococcus (log CFU/g)
entero_ctl  = np.round(np.random.normal(8.8, 1.0, N_CONTROL), 2)
ecoli_pof   = np.round(np.random.normal(10.3, 1.6, N_POF), 2)        # Escherichia coli (log CFU/g)
ecoli_ctl   = np.round(np.random.normal(9.8, 1.3, N_CONTROL), 2)
gmgus_pof   = np.round(np.random.normal(482, 35, N_POF), 2)          # gmGUS activity (U/mL)
gmgus_ctl   = np.round(np.random.normal(1742, 142, N_CONTROL), 2)
amh_pof     = np.round(np.random.normal(2.4, 0.4, N_POF), 2)         # AMH (ng/mL)
amh_ctl     = np.round(np.random.normal(12.7, 2.9, N_CONTROL), 2)
fsh_pof     = np.round(np.random.normal(73.7, 10.3, N_POF), 2)       # FSH (U/mL)
fsh_ctl     = np.round(np.random.normal(6.3, 1.2, N_CONTROL), 2)
lh_pof      = np.round(np.random.normal(42.8, 5.4, N_POF), 2)        # LH (U/L)
lh_ctl      = np.round(np.random.normal(4.2, 0.9, N_CONTROL), 2)
e2_pof      = np.round(np.random.normal(45.3, 6.3, N_POF), 2)        # E2 (pmol/L)
e2_ctl      = np.round(np.random.normal(179.1, 28.6, N_CONTROL), 2)

# Table S7, in the published column order
columns = [
    ("Lactobacillus (log CFU/g)", lacto_pof, lacto_ctl),
    ("Bifidobacterium (log CFU/g)", bifido_pof, bifido_ctl),
    ("Enterococcus (log CFU/g)", entero_pof, entero_ctl),
    ("Escherichia coli (log CFU/g)", ecoli_pof, ecoli_ctl),
    ("gmGUS activity (U/mL)", gmgus_pof, gmgus_ctl),
    ("AMH (ng/mL)", amh_pof, amh_ctl),
    ("FSH (U/mL)", fsh_pof, fsh_ctl),
    ("LH (U/L)", lh_pof, lh_ctl),
    ("E2 (pmol/L)", e2_pof, e2_ctl),
]
print("Group," + ",".join(name for name, pof, ctl in columns))
for i in range(N_POF):
    print("POF," + ",".join(str(pof[i]) for name, pof, ctl in columns))
for i in range(N_CONTROL):
    print("Control," + ",".join(str(ctl[i]) for name, pof, ctl in columns))
```

- **Distributions.** Every block is a normal distribution. The 18 (mean, SD) pairs are the
  group summaries printed in the paper's Tables 2 and 3 rounded to 1 decimal, and to an integer
  for gmGUS: for example POF Lactobacillus 8.27 ± 0.95 becomes (8.3, 0.9), control gmGUS
  1742.17 ± 141.65 becomes (1742, 142), control E2 179.13 ± 28.64 becomes (179.1, 28.6). Two means
  do not follow the rule: control Bifidobacterium 10.17 is 10.1 in the recipe and POF Enterococcus
  9.15 is 9.1.
- **Stream positions.** One seed, 1,026 consecutive normal draws. Variable by variable in the
  table's column order, the POF block (62 draws) comes before the control block (52 draws):
  Lactobacillus takes draws 0–113, Bifidobacterium 114–227, and so on to E2 at 912–1025. No draw
  is skipped and no draw is left over.
- **Rounding.** Every cell equals the generated value rounded to 2 decimals; the table omits
  trailing zeros (87 cells print 1 decimal, 6 print none).
- **No derived columns.** Table S7 has none.
- **Disclosure.** The paper does not say that Table S7, or any per-subject value, was generated.
  The only mention of simulation is the data availability sentence quoted above.

To run and check the program, see "How to reproduce".

## Published vs generated values

First and last rows of each group for five of the nine columns; `compare.csv` has all 1,026 cells
with the unrounded generated values.

<table>
<tr><th rowspan="2">Row</th><th rowspan="2">Group</th><th colspan="2">Lactobacillus (log CFU/g)</th><th colspan="2">Bifidobacterium (log CFU/g)</th><th colspan="2">gmGUS activity (U/mL)</th><th colspan="2">AMH (ng/mL)</th><th colspan="2">E2 (pmol/L)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>POF</td><td>8.75</td><td>8.75</td><td>8.03</td><td>8.03</td><td>478.25</td><td>478.25</td><td>2.41</td><td>2.41</td><td>46.87</td><td>46.87</td></tr>
<tr><td>2</td><td>POF</td><td>8.18</td><td>8.18</td><td>8.47</td><td>8.47</td><td>445.77</td><td>445.77</td><td>3.07</td><td>3.07</td><td>55.24</td><td>55.24</td></tr>
<tr><td>61</td><td>POF</td><td>7.87</td><td>7.87</td><td>8.45</td><td>8.45</td><td>499.53</td><td>499.53</td><td>1.72</td><td>1.72</td><td>50.6</td><td>50.60</td></tr>
<tr><td>62</td><td>POF</td><td>8.13</td><td>8.13</td><td>8.94</td><td>8.94</td><td>447.79</td><td>447.79</td><td>3.01</td><td>3.01</td><td>41.19</td><td>41.19</td></tr>
<tr><td>63</td><td>Control</td><td>8.87</td><td>8.87</td><td>10.12</td><td>10.12</td><td>1756.11</td><td>1756.11</td><td>12.24</td><td>12.24</td><td>166.34</td><td>166.34</td></tr>
<tr><td>64</td><td>Control</td><td>8.76</td><td>8.76</td><td>11.84</td><td>11.84</td><td>1848.7</td><td>1848.70</td><td>11.46</td><td>11.46</td><td>125.06</td><td>125.06</td></tr>
<tr><td>113</td><td>Control</td><td>10.27</td><td>10.27</td><td>10.18</td><td>10.18</td><td>1476.35</td><td>1476.35</td><td>11.18</td><td>11.18</td><td>228.51</td><td>228.51</td></tr>
<tr><td>114</td><td>Control</td><td>13.16</td><td>13.16</td><td>8.81</td><td>8.81</td><td>1692.09</td><td>1692.09</td><td>14.12</td><td>14.12</td><td>191.58</td><td>191.58</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **The constants are pinned to 1 decimal, and Tables 2–3's own values are excluded.** For each
   of the 18 blocks a linear program finds every (mean, SD) that reproduces all of the block's
   printed digits from the seed-42 draws. The intervals are at most 0.0015 wide (POF
   Lactobacillus: mean 8.2993–8.3003, SD 0.8992–0.9006) and each contains the rounded constant
   of `replay.py`. The mean ± SD printed in Tables 2–3 lies outside the allowed range in 18 of 18
   blocks.
2. **Tables 2 and 3 do not equal the statistics of Table S7.** None of the 18 printed group means
   equals the Table S7 mean to 2 decimals. Examples: control gmGUS 1742.17 ± 141.65 printed,
   1710.43 ± 135.80 in Table S7; control AMH 12.73 ± 2.91 printed, 12.26 ± 3.21; POF
   Lactobacillus 8.27 ± 0.95 printed, 8.16 ± 0.81. For E. coli the paper reports t = 1.727,
   P = 0.087 (no significant difference); a t-test on Table S7 gives P = 0.032. For Enterococcus
   the paper's P = 0.083 compares with P = 0.61 from Table S7.
3. **The within-POF correlations in the Results are not those of Table S7.** The Results report
   12 Pearson correlations in the POF group (|r| 0.321–0.431, all significant). In the 62 POF
   rows of Table S7 only 2 of the 12 have P < 0.05, 4 have the opposite sign (for example
   Lactobacillus vs LH: +0.411 reported, −0.258 in Table S7; gmGUS vs E2: +0.374 reported,
   −0.127), and no gut-variable vs hormone pair exceeds |r| = 0.290.
4. **Supplementary Table S3 differs too.** Its six Pearson / Spearman pairs (group not stated)
   match neither the POF rows nor all 114 rows. Its gmGUS vs FSH (r = 0.42) also has the opposite
   sign to the Results text (r = −0.423).
5. **Table 4's AUCs are lower than Table S7 gives.** AUC for POF vs control: Lactobacillus 0.773
   printed, 0.924 from Table S7; Bifidobacterium 0.758 vs 0.914; gmGUS 0.770 vs 1.000. In Table S7
   the highest POF gmGUS value is 589.76 U/mL and the lowest control value is 1391.03 U/mL, so the
   two groups do not overlap.
6. **Supplementary Table S2's K–S statistics are not reproduced** by Table S7, whether computed
   on all 114 rows or within each group (for example E. coli D = 0.215 printed; 0.046 on all
   rows, 0.072 POF, 0.077 control).
7. **Other.** POF FSH values in Table S7 range from 52.26 to 91.77 U/mL, consistent with the
   inclusion criterion "FSH level ≥ 40 IU/L". Supplementary Table S4 splits the POF group into
   amenorrhea subgroups of n = 18 and n = 22, 40 women in total, against 62 in the POF group.

## Figures

None of the paper's figures plots the Table S7 values themselves: Fig. 1 is a flow chart, Fig. 2 a
heat map of correlation coefficients and Figs. 3–4 ROC curves, so there is no figure overlay.
Observations 3 and 5 compare the statistics those figures report with Table S7.

## Not explained

- Every cell of Table S7 is reproduced; no row, column or draw is left unexplained.
- How Tables 2–4, Supplementary Tables S2–S6 and the correlations in the Results were obtained.
  They are not recomputable from Table S7 (observations 2–6), and their own source is not given.
- What the data availability statement's "simulation experiment data" refers to.

## Open checks

- Whether the authors hold a different per-subject dataset behind Tables 2–4; the data
  availability statement says data are "available from the corresponding author upon request".
- No earlier version (preprint or thesis) of this work was found in Europe PMC.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the
  values entered the paper.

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
| F1B1 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(8.3, 0.9, 62)` | — | 0–61 | 62 of 62 |
| F1B2 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(8.2, 0.9, 176)` | — | 114–175 | 62 of 62 |
| F1B3 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(9.1, 1.1, 290)` | — | 228–289 | 62 of 62 |
| F1B4 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(10.3, 1.6, 404)` | — | 342–403 | 62 of 62 |
| F1B5 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(482, 35, 518)` | — | 456–517 | 62 of 62 |
| F1B6 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(2.4, 0.4, 632)` | — | 570–631 | 62 of 62 |
| F1B7 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(73.7, 10.3, 746)` | — | 684–745 | 62 of 62 |
| F1B8 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(42.8, 5.4, 860)` | — | 798–859 | 62 of 62 |
| F1B9 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(45.3, 6.3, 974)` | — | 912–973 | 62 of 62 |
| F1B10 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(10.2, 1.2, 114)` | — | 62–113 | 52 of 52 |
| F1B11 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(10.1, 1.2, 228)` | — | 176–227 | 52 of 52 |
| F1B12 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(8.8, 1, 342)` | — | 290–341 | 52 of 52 |
| F1B13 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(9.8, 1.3, 456)` | — | 404–455 | 52 of 52 |
| F1B14 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(1742, 142, 570)` | — | 518–569 | 52 of 52 |
| F1B15 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(12.7, 2.9, 684)` | — | 632–683 | 52 of 52 |
| F1B16 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(6.3, 1.2, 798)` | — | 746–797 | 52 of 52 |
| F1B17 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(4.2, 0.9, 912)` | — | 860–911 | 52 of 52 |
| F1B18 | 12905_2025_4159_MOESM1_ESM.docx [table 7] | `np.random.seed(42)`, then `np.random.normal(179.1, 28.6, 1026)` | — | 974–1025 | 52 of 52 |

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
| `README.md` | this write-up |
| `table_s7.csv` | Supplementary Table S7, transcribed (114 rows, 9 value columns), with a `row` number |
| `replay.py` | regenerates every cell with NumPy and compares; writes `compare.csv`; exits non-zero on any mismatch |
| `compare.csv` | published, generated (unrounded) and diff for each of the 1,026 cells |
| `checks.py` | constant intervals and Table S7 vs the paper's Tables 2–4, S2, S3 and Results correlations |
| `requirements.txt` | `numpy`, `scipy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "None."
