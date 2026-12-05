# Genetic determinants of yeast sensitivity to astolides A and B

R scripts and source-data documentation accompanying the manuscript **“Genetic determinants of *Saccharomyces cerevisiae* sensitivity to the non-polyene macrolides astolides A and B”** (submitted to *Microorganisms*).

The scripts analyse growth kinetics, colony-forming ability (CFU), and propidium iodide (PI) staining in wild-type and mutant yeast strains, and generate the corresponding quantitative figures.

## Repository contents

| File | Purpose |
| --- | --- |
| `AstA_AstB_v4.R` | Growth-curve processing, statistical analysis, and figure generation. |
| `AstA_AstB_PI_CFU_v3.R` | Analysis of CFU and flow-cytometry gate counts, including concentration responses and strain comparisons. |
| `GrowthCurves.R` | Previously developed growth-rate estimation utility (v0.6.0), called by the growth analysis to generate Figure S1B. Available from the [Knorre-lab/GrowthCurves repository](https://github.com/Knorre-lab/GrowthCurves). |
| `SupplementaryDataset.xlsx` | Source dataset accompanying the manuscript. The `Legend_Comments` worksheet describes the data and their correspondence to the manuscript figures. |

## Input data

The scripts read text files rather than the Excel workbook directly. Place the corresponding UTF-8 TSV and CSV files in a `Datasets/` directory, using the following filenames. The original workbook is provided as supplementary data.

| Workbook worksheet | Required input filename | Manuscript figures |
| --- | --- | --- |
| `AstAAstB_YPD` | `AstAAstB_YPD.tsv` | 2–5, S1, S2 |
| `ControlDataset` | `AstAAstB - ControlDataset.tsv` | S3 |
| `PI_flowCytometry` | `AstAAstB - PI_flowCytometry.tsv` | 6A (PI), S7; gate-count summaries for S5 |
| `CFUdata` | `Astolides_spots_strains_dec2026_.csv` | 6A (CFU), S6 |

Use the original numerical values and column names. Growth time columns are in minutes; antifungal concentrations are in µg/mL. For the control-growth dataset, tBOOH and NaCl concentrations are in mM. The PI data include the `od` field, gate-event counts and experimental metadata. CFU percentages (`CFU_perc`) are already normalized to the initial CFU count (time zero = 100%) and must not be normalized again to the 3-h solvent control.

For exact reproducibility, the recommended release includes the four TSV/CSV files actually used by the scripts, in addition to the Excel workbook. If exporting directly from the workbook, preserve numeric time-column headings, use consistent date formats (the supplied PI/CFU script expects `DD.MM.YYYY`), trim whitespace in medium names, and preserve or explicitly map the strain identifiers. The workbook contains a mixture of date representations in `CFUdata`, including Excel date values and text dates. Perform any conversion in the exported files, not in the original numerical worksheets.

## Software requirements

- R (the manuscript analysis used R 4.4.1).
- R packages: `tidyverse`, `gridExtra`, `svglite`; `ggh4x` is optional for nested facet headings. The PI/CFU script does not require `patchwork`.
- ImageMagick with the `convert` executable on the system PATH, for PNG export by the growth script.

```r
install.packages(c("tidyverse", "gridExtra", "svglite", "ggh4x"))
```

Download `GrowthCurves.R` (version 0.6.0, used in this study) from [Knorre-lab/GrowthCurves](https://github.com/Knorre-lab/GrowthCurves). The helper uses base R only. Place it in the repository root (the working directory from which the growth analysis is run).

## Running the analyses

1. Place the input TSV/CSV files in `Datasets/` and create an output directory, e.g. `FiguresSpawnHere/`.
2. In `AstA_AstB_v4.R`, set `data_dir` and `figure_dir` to the corresponding local directories. The supplied script contains absolute paths from the original analysis computer.
3. Run the scripts from the repository root:

```bash
Rscript AstA_AstB_v4.R
ASTOLIDES_DATA_DIR="$PWD/Datasets" Rscript AstA_AstB_PI_CFU_v3.R
```

The environment-variable override shown above is supported by the supplied PI/CFU script. Alternatively, set `DATA_DIR` directly in that script. Also set `OUT_DIR` in the PI/CFU script to a local output directory (the supplied version contains an absolute path). The growth script writes SVG and PNG figures to `figure_dir`; the PI/CFU script writes figures, parsed tables, descriptive summaries and exploratory statistical results to `OUT_DIR`.

## Analysis overview

### Growth kinetics

Growth recordings are converted from wide to long format, and the manuscript comparisons use YPD measurements. AUC is calculated by trapezoidal integration of OD over time (in hours), using observations up to 1075 min. For respiration-deficient strains, the AUC of each drug-treated recording is normalized to the mean solvent-control AUC for the same strain on the same experimental date. W303 is normalized to its own controls in the same way. The solvent-control column retains raw AUC values.

Mutants are compared with their corresponding parental strain (W303 or BY4741) using the Wilcoxon rank-sum test (Mann–Whitney test), with Benjamini–Hochberg correction within each figure. Figure S1 additionally reports maximum estimated specific growth rate (`Mu_14`) from `GrowthCurves.R`, using 150-min sliding windows within the first 14 h.

### PI staining and CFU

PI-positive and PI-negative fractions are calculated from the corresponding gate-event counts divided by the total gated events. CFU measurements are expressed relative to the initial CFU count. Values above 100% are retained. The final manuscript compares these endpoints after astolide exposure at initial densities of approximately 4 × 10^6 and 4 × 10^7 cells/mL (OD = 0.2 and 2, respectively). Individual observations and arithmetic means are displayed. The script reads the recorded OD for each PI measurement. WT CFU comparisons use dates with both densities by default. Mutant CFU and PI comparisons are exploratory; the script also exports date-matched signed-rank tests with Benjamini–Hochberg correction, matching pre-growth medium for CFU. PI exclusion is not itself a measure of clonogenic viability.

## Figure mapping

Some output filenames retain the numbering used during manuscript preparation. The following table uses the final manuscript numbering.

| Manuscript figure | Analysis / legacy output |
| --- | --- |
| 2 | PDR mutants: `Fig3_W303_pdr1pdr3_pdr5` |
| 3 | Membrane and LAM mutants: `Fig4_pmp3_erg3_lam` |
| 4 | Respiration-deficient mutants: `Fig5_W303_respiration_relative_AUC` |
| 5 | HOG1 mutant, YPD: `Fig6_YPD` |
| 6A | W303 PI-negative fraction and CFU concentration responses: `WT_PI_CFU_combined` |
| S1 | W303 concentration response (AUC and maximum growth rate): `Supplementary_figure_1` |
| S2 | Antioxidant-defense mutants: `Supplementary_figure_2` |
| S3 | tBOOH and NaCl positive controls: `Supplementary_figure_3` |
| S6 | Mutant CFU comparison: `Figure_S5_mutants_CFU` |
| S7 | Mutant PI-negative fraction comparison: `Figure_S4_mutants_PI` |

Additional outputs generated by the growth script (the original concentration-growth curves, raw AUC comparisons for respiratory mutants, YNB HOG1 comparison and exploratory LAM analysis) are not figures in the final manuscript. Figure 1 (chemical structures), Figure 6B (spot plate), Figure 7 (inoculum effect), Figure S4 (peroxide-sensitivity plate), and the fluorescence intensity distributions in Figure S5 are not regenerated by these two scripts from the four supplied data tables.

## Citation

When using these data or scripts, please cite the accompanying article in *Microorganisms*. The article DOI and the DOI of a versioned code/data release, if assigned, can be added here after publication.

<!-- PRE-RELEASE CHECK (remove after verification): The supplied v3 PI/CFU script reads both OD values and generates the combined WT plot. However, its mutant PI selection and date-matching keys do not explicitly restrict or match OD; verify that W303 PI controls are selected at the same density as mutant samples before releasing the code. Verify lam1234/Δlam1234 and petite aliases, date parsing, and local paths. No scripts or source data have been edited in preparing the documentation. -->
