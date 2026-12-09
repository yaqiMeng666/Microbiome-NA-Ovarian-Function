# Figure analysis and plotting code

R scripts for the study of gut microbial nicotinic acid metabolism and ovarian function. The scripts generate quantitative figure panels using the Source Data workbook associated with the article.

## Repository contents

| File | Description |
| --- | --- |
| `Figure1_S1_S2.R` | Analyses and plots associated with Figure 1 and Figures S1–S2 |
| `Figure2_S3_S4.R` | Analyses and plots associated with Figure 2 and Figures S3–S4 |
| `Figure3_S5_S6.R` | Analyses and plots associated with Figure 3 and Figures S5–S6 |
| `Figure4_S7.R` | Analyses and plots associated with Figure 4 and Figure S7 |
| `Figure5_S8.R` | Analyses and plots associated with Figure 5 and Figure S8 |
| `Source_data_reader.R` | Shared functions for reading and formatting the Source Data |
| `Install_packages.R` | Installation of required R packages |
| `Run_all.R` | Execution of all figure scripts |

Keep all R scripts in the repository root. `Source_data_reader.R` is required by the figure scripts.

## Requirements

R version 4.1 or later is required. The scripts were tested using R 4.5.3. Required packages are specified in `Install_packages.R`.

## Source data

The Source Data workbook will be made available in the supplementary materials accompanying the article upon publication. It is not included in this code repository.

Before running the scripts:

1. Obtain the Source Data Excel workbook from the article's supplementary materials once published.
2. Create a directory named `data` in the repository root.
3. Rename the workbook to `Source_data.xlsx` and place it in that directory.

The required input path, relative to the repository root, is `data/Source_data.xlsx`. This workbook contains the experimental measurements and precomputed result tables required by the scripts. The scripts require the workbook to run.

## Usage

Download or clone the repository, prepare the input workbook as described above, and set the R working directory to the repository root, which contains `Run_all.R`.

Install dependencies once, if needed:

```r
source("Install_packages.R", encoding = "UTF-8")
```

Run all figure scripts:

```r
source("Run_all.R", encoding = "UTF-8")
```

Alternatively, run an individual group of figures. For example:

```r
source("Figure2_S3_S4.R", encoding = "UTF-8")
```

## Outputs

PDF files are written to the corresponding subdirectory under `outputs/`. For example, `Figure2_S3_S4.R` writes its outputs to `outputs/Figure2_S3_S4/`.

Individual panels or subpanels are exported separately for figure assembly. Schematics and representative microscopy and immunoblot images are assembled separately.

## Analysis scope

The workbook contains both experimental measurements and precomputed analysis results. Transcriptomic differential-expression and enrichment plots use the supplied result tables. Metabolomic enrichment and PCA plots use the supplied enrichment results and PCA coordinates. These plotting steps do not rerun the upstream sequencing or full metabolomic processing workflows.

Random-number states are controlled within SparCC inference and network layout so that these steps are independent of preceding random operations.
