# Exploring and testing response patterns in categorical data: MCA and CFA in R

Code, data and outputs for the tutorial article:

> Muda, N., & [co-authors]. (in review). *A tutorial on exploring and testing response patterns in categorical data: Multiple correspondence analysis and configural frequency analysis in R*. Submitted to *Behavior Research Methods*.

The tutorial shows how to explore categorical and Likert-type data with multiple correspondence analysis (MCA), and then test specific response configurations with configural frequency analysis (CFA), using a random split of the sample into an exploration half (A) and a confirmation half (B).

Note: in this repository, CFA means **configural frequency analysis**, not confirmatory factor analysis.

## Contents

| Path | Description |
| --- | --- |
| `R/mca_cfa_combined.R` | Complete analysis script. Reproduces every number, table and figure in the article. Includes a short CFA function written in base R. |
| `data/analysis_data.csv` | The analysed sample (n = 2,617): ten Big Five items (E1 and E2 already reverse-keyed), gender, education, age, and the half (A or B) each respondent was assigned to. |
| `tables/` | Output tables written by the script (eigenvalues, contributions, bootstrap results, profiles, CFA results) and `sessionInfo.txt`. |
| `figures/` | Figures 1 to 7 as they appear in the article (PNG, 300 dpi). |

## How to reproduce the results

1. Install R (version 4.3 or later) and the packages:

   ```r
   install.packages(c("psych", "FactoMineR", "factoextra", "ggplot2", "ggrepel"))
   ```

2. Run the script from the repository's top folder:

   ```
   Rscript R/mca_cfa_combined.R
   ```

   It takes under 30 seconds and overwrites `tables/` and `figures/`. The random seed (`set.seed(2026)`) is fixed, so the split, the bootstrap and the clustering give the same results each time.

The script loads the data directly from the psych package, so `data/analysis_data.csv` is not needed to run it. The file is provided so that readers can inspect the analysed sample and the split without R.

The results in the article were produced with R 4.6.1 on Windows 10, FactoMineR 2.18, factoextra 2.2.0, psych 2.6.9, ggplot2 4.0.5 and ggrepel 0.9.8 (see `tables/sessionInfo.txt`). Small differences can occur with other versions, for example reversed signs of MCA axes or slightly different bootstrap minima. Two steps are written so that they do not depend on the FactoMineR version: the full set of eigenvalues is computed directly from the indicator matrix (recent FactoMineR versions return only the first `ncp` eigenvalues, which would make the adjusted inertia wrong), and the number of HCPC profiles is fixed at three.

If your results differ from the article, please open an issue and include the output of `sessionInfo()`.

## Data source

The data are the `bfi` dataset distributed with the psych R package (Revelle, 2024), collected in the Synthetic Aperture Personality Assessment (SAPA) project using International Personality Item Pool items, which are in the public domain (Goldberg, 1999). The data are anonymous. When using them, please cite:

- Revelle, W. (2026). *psych: Procedures for psychological, psychometric, and personality research* (R package version 2.6.9). Northwestern University.
- Revelle, W., Wilt, J., & Rosenthal, A. (2010). Individual differences in cognition: New methods for examining the personality-cognition link. In A. Gruszka, G. Matthews, & B. Szymura (Eds.), *Handbook of individual differences in cognition* (pp. 27–49). Springer.

## Licence

The code is released under the MIT licence (see `LICENSE`). The data remain subject to the terms of the psych package.

## Contact

Nora Muda, Department of Mathematical Sciences, Faculty of Science and Technology, Universiti Kebangsaan Malaysia (noramuda@ukm.edu.my).
