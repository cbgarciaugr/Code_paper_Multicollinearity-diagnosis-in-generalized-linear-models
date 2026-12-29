# Condition numbers in GLMs: replication of the real-data applications

Code to replicate Table 1 (the five real-data applications) of

> García-García, C. B., Bazán Guzmán, J. L. and Salmerón-Gómez, R.
> *Multicollinearity diagnosis in generalized linear models: A systematic
> review and empirical reassessment.*

**Everything here is written in base R. No package is needed to compute the
condition numbers**. The only optional dependency is `TH.data`, used solely to load the Bodyfat data.

## What is computed

For each application the GLM is fitted with and without intercept, and five
condition numbers are computed. All of them are
`sqrt(lambda_max / lambda_min)` (some published works report the ratio of
eigenvalues without the square root, i.e. the square of these values):

| Column | Formulation | Matrix |
|---|---|---|
| `CN_X` | Original design matrix, unit length | `X*` with `‖x*_j‖ = 1` |
| `CN_W (raw)` | No transformation | `X'WX` |
| `CN_MP` | MacKinnon and Puterman (1989): scale `X` to unit length, refit, then read `X*'WX*` | `X*'WX*` |
| `CN_WS` | Weissfeld and Sereika (1991): fit on raw `X`, then rescale the information matrix so its diagonal is 1 (intercept kept, no centering) | `S X'WX S`, `S = diag(X'WX)^(-1/2)` |
| `CN_OZ` | Ozkale (2021): intercept excluded, `W^(1/2) X` centered and scaled to unit length | `(W^(1/2) X)_{ulc}'(W^(1/2) X)_{ulc}` |

`CN_WS` is the formulation recommended in the manuscript.

## Applications

| Application | Model | Observations | Data |
|---|---|---|---|
| Lee cancer | Binomial (logit), `y ~ CELL + LI + TEMP` | 27 | `data/LeeCancer.csv` |
| Nitrogen | Gamma (inverse), `y ~ x1 + x2 + x3 + x4` | 25 | `data/Nitrogen.csv` |
| Mine | Poisson (log), `y ~ x1 + x2 + x3 + x4` | 44 | `data/Mine.csv` |
| Bodyfat | Gamma (log), `DEXfat ~` 9 anthropometric variables | 71 | `TH.data::bodyfat` |
| Plastic | Poisson (log), `Y ~ X1 + X2 + X3 + X4` | 100 | `data/Plastic.csv` |

The columns `x1` to `x6` of `data/LeeCancer.csv` are CELL, SMEAR, INFIL, LI,
BLAST and TEMP.

In the Lee cancer data `TEMP` (`x6`) is stored on a /100 scale and is
multiplied by 100 to match the scale used in the cited works. The Nitrogen
data have 25 observations, not the 26 stated in Chatterjee and Hadi (1988):
the original numbering skips observation 9.

Data sources: Lee (1974); Chatterjee and Hadi (1988); Myers (1990), with two
transcription errors corrected (row 30: `y = 2`, not 22; row 36: `x1 = 80`,
not 0); Marcondes Filho and Sant'Anna (2016); Penrose, Nelson and Fisher
(1985) via `TH.data`.

## How to run

From the root of the repository:

```r
# install.packages("TH.data")   # only needed for the Bodyfat data
source("replicate_table1.R")
```

or `Rscript replicate_table1.R` from a terminal. The script prints Table 1,
checks every value against the one printed in the manuscript, and writes
`output/table1_replicated.csv`. It also reproduces the specifications of
Ozkale (2021) for the Lee cancer and Nitrogen data. The output obtained when it was last run is
in `output/replicate_table1_output.txt`.

## Structure

```
R/cn_functions.R          # the five condition-number functions (base R)
replicate_table1.R        # data, models, Table 1, checks
data/                     # CSV files for four of the five datasets
output/                   # replicated table and console output
```
