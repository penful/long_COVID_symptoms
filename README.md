---
output:
  word_document: default
  html_document: default
  pdf_document: default
---


This repository contains R functions and a reproducible example accompanying the paper:

> Spinelli, D., Pennoni, F., Bartolucci, F., Vittadini, G.  (2026). 
**Analyzing long COVID symptoms using
a mutiple-timeframe hidden Markov
approach addressing censoring and
recovery**. 

The code provides the estimation functions of the hidden Markov models for longitudinal categorical data with covariates, including models with dropout and missing responses. The example included in the repository illustrates how to load the data, source the required functions, estimate a model with a fixed number of latent states, and save the objects.

## Repository structure

A recommended structure for the repository is the following:

```text
.
├── README.md
├── R/
│   ├── blkdiag.R
│   ├── complk_drop.R
│   ├── est_multilogit.R
│   ├── invglob.R
│   ├── lk_comp_cont_MISS.R
│   ├── lk_comp_latent.R
│   ├── lk_comp_latent_cont_MISS.R
│   ├── lk_comp_latent_drop.R
│   ├── lk_obs_drop.R
│   ├── lk_obs_latent_cont_MISS.R
│   ├── lk_obs_latent_drop.R
│   ├── lmbasic.cont.MISS.R
│   ├── lmbasic_drop.R
│   ├── lmcovlatent.R
│   ├── lmcovlatent.cont.MISS.R
│   ├── lmcovlatent_drop.R
│   ├── prob_multilogit.R
│   ├── prob_post_cov.R
│   └── recursions_drop.R
│   └── example_data.RData
│   └── example_model_fit.R
└── output/
    └── .gitkeep
```

The folder `R/` contains the functions used for model estimation and related computations. The folder contains an example dataset. It also contains a commented script showing how to run the model on the example data. 

## Requirements

The code is written in R. The example requires the following R packages:

```r
install.packages(c("LMest", "MultiLCIRT", "MASS"))
```

The example script checks whether the required packages are installed before running the analysis.

## Example data

The file `example_data.RData` contains the objects needed to run the example analysis. In particular, the example script expects the following objects to be available after loading the data file:

- `YYs1`: response array;
- `R1`: missing-response indicator or response-observation structure;
- `miss`: logical indicator for missing responses;
- `X1`: subject-level covariates;
- `X2`: time-varying covariates;
- `PSIor`: fixed matrix/array of conditional response probabilities used as input in the example.

The dataset is a simulated example dataset intended to make the code easy to run and inspect. It is provided for reproducibility of the example workflow and should not be interpreted as the full empirical dataset.

## Running the example

After cloning the repository and installing the required packages, run the example from the root directory of the repository:

```r
source("example_model_fit.R")
```

The script performs the following steps:

1. loads the example data from `data/example_data.RData`;
2. loads the required R packages;
3. sources all functions in the correct order;
4. checks that all required data objects are available;
5. estimates the model using `lmcovlatent_drop()` with `k = 5` latent states;
6. saves the objects in `output/estcov5.RData`.

The main model call used in the example is:

```r
estcov5 <- lmcovlatent_drop(
  S      = YYs1,
  R      = R1,
  miss   = miss,
  X1     = X1,
  X2     = X2,
  k      = 5,
  fort   = TRUE,
  fixPsi = TRUE,
  Psi    = PSIor,
  out_se = FALSE,
  output = TRUE
)
```

Depending on the computing environment and on the size of the data, the estimation procedure may take some time.

## Main functions

The main function used in the example is:

- `lmcovlatent_drop()`: estimates a latent Markov model with covariates in the latent process, allowing for missing responses and dropout-type values.

Additional functions provide likelihood evaluation, posterior probability computation, multinomial-logit updates, and estimation routines for related latent Markov model specifications, including models for continuous outcomes with missing responses.

## Output

The example script saves the objects as:

```text
estcov5.RData
```

The  object `estcov5` contains the estimated model parameters and information returned by `lmcovlatent_drop()`.



## Code availability

The methodology proposed in the paper was implemented in R. The example code and simulated data provided in this repository allow users to reproduce the example analysis. Additional code or data required to replicate the full empirical analysis may be obtained from the authors upon reasonable request, subject to data-sharing restrictions.

## License

Please add a `LICENSE` file before making the repository public. If you want the code to be reusable by other researchers, consider a standard open-source license such as MIT or GPL-3.
