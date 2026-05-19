############################################################
# Example script: Spinelli, D., Pennoni, F., Bartolucci, F. and Vittadini, G.
#
# This script illustrates how to reproduce the model fitting
# procedure using the example dataset provided with the repository.
#
# The example data are stored in the file "example_data.RData".
# The main model is fitted using the function lmcovlatent_drop().
############################################################

# ----------------------------------------------------------
# 1. Load the example data
# ----------------------------------------------------------

# The file should contain the objects required for the analysis,
# such as YYs1, R1, miss, X1, X2, and PSIor.
load("example_data.RData")


# ----------------------------------------------------------
# 2. Load required R packages
# ----------------------------------------------------------

# Install these packages first if they are not already available:
# install.packages("LMest")
# install.packages("MultiLCIRT")
# install.packages("MASS")

library(LMest)
library(MultiLCIRT)
library(MASS)


# ----------------------------------------------------------
# 3. Load the functions required for the analysis
# ----------------------------------------------------------

# Core functions
source("lmbasic_drop.R")
source("invglob.R")
source("complk_drop.R")
source("lk_obs_drop.R")
source("recursions_drop.R")
source("blkdiag.R")

# Functions for latent Markov models with covariates
source("lmcovlatent_drop.R")
source("prob_multilogit.R")
source("lk_comp_latent_drop.R")
source("prob_post_cov.R")
source("est_multilogit.R")
source("lk_obs_latent_drop.R")

# Functions for continuous responses with missing values
source("lk_comp_cont_MISS.R")
source("lk_comp_latent_cont_MISS.R")
source("lk_obs_latent_cont_MISS.R")
source("lmbasic.cont.MISS.R")
source("lmcovlatent.cont.MISS.R")

# Additional functions
source("lmcovlatent.R")
source("lk_comp_latent.R")


# ----------------------------------------------------------
# 4. Set the number of latent states
# ----------------------------------------------------------

# In this example, the model is fitted with k = 5 latent states.
k <- 5


# ----------------------------------------------------------
# 5. Fit the model
# ----------------------------------------------------------

# The function lmcovlatent_drop() estimates a latent Markov model
# with covariates and possible missing responses.
#
# Main arguments:
# - S: response array
# - R: response structure or response indicators
# - miss: missing-data indicator
# - X1: subject-level covariates
# - X2: time-varying covariates
# - k: number of latent states
# - fort: logical argument for computational settings
# - fixPsi: if TRUE, the initial Psi matrix is fixed
# - Psi: initial or fixed transition-related parameter matrix
# - out_se: if TRUE, standard errors are computed
# - output: if TRUE, intermediate output is printed

estcov5 <- lmcovlatent_drop(
  S      = YYs1,
  R      = R1,
  miss   = miss,
  X1     = X1,
  X2     = X2,
  k      = k,
  fort   = TRUE,
  fixPsi = TRUE,
  Psi    = PSIor,
  out_se = FALSE,
  output = TRUE
)


# ----------------------------------------------------------
# 6. Save the fitted model
# ----------------------------------------------------------

# The fitted object is saved so that it can be loaded later
# without rerunning the estimation procedure.

save(estcov5, file = "estcov5.RData")