# Internal helpers (not exported): use fitted model objects as input (argument Phi, or Drift in VARparam() and Gamma.fromCTM()).
#
# Supported:
# - 'ctStanFit' objects (ctsem, version 3 and later; ctFit()/ctStanFit()): the drift matrix and the diffusion covariance matrix
#   (DIFFUSIONcov), both as posterior means (Bayesian estimation) or point estimates (optimization).
# - 'varest' objects (vars::VAR()) of order 1: Phi = the lagged-effects matrix and SigmaVAR = the covariance matrix of the residuals.
#   A VAR(p) model of order p > 1 does not correspond to a CT-VAR(1) model, so then an error is given.
# - 'Arima' objects (stats::arima()) of an AR(1) model, that is, order = c(1, 0, 0) (without seasonal part):
#   Phi = the AR(1) coefficient and SigmaVAR = the innovation variance (sigma2), both as 1 x 1 matrices.
#   Other ARIMA models do not correspond to a CT-AR(1) model, so then an error is given.
# Note: for these objects, the DT matrices are the ones for the time-interval used in the analysis, that is, the input for DeltaT.

.IsFittedObject <- function(x) {
  inherits(x, c("ctStanFit", "varest", "Arima"))
}

.FromFittedObject <- function(x, DeltaT = NULL) {
  # DeltaT (only used for 'ctStanFit' objects): if not NULL, also the discrete-time matrices Phi(DeltaT) and SigmaVAR(DeltaT)
  # are returned (needed by functions that work with discrete-time input, like CTMparam() and StandPhi()).
  if (inherits(x, "ctStanFit")) {
    if (!requireNamespace("ctsem", quietly = TRUE)) {
      stop("The package ctsem is needed to extract the drift and diffusion matrices from a 'ctStanFit' object.", call. = FALSE)
    }
    pars <- ctsem::ctStanContinuousPars(x, calcfunc = mean)
    Drift <- unname(as.matrix(pars$DRIFT))
    Sigma <- unname(as.matrix(pars$DIFFUSIONcov))
    if (is.null(DeltaT)) {
      return(list(Phi = NULL, SigmaVAR = NULL, Drift = Drift, Sigma = Sigma))
    } else {
      Phi <- expm::expm(Drift * DeltaT)
      SigmaVAR <- VARparam(DeltaT, Drift, Sigma = Sigma)$SigmaVAR
      return(list(Phi = Phi, SigmaVAR = SigmaVAR, Drift = Drift, Sigma = Sigma))
    }
  }
  if (inherits(x, "varest")) {
    if (x$p != 1) {
      stop(paste0("The 'varest' object is a VAR(", x$p, ") model. Only a VAR(1) model corresponds to a CT-VAR(1) model ",
                  "(the lagged-effects matrix of the first lag in a VAR(p) model with p > 1 is not the Phi of a CT-VAR(1) model). ",
                  "Therefore, use a VAR(1) model (vars::VAR(..., p = 1))."), call. = FALSE)
    }
    Phi <- unname(as.matrix(vars::Acoef(x)[[1]]))
    SigmaVAR <- unname(stats::cov(stats::resid(x)))
    return(list(Phi = Phi, SigmaVAR = SigmaVAR, Drift = NULL, Sigma = NULL))
  }
  if (inherits(x, "Arima")) {
    arma <- x$arma # c(p, q, P, Q, period, d, D)
    if (!(arma[1] == 1 && arma[2] == 0 && arma[3] == 0 && arma[4] == 0 && arma[6] == 0 && arma[7] == 0)) {
      stop(paste0("The 'Arima' object is not an AR(1) model (order = c(1, 0, 0), without a seasonal part). ",
                  "Only an AR(1) model corresponds to a CT-AR(1) model."), call. = FALSE)
    }
    Phi <- matrix(unname(stats::coef(x)["ar1"]), 1, 1)
    SigmaVAR <- matrix(x$sigma2, 1, 1)
    return(list(Phi = Phi, SigmaVAR = SigmaVAR, Drift = NULL, Sigma = NULL))
  }
  stop("Unknown fitted object.", call. = FALSE)
}

# Internal helper (not exported): a single number (scalar) as input for a q x q matrix (q = 1) is turned into a 1 x 1 matrix.
.Scalar2Matrix <- function(x) {
  if (is.numeric(x) && is.null(dim(x)) && length(x) == 1) {
    x <- matrix(x, nrow = 1, ncol = 1)
  }
  x
}
