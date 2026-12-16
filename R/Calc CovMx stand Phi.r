
#' Calculate standardized lagged effects matrix and accompanying matrices
#'
#' This function calculates the (vectorized) standardized lagged effects matrix, their covariance matrix, and corresponding elliptical 95\% confidence interval (CI). There is also an interactive web application on my website: Standardizing and/or transforming lagged regression estimates (\url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}).
#'
#' @param N Optional. Number of persons (panel data) or number of measurement occasions - 1 (time series data). This is used in determining the covariance matrix of the vectorized standardized lagged effects. By default, N = NULL.
#' @param Phi (Un)standardized lagged effects matrix. If necessary, it is standardized and for the standardized and vectorized Phi the covariance matrix is determined.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used), "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX), "varest" of order 1 (from VAR(..., p = 1) in the vars package), and "Arima" of an AR(1) model (from arima(..., order = c(1, 0, 0)) in the stats package). Since a VAR(p) model with p > 1 and other ARIMA models do not correspond to a first-order continuous-time model, an error is given for those; see example below. From such an object, the Phi, SigmaVAR, and Gamma matrices are calculated/extracted.
#' @param SigmaVAR Residual covariance matrix of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#' @param Gamma Optional (either SigmaVAR or Gamma). Stationary covariance matrix, that is, the contemporaneous covariance matrix of the data.
#' Note that if Phi and SigmaVAR are known, Gamma can be calculated; hence, only SigmaVAR or Gamma is needed as input (if only Gamma, then use 'Gamma = Gamma' or set SigmaVAR to NULL, see examples below).
#' @param alpha Optional. The alpha level in determining the (1-alpha)*100\% CI. By default, alpha is set to 0.05, resulting in a 95\% CI.
#' @param DeltaT Optional. Only used when Phi is a fitted object from the class "ctStanFit" (ctsem): then, the (standardized) lagged effects Phi(DeltaT) for this time-interval are calculated from the drift and diffusion matrices. By default, DeltaT = 1. For all other input, Phi itself is used (and DeltaT is ignored).
#'
#' @return This function returns the vectorized standardized lagged effects and - if N is part of input - their covariance matrix and the corresponding elliptical/multivariate 95\% CI.
#' @author Rebecca M. Kuiper
#' @importFrom expm expm
#' @export
#' @examples
#'
#' # library(CTmeta)
#'
#' ## Example 1 ##
#'
#' # Input for examples below
#' N <- 643
#' Phi <- myPhi[1:2,1:2]
#' #Phi <- matrix(c(0.25, 0.10,
#' #                0.20, 0.36), byrow=T, ncol = 2)
#' q <- dim(Phi)[1]
#' SigmaVAR <- diag(q) # for ease
#' # Calculate the Gamma corresponding to Phi and SigmaVAR - used in the second example
#' Gamma <- Gamma.fromVAR(Phi, SigmaVAR) # ?Gamma.fromVAR
#'
#' #Example where SigmaVAR is known and Gamma unknown
#' StandPhi(N, Phi, SigmaVAR)
#'
#' #Example where Gamma is known and SigmaVAR unknown
#' StandPhi(N, Phi, NULL, Gamma)
#' # or
#' StandPhi(N, Phi, Gamma = Gamma)
#'
#'
#' ## Example 2: input from fitted object of class "varest" ##
#' #
#' N <- 643
#' data <- myData
#' if (!require("vars")) install.packages("vars")
#' library(vars)
#' out_VAR <- VAR(data, p = 1)
#' StandPhi(N, out_VAR)
#'
#'
#' ## Example 3: obtain only standardized lagged effects ##
#' Phi <- myPhi[1:2,1:2]
#' q <- dim(Phi)[1]
#' SigmaVAR <- diag(q) # for ease
#' #
#' StandPhi(N = NULL, Phi, SigmaVAR)
#' # or
#' StandPhi(Phi = Phi, SigmaVAR = SigmaVAR)
#'


StandPhi <- function(N = NULL, Phi, SigmaVAR = NULL, Gamma = NULL, alpha = 0.05, DeltaT = 1) {

  # A single number (q = 1) is also allowed as input for a matrix; it is turned into a 1 x 1 matrix:
  if(!missing(Phi)) Phi <- .Scalar2Matrix(Phi)
  if(!missing(SigmaVAR)) SigmaVAR <- .Scalar2Matrix(SigmaVAR)
  if(!missing(Gamma)) Gamma <- .Scalar2Matrix(Gamma)

  # Fitted object as input (ctStanFit, varest of order 1, or Arima AR(1)); see .FromFittedObject():
  if(.IsFittedObject(Phi)){
    .fo <- .FromFittedObject(Phi, DeltaT = DeltaT)
    Phi <- .fo$Phi
    if(is.null(SigmaVAR)) SigmaVAR <- .fo$SigmaVAR
  }

  # Checks:
  if(!is.null(N) & length(N) != 1){
    ErrorMessage <- (paste0("The argument N should be a scalar, that is, one number, that is, a vector with one element. Currently, N = ", N))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  #
  if(length(alpha) != 1){
    ErrorMessage <- (paste0("The argument alpha should be a scalar, that is, one number, that is, a vector with one element. Currently, alpha = ", alpha))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  #
  # Check on Phi
  if(any(class(Phi) == "varest")){
    SigmaVAR <- cov(resid(Phi))
    Phi <- Acoef(Phi)[[1]]
  } else if(any(class(Phi) == "ctsemFit")){
    B <- -1 * summary(Phi)$DRIFT
    Sigma <- summary(Phi)$DIFFUSION
    #
    VarEst <- VARparam(DeltaT, -B, Sigma)
    Phi <- VarEst$Phi
    SigmaVAR <- VarEst$SigmaVAR
  } else{
    #
    if(length(Phi) != 1){
      Check_Phi(Phi)
      q <- dim(Phi)[1]
    } else{
      q <- 1
    }
    #
    # Check on SigmaVAR and Gamma
    if(is.null(SigmaVAR) & is.null(Gamma)){ # Both SigmaVAR and Gamma unknown
      ErrorMessage <- (paste0("Both SigmaVAR and Gamma are NULL; either one (or both) should be part of the input. In case of first matrix, specify 'SigmaVAR = SigmaVAR'."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }else if(!is.null(SigmaVAR)){ # SigmaVAR known
      # Check on SigmaVAR
      Check_SigmaVAR(SigmaVAR, q)
    }else if(!is.null(Gamma)){ # Gamma known
      # Checks on Gamma
      Check_Gamma(Gamma, q)
    }
  }
  #
  if(length(Phi) == 1){
    q <- 1
  }else{
    q <- dim(Phi)[1]
  }

  # Calculate Gamma and Sigma - if necessary
  if(!is.null(Gamma)){ # Gamma known
    if(is.null(SigmaVAR)){ # SigmaVAR unknown, calculate it
      # Calculate SigmaVAR
      if(q != 1){
        SigmaVAR <- Gamma - Phi %*% Gamma %*% t(Phi)
      }else{
        SigmaVAR <- Gamma - Phi * Gamma * Phi
      }
    }
  }else if(!is.null(SigmaVAR)){  # Gamma unknown and SigmaVAR known, calculate Gamma from SigmaVAR and Phi
    # Calculate Gamma
    Gamma <- Gamma.fromVAR(Phi, SigmaVAR)
  }


if(q > 1){
  # Note: sqrt(diag(diag(Gamma))) is NOT used here -- for a 1x1 Gamma, diag(x) with a single
  # non-integer x is R's "create an x-by-x identity matrix" shorthand (see ?diag), not "a 1x1
  # matrix containing x"; e.g. diag(diag(matrix(2.5,1,1))) silently returns a 2x2 identity matrix.
  # diag(sqrt(diag(Gamma)), nrow = nrow(Gamma)) is the dimension-safe equivalent for every q
  # (including q = 1, handled in the else-branch below), and matches the old formula exactly for q > 1.
  Sxy <- diag(sqrt(diag(Gamma)), nrow = nrow(Gamma))
  Gamma_s <- solve(Sxy) %*% Gamma %*% solve(Sxy)
  Phi_s <- solve(Sxy) %*% Phi %*% Sxy
  SigmaVAR_s <- solve(Sxy) %*% SigmaVAR %*% solve(Sxy)
  #
  S <- diag(sqrt(diag(SigmaVAR)), nrow = nrow(SigmaVAR))
  ResidCorrMx <- solve(S) %*% SigmaVAR %*% solve(S)
  #
  vecPhi <- as.vector(t(Phi_s))
}else{
  # See the q > 1 branch above for why diag(diag(Gamma)) is unsafe for a 1x1 Gamma; here q == 1 is
  # exactly the case that formula got wrong, so a explicit 1x1 matrix is built directly instead.
  Sxy <- matrix(sqrt(Gamma), 1, 1)
  Gamma_s <- solve(Sxy) * Gamma * solve(Sxy)
  Phi_s <- solve(Sxy) * Phi * Sxy
  SigmaVAR_s <- solve(Sxy) * SigmaVAR * solve(Sxy)
  #
  S <- matrix(sqrt(SigmaVAR), 1, 1)
  ResidCorrMx <- solve(S) * SigmaVAR * solve(S)
  #
  vecPhi <- Phi_s
}


if(!is.null(N)){

  CovMx <- kronecker(SigmaVAR_s, solve(Gamma_s)) / (N-q)

  # Determine the elliptical/multivariate (1-alpha)*100% CI for each element of vecPhi.
  #
  # This is the EXACT projection of the confidence ellipsoid {x : (x-mu)'CovMx^-1(x-mu) <= Chi2}
  # onto each coordinate, mu_k +/- sqrt(Chi2 * CovMx_kk) -- using only the diagonal of CovMx, no
  # eigendecomposition needed. (Until Sept 2026 this instead used eigen(CovMx) and took the
  # per-element min/max over only the q*q ellipsoid-boundary points lying along CovMx's own
  # eigenvectors; that construction always under-covers relative to the ellipsoid's true per-element
  # extent, since those points are a strict subset of the full boundary, and -- because CovMx =
  # kron(SigmaVAR_s, solve(Gamma_s)) is a Kronecker product -- its eigenvalues are often (near-)
  # degenerate, which made eigen()'s eigenvector choice numerically unstable and could even make the
  # resulting interval change non-smoothly as a function of e.g. DeltaT. The formula below is the
  # mathematically exact marginal extent, and -- because the q*q resulting per-element intervals
  # jointly contain the whole ellipsoid -- gives correct SIMULTANEOUS (1-alpha) coverage for all q*q
  # elements at once (a Scheffe-type argument), which the old construction did not.)
  mu_Phi <- vecPhi
  CovMx_Phi <- CovMx
  Chi2 <- qchisq(p=alpha, df=(q*q), lower.tail=FALSE)
  CovMx_diag <- diag(CovMx_Phi)
  if(any(CovMx_diag < 0)){
    message("Some of the diagonal entries of the covariance matrix of Phi are negative (a numerical artifact of a near-singular covariance matrix). \n",
            "The corresponding confidence interval(s), in $multiCI_vecStandPhi_DeltaT, are NA."
    )
    which_neg <- which(CovMx_diag < 0)
    CovMx_diag[which_neg] <- NA
  }
  halfwidth <- sqrt(Chi2 * CovMx_diag)
  minPhi <- mu_Phi - halfwidth
  maxPhi <- mu_Phi + halfwidth
  multiCI <- rbind(minPhi, maxPhi)
  rownames(multiCI) <- c("LB", "UB")
  sub = NULL
  for(i in 1:q){
    sub = c(sub, paste0("Phi", i, 1:q, sep=""))
  }
  colnames(multiCI) <- sub
}


############################################################################################################

if(!is.null(N)){
  final <- list(Phi_DeltaT = Phi, StandPhi_DeltaT = Phi_s,
                vecStandPhi_DeltaT = vecPhi, CovMx_vecStandPhi_DeltaT = CovMx,
                multiCI_vecStandPhi_DeltaT = multiCI,
                SigmaVAR_DeltaT = SigmaVAR, standSigmaVAR_DeltaT = SigmaVAR_s,
                ResidCorrMx = ResidCorrMx,
                Gamma = Gamma, standGamma = Gamma_s)
  #N = N, alpha = alpha
}else{
  final <- list(Phi_DeltaT = Phi, StandPhi_DeltaT = Phi_s,
                SigmaVAR_DeltaT = SigmaVAR, standSigmaVAR_DeltaT = SigmaVAR_s,
                ResidCorrMx = ResidCorrMx,
                Gamma = Gamma, standGamma = Gamma_s)
  #N = N
}

return(final)
}
