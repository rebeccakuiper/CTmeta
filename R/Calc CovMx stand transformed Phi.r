
#' StandTransPhi
#'
#' This function calculates the (vectorized) transformed standardized Phi, their covariance matrix and elliptical 95\% confidence interval (CI). There is also an interactive web application on my website: Standardizing and/or transforming lagged regression estimates (\url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}).
#'
#' @param DeltaTStar The time interval to which the (un)standardized lagged effects matrix (Phi) should be transformed to.
#' @param DeltaT Optional. The time interval used. Hence, Phi(DeltaT) will be transformed to Phi(DeltaTStar) and standardized. By default, DeltaT = 1.
#' @param N Optional. Number of persons (panel data) or number measurement occasions - 1 (time series data). This is used in determining the covariance matrix of the vectorized standardized lagged effects. By default, N = NULL.
#' @param Phi (Un)standardized lagged effects matrix. If necessary, it is standardized, then it is transformed and for this vectorized Phi the covariance matrix is determined.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used), "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX), "varest" of order 1 (from VAR(..., p = 1) in the vars package), and "Arima" of an AR(1) model (from arima(..., order = c(1, 0, 0)) in the stats package). Since a VAR(p) model with p > 1 and other ARIMA models do not correspond to a first-order continuous-time model, an error is given for those; see example below. From such an object, the Phi, SigmaVAR, and Gamma matrices are calculated/extracted.
#' @param SigmaVAR Residual covariance matrix of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#' @param Gamma Optional (either SigmaVAR or Gamma). Stationary covariance matrix, that is, the contemporaneous covariance matrix of the data.
#' Note that if Phi and SigmaVAR are known, Gamma can be calculated; hence, only SigmaVAR or Gamma is needed as input (if only Gamma, then use 'Gamma = Gamma' or set SigmaVAR to NULL, see examples below).
#' @param alpha Optional. The alpha level in determining the (1-alpha)*100\% CI. By default, alpha = 0.05; resulting in a 95\% CI
#'
#' @return This function returns the vectorized transformed (standardized) lagged effects and - if N is part of input - their covariance matrix and the corresponding elliptical/multivariate 95\% CI. If both Sigma and Gamma are not part of the input, only the transformed Phi is calculated.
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
#' DeltaTStar <- 1
#' DeltaT <- 2
#' N <- 643
#' # Phi(DeltaT)
#' Phi <- myPhi[1:2,1:2]
#' #Phi <- matrix(c(0.25, 0.10,
#' #               0.20, 0.36), byrow=T, ncol = 2)
#' # SigmaVAR(DeltaT)
#' q <- dim(Phi)[1]
#' SigmaVAR <- diag(q) # for ease
#' # Calculate the Gamma corresponding to Phi and SigmaVAR - used in the second example
#' Gamma <- Gamma.fromVAR(Phi, SigmaVAR) # ?Gamma.fromVAR
#'
#' #Example where only SigmaVAR is known and not Gamma
#' StandTransPhi(DeltaTStar, DeltaT, N, Phi, SigmaVAR)
#'
#' #Example where only Gamma is known and not SigmaVAR
#' StandTransPhi(DeltaTStar, DeltaT, N, Phi, NULL, Gamma)
#' # or
#' StandTransPhi(DeltaTStar, DeltaT, N, Phi, Gamma = Gamma)
#'
#'
#' ## Example 2: input from fitted object of class "varest" ##
#' #
#' DeltaTStar <- 1
#' DeltaT <- 2
#' N <- 643
#' data <- myData
#' if (!require("vars")) install.packages("vars")
#' library(vars)
#' out_VAR <- VAR(data, p = 1)
#' StandTransPhi(DeltaTStar, DeltaT, N, out_VAR)
#'
#'
#' ## Example 3: obtain only (un)standardized transformed lagged effects ##
#' # Note: Use Phi and SigmaVAR from Example 1
#' DeltaTStar <- 1
#' DeltaT <- 2
#' StandTransPhi(DeltaTStar, DeltaT, N = NULL, Phi, SigmaVAR)
#' # or
#' StandTransPhi(DeltaTStar, DeltaT, Phi = Phi, SigmaVAR = SigmaVAR)
#'
#'
#' ## Example 4: obtain only (unstandardized) transformed lagged effects ##
#' # Note: Use Phi from Example 1
#' DeltaTStar <- 1
#' DeltaT <- 2
#' StandTransPhi(DeltaTStar, DeltaT, N = NULL, Phi)
#' # or
#' StandTransPhi(DeltaTStar, DeltaT, Phi = Phi)
#'


StandTransPhi <- function(DeltaTStar, DeltaT = 1, N = NULL, Phi, SigmaVAR = NULL, Gamma = NULL, alpha=0.05) {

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
  if(length(DeltaTStar) != 1){
    ErrorMessage <- (paste0("The argument DeltaTStar should be a scalar, that is, one number, that is, a vector with one element. Currently, DeltaTStar = ", DeltaTStar))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(length(DeltaT) != 1){
    ErrorMessage <- (paste0("The argument DeltaT should be a scalar, that is, one number, that is, a vector with one element. Currently, DeltaT = ", DeltaT))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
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
    SigmaVARandGammaNull <- 0
    if(is.null(SigmaVAR) & is.null(Gamma)){ # Both SigmaVAR and Gamma unknown
      SigmaVARandGammaNull <- 1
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


ratioDeltaT <- DeltaTStar / DeltaT


warning <- "No warnings (since there are no complex eigenvalues)"
Warning <- 0
if(ratioDeltaT != 1){
  if(q > 1){
    eigenPhi <- eigen(Phi)
    V <- eigenPhi$vectors
    D <- diag(eigenPhi$values)
    Phi_DeltaT <- V %*% D^ratioDeltaT %*% solve(V)
    EigValsPhi <- eigenPhi$values
  } else{
    # q = 1: Phi is its own (only) eigenvalue -- there is no eigen() to call, but a negative
    # scalar Phi raised to a non-integer ratioDeltaT is complex in R too (e.g. (-0.5)^2.3), so the
    # complex-eigenvalue check just below still applies and needs a value to check; EigValsPhi
    # covers both branches uniformly. (Note: eigenPhi itself is intentionally left undefined here,
    # since referencing eigenPhi$values below regardless of q -- as this block used to do -- is
    # exactly what crashed with "object 'eigenPhi' not found" for every q = 1 call.)
    Phi_DeltaT <- Phi^ratioDeltaT
    EigValsPhi <- Phi
  }
  if(any(is.complex(EigValsPhi))){
    # DeltaTStar%%DeltaT == 0 means the ratio IS an integer (the safe, unique case).
    if(DeltaTStar%%DeltaT != 0){
      warning <- "There is at least one pair of complex eigenvalues and the ratio of DeltaTs (i.e., DeltaT*/DeltaT) is not an integer, so the solution for Phi(DeltaT*) is NOT unique."
      Warning <- 1
    }else{
      warning <- "There is at least one pair of complex eigenvalues, but the ratio of DeltaTs (i.e., DeltaT*/DeltaT) is an integer, so the solution for Phi(DeltaT*) is unique."
    }
    # Note (in the next code): The exact '== 0' check almost always
    # fails and a genuinely real Phi_DeltaT is left as a complex-typed object -- which later crashes
    # (e.g. "invalid 'type' (complex) of argument") the first time it hits a real-only function like
    # apply(..., min/max). Using a small numerical tolerance instead correctly strips that noise while
    # still leaving a genuinely (non-negligibly) complex Phi_DeltaT complex, as intended.
    if(all(abs(Im(Phi_DeltaT)) < 1e-8)){
      Phi_DeltaT <- Re(Phi_DeltaT)
    }
  }
} else{
  Phi_DeltaT <- Phi
}


if(!(is.null(SigmaVAR) & is.null(Gamma))){

  # Note: sqrt(diag(diag(X))) is NOT used below -- for a 1x1 X, diag(x) with a single non-integer
  # x is R's "create an x-by-x identity matrix" shorthand (see ?diag), not "a 1x1 matrix containing
  # x". diag(sqrt(diag(X)), nrow = nrow(X)) is the dimension-safe equivalent, matching the old
  # formula exactly for q > 1 (where Gamma/SigmaVAR_DeltaT are always proper matrices). In the
  # q = 1 branch below, Gamma may additionally be a bare scalar rather than a matrix at all
  # (Check_Gamma() allows this), so that branch wraps with as.matrix(.) first (see Calc CovMx
  # stand Phi.r for the equivalent q = 1 handling in StandPhi()).
  if(q > 1){
    SigmaVAR_DeltaT <- Gamma - Phi_DeltaT %*% Gamma %*% t(Phi_DeltaT)
    #
    Sxy <- diag(sqrt(diag(Gamma)), nrow = nrow(Gamma))
    Gamma_s <- solve(Sxy) %*% Gamma %*% solve(Sxy)
    Phi_DeltaT_s <- solve(Sxy) %*% Phi_DeltaT %*% Sxy
    SigmaVAR_DeltaT_s <- solve(Sxy) %*% SigmaVAR_DeltaT %*% solve(Sxy)
    #
    S <- diag(sqrt(diag(SigmaVAR_DeltaT)), nrow = nrow(SigmaVAR_DeltaT))
    ResidCorrMx <- solve(S) %*% SigmaVAR_DeltaT %*% solve(S)
    #
    vecPhi <- as.vector(t(Phi_DeltaT_s))
  }else{
    SigmaVAR_DeltaT <- Gamma - Phi_DeltaT * Gamma * t(Phi_DeltaT)
    #
    # Gamma (and hence SigmaVAR_DeltaT, built from it via elementwise * above) may be a bare
    # scalar here, not a matrix at all -- Check_Gamma() explicitly allows that when q = 1.
    # as.matrix(.) first makes diag(sqrt(diag(.)), nrow = nrow(.)) safe in that case too.
    Sxy <- diag(sqrt(diag(as.matrix(Gamma))), nrow = nrow(as.matrix(Gamma)))
    Gamma_s <- solve(Sxy) * Gamma * solve(Sxy)
    Phi_DeltaT_s <- solve(Sxy) * Phi_DeltaT * Sxy
    SigmaVAR_DeltaT_s <- solve(Sxy) * SigmaVAR_DeltaT * solve(Sxy)
    #
    S <- diag(sqrt(diag(as.matrix(SigmaVAR_DeltaT))), nrow = nrow(as.matrix(SigmaVAR_DeltaT)))
    ResidCorrMx <- solve(S) * SigmaVAR_DeltaT * solve(S)
    #
    vecPhi <- Phi_DeltaT_s
  }


  if(!is.null(N)){

    CovMx = kronecker(SigmaVAR_DeltaT_s, solve(Gamma_s)) / (N-q)

    # Determine the elliptical/multivariate (1-alpha)*100% CI for each element of vecPhi. This is
    # the EXACT projection of the confidence ellipsoid {x : (x-mu)'CovMx^-1(x-mu) <= Chi2} onto each
    # coordinate, mu_k +/- sqrt(Chi2 * CovMx_kk); see the identical fix (and its rationale) in
    # StandPhi() / Calc CovMx stand Phi.r for the full explanation of why this replaces the old
    # eigen(CovMx)-based vertex construction (under-coverage + numerical instability under
    # (near-)degenerate eigenvalues of the Kronecker-structured CovMx).
    mu_Phi <- vecPhi
    CovMx_Phi <- CovMx
    Chi2 <- qchisq(p=alpha, df=(q*q), lower.tail=FALSE)
    CovMx_diag <- diag(CovMx_Phi)
    if(any(CovMx_diag < 0)){
      if(warning == "No warnings (since there are no complex eigenvalues)"){
        warning <- NULL
      }
      warning <- c(warning,
                   paste("Some of the diagonal entries of the covariance matrix of Phi are negative (a numerical artifact of a near-singular covariance matrix).",
                         "The corresponding confidence interval(s), in $multiCI_vecStandPhi_DeltaTStar, are NA.")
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

}


############################################################################################################

if(is.null(SigmaVAR) & is.null(Gamma)){
  final <- list(Phi_DeltaTStar = Phi_DeltaT,
                #DeltaTStar = DeltaTStar, DeltaT = DeltaT, Phi = Phi,
                Warning = Warning, warning = warning)
}else if(!is.null(N)){
  final <- list(Phi_DeltaTStar = Phi_DeltaT,
                SigmaVAR_DeltaTStar = SigmaVAR_DeltaT,
                ResidCorrMx_DeltaTStar = ResidCorrMx,
                Gamma = Gamma,
                standPhi_DeltaTStar = Phi_DeltaT_s,
                vecStandPhi_DeltaTStar = vecPhi, CovMx_vecStandPhi_DeltaTStar = CovMx,
                multiCI_vecStandPhi_DeltaTStar = multiCI,
                standSigmaVAR_DeltaTStar = SigmaVAR_DeltaT_s,
                standGamma = Gamma_s,
                #DeltaTStar = DeltaTStar, DeltaT = DeltaT, N = N, Phi = Phi, SigmaVAR = SigmaVAR, alpha = alpha,
                Warning = Warning, warning = warning)
} else{
  final <- list(Phi_DeltaTStar = Phi_DeltaT,
                SigmaVAR_DeltaTStar = SigmaVAR_DeltaT,
                ResidCorrMx_DeltaTStar = ResidCorrMx,
                Gamma = Gamma,
                standPhi_DeltaTStar = Phi_DeltaT_s,
                standSigmaVAR_DeltaTStar = SigmaVAR_DeltaT_s, standGamma = Gamma_s,
                # DeltaTStar = DeltaTStar, DeltaT = DeltaT, Phi = Phi, SigmaVAR = SigmaVAR,
                Warning = Warning, warning = warning)
}

return(final)


if(SigmaVARandGammaNull == 1){
  cat(" \n")
  cat(" \n")
cat("Note: \n")
cat(paste0("Both SigmaVAR and Gamma are NULL. \n"))
cat(paste0("Consequently, only the (unstandardized) transformed Phi is calculated. \n"))
cat(paste0("In case you want a standarized matrix or more: either SigmaVAR and/or Gamma should be part of the input. In case of first matrix, specify 'SigmaVAR = <insert your matrix name>'. \n"))
cat(" \n")
#stop()
}


}
