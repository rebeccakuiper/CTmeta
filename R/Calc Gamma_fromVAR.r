
#' Calculate the stationary covariance matrix Gamma
#'
#' Calculates the stationary covariance matrix (Gamma) from the discrete-time (un)standardized lagged effects matrix (Phi) and residual covariance matrix (SigmaVAR). There is also an interactive web application on my website: Standardizing and/or transforming lagged regression estimates (\url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}).
#'
#' @param Phi (Un)standardized lagged effects matrix.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used), "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX), "varest" of order 1 (from VAR(..., p = 1) in the vars package), and "Arima" of an AR(1) model (from arima(..., order = c(1, 0, 0)) in the stats package). Since a VAR(p) model with p > 1 and other ARIMA models do not correspond to a first-order continuous-time model, an error is given for those; see example below. From such an object, the Phi and SigmaVAR matrices are calculated/extracted.
#' @param SigmaVAR Residual covariance matrix of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#'
#' @return This function returns the stationary covariance matrix, that is, the contemporaneous covariance matrix of the data.
#' @author Rebecca M. Kuiper
#' @importFrom expm expm
#' @export
#' @examples
#'
#' # library(CTmeta)
#'
#' ## Example 1 ##
#' #
#' Phi <- myPhi[1:2,1:2]
#' #Phi <- matrix(c(0.50, 0.15, 0.25, 0.40), byrow=T, ncol = 2)
#' q <- dim(Phi)[1]
#' SigmaVAR <- diag(q) # for ease
#' Gamma.fromVAR(Phi, SigmaVAR)
#'
#'
#' ## Example 2: input from fitted object of class "varest" ##
#' #
#' data <- myData
#' if (!require("vars")) install.packages("vars")
#' library(vars)
#' out_VAR <- VAR(data, p = 1)
#' Gamma.fromVAR(out_VAR)
#'


Gamma.fromVAR <- function(Phi, SigmaVAR) {

  # A single number (q = 1) is also allowed as input for a matrix; it is turned into a 1 x 1 matrix:
  if(!missing(Phi)) Phi <- .Scalar2Matrix(Phi)
  if(!missing(SigmaVAR)) SigmaVAR <- .Scalar2Matrix(SigmaVAR)

  # Fitted object as input (ctStanFit, varest of order 1, or Arima AR(1)); see .FromFittedObject():
  if(.IsFittedObject(Phi)){
    .fo <- .FromFittedObject(Phi, DeltaT = 1)
    Phi <- .fo$Phi
    if(missing(SigmaVAR) || is.null(SigmaVAR)) SigmaVAR <- .fo$SigmaVAR
  }

  # Check on Phi
  if(any(class(Phi) == "varest")){
    SigmaVAR <- cov(resid(Phi))
    Phi <- Acoef(Phi)[[1]]
    #
    if(length(Phi) == 1){
      q <- 1
    }else{
      q <- dim(Phi)[1]
    }
  } else if(any(class(Phi) == "ctsemFit")){
    B <- -1 * summary(Phi)$DRIFT
    Sigma <- summary(Phi)$DIFFUSION
    #
    VarEst <- VARparam(DeltaT, -B, Sigma)
    Phi <- VarEst$Phi
    SigmaVAR <- VarEst$SigmaVAR
    #
    if(length(Phi) == 1){
      q <- 1
    }else{
      q <- dim(Phi)[1]
    }
  } else{
    #
    if(length(Phi) == 1){
      q <- 1
    }else{
      Check_Phi(Phi)
      q <- dim(Phi)[1]
    }

    # Checks on SigmaVAR
    Check_SigmaVAR(SigmaVAR, q)

  }


if(q > 1){
  vecS <- as.vector(SigmaVAR)
  PhiKronPhi <- kronecker(Phi, Phi)
  #
  IdmxMinPhiKronPhi <- diag(q*q) - PhiKronPhi
  Decomp <- eigen(IdmxMinPhiKronPhi, symmetric=F)
  Eigen <- Decomp$val
  #
  ErrorMessage <- NULL
  if (any(is.na(log(Eigen)))){ # In that case, there does not exist a solution
    ErrorMessage <- "The stationar covariance matrix 'Gamma' cannot be calculated. You may want to check whether Phi and SigmaVAR are specified correctly."
    ##final <- list(ErrorMessage = ErrorMessage)
    ##return(final)
    #return(ErrorMessage)
    #stop(ErrorMessage)
  }
  #
  vecGamma <- solve(IdmxMinPhiKronPhi) %*% vecS

  Gamma_fromVAR <- matrix(vecGamma, nrow=q)
} else{
  ErrorMessage <- NULL
  if(Phi^2 == 1){
    ErrorMessage <- "The stationar variance 'Gamma' cannot be calculated because Phi = 1."
  }else{
    Gamma_fromVAR <- SigmaVAR / (1 - Phi^2)
  }
}


  ############################################################################################################

  if (is.null(ErrorMessage)){
    invisible(ErrorMessage)
    return(Gamma_fromVAR)
  }else{
    return(ErrorMessage)
  }

}
