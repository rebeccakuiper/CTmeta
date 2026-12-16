#' Discrete-time estimates from continuous-time estimates
#'
#' The discrete-time lagged-effects model matrices corresponding to the continuous-time ones. The interactive web application 'Phi-and-Psi-Plots and Find DeltaT' also contains this functionality, you can find it on my website: \url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}.
#'
#' @param DeltaT Optional. The time interval used. By default, DeltaT = 1.
#' @param Drift Matrix of size q times q of (un)standardized continuous-time lagged effects, called drift matrix. Note that Phi(DeltaT) = expm(Drift*DeltaT). By default, input for Phi is used; only when Phi = NULL, Drift will be used.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used) and "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX); see example below. From such an object, the (standardized) Drift and Sigma matrices are extracted.
#' @param Sigma Residual covariance matrix of the first-order continuous-time (CT-VAR(1)) model, that is, the diffusion matrix. By default, input for Sigma is used; only when Sigma = NULL, Gamma will be used.
#' @param Gamma Optional (either Sigma or Gamma). Stationary covariance matrix, that is, the contemporaneous covariance matrix of the data. By default, input for Sigma is used; only when Sigma = NULL, Gamma will be used.
#' Note that if Drift and Sigma are known, Gamma can be calculated; hence, either Sigma or Gamma is needed as input.
#'
#' @return The output renders the discrete-times equivalent matrices of the continuous-time ones.
#' @author Rebecca M. Kuiper
#' @importFrom expm expm
#' @export
#' @examples
#'
#' # library(CTmeta)
#'
#' ## Example 1 ##
#'
#' ##################################################################################################
#' # Input needed in examples below with q=2 variables.
#' # I will use the example matrix stored in the package:
#' DeltaT <- 1
#' Drift <- myDrift
#' q <- dim(Drift)[1]
#' Sigma <- diag(q) # for ease
#' #
#' Gamma <- Gamma.fromCTM(Drift, Sigma)
#' ##################################################################################################
#'
#' DeltaT <- 1
#' VARparam(DeltaT, Drift, Sigma)
#' # or
#' VARparam(DeltaT, Drift, Gamma = Gamma)
#'
#'
#' ## Example 2: input from fitted object of class "ctsemFit" ##
#' #
#' #data <- myData
#' #if (!require("ctsemFit")) install.packages("ctsemFit")
#' #library(ctsemFit)
#' #out_CTM <- ctFit(...)
#' #
#' #DeltaT <- 1
#' #VARparam(DeltaT, out_CTM)
#'


VARparam <- function(DeltaT = 1, Drift, Sigma = NULL, Gamma = NULL) {

  # A single number (q = 1) is also allowed as input for a matrix; it is turned into a 1 x 1 matrix:
  if(!missing(Drift)) Drift <- .Scalar2Matrix(Drift)
  if(!missing(Sigma)) Sigma <- .Scalar2Matrix(Sigma)
  if(!missing(Gamma)) Gamma <- .Scalar2Matrix(Gamma)

  # Fitted object as input (ctStanFit); see .FromFittedObject():
  if(.IsFittedObject(Drift)){
    .fo <- .FromFittedObject(Drift)
    if(is.null(.fo$Drift)) stop("For a discrete-time model (a 'varest' or 'Arima' object), use CTMparam() first (or use that object as input for the argument Phi in the other functions).", call. = FALSE)
    Drift <- .fo$Drift
    if(is.null(Sigma) && is.null(Gamma)) Sigma <- .fo$Sigma
  }
# DeltaT = time interval
# q = Number of dimensions, that is, number of dependent variables

  #DeltaT <- 1
  #kronsum <- kronecker(diag(q),B) + kronecker(B,diag(q))
  #SigmaVAR <- matrix((solve(kronsum) %*% (diag(q*q) - expm(-kronsum * DeltaT)) %*% as.vector(Sigma)), ncol=q, nrow=q)



  #  #######################################################################################################################
  #
  #  #if (!require("expm")) install.packages("expm")
  #  library(expm)
  #
  #  #######################################################################################################################

  # Checks:
  if(length(DeltaT) != 1){
    ErrorMessage <- (paste0("The argument DeltaT should be a scalar, that is, one number, that is, a vector with one element. Currently, DeltaT = ", DeltaT))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  #
  #
  if(any(class(Drift) == "ctsemFit")){
    B <- -1 * summary(Drift)$DRIFT
    Sigma <- summary(Drift)$DIFFUSION
  }else{
    # Drift = A = -B
    # B is drift matrix that is pos def, so Phi(DeltaT) = expm(-B*DeltaT)
    B <- -Drift
    #
    # Check on B
    if(length(Drift) > 1){
      Check_B(B)
      if(all(Re(eigen(Drift)$val) > 0)){
        cat("All (the real parts of) the eigenvalues of the drift matrix Drift are positive. Therefore. I assume the input for Drift was B = -A instead of A. I will use Drift = -B = A.")
        cat("Note that Phi(DeltaT) = expm(-B*DeltaT) = expm(A*DeltaT) = expm(Drift*DeltaT).")
        Drift = -Drift
      }
      if(any(Re(eigen(Drift)$val) > 0)){
        #ErrorMessage <- ("The function stopped, since some of (the real parts of) the eigenvalues of the drift matrix Drift are positive.")
        #return(ErrorMessage)
        #stop(ErrorMessage)
        cat("If the function stopped, this is because some of (the real parts of) the eigenvalues of the drift matrix Drift are positive.")
      }
    }
  }
  #
  if(length(B) == 1){
    q <- 1
  }else{
    q <- dim(B)[1]
  }
  #
  # Check on Sigma, and Gamma
  if(is.null(Gamma) & is.null(Sigma)){ # Both unknown
    ErrorMessage <- (paste0("The arguments Sigma or Gamma are NULL: one should be part of the input. Notably, in case of the last matrix, specify 'Gamma = Gamma'."))
    return(ErrorMessage)
    stop(ErrorMessage)
  }else if(is.null(Gamma)){ # Gamma unknown, calculate Gamma from Drift & Sigma

    if(!is.null(Sigma)){ # Sigma known, calculate Gamma from Drift=-B & Sigma

      # Checks on Sigma
      Check_Sigma(Sigma, q)

      # Calculate Gamma
      Gamma <- Gamma.fromCTM(-B, Sigma)

    }

  }else if(!is.null(Gamma)){ # Gamma known, check on Gamma needed and calculate Sigma

    # Checks on Gamma
    Check_Gamma(Gamma, q)

    # Calculate Sigma
    if(q == 1){
      Sigma <- B * Gamma + (B * Gamma)
    }else{
      Sigma <- B %*% Gamma + t(B %*% Gamma)
    }

  }else{

    # Checks on Sigma
    Check_Sigma(Sigma, q)

    # Checks on Gamma
    Check_Gamma(Gamma, q)

  }



# Phi = exp{-B * DeltaT} = V exp{-Eigenvalues * DeltaT} V^-1 = V D_Phi V^-1
if(q == 1){
  ParamVAR <- exp(-B*DeltaT)

  kronsum <- kronecker(diag(q),B) + kronecker(B,diag(q))
  Sigma_VAR <- matrix((solve(kronsum) %*% (diag(q*q) - exp(-kronsum * DeltaT)) %*% as.vector(Sigma)), ncol=q, nrow=q)
  #if(all(abs(Im(Sigma_VAR)) < 0.0001) == TRUE){Sigma_VAR <- Re(Sigma_VAR)}

}else{
  ParamVAR <- expm(-B*DeltaT)

  kronsum <- kronecker(diag(q),B) + kronecker(B,diag(q))
  Sigma_VAR <- matrix((solve(kronsum) %*% (diag(q*q) - expm(-kronsum * DeltaT)) %*% as.vector(Sigma)), ncol=q, nrow=q)
  #if(all(abs(Im(Sigma_VAR)) < 0.0001) == TRUE){Sigma_VAR <- Re(Sigma_VAR)}

}
#if(all(abs(Im(ParamVAR)) < 0.0001) == TRUE){ParamVAR <- Re(ParamVAR)}



# Stable process info
Decomp_ParamVAR <- eigen(ParamVAR, symmetric=F)
Eigen_ParamVAR <- Decomp_ParamVAR$val
# Note: eigen(B)$val is used as a vector here; previously it was turned into a diagonal matrix
# (diag(eigen(B)$val)), whose off-diagonal zeros made the check all(Re(Eigen_ParamCTM) > 0) below
# always FALSE for q > 1 (so StableProcess was FALSE, also for stable processes), and which made the
# output 'eigenvalueDrift' a matrix instead of a vector (as in CTMparam()).
Eigen_ParamCTM <- eigen(as.matrix(B))$val # = -log(Eigen_ParamVAR) / DeltaT
StableProcess <- FALSE
if(all(Re(Eigen_ParamCTM) > 0)){
  if(all(abs(Eigen_ParamVAR) < 1)){
    StableProcess <- TRUE
  }
}

# Standardized matrices
# Note: sqrt(diag(diag(Gamma))) is NOT used here -- for a 1x1 Gamma, diag(x) with a single
# non-integer x is R's "create an x-by-x identity matrix" shorthand (see ?diag), not "a 1x1
# matrix containing x"; and Check_Gamma()-style validation elsewhere in this package explicitly
# allows Gamma to be a bare scalar (not a matrix at all) when q = 1, which diag()/nrow() on
# their own don't handle either. Coercing via as.matrix(Gamma) first makes both
# diag(sqrt(diag(.)), nrow = nrow(.)) safe and correct for every q, including q = 1 (see
# Calc CovMx stand Phi.r).
Gamma_mat <- as.matrix(Gamma)
Sxy <- diag(sqrt(diag(Gamma_mat)), nrow = nrow(Gamma_mat))
Gamma_s <- solve(Sxy) %*% Gamma %*% solve(Sxy)
ParamVAR_s <- solve(Sxy) %*% ParamVAR %*% Sxy
Sigma_VAR_s <- solve(Sxy) %*% Sigma_VAR %*% solve(Sxy)
#
diagS <- diag(as.matrix(Sigma_VAR))
if(any(diagS < 0)){
  ResidCorrMx <- "Since the DT residual covariance matrix SigmaVAR(DeltaT) has at least one negative diagonal element (i.e., negative residual variance), the corresponding DT residual correlation matrix 'ResidCorrMx' cannot be calculated."
}else{
  # Same diag() gotcha as above: diagS is already a vector (the extracted diagonal), so
  # diag(diagS) alone would hit the same 1x1 shorthand trap; diag(sqrt(diagS), nrow = length(diagS))
  # is the dimension-safe equivalent (length() is always safe here, since diagS is already a plain vector).
  S <- diag(sqrt(diagS), nrow = length(diagS))
  ResidCorrMx <- solve(S) %*% Sigma_VAR %*% solve(S)
}


############################################################################################################

#final <- list(Phi = ParamVAR, SigmaVAR = Sigma_VAR, Gamma = Gamma)
final <- list(eigenvalueDrift = -Eigen_ParamCTM,
              eigenvaluePhi_DeltaT = Eigen_ParamVAR,
              StableProcess = StableProcess,
              Phi = ParamVAR,
              SigmaVAR = Sigma_VAR,
              ResidCorrMx = ResidCorrMx,
              Gamma = Gamma,
              standPhi = ParamVAR_s,
              standSigmaVAR = Sigma_VAR_s,
              standGamma = Gamma_s)
return(final)

}

