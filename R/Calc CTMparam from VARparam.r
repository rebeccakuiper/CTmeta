#' Continuous-time estimates from discrete-time estimates
#'
#' The continuous-time lagged-effects model matrices corresponding to the discrete-time ones. The interactive web application 'Phi-and-Psi-Plots and Find DeltaT' also contains this functionality, you can find it on my website: \url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}.
#'
#' @param DeltaT Optional. The time interval used. By default, DeltaT = 1.
#' @param Phi (Un)standardized lagged effects matrix. If necessary, it is standardized and for the standardized and vectorized Phi the covariance matrix is determined.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used), "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX), "varest" of order 1 (from VAR(..., p = 1) in the vars package), and "Arima" of an AR(1) model (from arima(..., order = c(1, 0, 0)) in the stats package). Since a VAR(p) model with p > 1 and other ARIMA models do not correspond to a first-order continuous-time model, an error is given for those; see example below. From such an object, the Phi and SigmaVAR matrices are extracted.
#' @param SigmaVAR Optional (needed to also calculate continuous-time equivalent and to calculate standardized paramater matrices). Residual covariance matrix of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#' @param Gamma Optional (either SigmaVAR or Gamma). Stationary covariance matrix, that is, the contemporaneous covariance matrix of the data.
#' Note that if Phi and SigmaVAR are known, Gamma can be calculated; hence, either SigmaVAR or Gamma is needed as input.
#'
#' @return The output renders the continuous-time equivalent matrices of the discrete-times ones, together with some checks (namely, the stability of the process and uniqueness of the solution; see the function 'ChecksCTM' for checks on all matrices).
#' @author Rebecca M. Kuiper
#' @importFrom expm expm
#' @importFrom expm logm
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
#' Phi <- myPhi[1:2, 1:2]
#' #
#' q <- dim(Phi)[1]
#' SigmaVAR <- diag(q) # for ease
#' #
#' Gamma <- Gamma.fromVAR(Phi, SigmaVAR)
#' ##################################################################################################
#'
#' CTMparam(DeltaT, Phi, SigmaVAR)
#' # or
#' CTMparam(DeltaT, Phi, Gamma = Gamma)
#'
#'
#' ## Example 2: input from fitted object of class "varest" ##
#' #
#' DeltaT <- 1
#' data <- myData
#' if (!require("vars")) install.packages("vars")
#' library(vars)
#' out_VAR <- VAR(data, p = 1)
#' CTMparam(DeltaT, out_VAR)
#'


CTMparam <- function(DeltaT, Phi, SigmaVAR = NULL, Gamma = NULL) {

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
# DeltaT = time interval (although in VAR itself 1 is used!)
# q = Number of dimensions, that is, number of dependent variables
# Phi = matrix of size qxq with autoregressive and cross-lagged effects, matrix with lagged coefficients
# SigmaVAR = covariance matrix of size qxq, covariance matrix of innovations

  #  #######################################################################################################################
  #
  #  #if (!require("expm")) install.packages("expm")
  #  library(expm)
  #
  #  #######################################################################################################################

  # Checks:
  if(length(DeltaT) != 1){
    ErrorMessage <- (paste0("The argument DeltaT should be a scalar, that is, one number, that is, a vector with one element."))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  #
  B <- NULL
  Sigma <- NULL
  #
  # Check on Phi
  if(any(class(Phi) == "varest")){
    SigmaVAR <- cov(resid(Phi))
    Phi <- Acoef(Phi)[[1]]
    # Calculate Gamma
    Gamma <- Gamma.fromVAR(Phi, SigmaVAR)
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
    Gamma <- Gamma.fromCTM(-B, Sigma)
    #
    #VarEst <- VARparam(DeltaT, -B, Sigma)
    #Phi <- VarEst$Phi
    #SigmaVAR <- VarEst$SigmaVAR
    #
    if(length(B) == 1){
      q <- 1
    }else{
      q <- dim(B)[1]
    }
  } else{
    #
    if(length(Phi) == 1){
      q <- 1
    }else{
      Check_Phi(Phi)
      q <- dim(Phi)[1]
    }
    #
    #Check on Phi
    Check_Phi(Phi)
    #
    # Check on SigmaVAR and Gamma
    if(is.null(SigmaVAR) & is.null(Gamma)){ # Both SigmaVAR and Gamma unknown
      #ErrorMessage <- (paste0("The arguments SigmaVAR and Gamma are not found: Both SigmaVAR and Gamma are unknown; either one (or both) should be part of the input. In case of first matrix, specify 'SigmaVAR = SigmaVAR'."))
      #return(ErrorMessage)
      #stop(ErrorMessage)
      #
      #print(paste0("Note: Both SigmaVAR and Gamma are unknown; Hence, the continuous-time residual covariance matrix Sigma and the the standardized parameter matrices cannot be calculated."))
    }else if(is.null(Gamma)){ # Gamma unknown, calculate Gamma from SigmaVAR and Phi

      # Check on SigmaVAR
      Check_SigmaVAR(SigmaVAR, q)

      # Calculate Gamma
      Gamma <- Gamma.fromVAR(Phi, SigmaVAR)

    }else if(is.null(SigmaVAR)){ # SigmaVAR unknown, calculate SigmaVAR from Gamma and Phi

      # Checks on Gamma
      Check_Gamma(Gamma, q)

      # Calculate SigmaVAR
      if(q == 1){
        SigmaVAR <- Gamma - Phi * Gamma * Phi
      }else{
        SigmaVAR <- Gamma - Phi %*% Gamma %*% t(Phi)
      }

    }else{ # Both SigmaVAR and Gamma known

      # Check on SigmaVAR
      Check_SigmaVAR(SigmaVAR, q)

      # Checks on Gamma
      Check_Gamma(Gamma, q)

    }
  }


if(is.null(B)){
  Decomp_ParamVAR <- eigen(Phi, symmetric=F)
  Eigen_ParamVAR <- Decomp_ParamVAR$val
  #
  #if (any(is.na(logm(Phi)) == TRUE)){ # In that case, there does not exist a solution A=-B for Phi # Note: logm(Phi) can (sometimes) exist when an EV < 0... so, I use the next check:
  if (any(is.na(log(Eigen_ParamVAR)))){ # In that case, there does not exist a solution A=-B for Phi
    ErrorMessage <- "'Phi' does not have a CTM-equivalent drift matrix. That is, there is no positive autocorrelation (as in the first-order continuous-time models), since one or more eigenvalues (have real parts which) are negative."
    final <- list(ErrorMessage = ErrorMessage)
    return(final)
    stop(ErrorMessage)
  }
  # I at first wanted to filter out those where the real part of the eigenvalue of Phi is negative, but I don't think that is correct in all complex cases, so I decided to do the check above.
  #if (any(Re(Eigen_ParamVAR) <= 0)){ #
  #  ErrorMessage <- "At least one of the eigenvalues of 'Phi' is (has a real part)  smaller than or equal to 0; so, no positive autocorrelation (like CTM models)."
  #  final <- list(ErrorMessage = ErrorMessage)
  #  return(final)
  #  stop(ErrorMessage)
  #}


  # B = - log(Phi) / DeltaT = V log(-Eigenvalues / DeltaT) V^-1
  if(q == 1){
    B <- -log(Phi)/DeltaT
  }else{
    B <- -logm(Phi)/DeltaT
  }
}
#if(all(abs(Im(B)) < 0.0001) == TRUE){B <- Re(B)}

if(is.null(SigmaVAR) & is.null(Gamma)){
  Sigma <- "Input for SigmaVAR(DeltaT) or Gamma is required to calculate the corresponding CT residual covariance matrix 'Sigma'."
  ResidCorrMx <- "Input for SigmaVAR(DeltaT) or Gamma is required to calculate the corresponding CT residual correlation matrix 'ResidCorrMx'."
  Gamma <- "Input for SigmaVAR(DeltaT) or Gamma is required to calculate the corresponding stationary covariance matrix 'Gamma'."
  Gamma_s <- "Input for SigmaVAR(DeltaT) or Gamma is required to calculate the corresponding stationary correlation matrix 'standGamma'."
  Drift_s <- "Input for SigmaVAR(DeltaT) or Gamma is required to calculate the corresponding standardized CT lagged relationships matrix 'standDrift'."
  Sigma_s <- "Input for SigmaVAR(DeltaT) or Gamma is required to calculate the corresponding standardized CT residual covariance matrix 'standSigma'."
}else{
  if(is.null(Sigma)){
    kronprod <- kronecker(Phi,Phi)
    if(q == 1){
      Sigma <- (-1/DeltaT) * matrix((solve(diag(q*q) - kronprod) %*% log(kronprod) %*% as.vector(SigmaVAR)), ncol=q, nrow=q)
    }else{
      Sigma <- (-1/DeltaT) * matrix((solve(diag(q*q) - kronprod) %*% logm(kronprod) %*% as.vector(SigmaVAR)), ncol=q, nrow=q)
      #if(all(abs(Im(Sigma)) < 0.0001) == TRUE){Sigma <- Re(Sigma)}
    }
  }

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
  Drift_s <- solve(Sxy) %*% (-B) %*% Sxy
  Sigma_s <- solve(Sxy) %*% Sigma %*% solve(Sxy)
  #
  diagS <- diag(as.matrix(Sigma))
  if(any(diagS < 0)){
    ResidCorrMx <- "Since the CT residual covariance matrix Sigma has at least one negative diagonal element (i.e., negative residual variance), the corresponding CT residual correlation matrix 'ResidCorrMx' cannot be calculated."
  }else{
    # Same diag() gotcha as above: diagS is already a vector (the extracted diagonal), so
    # diag(diagS) alone would hit the same 1x1 shorthand trap; diag(sqrt(diagS), nrow = length(diagS))
    # is the dimension-safe equivalent (length() is always safe here, since diagS is already a plain vector).
    S <- diag(sqrt(diagS), nrow = length(diagS))
    ResidCorrMx <- solve(S) %*% Sigma %*% solve(S)
  }

} # end 'else' belonging to Svar not NULL



Eigen_ParamCTM <- eigen(B)$val # = -log(Eigen_ParamVAR) / DeltaT

StableProcess <- FALSE
StableProcess_message <- "The process is NOT stable, it is exploding (since not all (real parts of) the eigenvalues of Drift are positive or, equivalenty, not all absolute values of the eigenvalues of Phi are smaller than one)."
if(all(Re(Eigen_ParamCTM) > 0)){
  if(all(abs(Eigen_ParamVAR) < 1)){
    StableProcess <- TRUE
    StableProcess_message <- "The process is stable, it is restore to its equilibrium (since all (real parts of) the eigenvalues of Drift are positive or, equivalenty, all absolute values of the eigenvalues of Phi are smaller than one)."
  }
}

UniqueSolution <- FALSE
UniqueSolution_message <- "The resulting drift matrix Drift is NOT unique, there exist multiple solutions (since the eigenvalues of Drift (and thus also Phi) are complex, that is, have a non-zero imaginary part)."
if(all(Im(Eigen_ParamCTM) == 0)){
  UniqueSolution <- TRUE
  UniqueSolution_message <- "The resulting drift matrix Drift is unique (since the eigenvalues of Drift (and thus also Phi) are, that is, have a zero imaginary part)."
}else if(all(abs(Im(Eigen_ParamCTM)) < base::pi/DeltaT)){
  UniqueSolution <- TRUE
  UniqueSolution_message <- "The resulting drift matrix Drift is unique for your sampling frequency, that is, for your used DeltaT (since the imaginary part of the complex eigenvalues of Drift lie in (-pi/DeltaT, pi/DeltaT)); i.e., you measured frequently enough to know that it is this drift matrix and not another solution (which do exist, as can be seen from the plots)."
}
#
##Multiple solutions - only if q=2!
#N = 1
#for(N in 1:3){
#  im <- complex(real = 0, imaginary = 1)
#  diagN <- diag(2)
#  diagN[1,1] <- -1
#  diagN <- N * diagN
#  Drift_N = (-B) + (2 * base::pi * im / DeltaT) * V_ParamVAR_1 %*% diagN %*% solve(V_ParamVAR_1)
#  Drift_N
#  print(Drift_N)
#}
#all(abs((2 * base::pi * im / DeltaT) * V_ParamVAR_1 %*% diagN %*% solve(V_ParamVAR_1)) == 0)




############################################################################################################

final <- list(Drift = -B,
              Sigma = Sigma,
              ResidCorrMx = ResidCorrMx,
              Gamma = Gamma,
              standDrift = Drift_s,
              standSigma = Sigma_s,
              standGamma = Gamma_s,
              UniqueSolutionDrift = UniqueSolution,
              UniqueSolutionDrift_message = UniqueSolution_message,
              StableProcess = StableProcess,
              StableProcess_message = StableProcess_message,
              eigenvalueDrift = -Eigen_ParamCTM,
              eigenvaluePhi_DeltaT = Eigen_ParamVAR)

return(final)



}
