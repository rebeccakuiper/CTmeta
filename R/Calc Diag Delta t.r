#' Time-interval (DeltaT) for which the (discrete-time) residual covariance matrix is diagonal
#'
#' Time-interval (DeltaT) for which the (discrete-time) residual covariance matrix (i.e., SigmaVAR(DeltaT)) is diagonal (together with that diagonal SigmaVAR and corresponding lagged-effects matrix Phi). The interactive web application 'Phi-and-Psi-Plots and Find DeltaT' also contains this functionality, you can find it on my website: \url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}.
#'
#' @param Phi Matrix of size q times q of (un)standardized lagged effects of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used), "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX), "varest" of order 1 (from VAR(..., p = 1) in the vars package), and "Arima" of an AR(1) model (from arima(..., order = c(1, 0, 0)) in the stats package). Since a VAR(p) model with p > 1 and other ARIMA models do not correspond to a first-order continuous-time model, an error is given for those; see example below. From such an object, the (standardized) Drift matrix is calculated/extracted.
#' @param SigmaVAR Residual covariance matrix of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#' @param Drift Optional (either Phi or Drift). Underling first-order continuous-time lagged effects matrix (i.e., Drift matrix) of the discrete-time lagged effects matrix Phi(DeltaT). By default, input for Phi is used; only when Phi = NULL, Drift will be used.
#' @param Sigma Optional (either SigmaVAR, Sigma or Gamma). Residual covariance matrix of the first-order continuous-time (CT-VAR(1)) model, that is, the diffusion matrix. By default, input for SigmaVAR is used; only when SigmaVAR = NULL, Sigma will be used.
#' @param Gamma Optional (either SigmaVAR, Sigma or Gamma). Stationary covariance matrix, that is, the contemporaneous covariance matrix of the data. By default, input for SigmaVAR is used; only when SigmaVAR = NULL, Gamma will be used.
#' Note that if Phi and SigmaVAR (or Drift and Sigma) are known, Gamma can be calculated; hence, only one out of SigmaVAR, Sigma, and Gamma is needed as input.
#' @param xstart_DeltaT Optional. Since all time-intervals are searched, a starting value is no longer needed. When there are multiple solutions and xstart_DeltaT is specified, the solution closest to xstart_DeltaT is reported in DeltaT_diag; otherwise, the smallest one. All solutions are given in DeltaT_diag_all.
#' @param DeltaT Optional. The time-interval to which the input Phi (and SigmaVAR) belongs; used to determine the drift matrix from Phi (only relevant for discrete-time input). By default, DeltaT = 1.
#'
#' @return The output renders the time-interval for which the (discrete-time) residual covariance matrix (SigmaVAR) is diagonal (DeltaT_diag), together with that diagonal SigmaVAR and corresponding lagged-effects matrix Phi (i.e., SigmaVAR(DeltaT_diag) and Phi(DeltaT_diag)). All time-intervals for which SigmaVAR is diagonal are given in DeltaT_diag_all. If there is no such (positive) time-interval, DeltaT_diag = 0 is returned, together with a message. The search is done on a fine grid of time-intervals (in real arithmetic, so also for drift matrices with complex eigenvalues), up to the time-interval at which all lagged effects are practically 0.
#' @author Rebecca M. Kuiper
#' @importFrom expm expm
#' @importFrom nleqslv nleqslv
#' @export
#' @examples
#'
#' # library(CTmeta)
#'
#' ## Example 1 ##
#' # Here, DeltaT_diag = 0
#'
#' ##################################################################################################
#' # Input needed in examples below with q=2 variables.
#' # I will use the example matrices stored in the package:
#' DeltaT <- 1
#' Phi <- myPhi[1:2, 1:2] # = Phi(1), that is, Phi when DeltaT = 1
#' q <- dim(Phi)[1]
#' #SigmaVAR <- diag(q) # Then, DeltaT_diag = 1 (since, implicitly, DeltaT = 1)
#' Gamma <- matrix(c(1, 0.5, 0.4, 1), byrow = T, nrow = q, ncol = q)
#' SigmaVAR <- Gamma - Phi %*% Gamma %*% t(Phi)
#' # or:
#' Drift <- myDrift
#' Sigma <- diag(2) # for ease. Note that this is not the CT-equivalent of SigmaVAR.
#' ##################################################################################################
#'
#' DiagDeltaT(Phi, SigmaVAR)
#'
#' # If you would use the drift matrix Drift as input, then use:
#' DiagDeltaT(Drift = Drift, Sigma = Sigma)
#'
#'
#' # Note that the function 'SigmaVARPlot' can help to see whether there is a DeltaT for which SigmaVAr(DeltaT) is diagonal.
#' SigmaVARPlot(DeltaT, Phi, SigmaVAR)
#'
#'
#'
#' ## Example 2: input from fitted object of class "varest" ##
#' # Here, there exists a DeltaT_diag unequal to 0
#' #
#' data <- myData
#' if (!require("vars")) install.packages("vars")
#' library(vars)
#' out_VAR <- VAR(data, p = 1)
#'
#' DiagDeltaT(out_VAR)
#'
#' # Note that the function 'SigmaVARPlot' can help to see whether there is a DeltaT for which SigmaVAr(DeltaT) is diagonal.
#' SigmaVARPlot(DeltaT, out_VAR)
#' SigmaVARPlot(DeltaT, out_VAR, Min = 0, Max = 1)
#'
#'
#'
#' ## Example 3 ##
#' # Here, there exists a DeltaT_diag unequal to 0 (DeltaT_diag = 0.3565)
#'
#' q <- 2
#' Phi_2 <- matrix(c(0.5543025, 0.2547274,
#'                   0.1477329, 0.6612970),
#'                 nrow = q, ncol = q)
#' SigmaVAR_2 <- matrix(c(1.1990749, 0.1990749,
#'                        0.1990749, 1.1990749),
#'                      nrow = q, ncol = q)
#'
#' DiagDeltaT(Phi_2, SigmaVAR_2)
#'
#' # Note that the function 'SigmaVARPlot' can help to see whether there is a DeltaT for which SigmaVAr(DeltaT) is diagonal.
#' DeltaT <- 1
#' SigmaVARPlot(DeltaT, Phi_2, SigmaVAR_2)
#' SigmaVARPlot(DeltaT, Phi_2, SigmaVAR_2, Min = 0, Max = 1)
#'


DiagDeltaT <- function(Phi = NULL, SigmaVAR = NULL, Drift = NULL, Sigma = NULL, Gamma = NULL, xstart_DeltaT = 1, DeltaT = 1) {

  # A single number (q = 1) is also allowed as input for a matrix; it is turned into a 1 x 1 matrix:
  if(!missing(Phi)) Phi <- .Scalar2Matrix(Phi)
  if(!missing(Drift)) Drift <- .Scalar2Matrix(Drift)
  if(!missing(SigmaVAR)) SigmaVAR <- .Scalar2Matrix(SigmaVAR)
  if(!missing(Sigma)) Sigma <- .Scalar2Matrix(Sigma)
  if(!missing(Gamma)) Gamma <- .Scalar2Matrix(Gamma)

  # Fitted object as input (ctStanFit, varest of order 1, or Arima AR(1)); see .FromFittedObject():
  if(.IsFittedObject(Phi)){
    .fo <- .FromFittedObject(Phi)
    Phi <- .fo$Phi
    if(is.null(Drift)) Drift <- .fo$Drift
    if(is.null(SigmaVAR)) SigmaVAR <- .fo$SigmaVAR
    if(is.null(Sigma)) Sigma <- .fo$Sigma
  }
  #Phi = NULL; SigmaVAR = NULL; Drift = NULL; Sigma = NULL; Gamma = NULL; xstart_DeltaT = 1
  #xstart_DeltaT <- 1

  # DeltaT: the time-interval to which the input Phi (and SigmaVAR) belongs; needed for determining the drift matrix from Phi.
  if(length(DeltaT) != 1 || !is.numeric(DeltaT) || DeltaT <= 0){
    stop("The argument DeltaT should be one positive number.", call. = FALSE)
  }

  # Needed: check on CTM param, Phi, and Gamma

  ErrorMessage <- NULL
  #
  # Check on Phi
  if(any(class(Phi) == "varest")){
    SigmaVAR <- cov(resid(Phi))
    Phi <- Acoef(Phi)[[1]]
    #
    Gamma <- Gamma.fromVAR(Phi, SigmaVAR)
    #
    #CTparam <- CTMparam (DeltaT, Phi, SigmaVAR)
    #Drift <- CTparam$Drift
    #Sigma <- CTparam$Sigma
    CTMp <- CTMparam(DeltaT, Phi)
    if(is.null(CTMp$ErrorMessage)){
      Drift <- CTMp$Drift  # Drift <- logm(Phi)/DeltaT  # Phi <- expm(Drift * DeltaT)
    }else{
      ErrorMessage <- CTMp$ErrorMessage
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  } else if(any(class(Phi) == "ctsemFit")){
    Drift <- summary(Phi)$DRIFT
    Sigma <- summary(Phi)$DIFFUSION
    #
    Gamma <- Gamma.fromCTM(Drift, Sigma)
    #
    VarEst <- VARparam(DeltaT, Drift, Sigma)
    Phi <- VarEst$Phi
    #SigmaVAR <- VarEst$SigmaVAR
  } else{

    # Drift = A = -B
    # B is drift matrix that is pos def, so Phi(DeltaT) = expm(-B*DeltaT)
    if(is.null(Phi)){
      if(!is.null(Drift)){

        if(length(Drift) == 1){
          Phi <- exp(Drift*DeltaT)
        }else{
          Phi <- expm(Drift*DeltaT)
        }

        B <- -Drift

        # Check on B
        if(length(B) > 1){
          Check_B_or_Phi(B)
          if(all(Re(eigen(B)$val) < 0)){
            cat("All (the real parts of) the eigenvalues of the drift matrix Drift are positive. Therefore. I assume the input for Drift was B = -A instead of A (or -Phi instead of Phi). I will use Drift = -B = A.")
            cat("Note that Phi(DeltaT) = expm(-B*DeltaT) = expm(A*DeltaT) = expm(Drift*DeltaT).")
            Drift <- -B
            #
            if(length(Drift) == 1){
              Phi <- exp(Drift*DeltaT)
            }else{
              Phi <- expm(Drift*DeltaT)
            }
          }
          if(any(Re(eigen(B)$val) < 0)){
            #ErrorMessage <- ("The function stopped, since some of (the real parts of) the eigenvalues of the drift matrix Drift are positive.")
            #stop(ErrorMessage)
            cat("If the function stopped, this is because some of (the real parts of) the eigenvalues of the drift matrix Drift are positive.")
          }
        }
      }else{ # is.null(Drift)
        ErrorMessage <- ("Either the drift matrix Drift or the autoregressive matrix Phi should be input to the function.")
        #("Note that Phi(DeltaT) = expm(-B*DeltaT).")
        return(ErrorMessage)
        stop(ErrorMessage)
      }
    }else{ # Phi not NULL
      if(length(Phi) != 1){
        Check_Phi_or_B(Phi)
      }
    }
    #
    if(length(Phi) == 1){
      q <- 1
    }else{
      q <- dim(Phi)[1]
    }
    #
    if(is.null(Drift)){
      CTMp <- CTMparam(DeltaT, Phi)
      if(is.null(CTMp$ErrorMessage)){
        Drift <- CTMp$Drift  # Drift <- logm(Phi)/DeltaT  # Phi <- expm(Drift * DeltaT)
      }else{
        ErrorMessage <- CTMp$ErrorMessage
        return(ErrorMessage)
        stop(ErrorMessage)
      }
    }

    # Check on SigmaVAR, Sigma, and Gamma
    if(is.null(SigmaVAR) & is.null(Gamma) & is.null(Sigma)){ # All three unknown
      ErrorMessage <- (paste0("The arguments SigmaVAR, Sigma, or Gamma are not found: one should be part of the input. Notably, in case of the first matrix, specify 'SigmaVAR = SigmaVAR'."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }else if(is.null(Gamma)){ # Gamma unknown

      if(!is.null(SigmaVAR)){ # SigmaVAR known, use SigmaVAR and Phi or Drift

        # Check on SigmaVAR
        Check_SigmaVAR(SigmaVAR, q)

        # Calculate Gamma
        Gamma <- Gamma.fromVAR(Phi, SigmaVAR)
        # TO DO
        #if (!is.null(Gamma$ErrorMessage)){ # In that case, there does not exist a solution
        #  final <- list(ErrorMessage = Gamma$ErrorMessage)
        #  return(final)
        #  stop(Gamma$ErrorMessage)
        #}

      }else if(!is.null(Sigma)){ # Sigma known

        # Check on Sigma
        Check_Sigma(Sigma, q)

        # Calculate Gamma
        Gamma <- Gamma.fromCTM(Drift, Sigma)
        # TO DO
        #if (!is.null(Gamma$ErrorMessage)){ # In that case, there does not exist a solution
        #  final <- list(ErrorMessage = Gamma$ErrorMessage)
        #  return(final)
        #  stop(Gamma$ErrorMessage)
        #}

      }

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

  # CHECKs (Check all matrices pos def and B=-Drift also not complex)
  Drift <- as.matrix(Drift)
  Gamma <- as.matrix(Gamma)
  q <- nrow(Drift)
  outcome.GammaAndChecks <- ChecksCTM(Drift, Gamma = Gamma)
  errorMatrices <- outcome.GammaAndChecks$error

  message_start <- "No message / warning / error. Hence, there is positive DeltaT for which the diagonals/variances in SigmaVAR are positive (and off-diagonals 0)."
  message <- message_start
  message_startvalues <- "Note: all time-intervals are searched, so a starting value is no longer needed. The argument xstart_DeltaT is only used to choose between multiple solutions: when it is specified, the solution closest to it is reported in DeltaT_diag (by default, the smallest one); all solutions are given in DeltaT_diag_all."

  # SigmaVAR(DeltaT) = Gamma - Phi(DeltaT) Gamma Phi(DeltaT)^T, with Phi(DeltaT) = expm(Drift * DeltaT).
  # Search over all time-intervals for which the off-diagonals of SigmaVAR(DeltaT) are all 0 (real arithmetic, so it also works for complex eigenvalues).
  .SigmaVAR_dt <- function(dt){
    P <- expm(Drift * dt)
    Gamma - P %*% Gamma %*% t(P)
  }
  sdG <- sqrt(diag(Gamma))
  .OffDiag <- function(dt){ # off-diagonals, scaled by the stationary SDs (so on a correlation-like scale)
    S <- .SigmaVAR_dt(dt) / (sdG %o% sdG)
    S[upper.tri(S)]
  }

  DeltaT_all <- numeric(0)
  if(q == 1){
    message <- "Since q = 1, SigmaVAR is a 1 x 1 matrix (a variance), which is diagonal for every DeltaT. Hence, there is no specific DeltaT for which SigmaVAR is diagonal."
  }else{
    ev <- eigen(Drift, only.values = TRUE)$values
    if(any(Re(ev) >= 0)){
      message <- "Not all (real parts of the) eigenvalues of the drift matrix are negative (i.e., the process is not stationary). Hence, DeltaT_diag could not be determined."
    }else{
      # Grid up to the time-interval at which all lagged effects are (practically) 0 (beyond that, SigmaVAR(DeltaT) equals Gamma)
      t_max <- log(1e6) / min(abs(Re(ev)))
      n_grid <- 5000
      if(any(abs(Im(ev)) > 1e-12)){ # oscillation: at least 100 grid points per period
        period <- 2 * pi / max(abs(Im(ev)))
        n_grid <- max(n_grid, ceiling(100 * t_max / period))
      }
      n_grid <- min(n_grid, 50000)
      dts <- seq(0, t_max, length.out = n_grid + 1)[-1]
      F <- t(vapply(dts, .OffDiag, numeric(q*(q-1)/2)))
      if(q == 2) F <- matrix(F, ncol = 1)
      # Roots per off-diagonal element (sign changes on the grid, refined with uniroot)
      candidates <- numeric(0)
      for(k in 1:ncol(F)){
        f_k <- function(dt) .OffDiag(dt)[k]
        s <- sign(F[, k])
        idx <- which(s[-1] * s[-length(s)] < 0)
        candidates <- c(candidates, dts[which(s == 0)])
        for(i in idx){
          candidates <- c(candidates, uniroot(f_k, c(dts[i], dts[i+1]), tol = 1e-12)$root)
        }
      }
      # A solution: all off-diagonals are 0 at that DeltaT
      candidates <- sort(candidates)
      for(dt in candidates){
        if(max(abs(.OffDiag(dt))) < 1e-6 & !any(abs(DeltaT_all - dt) < 1e-6)){
          DeltaT_all <- c(DeltaT_all, dt)
        }
      }
      if(length(DeltaT_all) == 0){
        message <- "There is no positive DeltaT such that SigmaVAR is a diagonal matrix. \n Only for DeltaT approximately 0, it is (approximately) a 0-matrix (which is diagonal when the diffusion matrix Sigma is diagonal)."
      }
    }
  }

  if(message == message_start){

    # Report the smallest solution, or (if xstart_DeltaT is specified) the one closest to xstart_DeltaT
    if(!missing(xstart_DeltaT) && length(xstart_DeltaT) == 1 && is.numeric(xstart_DeltaT)){
      DeltaT <- DeltaT_all[which.min(abs(DeltaT_all - xstart_DeltaT))]
    }else{
      DeltaT <- DeltaT_all[1]
    }
    if(length(DeltaT_all) > 1){
      message <- paste0(message, " \n There are multiple solutions (see DeltaT_diag_all); DeltaT_diag = ", signif(DeltaT, 6), " is reported.")
    }

    Phi_DeltaT <- expm(Drift * DeltaT)
    S <- .SigmaVAR_dt(DeltaT)
    S[upper.tri(S) | lower.tri(S)] <- 0 # off-diagonals are 0 (up to numerical precision)

    Sxy <- diag(sqrt(diag(Gamma)), nrow = nrow(Gamma))
    Gamma_s <- solve(Sxy) %*% Gamma %*% solve(Sxy)
    Phi_DeltaT_s <- solve(Sxy) %*% Phi_DeltaT %*% Sxy
    S_s <- solve(Sxy) %*% S %*% solve(Sxy)

    final <- list(DeltaT_diag = DeltaT,
                  DeltaT_diag_all = DeltaT_all,
                  message = message,
                  Phi_DeltaT_diag = Phi_DeltaT,
                  SigmaVAR_DeltaT_diag = S,
                  Gamma = Gamma,
                  StandPhi_DeltaT_diag = Phi_DeltaT_s,
                  StandSigmaVAR_DeltaT_diag = S_s,
                  Gamma_s = Gamma_s,
                  errorMatrices = errorMatrices,
                  message_startvalues = message_startvalues)

  }else{
    final <- list(DeltaT_diag = 0,
                  DeltaT_diag_all = DeltaT_all,
                  message = message,
                  Phi_DeltaT_diag = diag(q),
                  SigmaVAR_DeltaT_diag = matrix(0, q, q),
                  errorMatrices = errorMatrices,
                  message_startvalues = message_startvalues)
  }

  return(final)

}
