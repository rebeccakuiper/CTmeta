#' Time-interval (DeltaT) for which Phi_ij(DeltaT) reaches its minimum or maximum (together with that minimum or maximum)
#'
#' Time-interval (DeltaT) for which Phi_ij(DeltaT) reaches its minimum or maximum (together with that minimum or maximum). The interactive web application 'Phi-and-Psi-Plots and Find DeltaT' also contains this functionality, you can find it on my website: \url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}.
#'
#' @param DeltaT Optional. The time interval used. By default, DeltaT = 1.
#' @param Phi Matrix of size q times q of (un)standardized lagged effects.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used), "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX), "varest" of order 1 (from VAR(..., p = 1) in the vars package), and "Arima" of an AR(1) model (from arima(..., order = c(1, 0, 0)) in the stats package). Since a VAR(p) model with p > 1 and other ARIMA models do not correspond to a first-order continuous-time model, an error is given for those; see example below. From such an object, the (standardized) Drift matrix is calculated/extracted.
#' @param Drift Optional (either Phi or Drift). Matrix of size q times q of (un)standardized continuous-time lagged effects, called drift matrix. Note that Phi(DeltaT) = expm(Drift*DeltaT). By default, input for Phi is used; only when Phi = NULL, Drift will be used.
#'
#' @return The output renders, per element (i,j), the time-interval (DeltaT > 0) for which Phi_ij reaches a minimum/maximum together with this minimum/maximum Phi_ij. Note that even though a matrix is presented, the elements in it refer to different time-intervals when DeltaT differs per element (see in examples below).
#' The minima and maxima are found by locating the sign changes of the derivative of Phi_ij(DeltaT) on a fine grid of DeltaT values (from a small positive value up to the time-interval at which Phi(DeltaT) is practically zero; see 'DeltaT_searched'), which are then solved exactly. In case of an oscillating process (i.e., complex eigenvalues of the drift matrix), Phi_ij(DeltaT) can have multiple minima and maxima.
#' Per element, the minima/maxima are ordered by their size in absolute value: 'DeltaT_MinOrMaxPhi' and 'MinOrMaxPhi' give the overall (global) minimum or maximum of Phi_ij(DeltaT) for DeltaT > 0; 'DeltaT_MinOrMaxPhi_2' and 'MinOrMaxPhi_2' (and '_3') the second (and third) largest one (if present).
#' An element is NA when Phi_ij(DeltaT) has no (or no second/third) minimum or maximum for DeltaT > 0 (e.g., when it decreases or increases monotonically).
#' 'NrMinOrMax' gives the number of minima and maxima found per element, and 'AllMinOrMax' lists all of them (per element, ordered by DeltaT).
#' @author Rebecca M. Kuiper
#' @importFrom expm expm
#' @importFrom stats uniroot
#' @export
#' @examples
#'
#' # library(CTmeta)
#'
#' ## Example 1 ##
#'
#' ##################################################################################################
#' # Input needed in examples below with q=2 variables.
#' # I will use the example matrices stored in the package:
#' DeltaT <- 1
#' Phi <- myPhi[1:2, 1:2]
#' # or: Drift
#' Drift <- myDrift
#' ##################################################################################################
#'
#' MaxDeltaT(DeltaT = DeltaT, Phi = Phi)
#' # or
#' MaxDeltaT(DeltaT, Phi)
#'
#' # Note that the DeltaT for which Phi_ij reaches its maximum or minimum ('DeltaT_MinOrMaxPhi') differs per Phi_ij.
#' # Therefore, the matrix 'MinOrMaxPhi' is not a Phi-matrix, but each element should be inspected separately.
#' # To obtain the full Phi-matrix for a specific DeltaT one can use:
#' DeltaT_MinOrMaxPhi <- MaxDeltaT(DeltaT, Phi)$DeltaT_MinOrMaxPhi
#' StandTransPhi(DeltaTStar = DeltaT_MinOrMaxPhi[1,2], DeltaT, N = NULL, Phi)$Phi_DeltaTStar
#'
#' # If you would use the drift matrix Drift as input, then use:
#' MaxDeltaT(DeltaT, Drift = Drift)
#'
#'
#' # Note that the function 'PhiPlot' can help to see (per element) whether a minimum or maximum is reached.
#' PhiPlot(DeltaT, Phi)
#' # or:
#' ggPhiPlot(DeltaT, Phi)
#'
#' # In case of an oscillating process, there can be multiple minima and maxima;
#' # the output gives the three largest ones (in absolute value) per element and lists all of them in 'AllMinOrMax'.
#'
#'
#'
#' ## Example 2: input from fitted object of class "varest" ##
#' #
#' data <- myData
#' if (!require("vars")) install.packages("vars")
#' library(vars)
#' out_VAR <- VAR(data, p = 1)
#' DeltaT <- 1
#' MaxDeltaT(DeltaT, out_VAR)
#' #
#' ggPhiPlot(DeltaT, out_VAR)
#'

MaxDeltaT <- function(DeltaT = 1, Phi = NULL, Drift = NULL) {

  # A single number (q = 1) is also allowed as input for a matrix; it is turned into a 1 x 1 matrix:
  if(!missing(Phi)) Phi <- .Scalar2Matrix(Phi)
  if(!missing(Drift)) Drift <- .Scalar2Matrix(Drift)

  # Fitted object as input (ctStanFit, varest of order 1, or Arima AR(1)); see .FromFittedObject():
  if(.IsFittedObject(Phi)){
    .fo <- .FromFittedObject(Phi)
    Phi <- .fo$Phi
    if(is.null(Drift)) Drift <- .fo$Drift
  }

  #DeltaT <- 1
  #Drift <- matrix(c( -3.12 , 0.08, 0.00,  2.56, -2.80, -0.32,
  #                   -11.68, 9.44,-6.64), 3,3, byrow=TRUE)

  # Checks:
  ErrorMessage <- NULL
  #
  if(length(DeltaT) != 1){
    ErrorMessage <- (paste0("The argument DeltaT should be a scalar, that is, one number, that is, a vector with one element. Currently, DeltaT = ", DeltaT))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  #
  # Check on Phi
  if(any(class(Phi) == "varest")){
    Phi <- Acoef(Phi)[[1]]
    CTMp <- CTMparam(DeltaT, Phi)
    if(is.null(CTMp$ErrorMessage)){
      B <- -CTMp$Drift  # Drift <- logm(Phi)/DeltaT  # Phi <- expm(Drift * DeltaT)
    }else{
      ErrorMessage <- CTMp$ErrorMessage
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  } else if(any(class(Phi) == "ctsemFit")){
    B <- -1 * summary(Phi)$DRIFT
  } else{

    # Drift = A = -B
    # B is drift matrix that is pos def, so Phi(DeltaT) = expm(-B*DeltaT)
    if(is.null(Drift)){
      if(!is.null(Phi)){
        CTMp <- CTMparam(DeltaT, Phi)
        if(is.null(CTMp$ErrorMessage)){
          B <- -CTMp$Drift  # Drift <- logm(Phi)/DeltaT  # Phi <- expm(Drift * DeltaT)
        }else{
          ErrorMessage <- CTMp$ErrorMessage
          return(ErrorMessage)
          stop(ErrorMessage)
        }
      }else{ # is.null(Phi)
        ErrorMessage <- ("Either the drift matrix Drift or the autoregressive matrix Phi should be input to the function.")
        #("Note that Phi(DeltaT) = expm(-B*DeltaT).")
        return(ErrorMessage)
        stop(ErrorMessage)
      }
    }else{ # !is.null(Drift)
      B <- -Drift
    }
    # Check on B
    if(length(B) > 1){
      Check_B_or_Phi(B)
      if(all(Re(eigen(B)$val) < 0)){
        cat("All (the real parts of) the eigenvalues of the drift matrix Drift are positive. Therefore. I assume the input for Drift was B = -A instead of A (or -Phi instead of Phi). I will use Drift = -B = A.")
        cat("Note that Phi(DeltaT) = expm(-B*DeltaT) = expm(A*DeltaT) = expm(Drift*DeltaT).")
        B = -B
      }
      if(any(Re(eigen(B)$val) < 0)){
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


  # Search range and grid for DeltaT > 0.
  # Phi_ij(DeltaT) = [expm(-B*DeltaT)]_ij reaches a minimum or maximum where its derivative,
  # d Phi_ij(DeltaT) / d DeltaT = [-B %*% expm(-B*DeltaT)]_ij, changes sign.
  # (Previously, nleqslv() was used from three starting values. In case of complex eigenvalues
  # (i.e., an oscillating process) this could miss the relevant minimum/maximum or render a negative DeltaT.
  # Now, the sign changes of the derivative are located on a fine grid of DeltaT values,
  # and each of them is then solved exactly with uniroot().)
  B <- as.matrix(B)
  EV_B <- eigen(B)$values
  if(all(Re(EV_B) > 0)){
    # Stable process: after 10 'time constants' of the slowest component, Phi(DeltaT) is practically zero.
    DeltaT_upper <- 10 / min(Re(EV_B))
  }else{
    # Not a stable process: search a fixed range.
    DeltaT_upper <- 50 * DeltaT
  }
  step <- DeltaT_upper / 5000
  if(any(abs(Im(EV_B)) > 1e-10)){
    # Oscillating process: at least 100 grid points per period.
    step <- min(step, (2*base::pi / max(abs(Im(EV_B)))) / 100)
  }
  DeltaTs_grid <- seq(step, DeltaT_upper, by = step)
  nr_grid <- length(DeltaTs_grid)
  # Derivative of Phi(DeltaT) for all grid points
  dPhi_grid <- array(NA, dim = c(q, q, nr_grid))
  for(k in 1:nr_grid){
    dPhi_grid[, , k] <- -B %*% expm(-B * DeltaTs_grid[k])
  }

  # Find all minima and maxima per element
  AllOptima <- data.frame(i = integer(0), j = integer(0), DeltaT = numeric(0), Phi_ij = numeric(0))
  for(i in 1:q){
    for(j in 1:q){
      d_ij <- dPhi_grid[i, j, ]
      roots_ij <- numeric(0)
      for(k in 1:(nr_grid-1)){
        if(d_ij[k] == 0 && (k == 1 || d_ij[k-1] != 0)){
          roots_ij <- c(roots_ij, DeltaTs_grid[k])
        }else if(d_ij[k] * d_ij[k+1] < 0){
          f_ij <- function(x) (-B %*% expm(-B * x))[i, j]
          roots_ij <- c(roots_ij, uniroot(f_ij, c(DeltaTs_grid[k], DeltaTs_grid[k+1]), tol = 1e-12)$root)
        }
      }
      if(length(roots_ij) > 0){
        Phi_roots_ij <- sapply(roots_ij, function(x) expm(-B * x)[i, j])
        AllOptima <- rbind(AllOptima, data.frame(i = i, j = j, DeltaT = roots_ij, Phi_ij = Phi_roots_ij))
      }
    }
  }

  # Per element: the minima/maxima ordered by their size in absolute value,
  # so that the first one is the overall (global) minimum or maximum of Phi_ij(DeltaT) for DeltaT > 0.
  MaxDeltaT_mx <- Phi_MaxDeltaT_mx <- matrix(NA, nrow = q, ncol = q)
  MaxDeltaT_mx_2 <- Phi_MaxDeltaT_mx_2 <- matrix(NA, nrow = q, ncol = q)
  MaxDeltaT_mx_3 <- Phi_MaxDeltaT_mx_3 <- matrix(NA, nrow = q, ncol = q)
  NrOptima <- matrix(0, nrow = q, ncol = q)
  for(i in 1:q){
    for(j in 1:q){
      opt_ij <- AllOptima[AllOptima$i == i & AllOptima$j == j, ]
      NrOptima[i, j] <- nrow(opt_ij)
      if(nrow(opt_ij) > 0){
        opt_ij <- opt_ij[order(abs(opt_ij$Phi_ij), decreasing = TRUE), ]
        MaxDeltaT_mx[i, j] <- opt_ij$DeltaT[1]; Phi_MaxDeltaT_mx[i, j] <- opt_ij$Phi_ij[1]
        if(nrow(opt_ij) > 1){ MaxDeltaT_mx_2[i, j] <- opt_ij$DeltaT[2]; Phi_MaxDeltaT_mx_2[i, j] <- opt_ij$Phi_ij[2] }
        if(nrow(opt_ij) > 2){ MaxDeltaT_mx_3[i, j] <- opt_ij$DeltaT[3]; Phi_MaxDeltaT_mx_3[i, j] <- opt_ij$Phi_ij[3] }
      }
    }
  }
  # All minima and maxima, ordered per element by DeltaT
  AllOptima <- AllOptima[order(AllOptima$i, AllOptima$j, AllOptima$DeltaT), ]
  rownames(AllOptima) <- NULL


  ############################################################################################################

  if (is.null(ErrorMessage)){

    invisible(ErrorMessage)

    final <- list(DeltaT_MinOrMaxPhi = MaxDeltaT_mx,
                  MinOrMaxPhi = Phi_MaxDeltaT_mx,
                  DeltaT_MinOrMaxPhi_2 = MaxDeltaT_mx_2,
                  MinOrMaxPhi_2 = Phi_MaxDeltaT_mx_2,
                  DeltaT_MinOrMaxPhi_3 = MaxDeltaT_mx_3,
                  MinOrMaxPhi_3 = Phi_MaxDeltaT_mx_3,
                  NrMinOrMax = NrOptima,
                  AllMinOrMax = AllOptima,
                  DeltaT_searched = c(from = step, to = DeltaT_upper)
    )
    return(final)

  }else{
    return(ErrorMessage)
  }

}
