#' Area under the curves in the Phi(DeltaT)-plot
#'
#' Area under the curves in the Phi(DeltaT)-plot, for time-intervals from 0 to infinity and optionally for a user-specified range. The interactive web application 'Phi-and-Psi-Plots and Find DeltaT' also contains this functionality, you can find it on my website: \url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}.
#'
#' @param DeltaT Optional. The time interval used (only of interest if Phi is part of input). By default, DeltaT = 1.
#' @param Phi Matrix of size q times q of (un)standardized lagged effects.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used), "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX), "varest" of order 1 (from VAR(..., p = 1) in the vars package), and "Arima" of an AR(1) model (from arima(..., order = c(1, 0, 0)) in the stats package). Since a VAR(p) model with p > 1 and other ARIMA models do not correspond to a first-order continuous-time model, an error is given for those; see example below. From such an object, the (standardized) Drift matrix is calculated/extracted.
#' @param Drift Optional (either Phi or Drift). Matrix of size q times q of (un)standardized continuous-time lagged effects, called drift matrix. Note that Phi(DeltaT) = expm(Drift*DeltaT). By default, input for Phi is used; only when Phi = NULL, Drift will be used.
#' @param t_min Optional. The lower bound of the time-interval range (used for Area_range and absArea_range). By default, t_min = 0.
#' @param t_max Optional. The upper bound of the time-interval range (used for Area_range and absArea_range). By default, t_max = "inf", that is, infinity.
#'
#' @return The output renders, per element (i,j), the area under the curve for Phi_ij:
#' \item{Area}{The area under the curve of Phi_ij(DeltaT) for DeltaT from 0 to infinity. Areas below zero (where Phi_ij is negative) are subtracted from areas above zero.}
#' \item{Area_range}{The area under the curve of Phi_ij(DeltaT) for DeltaT from t_min to t_max (with negative areas subtracted).}
#' \item{absArea}{The absolute area under the curve, that is, the area between the curve of Phi_ij(DeltaT) and zero for DeltaT from 0 to infinity, where areas below zero are added (instead of subtracted); i.e., the integral of |Phi_ij(DeltaT)|. Computed exactly per segment between the time-intervals at which Phi_ij(DeltaT) is zero.}
#' \item{absArea_range}{The absolute area under the curve for DeltaT from t_min to t_max.}
#' \item{ZeroCrossings}{A list with, per element (i,j) (named "Phi_ij"), the time-intervals at which Phi_ij(DeltaT) changes sign (in the full range, from 0 to infinity; for t_max = "inf", searched up to the time-interval at which Phi(DeltaT) has practically vanished).}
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
#' # I will use the example matrices stored in the package:
#' DeltaT <- 1
#' Phi <- myPhi[1:2, 1:2]
#' # or: Drift
#' DeltaT <- 1
#' Drift <- myDrift
#' ##################################################################################################
#'
#' Area(DeltaT = DeltaT, Phi = Phi)
#' # or
#' Area(DeltaT, Phi)
#' # or, since DeltaT = 1
#' Area(Phi = Phi)
#'
#' # If you would use the drift matrix Drift as input, then use:
#' Area(DeltaT, Drift = Drift)
#'
#' # If, for instance, the time-interval range from 1 to 2 should be inspected (and not 0 to infinity), then use:
#' Area(DeltaT, Phi, t_min = 1, t_max = 2)
#'
#' # The absolute areas (where negative areas are added instead of subtracted) are given by absArea and absArea_range;
#' # they differ from Area and Area_range only for elements Phi_ij(DeltaT) that change sign:
#' out <- Area(DeltaT, Drift = Drift)
#' out$Area
#' out$absArea
#' out$ZeroCrossings
#'
#'
#' # Note that the function 'PhiPlot' can help for visualization of the curves in the Phi(DeltaT)-plot.
#' PhiPlot(DeltaT, Phi)
#'
#'
#' ## Example 2: input from fitted object of class "varest" ##
#' #
#' data <- myData
#' if (!require("vars")) install.packages("vars")
#' library(vars)
#' out_VAR <- VAR(data, p = 1)
#' DeltaT <- 1
#' Area(DeltaT, out_VAR)
#'

Area <- function(DeltaT = 1, Phi = NULL, Drift = NULL, t_min = 0, t_max = "inf") {

  # A single number (q = 1) is also allowed as input for a matrix; it is turned into a 1 x 1 matrix:
  if(!missing(Phi)) Phi <- .Scalar2Matrix(Phi)
  if(!missing(Drift)) Drift <- .Scalar2Matrix(Drift)

  # Fitted object as input (ctStanFit, varest of order 1, or Arima AR(1)); see .FromFittedObject():
  if(.IsFittedObject(Phi)){
    .fo <- .FromFittedObject(Phi)
    Phi <- .fo$Phi
    if(is.null(Drift)) Drift <- .fo$Drift
  }

  # Checks:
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


  B <- as.matrix(B) # (also for q = 1, such that expm() can be used)
  Area_full <- solve(B)
  if(t_max == "inf"){
    expB_max <- matrix(0, nrow = q, ncol = q)
  }else{
    expB_max <- expm(-B*t_max)
  }
  Area_range <- - solve(B) %*% ( expB_max - expm(-B*t_min) )


  ############################################################################################################

  # Absolute area under the curve: integral of |Phi_ij(t)|.
  # For each element, the time-intervals t at which Phi_ij(t) changes sign are determined (grid search + uniroot);
  # in between two consecutive zeros, the area is calculated exactly (using the closed form of the integral of expm(A t)),
  # and the absolute values of these areas are summed.
  absArea <- .AbsAreaPhi(B = B, t_min = 0, t_max = "inf")
  absArea_range <- .AbsAreaPhi(B = B, t_min = t_min, t_max = t_max)

  ############################################################################################################

  final <- list(Area = Area_full,
                Area_range = Area_range,
                absArea = absArea$absArea,
                absArea_range = absArea_range$absArea,
                ZeroCrossings = absArea$ZeroCrossings)

  return(final)

}


# Internal helper (not exported): absolute area under the curves of Phi_ij(t) = [expm(A t)]_ij, A = -B, for t from t_min to t_max,
# that is, the integral of |Phi_ij(t)|; plus the time-intervals at which Phi_ij(t) changes sign.
.AbsAreaPhi <- function(B, t_min = 0, t_max = "inf", tol = 1e-12) {
  A <- -as.matrix(B)
  q <- nrow(A)
  ev <- eigen(A)$values
  inf <- identical(t_max, "inf") || is.infinite(t_max)
  if (inf && any(Re(ev) >= 0)) {
    # not a stable process: the area up to infinity does not exist
    return(list(absArea = matrix(NA, q, q), ZeroCrossings = NULL))
  }
  Ainv <- solve(A)
  # integral of expm(A t) from a to b (b may be infinite; then expm(A b) = 0 for a stable process)
  PhiInt <- function(a, b) {
    if (is.infinite(b)) -Ainv %*% expm(A * a) else Ainv %*% (expm(A * b) - expm(A * a))
  }
  # search range: up to t_max, or (if t_max is infinite) up to the time-interval at which Phi(t) has practically vanished
  if (inf) {
    t_search <- max(t_min, 0) + log(1 / tol) / min(abs(Re(ev)))
  } else {
    t_search <- t_max
  }
  Names <- outer(1:q, 1:q, function(i, j) paste0("Phi", i, j))
  absArea <- matrix(0, q, q)
  ZeroCrossings <- vector("list", q * q); names(ZeroCrossings) <- as.vector(Names)
  if (t_search > t_min) {
    # grid fine enough to catch every sign change (in case of oscillation: 100 points per period)
    step <- (t_search - t_min) / 5000
    if (any(abs(Im(ev)) > 0)) step <- min(step, (2 * pi / max(abs(Im(ev)))) / 100)
    n_grid <- min(ceiling((t_search - t_min) / step), 1e5)
    grid <- seq(t_min, t_search, length.out = n_grid + 1)
    Phis <- sapply(grid, function(t) as.vector(Re(expm(A * t)))) # (q*q) x length(grid)
    if (q == 1) Phis <- matrix(Phis, nrow = 1)
    for (k in 1:(q * q)) {
      vals <- Phis[k, ]
      vals[abs(vals) < tol * max(1, max(abs(vals)))] <- 0 # treat numerical noise around zero as zero
      roots <- numeric(0)
      sgn <- sign(vals)
      nz <- which(sgn != 0)
      if (length(nz) > 1) {
        chg <- which(sgn[nz[-1]] != sgn[nz[-length(nz)]]) # sign changes between consecutive non-zero grid values
        for (c in chg) {
          lo <- grid[nz[c]]; hi <- grid[nz[c + 1]]
          f <- function(t) Re(expm(A * t))[k]
          roots <- c(roots, stats::uniroot(f, c(lo, hi), tol = 1e-12)$root)
        }
      }
      ZeroCrossings[[k]] <- roots
      breaks <- c(t_min, roots, if (inf) Inf else t_max)
      absArea[k] <- sum(sapply(seq_len(length(breaks) - 1), function(s) abs(Re(PhiInt(breaks[s], breaks[s + 1]))[k])))
    }
  } else if (inf) {
    absArea <- abs(Re(PhiInt(t_min, Inf)))
  }
  return(list(absArea = absArea, ZeroCrossings = ZeroCrossings))
}
