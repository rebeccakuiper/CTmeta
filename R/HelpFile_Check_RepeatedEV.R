#' Diagnose why a real drift matrix A (with expm(A) = Phi) need not be unique
#'
#' There are two independent mechanisms by which a real drift matrix A that exponentiates to a
#' given (real, invertible) Phi is not the only real drift matrix that does so ("aliasing"):
#'
#'  (1) COMPLEX EIGENVALUES: any complex-conjugate eigenvalue pair of A (equivalently, of Phi) has
#'      its own branch ambiguity -- shifting that pair's rotation frequency by any integer number
#'      of full turns (2*pi/DeltaT) gives a different real A that exponentiates to the exact same
#'      Phi(DeltaT). This is already checked for elsewhere in this package (is.complex(eigen(...)$values)).
#'
#'  (2) REPEATED EIGENVALUES (this file): if A has two or more coinciding eigenvalues (same real
#'      part AND same imaginary part -- not merely the same real part) whose eigenspace is
#'      genuinely diagonalizable (geometric multiplicity == algebraic multiplicity, i.e. NOT a
#'      defective/Jordan-block repeat), there is an ADDITIONAL, independent "mixing" freedom
#'      between the repeated copies: rotating between two repeated eigen-directions by a full turn
#'      leaves Phi unchanged but gives a genuinely different A. This applies to repeated REAL
#'      eigenvalues (e.g. the classic Phi = c*I case) just as much as to repeated COMPLEX pairs; it
#'      does NOT apply when the repeated eigenvalue is defective (Jordan block), since a defective
#'      repeat has no room to "mix" and its real logarithm remains unique there.
#'
#' Note that merely SHARING A REAL PART (with different imaginary parts, i.e., a different
#' oscillation frequency) does NOT by itself create this extra "mixing" ambiguity -- only eigenvalues
#' that coincide exactly (both real and imaginary part) and are diagonalizable do.
#'
#' @param M A real, square matrix: either the drift matrix Drift, or Phi itself (repeated/complex
#' eigenvalue structure is preserved by the exponential map, so checking either matrix gives the
#' same diagnosis).
#' @param tol Optional. Numerical tolerance used both for clustering near-identical eigenvalues and
#' for the rank computation that determines geometric multiplicity. By default, tol = 1e-6.
#'
#' @return A list with: HasComplexEV (logical), HasRepeatedEV (logical; TRUE only for a
#' diagonalizable repeat, i.e. excluding defective/Jordan-block repeats), eigenvalues, eigenvectors,
#' and RepeatedEVIndices (a list, one element per flagged repeated-eigenvalue cluster, with the
#' column-indices into eigenvectors belonging to that cluster).
#' @author Rebecca M. Kuiper
#' @export
Check_RepeatedEV <- function(M, tol = 1e-6) {

  M <- as.matrix(M)
  q <- nrow(M)

  if (q < 2) {
    return(list(HasComplexEV = FALSE, HasRepeatedEV = FALSE, eigenvalues = as.vector(M),
                eigenvectors = matrix(1), RepeatedEVIndices = list()))
  }

  EV <- eigen(M)
  values <- EV$values

  # Cluster eigenvalues that coincide (both real and imaginary part) within 'tol'.
  assigned <- rep(NA_integer_, q)
  cluster_id <- 0
  for (i in 1:q) {
    if (!is.na(assigned[i])) next
    cluster_id <- cluster_id + 1
    assigned[i] <- cluster_id
    if (i < q) {
      for (j in (i + 1):q) {
        if (is.na(assigned[j]) && Mod(values[i] - values[j]) < tol) {
          assigned[j] <- cluster_id
        }
      }
    }
  }

  HasRepeatedEV <- FALSE
  RepeatedEVIndices <- list()
  for (cid in unique(assigned)) {
    idx <- which(assigned == cid)
    if (length(idx) >= 2) {
      lambda <- values[idx[1]]
      # Geometric multiplicity of lambda = q - rank(M - lambda*I). Use an SVD-based rank, since
      # qr()$rank is not reliable for complex matrices (it does not rank-reveal them in base R).
      Mc <- M - lambda * diag(q)
      sv <- svd(Mc)$d
      rank_Mc <- sum(sv > tol * max(sv[1], 1))
      geo_mult <- q - rank_Mc
      if (geo_mult >= 2) {
        HasRepeatedEV <- TRUE
        RepeatedEVIndices[[length(RepeatedEVIndices) + 1]] <- idx
      }
    }
  }

  list(HasComplexEV = any(Im(values) != 0),
       HasRepeatedEV = HasRepeatedEV,
       eigenvalues = values,
       eigenvectors = EV$vectors,
       RepeatedEVIndices = RepeatedEVIndices)
}


#' Construct one illustrative alternative ("aliasing") drift matrix
#'
#' Builds a real drift matrix A_N that is genuinely different from Drift, yet satisfies
#' expm(A_N * DeltaT) == expm(Drift * DeltaT) exactly (up to numerical precision) -- i.e., another
#' valid drift matrix for the very same Phi(DeltaT). Two constructions are available, matching the
#' two mechanisms described in Check_RepeatedEV(): 'complex' reproduces this package's existing
#' per-conjugate-pair frequency shift (shifts every complex-eigenvalue pair by N full turns), and
#' 'repeated' constructs the additional "mixing" alternative that exists specifically because of a
#' repeated (diagonalizable) eigenvalue, by rotating between the first two repeated eigen-directions
#' of the first flagged repeated-eigenvalue cluster by N full turns. Only the FIRST detected
#' repeated cluster is used here -- like MaxDeltaT() elsewhere in this package, this function
#' illustrates ONE alternative solution for A, not the full (in general infinite, and for >1
#' repeated cluster or >1 complex pair, higher-dimensional) family of alternatives.
#'
#' @param Drift The drift matrix.
#' @param DeltaT The time interval, so that Phi(DeltaT) = expm(Drift*DeltaT).
#' @param N Optional. Which member of the aliasing family to construct (a positive integer: 1, 2,
#' ...); by default, N = 1.
#' @param use Optional. Which mechanism's alternative to construct: "complex" (default) for the
#' per-conjugate-pair frequency shift, or "repeated" for the repeated-eigenvalue mixing alternative.
#' @param EV Optional. A pre-computed eigen(Drift), to avoid recomputing it.
#' @param RepeatedEVInfo Optional. A pre-computed Check_RepeatedEV(Drift), to avoid recomputing it;
#' only used when use = "repeated".
#'
#' @return A real drift matrix (a genuinely different alternative to Drift for the same Phi(DeltaT)).
#' @author Rebecca M. Kuiper
#' @export
Construct_Aliasing_Drift <- function(Drift, DeltaT, N = 1, use = c("complex", "repeated"), EV = NULL, RepeatedEVInfo = NULL) {

  use <- match.arg(use)
  q <- nrow(Drift)
  if (is.null(EV)) EV <- eigen(Drift)
  V <- EV$vectors
  vals <- EV$values
  im <- complex(real = 0, imaginary = 1)
  Gfull <- matrix(0 + 0i, q, q)

  if (use == "complex") {

    # Existing mechanism: shift EVERY complex-conjugate pair's frequency by N full turns.
    W_complex <- which(Im(vals) != 0)
    NrComplexPairs <- length(W_complex) / 2
    tellerComplex <- -1
    for (i in seq_len(NrComplexPairs)) {
      tellerComplex <- tellerComplex + 2
      index <- W_complex[tellerComplex]
      Gfull[index, index] <- 1
      Gfull[index + 1, index + 1] <- -1
      # Note if nr of complex pairs > 1: 'Gfull' should always be x and -x within a conjugate pair,
      # but over the complex pairs x does not have to be the same...
    }
    A_N <- Drift + (2 * pi * N * im / DeltaT) * (V %*% Gfull %*% solve(V))

  } else { # use == "repeated"

    if (is.null(RepeatedEVInfo)) RepeatedEVInfo <- Check_RepeatedEV(Drift)
    if (length(RepeatedEVInfo$RepeatedEVIndices) == 0) {
      stop("Construct_Aliasing_Drift(use = 'repeated') was called, but Drift has no repeated ",
           "(diagonalizable) eigenvalue -- there is no 'repeated eigenvalue' mixing alternative to construct.")
    }
    idx <- RepeatedEVInfo$RepeatedEVIndices[[1]]
    lambda <- vals[idx[1]]

    if (Im(lambda) == 0) {
      # Repeated REAL eigenvalue: mix its first two repeated eigen-directions directly -- since
      # both directions carry the very same (real) eigenvalue, any rotation between them commutes
      # with Drift, so a full turn (N = 1, 2, ...) leaves Phi unchanged.
      i1 <- idx[1]; i2 <- idx[2]
      Gfull[i1, i2] <- 1; Gfull[i2, i1] <- -1
    } else {
      # Repeated COMPLEX pair: mix the first two repeated copies of lambda, and -- to keep A_N real
      # -- simultaneously mix the corresponding two repeated copies of its conjugate lambda_bar.
      # The conjugate copy of a given eigenvector is identified by matching it (after normalizing
      # for scale/phase) against Conj() of the candidate eigenvectors in the conjugate cluster.
      lambda_conj <- Conj(lambda)
      idx_conj <- which(Mod(vals - lambda_conj) < 1e-6)
      normalize <- function(v) { k <- which.max(Mod(v)); v * exp(-1i * Arg(v[k])) / Mod(v[k]) }
      partner_of <- function(i) {
        vi <- normalize(V[, i])
        d <- sapply(idx_conj, function(j) sum(Mod(vi - normalize(Conj(V[, j])))^2))
        idx_conj[which.min(d)]
      }
      i1 <- idx[1]; i3 <- idx[2]
      i2 <- partner_of(i1); i4 <- partner_of(i3)
      Gfull[i1, i3] <- 1; Gfull[i3, i1] <- -1
      Gfull[i2, i4] <- 1; Gfull[i4, i2] <- -1
    }
    A_N <- Drift + (2 * pi * N / DeltaT) * (V %*% Gfull %*% solve(V))
  }

  Re(A_N)
}
