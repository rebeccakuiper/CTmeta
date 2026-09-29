#' Phi-plot of (standardized) Phi, with elliptical confidence intervals, based on its underlying drift matrix
#'
#' This function makes a Phi-plot of the standardized Phi(DeltaT) for a range of time intervals, based on its
#' underlying drift matrix, together with the elliptical/multivariate (1-alpha)*100\% confidence interval (CI)
#' for each element of Phi(DeltaT); see \code{\link{StandPhi}}. One panel is made per element of Phi, in a
#' facetted grid, since showing q*q ribbons in a single panel (as ggPhiPlot() does for the point estimates)
#' would be unreadable.
#'
#' Note that this function always works with the *standardized* Drift/Gamma (and hence standardized Phi),
#' since the elliptical CI from \code{\link{StandPhi}} is only meaningful for standardized lagged effects
#' (it is what makes cross-lagged effects comparable in the first place). Either continuous-time input
#' (Drift, and Gamma or Sigma) or discrete-time input (Phi and SigmaVAR, with DeltaT) can be provided; in
#' the latter case, CTMparam() is used to obtain the corresponding Drift (and Gamma, if needed).
#'
#' @param DeltaT Optional. The time interval used for the (un)standardized input matrices. By default, DeltaT = 1.
#' @param Phi Optional (either Phi or Drift; used together with SigmaVAR). Matrix of size q times q of (un)standardized lagged effects.
#' It also takes a fitted object from the classes "varest" (from the VAR() function in vars package) and "ctsemFit" (from the ctFit() function in the ctsem package); see ggPhiPlot() for an example of such usage.
#' @param Drift Optional (either Phi or Drift; used together with Gamma or Sigma). Underlying continuous-time lagged effects matrix (i.e., Drift matrix) of the discrete-time lagged effects matrix Phi(DeltaT).
#' @param SigmaVAR Optional (needed together with Phi). Residual covariance matrix of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#' @param Sigma Optional (either Sigma or Gamma; used together with Drift). Residual covariance matrix of the first-order continuous-time (CT-VAR(1)) model, that is, the diffusion matrix.
#' @param Gamma Optional (either Sigma or Gamma; used together with Drift). Stationary covariance matrix, that is, the contemporaneous covariance matrix of the data.
#' @param N Required. Number of persons (panel data) or number of measurement occasions - 1 (time series data); used by \code{\link{StandPhi}} to determine the covariance matrix (and hence the CI) of the vectorized standardized Phi. Unlike an illustrative plot of Phi(DeltaT) alone, a CI cannot be shown without a sample size, so N has no default here -- use your study's (or an intended/planned) N.
#' @param alpha Optional. The alpha level for the (1-alpha)*100\% CI. By default, alpha = 0.05, resulting in a 95\% CI.
#' @param Min Optional. Minimum time interval used in the plot. By default, Min = 0. Note that DeltaT = 0 itself is skipped internally: Phi(0) = I exactly, so the CI there would be a zero-width point and StandPhi() cannot standardize a residual covariance matrix of exactly zero.
#' @param Max Optional. Maximum time interval used in the plot. By default, Max = 10.
#' @param Step Optional. The step-size taken in the time intervals. By default, Step = 0.1.
#' @param DiagYaxis Optional. Vector of length 2, the (starting) y-axis limits used for the diagonal (autoregressive) panels. If the CI does not fit, the panel automatically expands (scales = "free_y" per panel), so this only sets a sensible starting range. By default, DiagYaxis = c(-0.2, 1).
#' @param offDiagYaxis Optional. Vector of length 2, the (starting) y-axis limits used for the off-diagonal (cross-lagged) panels; see DiagYaxis. By default, offDiagYaxis = c(-0.5, 0.5).
#' @param CItransparency Optional. Alpha-transparency (0 = fully transparent, 1 = fully opaque) of the CI ribbon. By default, CItransparency = 0.15.
#' @param ShowDrift Optional. Indicator (TRUE/FALSE) for whether the corresponding (standardized) Drift_ij value is shown in each panel's header box, alongside Phi(DeltaT)_ij. By default, ShowDrift = TRUE.
#' @param Title Optional. A character or a list consisting of maximum 2 character-strings or 'expression' class objects that together represent the title of the plot; see ggPhiPlot(). By default, Title = NULL, in which case a default title is used.
#'
#' @return This function returns a Phi-plot with elliptical/multivariate confidence intervals for a range of time intervals. The default subtitle automatically wraps onto as many lines as needed so it does not run off the plot; when the eventual output size is known in advance (e.g. before a specific \code{ggsave(..., width = , height = )} call), open a graphics device of that same size (e.g. \code{png(width = , height = )}) before calling this function, so the wrapping is based on the exact size rather than an estimate.
#' @author Nuria Real-Brioso, Rebecca M. Kuiper
#' @importFrom expm expm
#' @importFrom ggplot2 ggplot
#' @import dplyr
#' @export
#' @examples
#'
#' # library(CTmeta)
#'
#' ### Make a Phi-plot with confidence intervals ###
#'
#' set.seed(1)
#' q <- 2
#' Drift <- myDrift
#' Gamma <- diag(q)
#' #
#' ggPhiPlot_CI(Drift = Drift, Gamma = Gamma, N = 200)
#' #
#' # Using discrete-time input instead:
#' DeltaT <- 1
#' Phi <- myPhi[1:2,1:2]
#' SigmaVAR <- diag(q)
#' ggPhiPlot_CI(DeltaT = DeltaT, Phi = Phi, SigmaVAR = SigmaVAR, N = 200)
#'


ggPhiPlot_CI <- function(DeltaT = 1, Phi = NULL, Drift = NULL, SigmaVAR = NULL, Sigma = NULL, Gamma = NULL,
                          N, alpha = 0.05, Min = 0, Max = 10, Step = 0.1,
                          DiagYaxis = c(-0.2, 1), offDiagYaxis = c(-0.5, 0.5),
                          CItransparency = 0.15, ShowDrift = TRUE, Title = NULL) {

  # Checks (same style/messages as ggPhiPlot(), see Phi-ggplot.R):
  if(length(DeltaT) != 1){
    ErrorMessage <- (paste0("The argument DeltaT should be a scalar, that is, one number, that is, a vector with one element. Currently, DeltaT = ", DeltaT))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(missing(N) || is.null(N) || length(N) != 1 || N <= 0){
    ErrorMessage <- ("The argument N (sample size) is required and should be a single positive number: a confidence interval cannot be determined without it. See StandPhi().")
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(length(alpha) != 1 || alpha <= 0 || alpha >= 1){
    ErrorMessage <- (paste0("The argument alpha should be a scalar strictly between 0 and 1. Currently, alpha = ", alpha))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(length(Min) != 1 | length(Max) != 1 | length(Step) != 1){
    ErrorMessage <- ("The arguments Min, Max, and Step should each be a scalar, that is, one number.")
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(length(CItransparency) != 1 || CItransparency < 0 || CItransparency > 1){
    ErrorMessage <- (paste0("The argument CItransparency should be a scalar between 0 and 1. Currently, CItransparency = ", CItransparency))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(length(DiagYaxis) != 2 | length(offDiagYaxis) != 2){
    ErrorMessage <- ("The arguments DiagYaxis and offDiagYaxis should each be a vector of length 2.")
    return(ErrorMessage)
    stop(ErrorMessage)
  }


  ################################################################################################
  # Resolve Drift (mirrors ggPhiPlot()'s Phi/Drift resolution; see Phi-ggplot.R) --------------
  ################################################################################################

  if(any(class(Phi) == "varest")){
    Phi_VARest <- Acoef(Phi)[[1]]
    SigmaVAR <- cov(resid(Phi))
    CTMp <- CTMparam(DeltaT, Phi_VARest)
    if(is.null(CTMp$ErrorMessage)){
      Drift <- CTMp$Drift
    }else{
      ErrorMessage <- CTMp$ErrorMessage
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    Phi <- Phi_VARest
  } else if(any(class(Phi) == "ctsemFit")){
    Sigma <- summary(Phi)$DIFFUSION
    Drift <- summary(Phi)$DRIFT
    Phi <- NULL
  } else{
    if(is.null(Drift)){
      if(!is.null(Phi)){
        CTMp <- CTMparam(DeltaT, Phi, SigmaVAR = SigmaVAR, Gamma = Gamma)
        if(is.null(CTMp$ErrorMessage)){
          Drift <- CTMp$Drift
        }else{
          ErrorMessage <- CTMp$ErrorMessage
          return(ErrorMessage)
          stop(ErrorMessage)
        }
      }else{
        ErrorMessage <- ("Either the drift matrix Drift or the autoregressive matrix Phi should be part of the input.")
        return(ErrorMessage)
        stop(ErrorMessage)
      }
    }
  }
  #
  q <- dim(Drift)[1]
  stopifnot(is.matrix(Drift), ncol(Drift) == q, q >= 1)


  ################################################################################################
  # Resolve Gamma and standardize Drift & Gamma ------------------------------------------------
  # (Completes the two input paths that were TO DO stubs in the original draft script: Drift +
  # Sigma, and Drift + Gamma, both now handled -- and standardized the same way ggPhiPlot() does
  # for Stand = 1, i.e. via Sxy = sqrt(diag(diag(Gamma))).)
  ################################################################################################

  if(is.null(Gamma) & is.null(Sigma) & is.null(SigmaVAR)){
    ErrorMessage <- ("One of SigmaVAR, Sigma, or Gamma should be part of the input (together with Phi or Drift, respectively).")
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(is.null(Gamma)){
    if(!is.null(SigmaVAR)){
      Check_SigmaVAR(SigmaVAR, q)
      if(is.null(Phi)){
        Phi <- expm(Drift * DeltaT)
      }
      Gamma <- Gamma.fromVAR(Phi, SigmaVAR)
    }else if(!is.null(Sigma)){
      Check_Sigma(Sigma, q)
      Gamma <- Gamma.fromCTM(Drift, Sigma)
    }
  }else{
    Check_Gamma(Gamma, q)
  }

  # Standardize Drift and Gamma (same transformation as ggPhiPlot()'s Stand = 1 and as StandPhi()
  # applies internally to Phi/SigmaVAR); this makes elements of Phi comparable across (i,j) so the
  # panels can be read side by side.
  #
  # Note: sqrt(diag(diag(Gamma))) is NOT used here -- for a 1x1 Gamma, diag(x) with a single
  # non-integer x is R's "create an x-by-x identity matrix" shorthand (see ?diag), not "a 1x1 matrix
  # containing x"; e.g. diag(diag(matrix(2.5,1,1))) silently returns a 2x2 identity matrix, which
  # would then make the standardization below fail (or silently misbehave) for q = 1. Building Sxy
  # via diag(..., nrow = nrow(Gamma)) is the dimension-safe equivalent, correct for every q,
  # including q = 1 (the same fix applied to StandPhi() itself; see Calc CovMx stand Phi.r).
  Sxy   <- diag(sqrt(diag(Gamma)), nrow = nrow(Gamma))
  Gamma <- solve(Sxy) %*% Gamma %*% solve(Sxy)
  Drift <- solve(Sxy) %*% Drift %*% Sxy


  ################################################################################################
  # Corrected elliptical-CI helper -------------------------------------------------------------
  #
  # StandPhi()'s own $multiCI_vecStandPhi_DeltaT (see Calc CovMx stand Phi.r) builds the CI by
  # taking the q*q vertices of the confidence ellipsoid along ITS OWN eigenvectors (of CovMx_Phi)
  # and then taking the per-element min/max over those 2*q*q points. That is only a SUBSET of the
  # ellipsoid's boundary, so (a) it understates the true per-element extent of the ellipsoid
  # (it should reach further out) and, more importantly here, (b) because CovMx_Phi = kron(SigmaVAR_s,
  # solve(Gamma_s))/(N-q) is a Kronecker product, several of its q*q eigenvalues are generically
  # equal or very close (e.g. whenever two eigenvalue RATIOS of the two factor matrices coincide),
  # so eigen()'s choice of eigenvectors within/near a (near-)degenerate eigenspace is numerically
  # unstable -- it can rotate abruptly from one DeltaT grid point to the next even though CovMx_Phi
  # itself changes smoothly with DeltaT. That is the mechanism behind the non-smooth "notches" seen
  # when plotting the CI across a range of DeltaT (confirmed numerically: the discontinuities
  # disappear when using the formula below instead, and did NOT depend on any random seed, because
  # nothing here is stochastic -- StandPhi()'s CI is a deterministic function of Phi/Gamma/N/alpha).
  #
  # The fix used here computes the EXACT marginal range of the ellipsoid {x : (x-mu)'CovMx^-1(x-mu)
  # <= Chi2} along each coordinate directly, which is mu_k +/- sqrt(Chi2 * CovMx_kk) -- i.e. only
  # the DIAGONAL of CovMx is needed, no eigen-decomposition at all. This is both the mathematically
  # correct (exact, not just a lower bound) per-element extent of the simultaneous confidence
  # ellipsoid, and it is smooth in DeltaT by construction, since diag(CovMx(DeltaT)) is smooth.
  ################################################################################################

  .MarginalEllipseCI <- function(mu, CovMx, alpha, q2){
    Chi2 <- qchisq(p = alpha, df = q2, lower.tail = FALSE)
    v <- diag(CovMx)
    halfwidth <- suppressWarnings(sqrt(Chi2 * v)) # v should be >=0 (it is a variance); guard just in case
    list(LB = mu - halfwidth, UB = mu + halfwidth)
  }


  ################################################################################################
  # Build the dataset across DeltaT ------------------------------------------------------------
  ################################################################################################

  deltas <- seq(Min, Max, by = Step)
  if(any(deltas <= 0)){
    # At DeltaT = 0, Phi(0) = I exactly, so SigmaVAR(0) = Gamma - Phi(0) Gamma Phi(0)' = 0 exactly;
    # StandPhi() then divides by (the diagonal of) that zero matrix while standardizing it and
    # errors ("system is exactly singular"). The CI there is a zero-width point anyway (mu is exact,
    # no uncertainty), so DeltaT = 0 is simply skipped rather than worked around inside StandPhi().
    message("Note: DeltaT = 0 is skipped (Phi(0) = I exactly, so the confidence interval there is a zero-width point and StandPhi() cannot standardize a residual covariance matrix of exactly zero).")
    deltas <- deltas[deltas > 0]
  }
  rows <- rep(seq_len(q), each = q)
  cols <- rep(seq_len(q), times = q)

  results <- do.call(rbind, lapply(deltas, function(delta){
    Phi_delta <- expm(Drift * delta)
    # StandPhi() is reused as-is for the standardization and CovMx (those are not affected by the
    # issue above); only the CI itself is recomputed via .MarginalEllipseCI() instead of using
    # StandPhi()'s own $multiCI_vecStandPhi_DeltaT, for the reasons explained above.
    res <- StandPhi(N = N, Phi = Phi_delta, Gamma = Gamma, alpha = alpha)
    CI <- .MarginalEllipseCI(res$vecStandPhi_DeltaT, res$CovMx_vecStandPhi_DeltaT, alpha, q*q)
    data.frame(delta    = delta,
               row      = rows,
               col      = cols,
               CT       = as.vector(t(Drift)),
               estimate = res$vecStandPhi_DeltaT,
               LB       = CI$LB,
               UB       = CI$UB)
  }))
  rownames(results) <- NULL

  diagonal <- results$row == results$col
  results$ymin_panel <- ifelse(diagonal, DiagYaxis[1], offDiagYaxis[1])
  results$ymax_panel <- ifelse(diagonal, DiagYaxis[2], offDiagYaxis[2])

  # Panel strip labels: parsed Greek Phi(Delta[t])[ij] expressions, consistent with ggPhiPlot()'s
  # legend labels (see Phi-ggplot.R); facet_wrap() renders these via labeller = label_parsed. When
  # ShowDrift = TRUE, the panel's own (standardized) Drift_ij value is shown alongside it in the
  # same header box (rather than as a separate in-panel annotation), using the same ij subscript
  # convention as Phi(Delta[t])_ij, on its own line below Phi(Delta[t])_ij (via plotmath atop(),
  # since plotmath expressions don't honour a literal "\n").
  CT_lookup <- results$CT[match(paste(rows, cols), paste(results$row, results$col))]
  if(ShowDrift){
    panel_str    <- sprintf('atop(Phi(Delta[t])[\"%d%d\"], Drift[\"%d%d\"]==\"%s\")',
                             results$row, results$col, results$row, results$col, sprintf("%.3f", results$CT))
    panel_levels <- sprintf('atop(Phi(Delta[t])[\"%d%d\"], Drift[\"%d%d\"]==\"%s\")',
                             rows, cols, rows, cols, sprintf("%.3f", CT_lookup))
  }else{
    panel_str    <- sprintf('Phi(Delta[t])[\"%d%d\"]', results$row, results$col)
    panel_levels <- sprintf('Phi(Delta[t])[\"%d%d\"]', rows, cols)
  }
  results$panel <- factor(panel_str, levels = panel_levels)

  # Row-based colour + reciprocal-pair-based linetype, matching ggPhiPlot()'s convention (same
  # colour for effects belonging to the same outcome variable/row; same linetype for Phi_ij/Phi_ji).
  pairs <- if(q > 1) combn(seq_len(q), 2) else matrix(nrow = 2, ncol = 0)
  pair_lty <- setNames(rep(c("dashed", "dotted", "dotdash", "longdash", "twodash"), length.out = max(1, ncol(pairs))),
                        apply(pairs, 2, paste0, collapse = ""))
  lty_mx <- outer(seq_len(q), seq_len(q), Vectorize(function(i, j){
    if(i == j) "solid" else pair_lty[paste0(pmin(i,j), pmax(i,j))]
  }))
  results$row_factor <- factor(results$row, levels = seq_len(q))
  results$linetype   <- factor(lty_mx[cbind(results$row, results$col)])
  RowColours <- rep(seq_len(q), length.out = q) # base colour index per row, as in ggPhiPlot()


  ################################################################################################
  # Axis labels (same style/expressions as ggPhiPlot(); see Phi-ggplot.R) -----------------------
  ################################################################################################

  Xlab <- expression("Time-interval"~(Delta[t]))
  Ylab <- expression(Phi(Delta[t])~values)


  ################################################################################################
  # Base plot (everything except the title/subtitle) -- built first so the title/subtitle text can
  # be measured against the plot's *actual* layout, i.e. how much horizontal room is left for the
  # title once the y-axis title/tick labels have taken their share, rather than guessed from the
  # overall device width alone. Guessing from device width alone was the cause of a reported
  # subtitle-clipping bug: a subtitle line that was measured as "fits the device" could still run
  # off the right edge of the actual plot, because the left inset taken up by the y-axis title and
  # labels was never accounted for.
  ################################################################################################

  StandPhiPlot_base <- ggplot(results, aes(delta, estimate, colour = row_factor, linetype = linetype)) +
    geom_ribbon(aes(ymin = LB, ymax = UB, fill = row_factor), alpha = CItransparency, colour = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.75) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
    geom_blank(aes(y = ymin_panel)) +
    geom_blank(aes(y = ymax_panel)) +
    facet_wrap(~panel, ncol = q, scales = "free_y", labeller = label_parsed) +
    scale_colour_manual(values = RowColours, guide = "none") +
    scale_fill_manual(values = RowColours, guide = "none") +
    scale_linetype_manual(values = setNames(levels(results$linetype), levels(results$linetype)), guide = "none") +
    xlab(Xlab) + ylab(Ylab) +
    theme_classic() +
    theme(plot.title = element_text(margin = margin(t = 20), hjust = 0.5))


  ################################################################################################
  # Title, subtitle -------------------------------------------------------------------------------
  ################################################################################################

  # (1-alpha)*100% as an actual number (e.g. 95 for the default alpha = 0.05), used in the default
  # subtitle below.
  CI_pct <- (1 - alpha) * 100
  CI_pct <- if(CI_pct == round(CI_pct)) as.character(round(CI_pct)) else format(CI_pct, trim = TRUE)

  # For q = 1 (a single, scalar Phi), "parameters"/"their" is grammatically wrong for the one
  # parameter being plotted; use the singular instead.
  ParamWord <- if(q == 1) "parameter" else "parameters"
  PossWord  <- if(q == 1) "its" else "their"

  # Opens a throwaway PNG device using the same graphics backend ggsave() itself defaults to (the
  # ragg package, when installed -- ggplot2's own default since it gives higher-quality
  # anti-aliased output -- otherwise the base grDevices png device). This matters: different
  # backends use different font-metric tables, and the gap is not trivial (the ragg backend was
  # measured, for this package's subtitle text, at roughly 15-20% wider than the base png device
  # for the same string at the same font size). Measuring width on the wrong backend was the root
  # cause of a reported subtitle-clipping bug -- a line measured as "fits" under one backend's
  # metrics could still be wider than available once actually drawn by ggsave()'s backend.
  .OpenMeasuringDevice <- function(width_in = 8, height_in = 3){
    tmpf <- tempfile(fileext = ".png")
    if (requireNamespace("ragg", quietly = TRUE)) {
      ragg::agg_png(tmpf, width = width_in, height = height_in, units = "in", res = 100)
    } else {
      grDevices::png(tmpf, width = width_in, height = height_in, units = "in", res = 100)
    }
    tmpf
  }
  # Measures the rendered width (in inches, at the exact font size theme_classic() uses for
  # plot.subtitle) of a plotmath expression, via a throwaway device on the same backend ggsave()
  # will use (see .OpenMeasuringDevice) -- not whatever device happens to already be open (which,
  # if the caller pre-opened one with base png()/pdf(), could use different, mismatched metrics.
  .MeasureW <- function(expr, fontsize = 11){
    tryCatch({
      tmpf <- .OpenMeasuringDevice()
      on.exit({grDevices::dev.off(); unlink(tmpf)}, add = TRUE)
      grid::convertWidth(grid::grobWidth(grid::textGrob(expr, gp = grid::gpar(fontsize = fontsize))),
                          "in", valueOnly = TRUE)
    }, error = function(e) Inf)
  }
  # How much horizontal room the title/subtitle actually has: the currently open device's width
  # (when the caller pre-opened a sized png()/pdf(), or is on an interactively-sized on-screen
  # device) or, absent one, a width estimate that scales with q (roughly what facet_wrap(ncol = q)
  # itself implies) -- minus whatever StandPhiPlot_base's own left-hand y-axis title/tick labels
  # take up, measured directly off its real layout (by laying it out, just once, against a
  # same-sized throwaway device, on the same backend as .MeasureW) rather than guessed at, since
  # that inset is what actually determines when title/subtitle text starts running off the right
  # edge.
  .AvailableTitleWidth <- function(base_plot, ncol_panels){
    width_in <- tryCatch({
      if (grDevices::dev.cur() != 1) grDevices::dev.size("in")[1] else NA_real_
    }, error = function(e) NA_real_)
    if (is.na(width_in) || !is.finite(width_in) || width_in <= 0) width_in <- max(7, 3.2 * ncol_panels)
    avail <- tryCatch({
      tmpf <- .OpenMeasuringDevice(width_in, max(4, width_in * 0.6))
      on.exit({grDevices::dev.off(); unlink(tmpf)}, add = TRUE)
      gt <- ggplot2::ggplotGrob(base_plot)
      # facet_wrap()'s panel grobs are named "panel-<row>-<col>" (not the bare "panel" a single-
      # panel plot would use), so match by prefix to cover both.
      panel_cols <- grep("^panel", gt$layout$name)
      lo <- min(gt$layout$l[panel_cols]); hi <- max(gt$layout$r[panel_cols])
      # The panel columns themselves are "null" units -- they expand to fill whatever space is
      # left over, which only resolves to a physical size once the gtable is actually drawn.
      # Querying them directly here (before anything is drawn) silently converts them to ~0
      # rather than their true rendered size, which is what originally made this estimate
      # unusable. What CAN be measured directly, since they're fixed- or content-sized units, is
      # everything OUTSIDE the panel columns (the y-axis title, its tick labels, and the plot
      # margins/legend); subtracting that from the target device width gives the panel area's
      # width without ever needing the panel columns' own "null" widths to resolve.
      w_to_in <- function(u) tryCatch(grid::convertWidth(u, "in", valueOnly = TRUE), error = function(e) 0)
      left_inset  <- if (lo > 1) sum(vapply(gt$widths[seq_len(lo - 1)], w_to_in, numeric(1))) else 0
      right_inset <- if (hi < length(gt$widths)) sum(vapply(gt$widths[(hi + 1):length(gt$widths)], w_to_in, numeric(1))) else 0
      width_in - left_inset - right_inset
    }, error = function(e) NA_real_) # if the layout can't be measured, fall back to a conservative guess
    if (is.na(avail) || !is.finite(avail) || avail <= 0) avail <- 0.6 * width_in
    0.97 * avail # small safety margin for font-metric rounding
  }

  if(is.null(Title)){
    Title_1 <- expression(Phi(Delta[t])*"-plot"~with~elliptical~CIs)

    # Plotmath expressions (needed here for the Greek Delta[t]) don't honour a literal "\n", so any
    # wrapping below is done via atop() -- one bquote()'d fragment per line -- rather than relying
    # on any automatic wrapping (ggplot2 does not wrap plotmath text on its own). The sentence is
    # split into word-level tokens so it can be packed onto as many lines as it actually needs --
    # not just a fixed one-or-two -- with every line guaranteed, by direct measurement, to fit the
    # available width.
    WordTokens <- c("Standardized", "lagged", ParamWord, "and", PossWord,
                     paste0(CI_pct, "%"), "elliptical", "confidence", "interval,",
                     "as", "a", "function", "of", "the", "time-interval")
    MathTail <- bquote("(" * Delta[t] * ")")
    .Ln <- function(words, tail_math = NULL){
      txt <- paste(words, collapse = " ")
      if (is.null(tail_math)) bquote(.(txt)) else bquote(.(txt) * " " * .(tail_math))
    }
    .Stack <- function(lines){
      expr <- lines[[length(lines)]]
      if (length(lines) > 1) for (k in seq(length(lines) - 1, 1, by = -1)) expr <- bquote(atop(.(lines[[k]]), .(expr)))
      expr
    }
    .WrapGreedy <- function(word_tokens, tail_math, avail_in, max_lines = 8){
      n <- length(word_tokens); lines <- list(); cur <- character(0)
      for (i in seq_len(n)) {
        is_last <- (i == n)
        trial <- c(cur, word_tokens[i])
        w <- .MeasureW(.Ln(trial, if (is_last) tail_math else NULL))
        if (length(cur) > 0 && w > avail_in && length(lines) < max_lines - 1) {
          lines[[length(lines) + 1]] <- .Ln(cur, NULL)
          cur <- word_tokens[i]
        } else cur <- trial
      }
      lines[[length(lines) + 1]] <- .Ln(cur, tail_math)
      lines
    }

    avail_in <- .AvailableTitleWidth(StandPhiPlot_base, q)

    Title_2_OneLine <- .Ln(WordTokens, MathTail)
    Title_2_Line1   <- .Ln(WordTokens[1:9], NULL)                 # "...confidence interval,"
    Title_2_Line2   <- .Ln(WordTokens[10:15], MathTail)           # "as a function of the time-interval (Delta[t])"
    Title_2_TwoLine <- bquote(atop(.(Title_2_Line1), .(Title_2_Line2)))

    if(q > 1 && .MeasureW(Title_2_OneLine) <= avail_in){
      # Wide enough (e.g. many panels, or a generously-sized device): keep it on one line.
      Title_2 <- Title_2_OneLine
    }else if(.MeasureW(Title_2_Line1) <= avail_in && .MeasureW(Title_2_Line2) <= avail_in){
      # The natural break -- after the comma -- fits; use it. This is the common case, and is
      # always used for q = 1 (whose subtitle essentially never fits on one line).
      Title_2 <- Title_2_TwoLine
    }else{
      # Even the comma break doesn't fit (a narrow plot): pack the sentence onto as many lines as
      # it actually needs, guaranteeing every line fits.
      Title_2 <- .Stack(.WrapGreedy(WordTokens, MathTail, avail_in))
    }
  }else{
    if(length(Title) == 1){
      Title_1 <- if(is.list(Title)) Title[[1]] else Title
      Title_2 <- NULL
    }else if(length(Title) == 2){
      Title_1 <- Title[[1]]
      Title_2 <- Title[[2]]
      # A user-supplied *plain character* subtitle (unlike a plotmath expression) is wrapped onto
      # multiple lines via a literal "\n" when it's long enough to otherwise overflow the plot; a
      # user-supplied expression/language subtitle is left exactly as given, since it isn't safe to
      # rewrite arbitrary plotmath automatically.
      if(is.character(Title_2) && nchar(Title_2) > 60){
        Title_2 <- paste(strwrap(Title_2, width = 60), collapse = "\n")
      }
    }else{
      ErrorMessage <- (paste0("The argument Title should be a character or a list (containing at max 2 items)."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  }


  ################################################################################################
  # Plot ----------------------------------------------------------------------------------------
  ################################################################################################

  while (!is.null(dev.list()))  dev.off()  # to reset the graphics pars to defaults, as in ggPhiPlot()

  StandPhiPlot <- StandPhiPlot_base +
    ggtitle(as.expression(Title_1),
            subtitle = if(is.language(Title_2)) as.expression(Title_2) else Title_2)

  print(StandPhiPlot)


  ################################################################################################

  final <- list(StandPhiPlot = StandPhiPlot,
                StandPhiValues = results[, c("delta", "row", "col", "CT", "estimate", "LB", "UB")],
                Drift = Drift, Gamma = Gamma)
  return(invisible(final))
}
