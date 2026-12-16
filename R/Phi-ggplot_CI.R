#' Phi-plot of (standardized) Phi, with elliptical confidence intervals, based on its underlying drift matrix
#'
#' This function makes a Phi-plot of the standardized Phi(DeltaT) for a range of time intervals, based on its
#' underlying drift matrix, together with the elliptical/multivariate (1-alpha)*100\% confidence interval (CI)
#' for each element of Phi(DeltaT); see \code{\link{StandPhi}}. One panel is made per element of Phi, in a
#' facetted grid, since showing q*q ribbons in a single panel (as ggPhiPlot() does for the point estimates)
#' would be unreadable.
#'
#' Note that this function always shows the *standardized* Phi(DeltaT),
#' since the elliptical CI from \code{\link{StandPhi}} is only meaningful for standardized lagged effects
#' (it is what makes cross-lagged effects comparable in the first place). Either (un)standardized continuous-time input
#' (Drift, and Gamma or Sigma) or (un)standardized discrete-time input (Phi and SigmaVAR, with DeltaT) can be provided; in
#' the latter case, CTMparam() is used to obtain the corresponding Drift (and Gamma, if needed).
#'
#' @details
#' \strong{Priority of the input arguments.} If more than one set of input is provided, the following determines which is used:
#' \itemize{
#'   \item The stationary covariance matrix Gamma is taken from \code{Gamma} if it is provided;
#'   otherwise it is calculated from \code{Drift} and \code{Sigma}, if provided;
#'   and otherwise from \code{Phi} and \code{SigmaVAR}, if \code{SigmaVAR} is provided.
#'   Hence, \code{Gamma} is used over \code{Sigma} and \code{SigmaVAR}, and \code{Sigma} is used over \code{SigmaVAR}.
#'   \item \code{Drift} is used over \code{Phi}:
#'   the plotted Phi(DeltaT) is always calculated from the drift matrix, as expm(Drift * DeltaT).
#'   The only exception is when neither \code{Gamma} nor \code{Sigma} is provided, so that Gamma has to be calculated from \code{Phi} and \code{SigmaVAR},
#'   while \code{Phi} does not correspond to \code{Drift} (that is, \code{Phi} differs from expm(Drift * DeltaT), using a relative tolerance of 0.001).
#'   Then the confidence intervals would otherwise be based on a Gamma belonging to different dynamics than the plotted estimates, so \code{Drift} is ignored,
#'   \code{Phi} and \code{SigmaVAR} are used (with the drift matrix obtained from \code{Phi} via \code{\link{CTMparam}}), and a message is printed.
#'   \item If \code{Phi} is provided in addition to \code{Drift} and Gamma is obtained from \code{Gamma} or from \code{Sigma} (so not from \code{Phi} and \code{SigmaVAR}),
#'   \code{Phi} is not used at all.
#' }
#'
#'
#' @param DeltaT Optional. The time interval used for the (un)standardized input matrices. By default, DeltaT = 1.
#' @param Phi Optional (either Phi or Drift; used together with SigmaVAR). Matrix of size q times q of (un)standardized lagged effects.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used), "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX), "varest" of order 1 (from VAR(..., p = 1) in the vars package), and "Arima" of an AR(1) model (from arima(..., order = c(1, 0, 0)) in the stats package). Since a VAR(p) model with p > 1 and other ARIMA models do not correspond to a first-order continuous-time model, an error is given for those; see ggPhiPlot() for an example of such usage.
#' @param Drift Optional (either Phi or Drift; used together with Gamma or Sigma). Underlying continuous-time lagged effects matrix (i.e., Drift matrix) of the discrete-time lagged effects matrix Phi(DeltaT).
#' @param SigmaVAR Optional (needed together with Phi). Residual covariance matrix of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#' @param Sigma Optional (either Sigma or Gamma; used together with Drift). Residual covariance matrix of the first-order continuous-time (CT-VAR(1)) model, that is, the diffusion matrix.
#' @param Gamma Optional (either Sigma or Gamma; used together with Drift). Stationary covariance matrix, that is, the contemporaneous covariance matrix of the data.
#' @param N Required. Number of persons (panel data) or number of measurement occasions - 1 (time series data); used by \code{\link{StandPhi}} to determine the covariance matrix (and hence the CI) of the vectorized standardized Phi. Unlike an illustrative plot of Phi(DeltaT) alone, a CI cannot be shown without a sample size, so N has no default here -- use your study's (or an intended/planned) N.
#' @param alpha Optional. The alpha level for the (1-alpha)*100\% CI. By default, alpha = 0.05, resulting in a 95\% CI.
#' @param Min Optional. Minimum time interval used in the plot. By default, Min = 0, in which case the plot starts at the first time interval after 0 (i.e., at Step). Note that DeltaT = 0 itself is always skipped internally: Phi(0) = I exactly, so the CI there would be a zero-width point and StandPhi() cannot standardize a residual covariance matrix of exactly zero. A note about this is only printed when Min is explicitly set to a value <= 0 by the user, not when the default is used.
#' @param Max Optional. Maximum time interval used in the plot. By default, Max = 10.
#' @param Step Optional. The step-size taken in the time intervals. By default, Step = 0.1.
#' @param DiagYaxis Optional. Vector of length 2, the (starting) y-axis limits used for the diagonal (autoregressive) panels. If the CI does not fit, the panel automatically expands (scales = "free_y" per panel), so this only sets a sensible starting range. By default, DiagYaxis = c(-0.2, 1).
#' @param offDiagYaxis Optional. Vector of length 2, the (starting) y-axis limits used for the off-diagonal (cross-lagged) panels; see DiagYaxis. By default, offDiagYaxis = c(-0.5, 0.5).
#' @param CItransparency Optional. Alpha-transparency (0 = fully transparent, 1 = fully opaque) of the CI ribbon. By default, CItransparency = 0.15.
#' @param ShowDrift Optional. Indicator (TRUE/FALSE) for whether the corresponding (standardized) Drift_ij value is shown in each panel's header box, alongside Phi(DeltaT)_ij. By default, ShowDrift = TRUE.
#' @param Title Optional. A character or a list consisting of maximum 2 character-strings or 'expression' class objects that together represent the title and subtitle of the plot (the first element is the title, the second, if present, the subtitle); see ggPhiPlot(). By default, Title = NULL, in which case a default title and subtitle are used.
#'
#' @return This function returns a Phi-plot with elliptical/multivariate confidence intervals for a range of time intervals.
#' The default subtitle automatically wraps onto as many lines as needed so it does not run off the plot;
#' when the eventual output size is known in advance (e.g. before a specific \code{ggsave(..., width = , height = )} call),
#' open a graphics device of that same size (e.g. \code{png(width = , height = )}) before calling this function,
#' so the wrapping is based on the exact size rather than an estimate.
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


  if(is.null(Gamma) & is.null(Sigma) & is.null(SigmaVAR)){
    ErrorMessage <- ("One of SigmaVAR, Sigma, or Gamma should be part of the input (together with Phi or Drift, respectively).")
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(is.null(Gamma)){
    if(!is.null(Sigma)){
      Check_Sigma(Sigma, q)
      Gamma <- Gamma.fromCTM(Drift, Sigma)
    }else if(!is.null(SigmaVAR)){
      Check_SigmaVAR(SigmaVAR, q)
      if(is.null(Phi)){
        Phi <- expm(Drift * DeltaT)
      }else if(!identical(dim(as.matrix(Phi)), dim(as.matrix(Drift)))){
        ErrorMessage <- ("Phi and Drift do not have the same dimensions; please provide either one of them, or matrices of the same size.")
        return(ErrorMessage)
        stop(ErrorMessage)
      }else if(!isTRUE(all.equal(unname(as.matrix(Phi)), unname(as.matrix(expm(Drift * DeltaT))), tolerance = .001))){
        # Gamma is about to be calculated from Phi and SigmaVAR, whereas the plotted estimates are
        # based on Drift (expm(Drift*deltas)). If Phi and Drift describe different dynamics, the CIs
        # would be based on a Gamma that does not belong to the plotted process. So, in that case
        # Drift is ignored and replaced by the drift implied by Phi.
        message("Drift is ignored: it does not correspond to Phi (Phi differs from expm(Drift * DeltaT)); Phi and SigmaVAR are used.")
        CTMp <- CTMparam(DeltaT, as.matrix(Phi), SigmaVAR = SigmaVAR)
        if(!is.null(CTMp$ErrorMessage)){
          ErrorMessage <- CTMp$ErrorMessage
          return(ErrorMessage)
          stop(ErrorMessage)
        }
        Drift <- as.matrix(CTMp$Drift)
      }
      Gamma <- Gamma.fromVAR(Phi, SigmaVAR)
    }
  }else{
    Check_Gamma(Gamma, q)
  }

  # Standardize Drift and Gamma
  # (same transformation as ggPhiPlot()'s Stand = 1 and as StandPhi() applies internally to Phi/SigmaVAR);
  # this makes elements of Phi comparable across (i,j) so the panels can be read side by side.
  #
  Gamma <- as.matrix(Gamma)
  Sxy   <- diag(sqrt(diag(Gamma)), nrow = nrow(Gamma)) # dimension-safe: correct for every q
  Gamma <- solve(Sxy) %*% Gamma %*% solve(Sxy)
  Drift <- solve(Sxy) %*% Drift %*% Sxy



  ################################################################################################
  # Build the dataset across DeltaT ------------------------------------------------------------
  ################################################################################################

  deltas <- seq(Min, Max, by = Step)
  if(any(deltas <= 0)){
    # At DeltaT = 0, Phi(0) = I exactly, so SigmaVAR(0) = Gamma - Phi(0) Gamma Phi(0)' = 0 exactly;
    # StandPhi() then divides by (the diagonal of) that zero matrix while standardizing it and
    # errors ("system is exactly singular").
    # The CI there is a zero-width point anyway (mu is exact, no uncertainty),
    # so DeltaT = 0 is simply skipped rather than worked around inside StandPhi().
    # Only mention this when the user explicitly asked for Min <= 0;
    # with the default Min = 0, the message would be repeated on every call without telling the user anything actionable.
    if(!missing(Min)){
      message("Note: DeltaT = 0 is skipped (Phi(0) = I exactly, so the confidence interval there is a zero-width point and StandPhi() cannot standardize a residual covariance matrix of exactly zero).")
    }
    deltas <- deltas[deltas > 0]
  }
  rows <- rep(seq_len(q), each = q)
  cols <- rep(seq_len(q), times = q)

  results <- do.call(rbind, lapply(deltas, function(delta){
    Phi_delta <- expm(Drift * delta)
    # StandPhi() provides the standardized Phi, its covariance matrix, and the elliptical (1-alpha)*100% CI
    # (i.e, the exact marginal range mu_k +/- sqrt(Chi2 * CovMx_kk) of the confidence ellipsoid).
    res <- StandPhi(N = N, Phi = Phi_delta, Gamma = Gamma, alpha = alpha)
    CI <- list(LB = unname(res$multiCI_vecStandPhi_DeltaT["LB", ]),
               UB = unname(res$multiCI_vecStandPhi_DeltaT["UB", ]))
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

  # Panel strip labels: parsed Greek Phi(Delta[t])[ij] expressions, consistent with ggPhiPlot()'s legend labels (see Phi-ggplot.R);
  # facet_wrap() renders these via labeller = label_parsed.
  # When ShowDrift = TRUE, the panel's own (standardized) Drift_ij value is shown alongside it in the
  # same header box (rather than as a separate in-panel annotation), using the same ij subscript
  # convention as Phi(Delta[t])_ij, on its own line below Phi(Delta[t])_ij (via plotmath atop(),
  # since plotmath expressions do not honour/handle a literal "\n").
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

  # Row-based colour + reciprocal-pair-based linetype, matching ggPhiPlot()'s convention
  # (same colour for effects belonging to the same outcome variable/row; same linetype for Phi_ij/Phi_ji).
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
  # Axis labels (same style/expressions as ggPhiPlot(); see Phi-ggplot.R)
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

    # Plotmath expressions (needed here for the Greek Delta[t]) do not honour a literal "\n", so any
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
  # Plot
  ################################################################################################

  # (No longer closing all graphics devices here: that is not needed for a ggplot and it also closed the device that, e.g., Shiny or R Markdown draws in)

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
