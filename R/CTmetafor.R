#' Continuous-time meta-analysis on standardized lagged effects - a metafor-style interface
#'
#' Continuous-time meta-analysis (CTmeta) on standardized lagged effects (Phi) taking into account the various time-intervals used in the primary studies.
#'
#' It is set up to feel and behave like a \code{metafor} function. Concretely: (1) the
#' arguments that end up inside the underlying \code{metafor::rma.mv()}/\code{metafor::rma.uni()} call
#' (\code{method}, \code{random}, \code{struct}, \code{slab}) are top-level arguments here, so you can
#' change them directly, and any further \code{rma.mv}/\code{rma.uni} argument (e.g. \code{test},
#' \code{control}, \code{sparse}, \code{tdist}, \code{weighted}, ...) can be added or overridden via
#' \code{...}; and (2) the fitted \code{metafor} object(s) are kept, unmodified, in \code{$fit} on the
#' output, so \code{metafor} functions such as \code{funnel()}, \code{forest()}, \code{predict()} and
#' \code{confint()} can be applied directly to a \code{CTmetafor} object.
#'
#' There is also an interactive web application on my website to perform CTmeta:
#' \url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}.
#'
#' @param N Number of persons (panel data) or number of measurement occasions - 1 (time series data) used in the S primary studies. Matrix of size S times 1.
#' @param DeltaT The time intervals used in the S primary studies. Matrix of size S times 1. Note that all the time intervals should be on the same scale (e.g., two time-intervals of 60 minutes and 2 hours, should be either 60 and 120 or 1 and 2).
#' @param DeltaTStar The time interval (scalar) to which the standardized lagged effects matrix should be transformed to.
#' @param Phi Stacked matrix of size S*q times q or array with dimensions q times q times S of (un)standardized lagged effects matrices for all S primary studies in the meta-analysis; with q the number of variables (leading to an q times q lagged effects matrix in a single primary study). Note: In case primary studies report (lagged) correlation matrices, one can use the function 'TransPhi_Corr' to transform those to the corresponding standardized lagged effects matrices (see ?TransPhi_Corr).
#' @param SigmaVAR Stacked matrix of size S*q times q or array with dimensions q times q times S of residual covariance matrices of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#' @param Gamma Optional (either SigmaVAR or Gamma). Stacked matrix of size S*q times q or array with dimensions q times q times S of stationary covariance matrices, that is, the contemporaneous covariance matrices of the data sets.
#' Note that if Phi and Gamma are known, SigmaVAR can be calculated. Hence, only SigmaVAR or Gamma is needed as input (if only Gamma, then use 'Gamma = Gamma' or set SigmaVAR to NULL).
#' @param FEorRE Optional. Indicator (1 or 2) for a fixed-effect(s) (FEorRE = 1; default) or a random-effects (FEorRE = 2) model. It decides whether a \code{random} term is constructed for the pooling model at all, independently of \code{method} below.
#' @param BetweenLevel Optional. Only used if FEorRE = 2. A vector of length S indicating a higher-level grouping of the primary studies (e.g., because multiple studies used the same sample/cohort). If not NULL, a two-level random-effects meta-analysis is done, with \code{random = ~ 1 | BetweenLevel/Study}.
#' @param mods Optional (a metafor argument). An S x m matrix of m moderators to be included in the analysis. By default, mods = NULL. Note: unlike a bare call to rma.mv()/rma.uni(), CTmetafor always combines these moderators with the structural terms it needs internally (the overallPhi indicator in the multivariate case, and/or the DeltaT-group dummies) so that the pooled result can still be mapped back onto distinct standardized Phi elements. Notably, the standard formula syntax cannot be used here (e.g., 'mods = ~ mod1 + mod2' does not work).
#' @param method Optional (a metafor argument). By default (method = NULL), CTmetafor uses \code{method = "FE"} when FEorRE = 1 and \code{method = "ML"} when FEorRE = 2. Supply any other metafor \code{method} (e.g. \code{"REML"}, \code{"DL"}, \code{"PM"}, ...) to override this.
#' @param random Optional (a metafor argument). By default (random = NULL), CTmetafor builds the random-effects structure (if FEorRE = 2) as \code{random = ~ overallPhi | Study} (with \code{struct = "UN"}) when BetweenLevel is NULL, or \code{random = ~ 1 | BetweenLevel / Study} when BetweenLevel is not NULL / is supplied. Supply your own one-sided formula to override this outright - e.g. a completely different multilevel/multivariate structure. If your formula references BetweenLevel, also pass \code{BetweenLevel = ...} so CTmetafor can size/expand it correctly for you (otherwise it is looked up in your own calling environment, which is easy to get wrong). Supplying random switches the corresponding element-wise fits from \code{rma.uni} to \code{rma.mv} automatically, since only rma.mv understands random.
#' @param struct Optional (a metafor argument). Only used together with a random term. By default, struct = NULL results in \code{struct = "UN"} when there is no BetweenLevel, unset otherwise. Supply e.g. \code{struct = "CS"}, \code{struct = "HCS"}, \code{struct = "DIAG"}, ... to override.
#' @param slab Optional (a metafor argument). Labels for the outcomes. By default (slab = NULL), CTmetafor uses: "Study 1 Phi11", "Study 1 Phi12", ..., in the multivariate analysis, and metafor's own default (study number) in the per-element univariate analyses.
#' @param alpha Optional. The alpha level in determining the (1-alpha)*100\% confidence interval (CI). By default, alpha = 0.05; resulting in a 95\% CI.
#' @param PrintPlot Optional. Indicator (TRUE/FALSE or 1/0) for rendering a Phi-plot (TRUE or 1) or not (FALSE or 0). By default, PrintPlot = FALSE.
#' @param ... Optional, named only. Any further argument accepted by \code{metafor::rma.mv()} (multivariate analysis, or a per-element univariate analyses when \code{random} triggers rma.mv) or \code{metafor::rma.uni()} (per-element univariate analyses otherwise) - e.g. \code{test}, \code{control}, \code{sparse}, \code{tdist}, \code{weighted}, \code{level}, \code{digits}, or even \code{yi}/\code{V}/\code{mods}/\code{method}/\code{random}/\code{struct}/\code{slab} themselves for full manual control. These always win: they are applied last, after everything CTmetafor builds by default and after the top-level overrides above.
#'
#' @return The output comprises, among others, the overall vectorized transformed standardized lagged effects, their covariance matrix, and the corresponding elliptical/multivariate 95\% CI.
#' @author Rebecca M. Kuiper
#' Notably, \code{funnel()}, \code{forest()}, \code{predict()}, and \code{confint()} can be applied directly to a CTmetafor object; see examples.
#'
#' @importFrom fastDummies dummy_cols
#' @importFrom metafor rma.mv
#' @importFrom metafor rma.uni
#' @importFrom metafor funnel
#' @importFrom metafor forest
#' @importFrom stats predict
#' @importFrom stats confint
#' @importFrom utils modifyList
#' @export
#' @examples
#'
#' # library(CTmeta)
#'
#' ##################################################################################################
#' # Input needed in examples below with q=2 variables and S=3 primary studies
#' #
#' N <- matrix(c(643, 651, 473))
#' DeltaT <- matrix(c(2, 3, 1))
#' DeltaTStar <- 1
#' #
#' Phi <- myPhi
#' SigmaVAR <- mySigmaVAR
#' ##################################################################################################
#'
#'
#' ### 1. Performing CTmetafor ###
#'
#' ## Fixed effects (FE) model - without moderators ##
#'
#' CTma <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR)
#' CTma
#' summary(CTma)
#' #coef(CTma)
#' #vcov(CTma)
#'
#'
#' ## Random effects (RE) model - without moderators ##
#'
#' CTma <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR, FEorRE = 2)
#' #CTma
#' #summary(CTma)
#' CTma$tau2
#'
#' # Applying metafor functions directly to the output #
#' # (commented out here so that just running/checking these examples doesn't pop up plot windows;
#' # uncomment to try them)
#' #funnel(CTma)
#' #forest(CTma)                       # metafor's own per-row (per study x Phi-element) CIs
#' forest(CTma, elliptical_IC = TRUE) # CTmetafor's version using elliptical CIs instead of metafor's univariate CIs.
#' elliptical_IC_plot(CTma)           # CTmetafor's OWN overall pooled estimates + elliptical CI - so, not per study ad thus not a forest plot.
#' #predict(CTma)
#' #confint(CTma) # This is univariate and thus differs from the multivariate one of CTmeta
#' #
#' # The underlying rma.mv object is also available directly:
#' CTma$fit
#'
#'
#' ## Two-level RE model - without moderators ##
#'
#' BetweenLevel <- c(1, 1, 2) # Assuming the first two studies used the same sample/dataset
#'
#' CTma <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR, FEorRE = 2, BetweenLevel = BetweenLevel)
#' CTma
#' CTma$sigma2
#'
#'
#' ### Adding/overriding rma.mv arguments via '...' ###
#'
#' ## Add moderator (combined automatically with CTmetafor's own structure) ##
#'
#' # Moderator:
#' mods <- matrix(c(64, 65, 47)) # 1 moderator
#'
#' # FE model - with moderator #
#' CTma <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR, mods = mods)
#' CTma
#'
#'
#' # Moderators:
#' mods <- matrix(cbind(c(64,65,47), c(78,89,34)), ncol = 2) # 2 moderators
#' colnames(mods) <- c("Mod1", "Mod2") # two moderators, in each column one.
#'
#' # RE model - with (two) moderators #
#' CTma <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR, mods = mods, FEorRE = 2)
#' CTma
#' CTma$sigma2
#' #CTma$fit # metafor output
#'
#'
#' ## Override the random-effects structure and estimation method ##
#' ## (pass BetweenLevel too, so CTmetafor can size/expand it correctly for the formula) ##
#'
#' BetweenLevel <- c(1, 1, 2) # first two studies used the same sample/dataset
#'
#' # Two-level RE model - without moderators #
#' CTma <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR, FEorRE = 2, BetweenLevel = BetweenLevel,
#'                    random = ~ 1 | BetweenLevel / Study, method = "REML")
#' CTma
#' CTma$sigma2
#' #CTma$fit # metafor output
#'
#'
#' ## Pass an rma.mv-only argument straight through via '...' ##
#'
#' # RE model - without moderators #
#' CTma <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR, FEorRE = 2, test = "t")
#' # Notably, I favor model selection over null hypothesis testing;
#' # this is merely to show the possibilities.
#'
#'
#'
#' ## Examples for which the 'multivariate without dummies' analysis cannot be applied ##
#' ## By default, it will use another analysis ##
#'
#' # 'multivariate with dummy-variable' analysis #
#' # i.e., (multivariate) meta-analysis per unique time-interval group
#' # (Needs complex/negative eigenvalues in Phi
#' # PLUS a non-integer DeltaT*/DeltaT ratio for at least one such study)
#' PhiC <- matrix(c(0.2, 0.5, -0.5, 0.2), byrow = TRUE, ncol = 2) # Complex eigenvalues via an off-diagonal-dominant Phi
#' myPhi_C <- rbind(myPhi, PhiC, PhiC, PhiC)
#' mySigmaVAR2 <- rbind(mySigmaVAR, mySigmaVAR)
#' # DeltaT <- matrix(c(2, 3, 1)) # non-integer ratios
#' DeltaT2 <- rbind(DeltaT, DeltaT) # such that 2 studies per DeltaT
#' N2 <- rbind(N, N)
#' #
#' # FE model - without moderators #
#' CTma <- CTmetafor(N2, DeltaT2, DeltaTStar, myPhi_C, mySigmaVAR2)
#' CTma # Now, multivariate CTmeta analysis per DeltaT (and thus no transformation to DeltaTStar)
#'
#'
#' # 'per-element univariate without dummies' analysis #
#' # (needs a non-positive-definite per-study covariance matrix,
#' # which requires either N <= q or serious ill-conditioning).
#' Phi1 <- matrix(c(0.2508446, 0.02303906, 0.1263565, 0.49079432), byrow = TRUE, ncol = 2) # real eigenvalues
#' Phi2 <- matrix(c(0.30, 0.05, 0.15, 0.40), byrow = TRUE, ncol = 2)
#' Phi3 <- matrix(c(0.20, 0.15, 0.10, 0.45), byrow = TRUE, ncol = 2)
#' myPhi_NPD <- rbind(Phi1, Phi2, Phi3)
#' SigBad <- matrix(c(1, 0.9983856, 0.9983856, 1), 2, 2)  # ill-conditioned (near-collinearity) -> non-PD CovMx for study 1
#' SigOK  <- diag(2)
#' mySigmaVAR_NPD <- rbind(SigBad, SigOK, SigOK)
#' #
#' # FE model - without moderators #
#' CTma <- CTmetafor(N, DeltaT, DeltaTStar, myPhi_NPD, mySigmaVAR_NPD)
#' CTma # Now, univariate CTmeta analysis (with transformation to DeltaTStar)
#'
#'
#' # 'per-element univariate with dummies' analysis #
#' Phi1 <- matrix(c(0.2508446, 0.02303906, 0.1263565, 0.49079432), byrow = TRUE, ncol = 2) # real eigenvalues
#' Phi2 <- matrix(c(0.30, 0.05, 0.15, 0.40), byrow = TRUE, ncol = 2)
#' Phi3 <- matrix(c(0.20, 0.15, 0.10, 0.45), byrow = TRUE, ncol = 2)
#' PhiC <- matrix(c(0.2, 0.5, -0.5, 0.2), byrow = TRUE, ncol = 2) # Complex eigenvalues via an off-diagonal-dominant Phi
#' myPhi_CNPD <- rbind(Phi1, Phi2, Phi3, PhiC)
#' mySigmaVAR_CNPD <- rbind(diag(2), diag(2), diag(2), diag(2))
#' DeltaT_CNPD <- rbind(DeltaT, matrix(2)) # study 4: ratio = DeltaTStar/DeltaT = 1/2 = 0.5 (non-integer) -> (in code) Trans = 0
#' N_CNPD <- rbind(N, matrix(1)) # study 4: N = 1 <= q = 2 -> non-positive-definite CovMx -> (in code) Multivar = 0
#' #
#' # RE model - without moderators #
#' # (FE is not possible here -> FE model has no tau^2 to keep the pooling weight finite)
#' CTma <- CTmetafor(N_CNPD, DeltaT_CNPD, DeltaTStar, myPhi_CNPD, mySigmaVAR_CNPD, FEorRE = 2)
#' CTma # Now, univariate CTmeta analysis per DeltaT (and thus no transformation to DeltaTStar)
#'
#'
#'
#' ### 2. Make (customized) Phi-plot of resulting overall Phi ###
#'
#' ## default Phi-plot ##
#'
#' CTma <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR, PrintPlot = TRUE)
#' CTma$PhiPlot
#'
#'
#' ## Customized Phi-plot ##
#'
#' out_CTmetafor <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR)
#' overallPhi <- out_CTmetafor$Overall_standPhi
#' Title <- as.list(expression(paste0(Phi(Delta[t]), " plot:"),
#'    "How do the overall lagged parameters vary as a function of the time-interval"))
#' PhiPlot(DeltaTStar, overallPhi, Min = 0, Max = 40, Step = 0.5, Title = Title)
#' # or
#' ggPhiPlot <- ggPhiPlot(DeltaTStar, overallPhi, Min = 0, Max = 40, Step = 0.5, Title = Title)
#' ggPhiPlot$PhiPlot
#'
#'
#'
#' ### 3. Evaluate dominance of (absolute values of) cross-lagged effects ###
#'
#' if (!require("restriktor")) install.packages("restriktor") # Use restriktor package for function goric().
#'                                                            # Authors of goric(): Vanbrabant and Kuiper.
#' library(restriktor)
#'
#' out_CTmetafor <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR)
#' H1 <- "abs(overallPhi12) < abs(overallPhi21)"
#' goric(out_CTmetafor, hypotheses = list(H1)
#'      #type = "gorica",          # default (if CTmeta(for) object)
#'      #comparison = "complement" # default in case of one order-restricted / informative hypothesis
#' )
#'
#' # For a hypothesis regarding more elements of Phi
#' out_CTmetafor <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR)
#' H1 <- "abs(overallPhi12) < abs(overallPhi21); abs(overallPhi11) < abs(overallPhi22)"
#' goric(out_CTmetafor, hypotheses = list(H1))
#'
#'
#'
#' ### 4. What if primary studies report a (lagged) correlation matrix ###
#'
#' ## Using TransPhi_Corr ##
#' # (to obtain the CLPM estimates, for a specific time-interval)
#' # There are more/other options...
#'
#' q <- 2 # Number of variables
#' # each measured twice (i.e., there are 2 waves)
#' corr_YXYX <- matrix(c(1.00, 0.40, 0.63, 0.34,
#'                       0.40, 1.00, 0.31, 0.63,
#'                       0.63, 0.31, 1.00, 0.41,
#'                       0.34, 0.63, 0.41, 1.00), byrow = T, ncol = 2*q)
#' N <- matrix(c(643, 651, 473))
#' DeltaT <- matrix(c(2, 3, 1))
#' DeltaTStar <- 1
#' #
#' # Create input:
#' out_1 <- TransPhi_Corr(DeltaTStar = DeltaT[1], DeltaT = 1, N = N[1], corr_YXYX = corr_YXYX)
#' Phi_1 <- out_1$standPhi_DeltaTStar # CLPM estimates as if the time interval was DeltaTStar
#' SigmaVAR_1 <- out_1$standSigmaVAR_DeltaTStar
#' out_2 <- TransPhi_Corr(DeltaTStar = DeltaT[2], DeltaT = 1, N = N[2], corr_YXYX = corr_YXYX)
#' Phi_2 <- out_2$standPhi_DeltaTStar
#' SigmaVAR_2 <- out_2$standSigmaVAR_DeltaTStar
#' out_3 <- TransPhi_Corr(DeltaTStar = DeltaT[3], DeltaT = 1, N = N[3], corr_YXYX = corr_YXYX)
#' Phi_3 <- out_3$standPhi_DeltaTStar
#' SigmaVAR_3 <- out_3$standSigmaVAR_DeltaTStar
#' #
#' Phi <- rbind(Phi_1, Phi_2, Phi_3) # This, returns a stacked matrix of size S q times q.
#' SigmaVAR <- rbind(SigmaVAR_1, SigmaVAR_2, SigmaVAR_3)
#' #
#' out_CTmetafor <- CTmetafor(N, DeltaT, DeltaTStar, Phi, SigmaVAR)
#' #out_CTmetafor
#' out_CTmetafor$Overall_standPhi
#'
#'

CTmetafor <- function(N, DeltaT, DeltaTStar, Phi, SigmaVAR = NULL, Gamma = NULL,
                       FEorRE = 1, BetweenLevel = NULL,
                       mods = NULL,
                       method = NULL, random = NULL, struct = NULL, slab = NULL,
                       alpha = 0.05, PrintPlot = FALSE, ...) {

  extraArgs <- list(...)
  if (length(extraArgs) && (is.null(names(extraArgs)) || any(names(extraArgs) == ""))) {
    stop("ERROR: All (extra) arguments in ... must be named.", call. = FALSE)
  }

  S <- length(N)
  # Check
  if (S != length(DeltaT)) {
    ErrorMessage <- (paste0("The length of the arguments N and DeltaT are not the same, while they should both equate to S, the number of primary studies included in the meta-analysis.
                Notably, the length of N is ", S, " and the length of DeltaT is ", length(DeltaT)))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  #
  # Make sure N and DeltaT are matrices
  if (length(dim(N)) < 2) {
    N <- matrix(N, nrow = S, ncol = 1)
  }
  if (length(dim(DeltaT)) < 2) {
    DeltaT <- matrix(DeltaT, nrow = S, ncol = 1)
  }
  #
  if (length(dim(N)) == 2) {
    if (dim(N)[1] == 1 & dim(N)[2] != 1) {
      N <- matrix(N, nrow = S, ncol = 1)
    }
    if (dim(N)[1] != 1 & dim(N)[2] != 1) {
      ErrorMessage <- (paste0("The argument N should be a S x 1 matrix or an S-vector, with S = ", S, ". Currently, it is of size ", dim(N)[1], " x ", dim(N)[2], "."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  }
  if (length(dim(DeltaT)) == 2) {
    if (dim(DeltaT)[1] == 1 & dim(DeltaT)[2] != 1) {
      DeltaT <- matrix(DeltaT, nrow = S, ncol = 1)
    }
    if (dim(DeltaT)[1] != 1 & dim(DeltaT)[2] != 1) {
      ErrorMessage <- (paste0("The argument DeltaT should be a S x 1 matrix or an S-vector, with S = ", S, ". Currently, it is of size ", dim(DeltaT)[1], " x ", dim(DeltaT)[2], "."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  }
  #
  if (length(dim(N)) > 3) {
    ErrorMessage <- cat(cat(paste0("The argument N should be a S x 1 matrix or an S-vector, with S = ", S, ". Currently, it is of size ")), dim(N))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if (length(dim(DeltaT)) > 3) {
    ErrorMessage <- cat(cat(paste0("The argument N should be a S x 1 matrix or an S-vector, with S = ", S, ". Currently, it is of size ")), dim(DeltaT))
    return(ErrorMessage)
    stop(ErrorMessage)
  }

  # Check DeltaTStar
  if (length(DeltaTStar) != 1) {
    ErrorMessage <- cat(cat(paste0("The argument DeltaTStar should be a scalar, that is, one number, that is, a vector with one element. If you want to inspect multiple DeltaTStar values, you should do the analysis for each value seperately. Notably, currently, DeltaTStar = ")), DeltaTStar)
    return(ErrorMessage)
    stop(ErrorMessage)
  }

  # Check other arguments
  #
  if (length(alpha) != 1) {
    ErrorMessage <- cat(cat(paste0("The argument alpha should be a scalar, that is, one number, that is, a vector with one element. Currently, alpha = ")), alpha)
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  #
  if (FEorRE != 1 & FEorRE != 2) {
    ErrorMessage <- cat(cat(paste0("The argument FEorRE should be 1 or 2; not ")), FEorRE)
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if (FEorRE == 2 & !is.null(BetweenLevel)) {
    if (length(BetweenLevel) != S) {
      ErrorMessage <- (paste0("The argument BetweenLevel should be a S vector or S x 1 matrix.
                   Thus, the number of elements in BetweenLevel should equal S = ", S, " not ", length(BetweenLevel), "."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  }
  #
  if (!is.logical(PrintPlot) & PrintPlot != FALSE & PrintPlot != TRUE) {
    ErrorMessage <- cat(cat(paste0("The argument 'PrintPlot' should be T(RUE) or F(ALSE); or 1 or 0; not ")), PrintPlot)
    return(ErrorMessage)
    stop(ErrorMessage)
  }


  # Check on Phi
  if (length(Phi) == 1) {
    ErrorMessage <- (paste0("The argument Phi should not consist of one element: a meta-analysis on one single element is not meaningfull. Notably, it should be a stacked matrix of size S*q times q or array with dimensions q times q times S, with S = ", S, " the number of primary studies."))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  #
  if (is.null(dim(Phi))) {
    if (!is.null(length(Phi))) {
      ErrorMessage <- (paste0("The argument Phi is not a stacked matrix of size S*q times q or array with dimensions q times q times S, with S = ", S, ". Currently, it is a vector with ", length(Phi), "elements."))
      return(ErrorMessage)
      stop(ErrorMessage)
    } else {
      ErrorMessage <- (paste0("The argument Phi is not found: The lagged effects matrix Phi is unknown, but should be part of the input."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  }

  if (length(Phi) == S) {
    q <- 1
  } else {
    q <- dim(Phi)[2]
  }

  if (!is.null(mods)) {
    if (dim(mods)[1] != S) {
      ErrorMessage <- (paste0("The argument mods should be a S times m matrix, with m the number of moderators to be included in the model.
                   Thus, the number of rows of mods should equal S = ", S, " not ", dim(mods)[1], "."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  }
  Moderators <- as.numeric(!is.null(mods))

  # Phi
  if (length(dim(Phi)) < 2) {
    ErrorMessage <- (paste0("The lagged effects matrix Phi should be an S*q times q matrix or a q times q times S array, with S = ", S, " and q = ", q))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if (length(dim(Phi)) == 2) {
    Phi_studies <- array(data = NA, dim = c(q, q, S))
    teller <- 0
    for (s in 1:S) {
      Phi_studies[1:q, 1:q, s] <- matrix(t(Phi)[(teller + 1):(teller + q * q)], byrow = T, ncol = q * q)
      Phi_studies[1:q, 1:q, s] <- t(Phi_studies[1:q, 1:q, s])
      teller <- teller + q * q
    }
    Phi <- Phi_studies
  } else if (length(dim(Phi)) > 3) {
    ErrorMessage <- (paste0("The lagged effects matrix Phi should be an S*q times q matrix or a q times q times S array, with S = ", S, " and q = ", q, ". Currently, it is of size ", dim(Phi)))
    return(ErrorMessage)
    stop(ErrorMessage)
  }

  if (is.null(SigmaVAR) & is.null(Gamma)) { # Both SigmaVAR and Gamma unknown
    ErrorMessage <- (paste0("The arguments SigmaVAR and Gamma are not found: Both SigmaVAR and Gamma are unknown; either one (or both) should be part of the input. In case of first matrix, specify 'SigmaVAR = SigmaVAR'."))
    return(ErrorMessage)
    stop(ErrorMessage)
  } else if (is.null(Gamma)) { # Gamma unknown, calculate Gamma from SigmaVAR and Phi

    if (length(SigmaVAR) == 1) {
      ErrorMessage <- (paste0("The argument SigmaVAR should not consist of one element. Notably, it should be a stacked matrix of size S*q times q or array with dimensions q times q times S, with S = ", S, " the number of primary studies and q = ", q, " the number of variables."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }

    if (length(dim(SigmaVAR)) < 2) {
      ErrorMessage <- (paste0("The residual covariance matrix SigmaVAR should be an S*q times q matrix or a q times q times S array, with S = ", S, " and q = ", q))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    if (length(dim(SigmaVAR)) == 2) {
      SigmaVAR_studies <- array(data = NA, dim = c(q, q, S))
      teller <- 0
      for (s in 1:S) {
        SigmaVAR_studies[1:q, 1:q, s] <- SigmaVAR[(teller + 1):(teller + q), 1:q]
        teller <- teller + q
      }
      SigmaVAR <- SigmaVAR_studies
    } else if (length(dim(SigmaVAR)) > 3) {
      ErrorMessage <- (paste0("The residual covariance matrix SigmaVAR should be an S*q times q matrix or a q times q times S array, with S = ", S, " and q = ", q, ". Currently, it is of size ", dim(SigmaVAR)))
      return(ErrorMessage)
      stop(ErrorMessage)
    }

    Gamma_studies <- array(data = NA, dim = c(q, q, S))
    for (s in 1:S) {
      Gamma_studies[1:q, 1:q, s] <- Gamma.fromVAR(Phi[1:q, 1:q, s], SigmaVAR[1:q, 1:q, s])
    }
    Gamma <- Gamma_studies

  } else if (is.null(SigmaVAR)) { # SigmaVAR unknown, calculate SigmaVAR from Gamma and Phi

    if (length(Gamma) == 1) {
      ErrorMessage <- (paste0("The argument Gamma should not consist of one element. Notably, it should be a stacked matrix of size S*q times q or array with dimensions q times q times S, with S = ", S, " the number of primary studies and q = ", q, " the number of variables."))
      stop(ErrorMessage)
    }

    if (length(dim(Gamma)) < 2) {
      ErrorMessage <- (paste0("The covariance matrix Gamma should be an S*q times q matrix or a q times q times S array, with S = ", S, " and q = ", q))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    if (length(dim(Gamma)) == 2) {
      Gamma_studies <- array(data = NA, dim = c(q, q, S))
      teller <- 0
      for (s in 1:S) {
        Gamma_studies[1:q, 1:q, s] <- Gamma[(teller + 1):(teller + q), 1:q]
        teller <- teller + q
      }
      Gamma <- Gamma_studies
    } else if (length(dim(Gamma)) > 3) {
      ErrorMessage <- (paste0("The covariance matrix Gamma should be an S*q times q matrix or a q times q times S array, with S = ", S, " and q = ", q, ". Currently, it is of size ", dim(Gamma)))
      return(ErrorMessage)
      stop(ErrorMessage)
    }

    SigmaVAR_studies <- array(data = NA, dim = c(q, q, S))
    for (s in 1:S) {
      Gam <- Gamma[1:q, 1:q, s]
      Ph <- Phi[1:q, 1:q, s]
      SigmaVAR_studies[1:q, 1:q, s] <- Gam - Ph %*% Gam %*% t(Ph)
    }
    SigmaVAR <- SigmaVAR_studies

  } else { # Both SigmaVAR and Gamma known

    if (length(SigmaVAR) == 1) {
      ErrorMessage <- (paste0("The argument SigmaVAR should not consist of one element. It should be a stacked matrix of size S*q times q or array with dimensions q times q times S, with S = ", S, " the number of primary studies and q = ", q, " the number of variables."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    if (length(Gamma) == 1) {
      ErrorMessage <- (paste0("The argument Gamma should not consist of one element. It should be a stacked matrix of size S*q times q or array with dimensions q times q times S, with S = ", S, " the number of primary studies and q = ", q, " the number of variables."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }

    if (length(dim(SigmaVAR)) < 2) {
      ErrorMessage <- (paste0("The residual covariance matrix SigmaVAR should be an S*q times q matrix or a q times q times S array, with S = ", S, " and q = ", q))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    if (length(dim(SigmaVAR)) == 2) {
      SigmaVAR_studies <- array(data = NA, dim = c(q, q, S))
      teller <- 0
      for (s in 1:S) {
        SigmaVAR_studies[1:q, 1:q, s] <- SigmaVAR[(teller + 1):(teller + q), 1:q]
        teller <- teller + q
      }
      SigmaVAR <- SigmaVAR_studies
    } else if (length(dim(SigmaVAR)) > 3) {
      ErrorMessage <- (paste0("The residual covariance matrix SigmaVAR should be an S*q times q matrix or a q times q times S array, with S = ", S, " and q = ", q, ". Currently, it is of size ", dim(SigmaVAR)))
      return(ErrorMessage)
      stop(ErrorMessage)
    }

    if (length(dim(Gamma)) < 2) {
      ErrorMessage <- (paste0("The covariance matrix Gamma should be an S*q times q matrix or a q times q times S array, with S = ", S, " and q = ", q))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    if (length(dim(Gamma)) == 2) {
      Gamma_studies <- array(data = NA, dim = c(q, q, S))
      teller <- 0
      for (s in 1:S) {
        Gamma_studies[1:q, 1:q, s] <- Gamma[(teller + 1):(teller + q), 1:q]
        teller <- teller + q
      }
      Gamma <- Gamma_studies
    } else if (length(dim(Gamma)) > 3) {
      ErrorMessage <- (paste0("The covariance matrix Gamma should be an S*q times q matrix or a q times q times S array, with S = ", S, " and q = ", q, ". Currently, it is of size ", dim(Gamma)))
      return(ErrorMessage)
      stop(ErrorMessage)
    }

  }


  # Start with multivariate meta-an (GLS) on transformed variables
  Multivar <- 1
  Trans <- 1
  #
  StudiesComplexEV <- NULL
  StudiesNegEV <- NULL
  StudiesRepeatedEV <- NULL
  #
  StudiesCovMxNotPosDef <- NULL
  #
  vecStandPhi <- array(data = NA, dim = c(q * q, S))
  CovMxPhi <- array(data = NA, dim = c(q * q, q * q, S))
  #
  # Studies where Phi has complex eigenvalues, repeated eigenvalues, or at least one negative eigenvalue
  messageTrans <- "All eigenvalues are positive and real. Hence, the Phi's are transformed to Phi(DeltaT*) to account for the time-interval dependency and standardized (to make comparison of effects meaningful)."
  for (s in 1:S) {
    EV <- eigen(Phi[, , s])$values
    if (any(is.complex(EV))) { StudiesComplexEV <- c(StudiesComplexEV, s) }
    if (any(Re(EV) < 0)) { StudiesNegEV <- c(StudiesNegEV, s) }
    # Repeated (diagonalizable) eigenvalues are a SEPARATE reason the drift matrix belonging to
    # this study's Phi is not unique -- see HelpFile_Check_RepeatedEV.R. This is about eigenvalues
    # that coincide EXACTLY (same real part AND same imaginary part); merely sharing a real part
    # (i.e., a different oscillation frequency) does NOT create this extra ambiguity, so it is not
    # flagged here.
    if (Check_RepeatedEV(Phi[, , s])$HasRepeatedEV) { StudiesRepeatedEV <- c(StudiesRepeatedEV, s) }
  }
  ratioDeltaT <- DeltaTStar / DeltaT
  if (!is.null(StudiesComplexEV) | !is.null(StudiesNegEV) | !is.null(StudiesRepeatedEV)) {
    messageTrans <- "Some studies have eigenvalues of Phi that are complex, negative, and/or repeated, but for those studies the ratio DeltaT*/DeltaT is integer. Therefore, the Phi's are transformed to Phi(DeltaT*) to account for the time-interval dependency."
    # Note for the next code: An INTEGER DeltaT*/DeltaT ratio is the SAFE case;
    # a NON-integer ratio is the genuinely ambiguous one
    # (arbitrary principal-branch choice when raising a possibly-complex eigenvalue matrix to a
    # non-integer power) -- and, independently, a REPEATED (diagonalizable) eigenvalue means there
    # are multiple valid drift matrices belonging to this Phi to begin with (though there remains
    # just one Phi corresponding to those drift matrices), which likewise give different
    # Phi(DeltaT*) for a non-integer ratio.
    Reasons <- NULL
    if (any((ratioDeltaT[StudiesComplexEV] %% 1) != 0)) {
      Trans <- 0
      Reasons <- c(Reasons, "complex")
    }
    if (any((ratioDeltaT[StudiesNegEV] %% 1) != 0)) {
      Trans <- 0
      Reasons <- c(Reasons, "negative")
    }
    if (any((ratioDeltaT[StudiesRepeatedEV] %% 1) != 0)) {
      Trans <- 0
      Reasons <- c(Reasons, "repeated")
    }
    if (!is.null(Reasons)) {
      ReasonsTxt <- if (length(Reasons) == 1) {
        Reasons
      } else {
        paste(paste(Reasons[-length(Reasons)], collapse = ", "), "and/or", Reasons[length(Reasons)])
      }
      messageTrans <- paste0("There is at least one study for which the eigenvalues of Phi are ", ReasonsTxt, " and for which the ratio DeltaT*/DeltaT is not integer. Therefore, dummy variables are used to account for the time-interval dependency.")
    }
  }
  #
  messageMultivar <- "For each study, the covariance matrix is positive definite. Hence, a multivariate approach is used."
  if (Trans == 1) {
    messagePhi <- matrix(NA, ncol = 1, nrow = S)
    for (s in 1:S) {
      out <- StandTransPhi(DeltaTStar, DeltaT[s], N[s], Phi[, , s], Gamma = Gamma[, , s], SigmaVAR = SigmaVAR[, , s])
      vecStandPhi[, s] <- out$vecStandPhi_DeltaTStar
      CovMxPhi[, , s] <- out$CovMx_vecStandPhi_DeltaTStar
      messagePhi[s] <- out$warning
      if (any(eigen(CovMxPhi[, , s])$val < 0)) {
        StudiesCovMxNotPosDef <- c(StudiesCovMxNotPosDef, s)
        Multivar <- 0
      }
    }
    if (!is.null(StudiesCovMxNotPosDef)) {
      messageMultivar <- "There is at least one study for which the covariance matrix is not positive definite. Therefore, a univariate approach is used."
    }
  }
  #
  if (Trans == 0) { # then we cannot transform all the Phi's (uniquely), so use dummy method
    for (s in 1:S) {
      out <- StandPhi(N[s], Phi[, , s], Gamma[, , s], SigmaVAR[, , s])
      vecStandPhi[, s] <- out$vecStandPhi_DeltaT
      CovMxPhi[, , s] <- out$CovMx_vecStandPhi_DeltaT
      if (any(eigen(CovMxPhi[, , s])$val < 0)) {
        StudiesCovMxNotPosDef <- c(StudiesCovMxNotPosDef, s)
        Multivar <- 0
      }
      if (!is.null(StudiesCovMxNotPosDef)) {
        messageMultivar <- "There is at least one study for which the covariance matrix is not positive definite. Therefore, a univariate approach is used."
      }
    }
    if (Multivar == 0) {
      TI <- DeltaT
    } else {
      TI <- matrix(rep(as.matrix(DeltaT), each = q * q), ncol = dim(DeltaT)[2])
    }
    G <- length(unique(TI))
    D <- dummy_cols(TI)
    if (dim(D)[2] > G) {
      D <- D[, -1]
    }
    D. <- as.matrix(D)
    #D. <- D.[,order(unique(TI))] # not needed - actually masses up order
    if(G > 1){
      colnames(D.) <- unique(TI)[order(unique(TI))]
    }
  }
  #
  if (Multivar == 0) { # if not multivar, then we need only the variances and the original moderators and grouping variables
    varPhi <- apply(CovMxPhi, 3, diag) # Gives q times S matrix
    if (Moderators == 1) {
      Mod. <- mods
    }
    # Each per-element fit below pools over the S studies directly (unlike the multivariate
    # branches, there is no q*q-fold expansion), so a plain 1:S grouping variable is what a
    # user-supplied 'random' (or BetweenLevel) needs to reference.
    Study <- matrix(1:S, ncol = 1)
  } else { # if multivar, then we need to add an overallPhi variable and 'copy' the moderators and grouping variables
    sub <- NULL
    for (i in 1:q) {
      sub <- c(sub, paste0(i, 1:q, sep = ""))
    }
    overallPhi <- rep(sub, S)
    #
    Label_S <- paste0("Study ", rep(1:S, each = q * q))
    Label_Phi <- paste0(Label_S, " Phi", overallPhi)
    #
    if (Moderators == 1) {
      Mod. <- matrix(rep(as.matrix(mods), each = q * q), ncol = dim(mods)[2])
      colnames(Mod.) <- colnames(mods)
    }
    #
    if (FEorRE == 2) {
      if (Multivar == 1) {
        Study <- matrix(rep(1:S, each = q * q), ncol = 1)
        if (!is.null(BetweenLevel)) {
          BetweenLevel <- rep(BetweenLevel, each = q * q)
        }
      } else {
        Study <- matrix(rep(1:S), ncol = 1)
      }
    }
  }
  #
  # Meta-analysis
  CovMx <- array(0, dim = c(S * q * q, S * q * q))
  for (s in 1:S) {
    CovMx[((s - 1) * q^2 + 1):(s * q^2), ((s - 1) * q^2 + 1):(s * q^2)] <- CovMxPhi[, , s]
  }
  #
  fit <- NULL # will hold the fitted metafor object(s); see $fit in the returned list
  #
  # Multivar and Trans
  if (Multivar == 1 & Trans == 1) {

    vecVecStandPhi <- as.vector(vecStandPhi)

    if (FEorRE == 2) { # RE
      modsFormula <- if (Moderators == 1) ~ overallPhi + overallPhi:Mod. - 1 else ~ overallPhi - 1
      if (is.null(BetweenLevel)) {
        randomFormula <- ~ overallPhi | Study
        structDefault <- "UN" # with struct = "UN", the random effects are allowed to have different variances for each overallPhi and are allowed to be correlated
      } else {
        randomFormula <- ~ 1 | BetweenLevel / Study
        structDefault <- NULL
      }
      methodDefault <- "ML"
    } else { # FE
      modsFormula <- if (Moderators == 1) ~ overallPhi - 1 + overallPhi:Mod. else ~ overallPhi - 1
      randomFormula <- NULL
      structDefault <- NULL
      methodDefault <- "FE"
    }

    dataList <- list(overallPhi = overallPhi, Study = if (exists("Study")) Study else NULL,
                      BetweenLevel = if (!is.null(BetweenLevel)) BetweenLevel else NULL)
    if (Moderators == 1) dataList$Mod. <- Mod.
    dataList <- dataList[!vapply(dataList, is.null, logical(1))]

    metaan <- .CTmetafor_fit(useMV = TRUE, yi = vecVecStandPhi, V = CovMx,
                              modsFormula = modsFormula, randomFormula = randomFormula,
                              structDefault = structDefault, slabDefault = Label_Phi,
                              methodDefault = methodDefault,
                              method = method, random = random, struct = struct, slab = slab,
                              dataList = dataList, extraArgs = extraArgs)
    fit <- metaan
    tau2_metaan_MV <- if (FEorRE == 2) metaan$tau2 else NA
    sigma2_metaan_MV <- if (FEorRE == 2) metaan$sigma2 else NA

    Phi_metaan_MV <- coef(metaan)[1:q^2]
    CovMxPhi_metaan <- metaan$vb[1:q^2, 1:q^2]
    # elliptical 95%CI
    # Determine the elliptical/multivariate (1-alpha)*100% CI for each element of the overall Phi.
    # This is the EXACT projection of the confidence ellipsoid {x : (x-mu)'CovMx^-1(x-mu) <= Chi2}
    # onto each coordinate, mu_k +/- sqrt(Chi2 * CovMx_kk); see the identical fix (and its
    # rationale) in StandPhi() / Calc CovMx stand Phi.r (replaces the old eigen(CovMx)-based vertex
    # construction, which under-covers and is numerically unstable for a Kronecker-structured CovMx).
    vecPhi_metaan <- Phi_metaan_MV
    CovMx_metaan <- CovMxPhi_metaan
    Chi2 <- qchisq(p = alpha, df = (q * q), lower.tail = FALSE)
    CovMx_diag <- diag(CovMx_metaan)
    if (any(CovMx_diag < 0)) {
      message("Some of the diagonal entries of the covariance matrix of the overall Phi are negative (a numerical artifact of a near-singular covariance matrix). \n",
              "The corresponding confidence interval(s), in $LB_elliptical_CI and $UB_elliptical_CI, are NA.")
      which_neg <- which(CovMx_diag < 0)
      CovMx_diag[which_neg] <- NA
    }
    halfwidth <- sqrt(Chi2 * CovMx_diag)
    minPhi <- vecPhi_metaan - halfwidth
    maxPhi <- vecPhi_metaan + halfwidth
    multiCI <- rbind(minPhi, maxPhi)
    rownames(multiCI) <- c("LB", "UB")
    sub <- NULL
    for (i in 1:q) {
      sub <- c(sub, paste0("overallPhi", i, 1:q, sep = ""))
    }
    colnames(multiCI) <- sub
    vecPhi <- Phi_metaan_MV

  # Multivar and Dummies
  } else if (Multivar == 1 & Trans == 0) {

    vecVecStandPhi <- as.vector(vecStandPhi)

    if (FEorRE == 2) { # RE
      if (G > 1) {
        modsFormula <- if (Moderators == 1) ~ -1 + overallPhi:D. + overallPhi:Mod. else ~ -1 + overallPhi:D.
      } else { # G = 1, no use for dummies (only one group)
        modsFormula <- if (Moderators == 1) ~ overallPhi - 1 + overallPhi:Mod. else ~ overallPhi - 1
      }
      if (is.null(BetweenLevel)) {
        randomFormula <- ~ overallPhi | Study
        structDefault <- "UN"
      } else {
        randomFormula <- ~ 1 | BetweenLevel / Study
        structDefault <- NULL
      }
      methodDefault <- "ML"
    } else { # FE
      if (G > 1) {
        modsFormula <- if (Moderators == 1) ~ -1 + overallPhi:D. + overallPhi:Mod. else ~ -1 + overallPhi:D.
      } else {
        modsFormula <- if (Moderators == 1) ~ overallPhi - 1 + overallPhi:Mod. else ~ overallPhi - 1
      }
      randomFormula <- NULL
      structDefault <- NULL
      methodDefault <- "FE"
    }

    dataList <- list(overallPhi = overallPhi, D. = D., Study = if (exists("Study")) Study else NULL,
                      BetweenLevel = if (!is.null(BetweenLevel)) BetweenLevel else NULL)
    if (Moderators == 1) dataList$Mod. <- Mod.
    dataList <- dataList[!vapply(dataList, is.null, logical(1))]

    metaan <- .CTmetafor_fit(useMV = TRUE, yi = vecVecStandPhi, V = CovMx,
                              modsFormula = modsFormula, randomFormula = randomFormula,
                              structDefault = structDefault, slabDefault = Label_Phi,
                              methodDefault = methodDefault,
                              method = method, random = random, struct = struct, slab = slab,
                              dataList = dataList, extraArgs = extraArgs)
    fit <- metaan
    tau2_metaan_MV <- if (FEorRE == 2) metaan$tau2 else NA
    sigma2_metaan_MV <- if (FEorRE == 2) metaan$sigma2 else NA

    Phi_metaan_MV <- matrix(coef(metaan), length(unique(TI)), q^2, byrow = T)
    CovMxPhi_metaan <- metaan$vb
    # elliptical 95%CI, per unique time interval
    minPhi <- matrix(NA, length(unique(TI)), q^2)
    maxPhi <- matrix(NA, length(unique(TI)), q^2)
    sub <- NULL
    for (i in 1:q) {
      sub <- c(sub, paste0("overallPhi", i, 1:q, sep = ""))
    }
    dimnames(minPhi) <- dimnames(maxPhi) <- list(paste0("DeltaT=", unique(TI)[order(unique(TI))]), sub)
    tellerCovMx <- 1
    for (i in 1:length(unique(TI))) {
      vecPhi_metaan <- Phi_metaan_MV[i, ]
      CovMx_metaan <- CovMxPhi_metaan[tellerCovMx:(tellerCovMx + 3), tellerCovMx:(tellerCovMx + 3)]
      tellerCovMx <- tellerCovMx + 4
      # Elliptical/multivariate (1-alpha)*100% CI: exact projection of the confidence ellipsoid onto
      # each coordinate, mu_k +/- sqrt(Chi2 * CovMx_kk); see StandPhi() / Calc CovMx stand Phi.r for
      # the fix's full rationale (replaces the old eigen(CovMx)-based vertex construction).
      Chi2 <- qchisq(p = alpha, df = (q * q), lower.tail = FALSE)
      CovMx_diag <- diag(CovMx_metaan)
      if (any(CovMx_diag < 0)) {
        which_neg <- which(CovMx_diag < 0)
        CovMx_diag[which_neg] <- NA
      }
      halfwidth <- sqrt(Chi2 * CovMx_diag) # NA propagates automatically for any negative entry above
      minPhi[i, ] <- vecPhi_metaan - halfwidth
      maxPhi[i, ] <- vecPhi_metaan + halfwidth
    }
    vecPhi <- Phi_metaan_MV

  # Univar and Trans
  } else if (Multivar == 0 & Trans == 1) {

    Phi_metaan <- array(data = NA, dim = c(q, q))
    sePhi_metaan <- array(data = NA, dim = c(q, q))
    minPhi <- array(data = NA, dim = c(q, q))
    maxPhi <- array(data = NA, dim = c(q, q))
    tau2_metaan <- array(data = NA, dim = c(q, q))
    sigma2_metaan <- array(data = NA, dim = c(q, q))
    QEp_metaan <- array(data = NA, dim = c(q, q))
    QMp_metaan <- array(data = NA, dim = c(q, q))
    summaryMetaAnalysis_jk <- list()
    fit_jk <- list()
    useMV_elt <- !is.null(random) || (FEorRE == 2 && !is.null(BetweenLevel))
    randomFormula <- if (FEorRE == 2 && !is.null(BetweenLevel)) ~ 1 | BetweenLevel / Study else NULL
    modsFormula <- if (Moderators == 1) Mod. else NULL
    methodDefault <- if (FEorRE == 2) "ML" else "FE"
    dataList <- list(Study = Study, BetweenLevel = if (!is.null(BetweenLevel)) BetweenLevel else NULL)
    dataList <- dataList[!vapply(dataList, is.null, logical(1))]
    for (teller in 1:(q^2)) { # Do meta-analysis (over S studies) for each of the q*q SLEs
      j <- (teller + q - 1) %/% q
      k <- teller - (j - 1) * q
      Phi_jk <- vecStandPhi[teller, ]
      var <- varPhi[teller, ]

      metaan <- .CTmetafor_fit(useMV = useMV_elt, yi = Phi_jk,
                                V = if (useMV_elt) diag(var) else NULL,
                                vi = if (!useMV_elt) var else NULL,
                                modsFormula = modsFormula, randomFormula = randomFormula,
                                structDefault = NULL, slabDefault = NULL, methodDefault = methodDefault,
                                method = method, random = random, struct = struct, slab = slab,
                                dataList = dataList, extraArgs = extraArgs)

      if (FEorRE == 2) tau2_metaan[j, k] <- metaan$tau2
      if (FEorRE == 2) {
        L_sigma2 <- length(metaan$sigma2)
        if (L_sigma2 > 0) {
          if (length(dim(sigma2_metaan)) < 3) { # The, an additional dimension needs to be added, as done next.
            sigma2_metaan <- array(NA_real_, dim = c(q, q, L_sigma2)) # Now, we know the size, so this dimension size can be added.
            # Notably, in the next run, the size will already be ok; this will only be invoked in the first run of the loop.
            if (!is.null(metaan$s.names)) dimnames(sigma2_metaan)[[3]] <- metaan$s.names
          }
          if (L_sigma2 == dim(sigma2_metaan)[3]) {
            sigma2_metaan[j, k, ] <- metaan$sigma2
          } # else: a different number of components than earlier elements reported (shouldn't
            #       happen with a fixed random-effects structure) -- leave NA here rather than
            #       mis-align values across a resize.
        }
      }
      Phi_metaan[j, k] <- coef(metaan)[1]
      sePhi_metaan[j, k] <- metaan$se[1]
      minPhi[j, k] <- metaan$ci.lb[1]
      maxPhi[j, k] <- metaan$ci.ub[1]
      QEp_metaan[j, k] <- metaan$QEp
      if (Moderators == 1) QMp_metaan[j, k] <- metaan$QMp
      NameList <- paste0("j", j, "_k", k)
      summaryMetaAnalysis_jk[[NameList]] <- summary(metaan)
      fit_jk[[NameList]] <- metaan
    }
    vecPhi <- Phi_metaan
    fit <- fit_jk

  # Univar and Dummies
  } else if (Multivar == 0 & Trans == 0) {

    Phi_metaan_dum <- array(data = NA, dim = c(q, q, G))
    sePhi_metaan_dum <- array(data = NA, dim = c(q, q, G))
    minPhi <- array(data = NA, dim = c(q, q, G))
    maxPhi <- array(data = NA, dim = c(q, q, G))
    dimnames(minPhi)[3] <- dimnames(maxPhi)[3] <- list(paste0("DeltaT=", unique(TI)[order(unique(TI))]))
    tau2_metaan_dum <- array(data = NA, dim = c(q, q, G))
    sigma2_metaan_dum <- array(data = NA, dim = c(q, q, G))
    QEp_metaan <- array(data = NA, dim = c(q, q))
    QMp_metaan <- array(data = NA, dim = c(q, q))
    summaryMetaAnalysis_jk <- list()
    fit_jk <- list()
    for (teller in 1:(q^2)) { # Do meta-analysis (over S studies) for each of the q*q SLEs
      j <- (teller + q - 1) %/% q
      k <- teller - (j - 1) * q
      Phi_jk <- vecStandPhi[teller, ]
      var <- varPhi[teller, ]

      useMV_elt <- !is.null(random) || (FEorRE == 2 && !is.null(BetweenLevel))
      extraBase <- list()

      if (FEorRE == 2) { # RE
        methodDefault <- "ML"
        randomFormula <- if (!is.null(BetweenLevel)) ~ 1 | BetweenLevel / Study else NULL
        if (G > 1) {
          modsFormula <- if (Moderators == 1) ~ -1 + D. + Mod. else ~ -1 + D.
        } else { # G == 1: no dummies needed
          modsFormula <- if (Moderators == 1) ~ 1 + Mod. else NULL
        }
      } else { # FE
        methodDefault <- "FE"
        randomFormula <- NULL
        if (G > 1) {
          if (Moderators == 1) {
            modsFormula <- ~ -1 + D. + Mod.
          } else {
            modsFormula <- NULL
            extraBase <- list(mods = D., intercept = FALSE)
          }
        } else { # G == 1: no dummies needed
          if (Moderators == 1) {
            modsFormula <- ~ 1 + Mod.
          } else {
            modsFormula <- NULL
            extraBase <- list(intercept = TRUE)
          }
        }
      }

      dataList <- list(D. = D., Study = Study, BetweenLevel = if (!is.null(BetweenLevel)) BetweenLevel else NULL)
      if (Moderators == 1) dataList$Mod. <- Mod.
      dataList <- dataList[!vapply(dataList, is.null, logical(1))]

      metaan <- .CTmetafor_fit(useMV = useMV_elt, yi = Phi_jk,
                                V = if (useMV_elt) diag(var) else NULL,
                                vi = if (!useMV_elt) var else NULL,
                                modsFormula = modsFormula, randomFormula = randomFormula,
                                structDefault = NULL, slabDefault = NULL, methodDefault = methodDefault,
                                method = method, random = random, struct = struct, slab = slab,
                                dataList = dataList, extraBase = extraBase, extraArgs = extraArgs)

      if (FEorRE == 2) tau2_metaan_dum[j, k, ] <- metaan$tau2
      if (FEorRE == 2) {
        L_sigma2 <- length(metaan$sigma2)
        if (L_sigma2 > 0) {
          if (length(dim(sigma2_metaan_dum)) < 4) {
            sigma2_metaan_dum <- array(NA_real_, dim = c(q, q, G, L_sigma2)) # add appropriate size (only in first run of the loop)
            if (!is.null(metaan$s.names)) dimnames(sigma2_metaan_dum)[[4]] <- metaan$s.names
          }
          if (L_sigma2 == dim(sigma2_metaan_dum)[4]) {
            for (l in 1:L_sigma2) sigma2_metaan_dum[j, k, , l] <- metaan$sigma2[l]
          } # else: a different number of components than earlier elements reported (shouldn't
            #       happen with a fixed random-effects structure) -- leave NA rather than
            #       mis-align values across a resize.
        }
      }

      if (Moderators == 1) {
        Phi_metaan_dum[j, k, ] <- coef(metaan)[1:G]
        sePhi_metaan_dum[j, k, ] <- metaan$se[1:G]
      } else {
        Phi_metaan_dum[j, k, ] <- coef(metaan)
        sePhi_metaan_dum[j, k, ] <- metaan$se
      }
      minPhi[j, k, ] <- metaan$ci.lb[1:G]
      maxPhi[j, k, ] <- metaan$ci.ub[1:G]
      QEp_metaan[j, k] <- metaan$QEp
      if (Moderators == 1) QMp_metaan[j, k] <- metaan$QMp
      NameList <- paste0("j", j, "_k", k)
      summaryMetaAnalysis_jk[[NameList]] <- summary(metaan)
      fit_jk[[NameList]] <- metaan
    }
    vecPhi <- Phi_metaan_dum
    fit <- fit_jk
  }
  #
  # Output
  #
  # Plot
  if (PrintPlot == TRUE) {
    q <- sqrt(length(vecPhi))
    overallPhi_mat <- matrix(vecPhi, byrow = T, ncol = q)
    Title <- as.list(expression(Phi(Delta[t]) ~ plot), "How do the overall lagged parameters vary as a function of the time-interval")
    min_ <- min(DeltaT)
    max_ <- max(DeltaT)
    step_ <- (max_ - min_ + 1) / 50
    phi_plot <- ggPhiPlot(DeltaTStar, overallPhi_mat, Min = min_, Max = max_, Step = step_, Title = Title)
    if (is.null(phi_plot$ErrorMessage)) {
      PhiPlot <- phi_plot$PhiPlot
    } else {
      return(phi_plot$ErrorMessage)
      stop(phi_plot$ErrorMessage)
    }
  }
  #
  # Other output
  dT <- unique(DeltaT)[order(unique(DeltaT))]
  dT_star <- DeltaTStar
  if (!is.null(StudiesComplexEV)) names(StudiesComplexEV) <- "Study indices for which (some of) the eigenvalues are complex"
  if (!is.null(StudiesNegEV)) names(StudiesNegEV) <- "Study indices for which (some of) the eigenvalues are negative"
  if (!is.null(StudiesCovMxNotPosDef)) names(StudiesCovMxNotPosDef) <- "Study indices for which the covariance matrix is not positive definite"
  ratioDeltaT <- matrix(ratioDeltaT)
  colnames(ratioDeltaT) <- "Ratio DeltaT*/DeltaT"
  rownames(ratioDeltaT) <- paste0("Study ", rep(1:S))
  #
  # Multivar and Trans
  if (Multivar == 1 & Trans == 1) {
    #
    Overall_standPhi_DeltaTStar <- matrix(Phi_metaan_MV, byrow = T, ncol = q)
    rownames(Overall_standPhi_DeltaTStar) <- paste0("overallPhi", 1:q, ".")
    colnames(Overall_standPhi_DeltaTStar) <- paste0("overallPhi.", 1:q)
    #
    final <- list(NrStudies = S, N = N, DeltaT = DeltaT, Phi = Phi, SigmaVAR = SigmaVAR, Gamma = Gamma, Moderators = Moderators, mods = mods, FEorRE = FEorRE,
                  DeltaTStar = dT_star,
                  Overall_standPhi_DeltaTStar = Overall_standPhi_DeltaTStar,
                  Overall_vecStandPhi_DeltaTStar = Phi_metaan_MV,
                  LB_elliptical_CI = multiCI[1, ],
                  UB_elliptical_CI = multiCI[2, ],
                  alpha_CI = alpha,
                  CovMx_OverallPhi_DeltaTStar = CovMxPhi_metaan,
                  messageTrans = messageTrans, messageMultivar = messageMultivar,
                  StudiesComplexEV = StudiesComplexEV, StudiesNegEV = StudiesNegEV, StudiesRepeatedEV = StudiesRepeatedEV, StudiesCovMxNotPosDef = StudiesCovMxNotPosDef,
                  ratioDeltaT = ratioDeltaT,
                  messagePhi = messagePhi,
                  summaryMetaAnalysis = summary(metaan))
    if (FEorRE == 2) final$tau2 <- tau2_metaan_MV
    if (FEorRE == 2) final$sigma2 <- sigma2_metaan_MV
  # Multivar and Dummies
  } else if (Multivar == 1 & Trans == 0) {
    #
    labelPhi <- rep(paste0("overallPhi", 1:q, "."), q)
    labelDelta <- rep(rownames(minPhi), each = q)
    Overall_standPhi_PerUniqueTimeInterval = matrix(Phi_metaan_MV, byrow = T, ncol = q)
    rownames(Overall_standPhi_PerUniqueTimeInterval) <- paste(labelDelta, labelPhi)
    colnames(Overall_standPhi_PerUniqueTimeInterval) <- paste0("overallPhi.", 1:q)
    #
    rownames(Phi_metaan_MV) <- rownames(minPhi)
    colnames(Phi_metaan_MV) <- colnames(minPhi)
    #
    final <- list(NrStudies = S, N = N, DeltaT = DeltaT, DeltaTStar = DeltaTStar, Phi = Phi, SigmaVAR = SigmaVAR, Gamma = Gamma, Moderators = Moderators, mods = mods, FEorRE = FEorRE,
                  UniqueTimeIntervals = dT,
                  Overall_standPhi_PerUniqueTimeInterval = Overall_standPhi_PerUniqueTimeInterval,
                  Overall_vecStandPhi_PerUniqueTimeInterval = Phi_metaan_MV,
                  LB_elliptical_CI = minPhi,
                  UB_elliptical_CI = maxPhi,
                  alpha_CI = alpha,
                  CovMx_OverallPhi_PerUniqueTimeInterval = CovMxPhi_metaan,
                  messageTrans = messageTrans, messageMultivar = messageMultivar,
                  StudiesComplexEV = StudiesComplexEV, StudiesNegEV = StudiesNegEV, StudiesRepeatedEV = StudiesRepeatedEV, StudiesCovMxNotPosDef = StudiesCovMxNotPosDef,
                  ratioDeltaT = ratioDeltaT,
                  summaryMetaAnalysis = summary(metaan))
    if (FEorRE == 2) final$tau2 <- tau2_metaan_MV
    if (FEorRE == 2) final$sigma2 <- sigma2_metaan_MV
  # Univar and Trans
  } else if (Multivar == 0 & Trans == 1) {
    # Univariate without dummies
    #
    rownames(Phi_metaan) <- paste0("overallPhi", 1:q, ".")
    colnames(Phi_metaan) <- paste0("overallPhi.", 1:q)
    #
    labelPhi_q <- rep(paste0("overallPhi", 1:q), each = q)
    labelPhi_all <- paste0(labelPhi_q, 1:q)
    Overall_vecStandPhi_DeltaTStar <- c(t(Phi_metaan))
    names(Overall_vecStandPhi_DeltaTStar) <- labelPhi_all
    #
    rownames(minPhi) <- rownames(maxPhi) <- rownames(Phi_metaan)
    colnames(minPhi) <- colnames(maxPhi) <- colnames(Phi_metaan)
    #
    rownames(sePhi_metaan) <- rownames(Phi_metaan)
    colnames(sePhi_metaan) <- colnames(Phi_metaan)
    #
    final <- list(NrStudies = S, N = N, DeltaT = DeltaT, Phi = Phi, SigmaVAR = SigmaVAR, Gamma = Gamma, Moderators = Moderators, mods = mods, FEorRE = FEorRE,
                  DeltaTStar = dT_star,
                  Overall_standPhi_DeltaTStar = Phi_metaan, #matrix(Phi_metaan, byrow = T, ncol = q),
                  Overall_vecStandPhi_DeltaTStar = Overall_vecStandPhi_DeltaTStar, #c(t(Phi_metaan)), #Phi_metaan,
                  LB_CI = minPhi,
                  UB_CI = maxPhi,
                  alpha_CI = alpha,
                  se_Overall_standPhi_DeltaTStar = sePhi_metaan,
                  pvalue_HeterogeneityTest = QEp_metaan,
                  pvalue_OmnibusCoefTest_IfModerator = QMp_metaan,
                  messageTrans = messageTrans, messageMultivar = messageMultivar,
                  StudiesComplexEV = StudiesComplexEV, StudiesNegEV = StudiesNegEV, StudiesRepeatedEV = StudiesRepeatedEV, StudiesCovMxNotPosDef = StudiesCovMxNotPosDef,
                  ratioDeltaT = ratioDeltaT,
                  summaryMetaAnalysis_jk = summaryMetaAnalysis_jk)
    if (FEorRE == 2) final$tau2 <- tau2_metaan
    if (FEorRE == 2) final$sigma2 <- sigma2_metaan
  # Univar and Dummies
  } else if (Multivar == 0 & Trans == 0) {
    # Univariate with dummies
    #
    labelPhi <- rep(paste0("overallPhi", 1:q, "."), q)
    labelDelta <- rep(dimnames(minPhi)[[3]], each = q)
    Overall_vecStandPhi_PerUniqueTimeInterval = matrix(Phi_metaan_dum, byrow = T, ncol = q)
    rownames(Overall_vecStandPhi_PerUniqueTimeInterval) <- paste(labelDelta, labelPhi)
    colnames(Overall_vecStandPhi_PerUniqueTimeInterval) <- paste0("overallPhi.", 1:q)
    #
    labelPhi_j <- paste0("overallPhi", 1:q, ".")
    labelPhi_k <- paste0("overallPhi.", 1:q)
    dimnames(minPhi)[[1]] <- dimnames(maxPhi)[[1]] <- labelPhi_j
    dimnames(minPhi)[[2]] <- dimnames(maxPhi)[[2]] <- labelPhi_k
    dimnames(Phi_metaan_dum)[[1]] <- dimnames(sePhi_metaan_dum)[[1]] <- labelPhi_j
    dimnames(Phi_metaan_dum)[[2]] <- dimnames(sePhi_metaan_dum)[[2]] <- labelPhi_k
    dimnames(Phi_metaan_dum)[[3]] <- dimnames(sePhi_metaan_dum)[[3]] <- dimnames(minPhi)[[3]]
    final <- list(NrStudies = S, N = N, DeltaT = DeltaT, DeltaTStar = DeltaTStar, Phi = Phi, SigmaVAR = SigmaVAR, Gamma = Gamma, Moderators = Moderators, mods = mods, FEorRE = FEorRE,
                  UniqueTimeIntervals = dT,
                  Overall_standPhi_PerUniqueTimeInterval = Phi_metaan_dum,
                  Overall_vecStandPhi_PerUniqueTimeInterval = Overall_vecStandPhi_PerUniqueTimeInterval,
                  LB_CI = minPhi,
                  UB_CI = maxPhi,
                  alpha_CI = alpha,
                  se_Overall_standPhi_PerUniqueTimeInterval = sePhi_metaan_dum,
                  pvalue_HeterogeneityTest = QEp_metaan,
                  pvalue_OmnibusCoefTest = QMp_metaan,
                  messageTrans = messageTrans, messageMultivar = messageMultivar,
                  StudiesComplexEV = StudiesComplexEV, StudiesNegEV = StudiesNegEV, StudiesRepeatedEV = StudiesRepeatedEV, StudiesCovMxNotPosDef = StudiesCovMxNotPosDef,
                  ratioDeltaT = ratioDeltaT,
                  summaryMetaAnalysis_jk = summaryMetaAnalysis_jk)
    if (FEorRE == 2) final$tau2 <- tau2_metaan_dum
    if (FEorRE == 2) final$sigma2 <- sigma2_metaan_dum
  }

  if (PrintPlot == T) {
    final[["PhiPlot"]] <- PhiPlot
    print(PhiPlot)
  }

  final$fit <- fit
  final$call <- match.call()

  class(final) <- c("CTmetafor", "CTmeta", "list")
  final
}


# -----------------------------------------------------------------------------------------------
# S3 methods for class "CTmetafor"
# -----------------------------------------------------------------------------------------------


# -----------------------------------------------------------------------------------------------
# Internal helper (not exported): builds the argument list CTmeta's own pooling step would use by
# default, applies the user's top-level method/random/struct/slab overrides, then applies '...' as
# the final, all-overriding word, and calls rma.mv()/rma.uni(). This is what lets CTmetafor's users
# "easily add (or possibly change) arguments from the corresponding metafor function".
# -----------------------------------------------------------------------------------------------
.CTmetafor_fit <- function(useMV, yi, V = NULL, vi = NULL,
                           modsFormula = NULL, randomFormula = NULL,
                           structDefault = NULL, slabDefault = NULL, methodDefault,
                           method = NULL, random = NULL, struct = NULL, slab = NULL,
                           dataList = list(), extraBase = list(), extraArgs = list()) {

  argsList <- list(yi = yi)
  if (useMV) argsList$V <- V else argsList$vi <- vi

  if (!is.null(modsFormula)) argsList$mods <- modsFormula
  # rma.mv()/rma.uni() resolve formula terms (mods, random) by looking the variables up
  # themselves, not via the formula's own stored environment - which breaks here since the
  # formulas are built inside CTmetafor() but fit from this separate helper function. Passing
  # the referenced variables explicitly via 'data' sidesteps that entirely (and is itself
  # a normal, supported way to call rma.mv/rma.uni).
  if (length(dataList)) argsList$data <- dataList
  if (length(extraBase)) argsList <- utils::modifyList(argsList, extraBase)

  # random/struct only make sense for rma.mv; a user-supplied 'random' always wins and forces
  # the multivariate call (rma.uni has no 'random' argument at all).
  if (useMV) {
    finalRandom <- if (!is.null(random)) random else randomFormula
    if (!is.null(finalRandom)) {
      argsList$random <- finalRandom
      finalStruct <- if (!is.null(struct)) struct else structDefault
      if (!is.null(finalStruct)) argsList$struct <- finalStruct
    }
  }

  finalSlab <- if (!is.null(slab)) slab else slabDefault
  if (!is.null(finalSlab)) argsList$slab <- finalSlab

  argsList$method <- if (!is.null(method)) method else methodDefault

  if (length(extraArgs)) argsList <- utils::modifyList(argsList, extraArgs)

  do.call(if (useMV) metafor::rma.mv else metafor::rma.uni, argsList)
}


# Delegates a metafor/stats generic to the fit object(s) stored in a CTmetafor object's $fit.
.CTmetafor_delegate <- function(fit, fun, fun_name, ...) {
  if (!inherits(fit, "rma")) {
    message("This CTmetafor object used a per-element univariate meta-analysis (Multivar = 0): '",
            fun_name, "' is applied separately to each of the q*q standardized Phi elements ",
            "(see names(x$fit)). Returning a list of results, one per element.")
    return(lapply(fit, fun, ...))
  }
  fun(fit, ...)
}


.CTmetafor_overall <- function(x) {
  if (!is.null(x$Overall_vecStandPhi_DeltaTStar)) {
    # Multivar==1 & Trans==1 (no time-interval grouping), and Multivar==0 & Trans==1's own
    # Overall_vecStandPhi_DeltaTStar (see the Case C comment in .CTmetafor_bounds() below): both
    # already plain, already-flattened length-q^2 vectors in the same order as labelPhi_all
    # (row-major over the q x q Phi matrix: element-row j slow, element-column k fast) -- no
    # reordering needed.
    x$Overall_vecStandPhi_DeltaTStar
  } else if (!is.null(x$LB_elliptical_CI)) {
    # Case A -- Multivar==1 & Trans==0: Overall_vecStandPhi_PerUniqueTimeInterval and
    # LB_elliptical_CI/UB_elliptical_CI (see .CTmetafor_bounds()) are both G x q^2 matrices (G
    # unique-time-interval/DeltaT groups x q^2 Phi elements, both using the same "sub"-based
    # column order -- see Phi_metaan_MV / minPhi / maxPhi) -- already
    # matching shape/order, no reordering needed. (Deliberately NOT using
    # Overall_standPhi_PerUniqueTimeInterval here: that field is reshaped differently e
    # and would NOT match LB_elliptical_CI/UB_elliptical_CI's element order.)
    x$Overall_vecStandPhi_PerUniqueTimeInterval
  } else {
    # Case B -- Multivar==0 & Trans==0: LB_CI/UB_CI (see .CTmetafor_bounds()) are raw q x q x G
    # arrays. Overall_standPhi_PerUniqueTimeInterval (the "no vec" field) is ALSO a raw q x q x G
    # array, filled with the exact same [j, k, g] indexing in the exact same loop as LB_CI/UB_CI
    # (see Phi_metaan_dum / minPhi / maxPhi) -- so its as.vector() flatten
    # already matches theirs. (Deliberately NOT using Overall_vecStandPhi_PerUniqueTimeInterval
    # here: that field is a byrow-reshaped 2D matrix, whose as.vector()
    # flatten order does NOT match the raw arrays' -- verified numerically: for a toy q=2, G=3
    # case with distinct recognizable values, using the "vec" field here paired the row meant
    # for (j=1,k=2,g=1) with the actual (j=2,k=1,g=1) values.)
    x$Overall_standPhi_PerUniqueTimeInterval
  }
}

.CTmetafor_bounds <- function(x) {
  if (!is.null(x$LB_elliptical_CI)) {
    # Case A -- see .CTmetafor_overall(): already matches.
    list(LB = x$LB_elliptical_CI, UB = x$UB_elliptical_CI)
  } else if (!is.null(x$LB_CI) && length(dim(x$LB_CI)) == 2) {
    # Case C -- Multivar==0 & Trans==1 (per-element univariate, no time-interval grouping):
    # LB_CI/UB_CI are raw q x q matrices (see minPhi/maxPhi), whose
    # as.vector() flatten is column-major (element-row j fast, element-column k slow) -- but
    # Overall_vecStandPhi_DeltaTStar (what .CTmetafor_overall() returns here) is already
    # flattened ROW-major via 'c(t(Phi_metaan))' to match labelPhi_all's order (j
    # slow, k fast). Transposing LB_CI/UB_CI before flattening aligns the two. Verified
    # numerically: for a toy q=2 case with distinct recognizable values, the untransposed
    # as.vector(LB_CI) paired the label/value meant for (j=1,k=2) with the bound for (j=2,k=1).
    list(LB = t(x$LB_CI), UB = t(x$UB_CI))
  } else {
    # Case B -- see .CTmetafor_overall(): LB_CI/UB_CI are raw q x q x G arrays, already matching
    # Overall_standPhi_PerUniqueTimeInterval's order.
    list(LB = x$LB_CI, UB = x$UB_CI)
  }
}

# Row labels matching .CTmetafor_overall()/.CTmetafor_bounds()'s element order -- shared by
# print.CTmetafor() (see the two branches below) and elliptical_IC_plot.CTmetafor().
.CTmetafor_labels <- function(x, q) {
  # Row-major over the q x q Phi matrix (element-row j slow, element-column k fast) -- matches
  # Case A's G x q^2 matrices' column order, and Case C/DeltaTStar's already-flat vectors.
  labelPhi_q <- rep(paste0("overallPhi", 1:q), each = q)
  labelPhi_all <- paste0(labelPhi_q, 1:q)
  if (is.null(x$Overall_standPhi_PerUniqueTimeInterval)) {
    # Multivar==1 & Trans==1, and Case C (Multivar==0 & Trans==1): no time-interval grouping.
    return(labelPhi_all)
  }
  G <- length(x$UniqueTimeIntervals)
  if (!is.null(x$LB_elliptical_CI)) {
    # Case A: G x q^2 matrices -- element slow (outer, one full DeltaT sweep per element), group
    # fast (inner). outer() with a G-length and a q^2-length vector produces exactly a G x q^2
    # matrix, so as.vector() on it flattens identically to as.vector() on the G x q^2 value
    # matrices above -- correct by construction rather than by matching two independently-built
    # rep() patterns (which is what the pre-fix code did, incorrectly).
    as.vector(outer(paste0("DeltaT=", x$UniqueTimeIntervals), labelPhi_all, paste))
  } else {
    # Case B: q x q x G arrays -- natural column-major flatten is element-row j fast,
    # element-column k next, group g slowest. labelPhi_all above is the WRONG order for this (it's
    # row-major, j slow/k fast) -- need the column-major element label instead (j fast, k slow):
    labelPhi_colmajor <- paste0("overallPhi", rep(1:q, times = q), rep(1:q, each = q))
    labelArr <- array(NA_character_, dim = c(q, q, G))
    for (g in 1:G) labelArr[, , g] <- paste0("DeltaT=", x$UniqueTimeIntervals[g], " ", labelPhi_colmajor)
    as.vector(labelArr)
  }
}

# Value/label vectors for DISPLAY (print.CTmetafor()'s grouped branch, and
# elliptical_IC_plot.CTmetafor()) only -- does NOT touch what .CTmetafor_overall()/
# .CTmetafor_bounds() themselves return, so forest.CTmetafor()'s name-based row lookup
# (overall[cbind(grp, elem)], keyed on those two functions' own dimnames) is entirely unaffected
# by this.
#
# Case A ("multivariate with dummy-variable", Multivar==1 & Trans==0) used to
# display element-major/DeltaT-minor (all G groups for overallPhi11, then all G for overallPhi12,
# ...) -- see .CTmetafor_labels()'s Case A branch above. That doesn't match Case B ("per-element
# univariate with dummies", Multivar==0 & Trans==0), which displays DeltaT-major/element-minor
# (all q^2 elements for DeltaT=1, then all q^2 for DeltaT=2, ...) with elements in column-major
# order (overallPhi11, overallPhi21, overallPhi12, overallPhi22). This reorders Case A's display
# to match Case B's convention exactly; every other case is already in its final display order
# and is returned unchanged.
.CTmetafor_flatten_display <- function(x, q) {
  overall <- .CTmetafor_overall(x)
  bounds  <- .CTmetafor_bounds(x)
  if (is.null(x$Overall_standPhi_PerUniqueTimeInterval) || is.null(x$LB_elliptical_CI)) {
    # No DeltaT-grouping (Multivar==1 & Trans==1, or Case C: Multivar==0 & Trans==1), or Case B,
    # which already flattens DeltaT-major/element-minor by construction (see .CTmetafor_labels()'s
    # Case B branch) -- nothing to reorder.
    return(list(overall = as.vector(overall), LB = as.vector(bounds$LB), UB = as.vector(bounds$UB),
                labels = .CTmetafor_labels(x, q)))
  }
  # Case A: overall/bounds$LB/bounds$UB are G x q^2 matrices with columns in row-major element
  # order (overallPhi11, overallPhi12, overallPhi21, overallPhi22 -- see labelPhi_all). Reorder
  # those columns to column-major element order (overallPhi11, overallPhi21, overallPhi12,
  # overallPhi22 -- labelPhi_colmajor, Case B's convention), then transpose before flattening so
  # rows (DeltaT groups) vary slowest, i.e. all (reordered) elements for DeltaT=1 first, then all
  # for DeltaT=2, etc.
  labelPhi_all      <- paste0(rep(paste0("overallPhi", 1:q), each = q), 1:q)
  labelPhi_colmajor <- paste0("overallPhi", rep(1:q, times = q), rep(1:q, each = q))
  col_order <- match(labelPhi_colmajor, labelPhi_all)
  reorder_flatten <- function(m) as.vector(t(m[, col_order, drop = FALSE]))
  G <- length(x$UniqueTimeIntervals)
  # Built with the exact same column-major fill (G rows x q^2 cols, then transposed) as the
  # reordered value matrices above, so the label at position i is guaranteed -- by construction,
  # not by trusting two independently-built orderings to agree -- to describe the value at
  # position i in the flattened vectors below (same discipline as .CTmetafor_labels()'s Case A).
  labelMat <- matrix(paste0("DeltaT=", rep(x$UniqueTimeIntervals, times = q^2), " ",
                             rep(labelPhi_colmajor, each = G)),
                      nrow = G, ncol = q^2)
  list(overall = reorder_flatten(overall), LB = reorder_flatten(bounds$LB),
       UB = reorder_flatten(bounds$UB), labels = as.vector(t(labelMat)))
}


#' @exportS3Method print CTmetafor
#' @export print.CTmetafor
#' @export
print.CTmetafor <- function(x, digits = NULL, ...) {

  x <- unclass(x)
  NrDigits <- if (is.null(digits)) 3 else digits

  overall <- .CTmetafor_overall(x)
  bounds <- .CTmetafor_bounds(x)

  q <- dim(x$Phi[,,1])[1]

  if (!is.null(x$Overall_standPhi_PerUniqueTimeInterval)) {
    # 'multivariate or univariate with dummy-variable' analysis
    # i.e., (multivariate) meta-analysis per unique time-interval group
    disp <- .CTmetafor_flatten_display(x, q)
    output <- cbind(disp$overall, disp$LB, disp$UB)
    colnames(output) <- c("Overall_Phi", "LB", "UB")
    rownames(output) <- disp$labels
    #
    cat("\n")
    if (is.null(x$summaryMetaAnalysis_jk)) { # Multivariate
      if (!is.null(x$LB_elliptical_CI)) {
        cat(paste0("Per unique time-interval group, the overall estimates obtained with CTmetafor and their ", (1 - x$alpha_CI) * 100, "% elliptical/multivariate confidence interval: \n"))
      } else {
        cat(paste0("Per unique time-interval group, the overall estimates obtained with CTmetafor and their ", (1 - x$alpha_CI) * 100, "% (univariate) confidence interval: \n"))
      }
    } else { # Univariate
      if (!is.null(x$LB_elliptical_CI)) {
        cat(paste0("Per unique time-interval group, the overall univariate(!) estimates obtained with CTmetafor and their ", (1 - x$alpha_CI) * 100, "% elliptical/multivariate confidence interval: \n"))
      } else {
        cat(paste0("Per unique time-interval group, the overall univariate(!) estimates obtained with CTmetafor and their ", (1 - x$alpha_CI) * 100, "% (univariate) confidence interval: \n"))
      }
    }
    cat("\n")
    print(output, digits = NrDigits, right = F)

  } else { # Overall_standPhi_DeltaTStar
    # 'multivariate or per-element univariate without dummies' analysis
    output <- cbind(as.vector(overall), as.vector(bounds$LB), as.vector(bounds$UB))
    colnames(output) <- c("Overall_Phi", "LB", "UB")
    rownames(output) <- .CTmetafor_labels(x, q)
    #
    cat("\n")
    if (is.null(x$summaryMetaAnalysis_jk)) { # Multivariare
      if (!is.null(x$LB_elliptical_CI)) {
        cat(paste0("The overall estimates obtained with CTmetafor and their ", (1 - x$alpha_CI) * 100, "% elliptical/multivariate confidence interval: \n"))
      } else {
        cat(paste0("The overall estimates obtained with CTmetafor and their ", (1 - x$alpha_CI) * 100, "% (univariate) confidence interval: \n"))
      }
    } else { # Univariate
      if (!is.null(x$LB_elliptical_CI)) {
        cat(paste0("The overall univariate(!) estimates obtained with CTmetafor and their ", (1 - x$alpha_CI) * 100, "% elliptical/multivariate confidence interval: \n"))
      } else {
        cat(paste0("The overall univariate(!) estimates obtained with CTmetafor and their ", (1 - x$alpha_CI) * 100, "% (univariate) confidence interval: \n"))
      }
    }
    cat("\n")
    print(output, digits = NrDigits, right = F)
  }
  cat("\n")

  if (!is.null(x$tau2) && !is.null(x$sigma2)) {
    cat(paste0("Note: A random-effects model is used. The tau^2 values can be obtained via '$tau2' and/or sigma^2 via '$sigma2'."))
    cat("\n\n")
  } else {
    if (!is.null(x$tau2)) {
      cat(paste0("Note: A random-effects model is used. The tau^2 values can be obtained via '$tau2'."))
      cat("\n\n")
    }
    if (!is.null(x$sigma2)) {
      cat(paste0("Note: A random-effects model is used. The sigma^2 values can be obtained via '$sigma2'."))
      cat("\n\n")
    }
  }

  cat("CTmetafor Messages: \n")
  cat("- "); cat(x$messageTrans); cat("\n")
  cat("- "); cat(x$messageMultivar); cat("\n")

  if (!is.null(x$StudiesComplexEV)) { cat("\nThe studies with complex eigenvalues: \n"); cat(x$StudiesComplexEV); cat("\n") }
  if (!is.null(x$StudiesNegEV)) { cat("\nThe studies with negative (real parts of the) eigenvalues: \n"); cat(x$StudiesNegEV); cat("\n") }
  if (!is.null(x$StudiesRepeatedEV)) { cat("\nThe studies for which Phi has repeated eigenvalues (so there are multiple drift matrices belonging to that Phi, though there is just one Phi corresponding to those drift matrices): \n"); cat(x$StudiesRepeatedEV); cat("\n") }
  if (!is.null(x$StudiesCovMxNotPosDef)) { cat("\nThe studies with not-positive definite (i.e., negative semidefinite) covariance matrices: \n"); cat(x$StudiesCovMxNotPosDef); cat("\n") }

  cat("\nThe fitted metafor object(s) are available via '$fit' (see also funnel(), forest(), predict(), confint()).\n")

  return(invisible(x))
}

#' @exportS3Method summary CTmetafor
#' @export summary.CTmetafor
#' @export
summary.CTmetafor <- function(object, digits = NULL, ...) {
  x <- unclass(object)
  overall <- .CTmetafor_overall(x)
  bounds <- .CTmetafor_bounds(x)
  if (is.matrix(overall) || length(dim(overall)) > 1) {
    return(overall)
  }
  DF <- data.frame(Overall_Phi = as.vector(overall), LB = as.vector(bounds$LB), UB = as.vector(bounds$UB))
  if (requireNamespace("jtools", quietly = TRUE)) {
    NrDigits <- if (is.null(digits)) 3 else digits
    sig.digits <- is.null(digits)
    align <- if (is.null(digits)) NULL else "c"
    return(jtools::md_table(DF, digits = NrDigits, sig.digits = sig.digits, align = align))
  }
  print(DF, digits = if (is.null(digits)) 3 else digits)
  invisible(DF)
}

#' @exportS3Method coef CTmetafor
#' @export coef.CTmetafor
#' @export
coef.CTmetafor <- function(object, ...) {
  .CTmetafor_overall(unclass(object))
}

#' @exportS3Method vcov CTmetafor
#' @export vcov.CTmetafor
#' @export
vcov.CTmetafor <- function(object, ...) {
  x <- unclass(object)
  if (!is.null(x$CovMx_OverallPhi_DeltaTStar)) return(x$CovMx_OverallPhi_DeltaTStar)
  if (!is.null(x$CovMx_OverallPhi_PerUniqueTimeInterval)) return(x$CovMx_OverallPhi_PerUniqueTimeInterval)
  if (!is.null(x$se_Overall_standPhi_DeltaTStar)) return(diag(as.vector(x$se_Overall_standPhi_DeltaTStar)^2))
  diag(as.vector(x$se_Overall_standPhi_PerUniqueTimeInterval)^2)
}


#' @exportS3Method funnel CTmetafor
#' @export funnel.CTmetafor
#' @export
funnel.CTmetafor <- function(x, ...) .CTmetafor_delegate(x$fit, metafor::funnel, "funnel", ...)


#' Per-study forest plot, optionally with CTmetafor's own elliptical/multivariate CI diamonds
#'
#' By default (`elliptical_IC = FALSE`) this is unchanged: it delegates straight to
#' `metafor::forest()` on the fitted object(s) in `x$fit`, which -- for a real fitted `rma`/
#' `rma.mv` object -- draws a summary diamond at every row from `addfit = TRUE`'s own model-implied
#' ("fitted") value, using metafor's own per-coefficient marginal/profile Wald CI for that diamond's
#' width (see `elliptical_IC_plot()`'s documentation for how that differs from CTmetafor's own
#' elliptical/multivariate CI).
#'
#' With `elliptical_IC = TRUE`, the per-study rows show the same values as always, but each row's
#' DIAMOND is redrawn using CTmetafor's own elliptical/multivariate CI (`x$LB_elliptical_CI`/
#' `x$UB_elliptical_CI`) for that row's Phi element (and, for the dummy-variable/per-unique-time-
#' interval branch, that row's time-interval group) instead of metafor's own marginal CI.
#' Mechanically: the base plot is drawn with `addfit = FALSE` (suppressing metafor's own diamonds),
#' then `metafor::addpoly()` overlays new diamonds at the same row positions using CTmetafor's own
#' bounds, colored to match metafor's own `addfit = TRUE` diamond styling (soft gray fill/border,
#' not a plain black outline). Because `addpoly()` has to be layered onto an already-drawn plot,
#' the per-study point + whisker end up drawn first, i.e. underneath the diamond; they are then
#' re-drawn on top (recomputed the same way `forest()` itself computes them) so they stay legible
#' rather than being covered by the diamond. Each row is matched to its (element, time-interval
#' group) by NAME, via the fitted
#' model's own design matrix (`fit$X`) and coefficient names -- not by position -- specifically to
#' avoid the ordering pitfalls documented on `.CTmetafor_overall()`/`.CTmetafor_bounds()`/
#' `.CTmetafor_labels()` above. As a safety net, the values looked up this way are cross-checked
#' against `fitted(fit)` (which is what a diamond would show under the default `addfit = TRUE`); a
#' mismatch aborts with an error rather than silently drawing a wrong diamond.
#'
#' `elliptical_IC = TRUE` only applies when there is one fitted multivariate object with a single,
#' clean dummy-coded design (`x$fit` inherits `"rma"`, and every row's design-matrix has exactly one
#' predictor active): it falls back to the default plot (with an explanatory message) when `x$fit` is
#' instead a per-element list (Multivar = 0 -- there is no single joint/elliptical CI to draw diamonds
#' from in that case), when a (continuous) moderator was used (its pooled elliptical CI doesn't
#' correspond to any one study's moderator-adjusted fitted value), or if the design matrix otherwise
#' doesn't reduce to one dummy predictor per row.
#'
#' @param x A CTmetafor object.
#' @param ... Passed straight through to metafor::forest().
#' @param elliptical_IC If TRUE, draw the summary diamonds from CTmetafor's own elliptical/
#' multivariate CI instead of metafor's own per-coefficient CI. Defaults to FALSE (metafor's own
#' `forest()` behavior, unchanged).
#' @exportS3Method forest CTmetafor
#' @export forest.CTmetafor
#' @export
forest.CTmetafor <- function(x, ..., elliptical_IC = FALSE) {
  if (!isTRUE(elliptical_IC)) {
    return(.CTmetafor_delegate(x$fit, metafor::forest, "forest", ...))
  }

  xu <- unclass(x)
  fit <- xu$fit

  if (!inherits(fit, "rma")) {
    message("elliptical_IC = TRUE needs a single fitted (multivariate) metafor object, but this ",
            "CTmetafor object used a per-element univariate meta-analysis (Multivar = 0): there is ",
            "no single joint/elliptical CI across the q*q Phi elements in that case. Falling back ",
            "to the default per-study forest plot(s) (one metafor diamond per element, from its own ",
            "univariate CI).")
    return(.CTmetafor_delegate(fit, metafor::forest, "forest", ...))
  }
  if (isTRUE(xu$Moderators == 1)) {
    message("elliptical_IC = TRUE isn't supported together with a (continuous) moderator: the ",
            "pooled elliptical/multivariate CI doesn't correspond to any single study's ",
            "moderator-adjusted fitted value. Falling back to the default forest plot.")
    return(metafor::forest(fit, ...))
  }

  overall <- .CTmetafor_overall(xu)
  bounds  <- .CTmetafor_bounds(xu)

  # Map each forest-plot row (one per study x Phi element) to the single dummy predictor active
  # for it -- requires a clean 0/1 design (no continuous moderator column, no intercept mixed in).
  X <- fit$X
  one_per_row <- apply(X, 1, function(r) {
    i <- which(r != 0)
    length(i) == 1 && isTRUE(all.equal(unname(r[i]), 1))
  })
  if (!all(one_per_row)) {
    message("elliptical_IC = TRUE couldn't determine a clean one-to-one mapping from forest ",
            "plot rows to CTmetafor's own pooled estimates (the fitted model's design matrix ",
            "doesn't have exactly one dummy predictor active per study/row). Falling back to ",
            "the default forest plot.")
    return(metafor::forest(fit, ...))
  }
  coef_names <- colnames(X)
  row_param <- coef_names[apply(X, 1, function(r) which(r != 0))]

  if (!is.null(dim(overall))) {
    # Trans == 0 (dummy-variable / per-unique-time-interval branch): overall/bounds are DeltaT x
    # element matrices (see .CTmetafor_overall()/.CTmetafor_bounds()). Coefficient names here look
    # like "overallPhi11:D.2" (element name, ":D.", the DeltaT group's own dummy-column label -- see
    # colnames(D.) <- unique(TI)[order(unique(TI))] and the BUG FIX comment on the D. reordering bug
    # above). Split each into (element, group) and look them up BY NAME in overall/bounds -- this
    # sidesteps every element/group ordering subtlety fixed above, rather than relying on it.
    split_names <- strsplit(row_param, ":D.", fixed = TRUE)
    if (!all(lengths(split_names) == 2)) {
      message("elliptical_IC = TRUE couldn't parse this model's coefficient names into (Phi ",
              "element, time-interval group) pairs. Falling back to the default forest plot.")
      return(metafor::forest(fit, ...))
    }
    elem <- vapply(split_names, `[`, character(1), 1)
    grp  <- paste0("DeltaT=", vapply(split_names, `[`, character(1), 2))
    if (!all(elem %in% colnames(overall)) || !all(grp %in% rownames(overall))) {
      message("elliptical_IC = TRUE: the model's coefficient names don't match CTmetafor's own ",
              "per-unique-time-interval labels. Falling back to the default forest plot.")
      return(metafor::forest(fit, ...))
    }
    ov <- overall[cbind(grp, elem)]
    lb <- bounds$LB[cbind(grp, elem)]
    ub <- bounds$UB[cbind(grp, elem)]
  } else {
    # Trans == 1: overall/bounds are already plain named vectors ("overallPhi11", ...), matching
    # coef(fit)'s own names directly -- no parsing needed.
    if (!all(row_param %in% names(overall))) {
      message("elliptical_IC = TRUE: the model's coefficient names don't match CTmetafor's own ",
              "pooled-estimate labels. Falling back to the default forest plot.")
      return(metafor::forest(fit, ...))
    }
    ov <- overall[row_param]
    lb <- bounds$LB[row_param]
    ub <- bounds$UB[row_param]
  }

  # Safety net: what was just looked up for each row should equal that row's own fitted() value
  # (that's what a diamond would show under the default addfit = TRUE) -- if not, abort rather than
  # risk silently plotting a mismatched diamond.
  fitted_vals <- fitted(fit)
  if (!isTRUE(all.equal(unname(ov), unname(fitted_vals), tolerance = 1e-6))) {
    stop("elliptical_IC = TRUE: the CTmetafor pooled estimates looked up for each forest-plot ",
         "row don't match this model's own fitted() values -- aborting rather than risk plotting ",
         "a mismatched diamond. This suggests an unexpected model structure; please report this.")
  }

  res <- metafor::forest(fit, addfit = FALSE, ...)

  addpoly_rows <- rev(res$rows)
  # col/border: this used to hardcode col = "gray", border = "black" -- addpoly()'s own default
  # (par("fg") for both, i.e. plain black) is even starker. Either way, a solid black BORDER drawn
  # right on top of the row's own whisker reads as a black line swallowing that whisker rather than
  # a diamond next to it. metafor's own addfit = TRUE diamonds (the actual "metafor output" this is
  # meant to resemble -- see e.g. forest(rma(yi, vi, mods = ~x, data = dat)), which draws exactly
  # this kind of per-row fitted-value diamond automatically) use softer, closely-related tones for
  # both fill and border instead of a plain black outline: replicate that exact scheme here via
  # metafor's own (internal, unexported) color-adjustment helper, so this un-hardcodes to whatever
  # light/dark theme the user's plot is already using rather than assuming a white background.
  col    <- metafor:::.coladj(graphics::par("bg", "fg"), dark = 0.2, light = -0.2)
  border <- metafor:::.coladj(graphics::par("bg", "fg"), dark = 0.3, light = -0.3)
  metafor::addpoly(x = unname(ov), ci.lb = unname(lb), ci.ub = unname(ub),
                    rows = addpoly_rows, annotate = FALSE, mlab = "", col = col, border = border)

  # Re-draw each row's own point + whisker ON TOP of the diamond just added there. addpoly() has
  # to be layered onto an already-drawn forest() plot (it reads that plot's cached state), so the
  # per-study points/whiskers forest() draws are necessarily drawn FIRST and end up under the
  # diamonds. Plus put them back on top so they stay easy to read. Recomputed the
  # same way forest.rma() itself computes its default (non-addfit) per-study CI -- raw yi +/- a
  # normal critical value times sqrt(vi), at the model's own level (or a 'level' override passed
  # via '...') -- verified to reproduce forest()'s own annotated CI text exactly (e.g. "0.20 [
  # 0.03, 0.37]"). Skipped (leaving the diamonds on top, as before the fix) if the model doesn't
  # expose plain yi/vi to recompute from, or if '...' overrides how those get transformed/relabeled
  # (transf/atransf/ci.lb/ci.ub) -- this redraw doesn't attempt to replicate those, and getting it
  # wrong would be worse than leaving the (already-correct) diamond on top in that edge case.
  dots <- list(...)
  yi_study <- fit$yi
  vi_study <- if (!is.null(fit$vi)) fit$vi else if (!is.null(fit$V)) diag(fit$V) else NULL
  if (!is.null(yi_study) && !is.null(vi_study) && length(yi_study) == length(addpoly_rows) &&
      is.null(dots$transf) && is.null(dots$atransf) && is.null(dots$ci.lb) && is.null(dots$ci.ub)) {
    level_study <- if (!is.null(dots$level)) dots$level else fit$level
    crit <- stats::qnorm(level_study / 2, lower.tail = FALSE)
    alim <- res$alim
    lb_study <- pmax(yi_study - crit * sqrt(vi_study), alim[1])
    ub_study <- pmin(yi_study + crit * sqrt(vi_study), alim[2])
    tick <- 0.1 * res$cex
    graphics::segments(lb_study, addpoly_rows, ub_study, addpoly_rows)
    graphics::segments(lb_study, addpoly_rows - tick, lb_study, addpoly_rows + tick)
    graphics::segments(ub_study, addpoly_rows - tick, ub_study, addpoly_rows + tick)
    # Point size: forest()'s own per-study squares aren't all the same size -- they're scaled by
    # each study's own weight (bigger study = bigger square), which is what makes e.g. "Study 2"
    # visibly larger than "Study 3" in the plot underneath. Reusing a single fixed size here lost
    # that (every re-drawn square came out identical), which is what got reported. Recomputed via
    # forest.rma()'s own public 'weights()' method and its own psize formula (sqrt(weight),
    # linearly rescaled into its own default plim = c(0.5, 1.5) range) so the re-drawn squares
    # match the (now-hidden) ones underneath, size for size, study for study.
    psize <- tryCatch({
      plim <- if (!is.null(dots$plim)) dots$plim else c(0.5, 1.5)
      wi <- sqrt(unname(stats::weights(fit, type = "diagonal")))
      rng <- max(wi, na.rm = TRUE) - min(wi, na.rm = TRUE)
      if (!is.finite(rng) || rng <= sqrt(.Machine$double.eps)) {
        rep(1, length(wi))
      } else {
        (wi - min(wi, na.rm = TRUE)) / rng * (plim[2] - plim[1]) + plim[1]
      }
    }, error = function(e) NULL)
    if (is.null(psize) || length(psize) != length(yi_study)) psize <- rep(1, length(yi_study))
    graphics::points(yi_study, addpoly_rows, pch = 15, cex = res$cex * psize)
  }
  # The row -> (element, group) values just plotted, for anyone (including the verification
  # suite) who wants to double-check what the diamonds show without re-deriving it.
  attr(res, "elliptical_IC_values") <- list(row_param = row_param, overall = unname(ov),
                                             LB = unname(lb), UB = unname(ub), rows = addpoly_rows)
  invisible(res)
}

#' Plot CTmetafor's own overall (pooled) estimates with their elliptical/multivariate CI
#'
#' Note that this is not a forest plot -- a forest plot shows the individual STUDY-level results (the
#' q x q Phi per study), whereas this plot shows the resulting overall/pooled q x q overallPhi's, one
#' row per Phi element (or per DeltaT-group x Phi element for the dummy-variable branches).
#' See `forest(CTma)` for the actual per-study forest plot (metafor's own, delegated straight to the fitted object(s) in
#' `$fit`), and see `x$LB_elliptical_CI`/`x$UB_elliptical_CI` for the numbers plotted here.
#'
#' @param x A CTmetafor object.
#' @param ... Passed straight through to metafor::forest() (e.g. to override header/xlab/refline).
#' @param header Left/right header text above the plot. Defaults to "Parameter" on the left (rather
#' than metafor's own default of "Study", which doesn't apply here -- each row is a pooled Phi
#' element/parameter, not a study) and metafor's own default ("Estimate [95\% CI]") on the right.
#' @param xlab x-axis label below the plot. Defaults to "" (blank): metafor's own default
#' ("Observed Outcome") describes a per-study raw effect size, which isn't what's plotted here --
#' each row is already CTmetafor's own pooled estimate with its elliptical/multivariate CI, not an
#' individual observed outcome.
#' @export
elliptical_IC_plot <- function(x, ...) UseMethod("elliptical_IC_plot")

#' @export
elliptical_IC_plot.CTmetafor <- function(x, ..., header = "Overall parameter", xlab = "") {
  xu <- unclass(x)
  q <- dim(xu$Phi[, , 1])[1]
  disp <- .CTmetafor_flatten_display(xu, q)
  metafor::forest(x = disp$overall, ci.lb = disp$LB, ci.ub = disp$UB, slab = disp$labels,
                   header = header, xlab = xlab, ...)
}


#' @exportS3Method predict CTmetafor
#' @export predict.CTmetafor
#' @export
predict.CTmetafor <- function(object, ...) .CTmetafor_delegate(object$fit, stats::predict, "predict", ...)

#' @exportS3Method confint CTmetafor
#' @export confint.CTmetafor
#' @export
confint.CTmetafor <- function(object, ...) .CTmetafor_delegate(object$fit, stats::confint, "confint", ...)
