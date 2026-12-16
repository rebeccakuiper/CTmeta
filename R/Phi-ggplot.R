#' Phi-plot of Phi based on its underlying drift matrix
#'
#' This function makes a Phi-plot of Phi(DeltaT) for a range of time intervals based on its underlying drift matrix. There is also an interactive web application on my website to create a Phi-plot: Phi-and-Psi-Plots and Find DeltaT (\url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}).
#'
#' @param DeltaT Optional. The time interval used. By default, DeltaT = 1.
#' @param Phi Matrix of size q times q of (un)standardized lagged effects. Note that the Phi (or Drift) matrix should be standardized to make a fair comparison between cross-lagged effects.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used), "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX), "varest" of order 1 (from VAR(..., p = 1) in the vars package), and "Arima" of an AR(1) model (from arima(..., order = c(1, 0, 0)) in the stats package). Since a VAR(p) model with p > 1 and other ARIMA models do not correspond to a first-order continuous-time model, an error is given for those; see example below. From such an object, the (standardized) Phi/Drift matrix is calculated/extracted.
#' @param Drift Optional (either Phi or Drift). Underling continuous-time lagged effects matrix (i.e., Drift matrix) of the discrete-time lagged effects matrix Phi(DeltaT). By default, input for Phi is used; only when Phi = NULL, Drift will be used.
#' @param Stand Optional. Indicator for whether Phi (or Drift) should be standardized (1) or not (0). In case Stand = 1, one of the following matrices should be input as well: SigmaVAR, Sigma, or Gamma (or it is extracted from a fitted object). By default, Stand = 0.
#' @param SigmaVAR Optional (if Stand = 1, then either SigmaVAR, Sigma, or Gamma needed). Residual covariance matrix of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#' @param Sigma Optional (if Stand = 1, then either SigmaVAR, Sigma, or Gamma needed). Residual covariance matrix of the first-order continuous-time (CT-VAR(1)) model, that is, the diffusion matrix.
#' @param Gamma Optional (either SigmaVAR, Sigma or Gamma). Stationary covariance matrix, that is, the contemporaneous covariance matrix of the data.
#' @param Min Optional. Minimum time interval used in the Phi-plot. By default, Min = 0.
#' @param Max Optional. Maximum time interval used in the Phi-plot. By default, Max = 10.
#' @param Step Optional. The step-size taken in the time intervals. By default, Step = 0.05. Hence, using the defaults, the Phi-plots is based on the values of Phi(DeltaT) for DeltaT = 0, 0.05, 0.10, ..., 10. Note: Especially in case of complex eigenvalues, this step size should be very small (then, the oscillating behavior can be seen best).
#' @param WhichElements Optional. Matrix of same size as Drift denoting which element/line should be plotted (1) or not (0). By default, WhichElements = NULL. Note that even though not all lines have to be plotted, the full Drift matrix is needed to determine the selected lines.
#' @param Labels Optional. Vector with (character) labels of the lines to be plotted. The length of this vector equals the number of 1s in WhichElements (or equals q*q). By default, Labels = NULL, which renders labels with Greek letter of Phi (as a function of the time-interval) together with the indices (of outcome and predictor variables).
#' @param Col Optional. Vector with color values (integers) of the lines to be plotted. The length of this vector equals the number of 1s in WhichElements (or equals q*q). By default, Col = NULL, which renders the same color for effects that belong to the same outcome variable (i.e. a row in the Drift matrix). See \url{https://www.statmethods.net/advgraphs/parameters.html} for more information about the values.
#' @param Lty Optional. Vector with line type values (integers) of the lines to be plotted. The length of this vector equals the number of 1s in WhichElements (or equals q*q). By default, Lty = NULL, which renders solid lines for the autoregressive effects and the same type of dashed line for reciprocal effects (i.e., same type for Phi_ij as for Phi_ji). See \url{https://www.statmethods.net/advgraphs/parameters.html} for more information about the values.
#' @param Title Optional. A character or a list consisting of maximum 2 character-strings or 'expression' class objects that together represent the title of the Phi-plot. By default, Title = NULL, then the following code will be used for the title: as.list(expression(Phi(Delta[t])~plot), "How do the lagged parameters vary \\n as a function of the time-interval")). Note that the default 2-items list will result in 3 lines because of the use of '\\n'.
#' @param MaxMinPhi Work in progress, is available in PhiPlot(). Optional. An indicator (TRUE/FALSE) whether vertical lines for the optimum (maximum or minimum) should be added to the plot (TRUE) or not (FALSE). These values are obtained by the function MaxDeltaT(). By default, MaxMinPhi = FALSE; hence, by default, no vertical lines are added.
#'
#' @return This function returns a Phi-plot for a range of time intervals.
#' @author Rebecca M. Kuiper
#' @importFrom expm expm
#' @importFrom purrr map
#' @importFrom ggplot2 ggplot
#' @importFrom ggpubr ggarrange
#' @importFrom ggtext element_markdown
#' @import dplyr
#' @export
#' @examples
#'
#' # library(CTmeta)
#'
#' ### Make Phi-plot ###
#'
#' ## Example 1 ##
#'
#' # Phi(DeltaT)
#' DeltaT <- 1
#' Phi <- myPhi[1:2,1:2]
#' # or: Drift
#' Drift <- myDrift
#'
#' # Example 1.1: unstandardized Phi #
#' #
#' # Make plot of Phi
#' ggPhiPlot(DeltaT, Phi)
#' ggPhiPlot(DeltaT, Phi, Min = 0, Max = 10, Step = 0.01)           # Specifying range x-axis and precision
#' ggPhiPlot(DeltaT, Drift = Drift, Min = 0, Max = 10, Step = 0.01) # Using Drift instead of Phi
#'
#'
#' # Example 1.2: standardized Phi #
#' q <- dim(Phi)[1]
#' SigmaVAR <- diag(q) # for ease
#' ggPhiPlot(DeltaT, Phi, Stand = 1, SigmaVAR = SigmaVAR)
#' #
#' # Including minimum or maximum of Phi
#' ggPhiPlot(DeltaT, Phi, Stand = 1, SigmaVAR = SigmaVAR, MaxMinPhi = TRUE)
#'
#'
#' ## Example 2: input from fitted object of class "varest" ##
#'
#' DeltaT <- 1
#' data <- myData
#' if (!require("vars")) install.packages("vars")
#' library(vars)
#' out_VAR <- VAR(data, p = 1)
#'
#' # Example 2.1: unstandardized Phi #
#' ggPhiPlot(DeltaT, out_VAR)
#'
#' # Example 2.2: standardized Phi #
#' ggPhiPlot(DeltaT, out_VAR, Stand = 1)
#' # Example 2.3: a fitted object from the ctsem package (class 'ctStanFit') can be used in the same way #
#' # fit <- ctsem::ctFit(datalong = ..., model = ...)
#' # ggPhiPlot(Phi = fit)            # unstandardized Phi(DeltaT), based on the (posterior means of the) drift matrix
#' # ggPhiPlot(Phi = fit, Stand = 1) # standardized Phi(DeltaT), also using the diffusion matrix
#'
#'
#' ## Example 3: Change plot options ##
#' DeltaT <- 1
#' Phi <- myPhi[1:2,1:2]
#' q <- dim(Phi)[1]
#' SigmaVAR <- diag(q) # for ease
#' #
#' WhichElements <- matrix(1, ncol = q, nrow = q) # Now, all elements are 1
#' diag(WhichElements) <- 0 # Now, the autoregressive parameters are excluded by setting the diagonals to 0.
#' Lab <- c("12", "21")
#' Labels <- NULL
#' for(i in 1:length(Lab)){
#'  e <- bquote(expression(Phi(Delta[t])[.(Lab[i])]))
#'  Labels <- c(Labels, eval(e))
#' }
#' Col <- c(1,2)
#' Lty <- c(1,2)
#' # Standardized Phi
#' ggPhiPlot(DeltaT = 1, Phi, Stand = 1, SigmaVAR = SigmaVAR, Min = 0, Max = 10, Step = 0.05, WhichElements = WhichElements, Labels = Labels, Col = Col, Lty = Lty)
#'


ggPhiPlot <- function(DeltaT = 1, Phi = NULL, Drift = NULL, Stand = 0, SigmaVAR = NULL, Sigma = NULL, Gamma = NULL, Min = 0, Max = 10, Step = 0.05, WhichElements = NULL, Labels = NULL, Col = NULL, Lty = NULL, Title = NULL, MaxMinPhi = FALSE) {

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
# DeltaT = 1; Drift = NULL; Stand = 0; SigmaVAR = NULL; Sigma = NULL; Gamma = NULL; Min = 0; Max = 10; Step = 0.05; WhichElements = NULL; Labels = NULL; Col = NULL; Lty = NULL; Title = NULL; MaxMinPhi = FALSE
# library(expm); library(purrr); library(ggplot2); library(dplyr); library(ggpubr) # library(tidyverse)
# library(CTmeta); Phi <- myPhi[1:2,1:2]
#DeltaT = 1; Drift = NULL; Stand = 0; Sigma = NULL; Gamma = NULL; Min = 0; Max = 10; Step = 0.05; WhichElements = NULL; Labels = NULL; Col = NULL; Lty = NULL; Title = NULL; MaxMinPhi = FALSE
#DeltaT = 1; Drift = NULL; Stand = 0; Sigma = NULL; Gamma = NULL; Min = 0; Max = 10; Step = 0.05; Labels = NULL; Col = NULL; Lty = NULL; Title = NULL; MaxMinPhi = FALSE
#MaxMinPhi = TRUE

  # Note needed:
  #@import tidyverse
  #@import ggpubr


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
  if(Stand != 0 & Stand != 1){
    ErrorMessage <- (paste0("The argument Stand should be a 0 or a 1, not ", Stand))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(length(Min) != 1){
    ErrorMessage <- (paste0("The argument Min should be a scalar, that is, one number, that is, a vector with one element. Currently, Min = ", Min))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(length(Max) != 1){
    ErrorMessage <- (paste0("The argument Max should be a scalar, that is, one number, that is, a vector with one element. Currently, Max = ", Max))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(length(Step) != 1){
    ErrorMessage <- (paste0("The argument Step should be a scalar, that is, one number, that is, a vector with one element. Currently, Step = ", Step))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  if(!is.logical(MaxMinPhi) & MaxMinPhi != FALSE & MaxMinPhi != TRUE){
    ErrorMessage <- (paste0("The argument 'MaxMinPhi' should be T(RUE) or F(ALSE); or 1 or 0; not ", MaxMinPhi))
    return(ErrorMessage)
    stop(ErrorMessage)
  }
  #
  # Check on Phi
  if(any(class(Phi) == "varest")){
    Phi_VARest <- Acoef(Phi)[[1]]
    CTMp <- CTMparam(DeltaT, Phi_VARest)
    if(is.null(CTMp$ErrorMessage)){
      Drift <- CTMp$Drift  # Drift <- logm(Phi)/DeltaT  # Phi <- expm(Drift * DeltaT)
    }else{
      ErrorMessage <- CTMp$ErrorMessage
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  } else if(any(class(Phi) == "ctsemFit")){
    Drift <- summary(Phi)$DRIFT
  } else{

    if(is.null(Drift)){
      if(!is.null(Phi)){
        CTMp <- CTMparam(DeltaT, Phi)
        if(is.null(CTMp$ErrorMessage)){
          Drift <- CTMp$Drift  # Drift <- logm(Phi)/DeltaT  # Phi <- expm(Drift * DeltaT)
        }else{
          ErrorMessage <- CTMp$ErrorMessage
          return(ErrorMessage)
          stop(ErrorMessage)
        }
      }else{ # is.null(Phi)
        ErrorMessage <- ("Either the drift matrix Drift or the autoregressive matrix Phi should be input to the function.")
        #("Note that Phi(DeltaT) = expm(Drift*DeltaT).")
        return(ErrorMessage)
        stop(ErrorMessage)
      }
    }
    #
    # Check on B
    if(length(Drift) > 1){
      Check_B_or_Phi(B=-Drift)
      if(all(Re(eigen(Drift)$val) > 0)){
        cat("All (the real parts of) the eigenvalues of the drift matrix Drift are positive. Therefore. I assume the input for Drift was B = -A instead of A (or -Phi instead of Phi). I will use Drift = -B = A.")
        ("Note that Phi(DeltaT) = expm(-B*DeltaT) = expm(A*DeltaT) = expm(Drift*DeltaT).")
        catDrift = -Drift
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
  if(length(Drift) == 1){
    q <- 1
  }else{
    q <- dim(Drift)[1]
  }
  #
  #
  if(Stand == 1){
    # Check on SigmaVAR, Sigma, and Gamma
    if(any(class(Phi) == "varest")){
      SigmaVAR <- cov(resid(Phi))
      Phi <- Phi_VARest
      Gamma <- Gamma.fromVAR(Phi, SigmaVAR)
    }else if(any(class(Phi) == "ctsemFit")){
      Sigma <- summary(Phi)$DIFFUSION
      Gamma <- Gamma.fromCTM(Drift, Sigma)
    }else if(is.null(SigmaVAR) & is.null(Gamma) & is.null(Sigma)){ # All three unknown
      ErrorMessage <- (paste0("The arguments SigmaVAR, Sigma, or Gamma are not found: one should be part of the input (when Stand = 1). Notably, in case of the first matrix, specify 'SigmaVAR = SigmaVAR'."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }else if(is.null(Gamma)){ # Gamma unknown, calculate Gamma from Phi & SigmaVAR or Drift & Sigma

      if(!is.null(SigmaVAR)){ # SigmaVAR known, calculate Gamma from Phi & SigmaVAR

        # Check on SigmaVAR
        Check_SigmaVAR(SigmaVAR, q)

        # Calculate Gamma
        if(is.null(Phi)){
          if(q == 1){
            Phi <- exp(-B*DeltaT)
          }else{
            Phi <- expm(-B*DeltaT)
          }
        }
        Gamma <- Gamma.fromVAR(Phi, SigmaVAR)


      }else if(!is.null(Sigma)){ # Sigma known, calculate Gamma from Drift & Sigma

        # Check on Sigma
        Check_Sigma(Sigma, q)

        # Calculate Gamma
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
        Gamma <- Gamma.fromCTM(Drift, Sigma)

      }

    }else if(!is.null(Gamma)){ # Gamma known, only check on Gamma needed

      # Checks on Gamma
      Check_Gamma(Gamma, q)

    }

    # Standardize Drift and Gamma
    # Note: sqrt(diag(diag(Gamma))) is NOT used here -- for a 1x1 Gamma, diag(x) with a single
    # non-integer x is R's "create an x-by-x identity matrix" shorthand (see ?diag), not "a 1x1
    # matrix containing x"; and Check_Gamma() explicitly allows Gamma to be a bare scalar (not a
    # matrix at all) when q = 1, which diag()/nrow() on their own don't handle either. Coercing
    # via as.matrix(Gamma) first makes both diag(sqrt(diag(.)), nrow = nrow(.)) safe and correct
    # for every q, including q = 1 (see Calc CovMx stand Phi.r).
    Gamma_mat <- as.matrix(Gamma)
    Sxy <- diag(sqrt(diag(Gamma_mat)), nrow = nrow(Gamma_mat))
    Gamma <- solve(Sxy) %*% Gamma %*% solve(Sxy)
    Drift <- solve(Sxy) %*% Drift %*% Sxy
    #Sigma_s <- solve(Sxy) %*% Sigma %*% solve(Sxy)
  }
  #
  #
  if(!is.null(WhichElements)){
    # Check on WhichElements
    Check_WhichElts(WhichElements, q)
    nrLines <- sum(WhichElements)
  } else{
    WhichElements <- matrix(1, ncol = q, nrow = q)
    nrLines <- q*q #<- sum(WhichElements)
  }
  WhichTF <- matrix(as.logical(WhichElements), q, q)
  #
  if(!is.null(Labels)){
    if(length(Labels) != nrLines){
      ErrorMessage <- (paste0("The argument Labels should contain ", nrLines, " elements, that is, q*q or the number of 1s in WhichElements (or WhichElements is incorrectly specified); not ", length(Labels)))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    #if(any(!is.character(Labels))){ # Note: This does not suffice, since it could also be an expression
    #  ErrorMessage <- (paste0("The argument Labels should consist of solely characters."))
    #  stop(ErrorMessage)
    #}
  }
  if(!is.null(Col)){
    if(length(Col) != nrLines){
      ErrorMessage <- (paste0("The argument Col should contain ", nrLines, " elements, that is, q*q or the number of 1s in WhichElements (or WhichElements is incorrectly specified); not ", length(Col)))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    if(any(Col %% 1 != 0)){
      ErrorMessage <- (paste0("The argument Col should consist of solely integers."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  }
  if(!is.null(Lty)){
    if(length(Lty) != nrLines){
      ErrorMessage <- (paste0("The argument Lty should contain ", nrLines, " elements, that is, q*q or the number of 1s in WhichElements (or WhichElements is incorrectly specified); not ", length(Lty)))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    if(any(Lty %% 1 != 0)){
      ErrorMessage <- (paste0("The argument Lty should consist of solely integers."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
  }
  if(!is.null(Title)){
    if(length(Title) != 1 & !is.list(Title)){
      ErrorMessage <- (paste0("The argument Title should be a character or a list (containing at max 2 items)."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    if(length(Title) > 2){
      ErrorMessage <- (paste0("The list Title should at max contain 2 items. Currently, it consists of ", length(Title), " items."))
      return(ErrorMessage)
      stop(ErrorMessage)
    }
    # Option: Also check whether each element in list either a "call" or a 'character' is...
  }


  #def.par <- par(no.readonly = TRUE) # save default, for resetting...
  #par(def.par)  #- reset to default

  if(is.null(Labels)){
    #subscripts = NULL
    #for(i in 1:q){
    #  subscripts = c(subscripts, paste0(i, 1:q, sep=""))
    #}
    subscripts = NULL
    for(j in 1:q){
      for(i in 1:q){
        if(WhichElements[j,i] == 1){
          subscripts = c(subscripts, paste0(j, i, sep=""))
        }
      }
    }
    legendT = NULL
    for(i in 1:length(subscripts)){
      e <- bquote(expression(Phi(Delta[t])[.(subscripts[i])]))
      legendT <- c(legendT, eval(e))
    }
  } else{
    legendT <- as.vector(Labels)
  }

  if(is.null(Title)){
    Title_1 <- expression(Phi(Delta[t])~plot)
    Title_2 <- "How do the lagged parameters vary \n as a function of the time-interval"
  }else{
    if(length(Title) == 1){
      if(is.list(Title)){
        Title_1 <- Title[[1]]
      }else{
        Title_1 <- Title
      }
      Title_2 <- NULL
    }else if(length(Title) == 2){
      Title_1 <- Title[[1]]
      Title_2 <- Title[[2]]
    }
  }

  if(is.null(Col)){
    Col_mx <- matrix(NA, ncol = q, nrow = q)
    for(i in 1:q){
      Col_mx[i, 1:q] <- i
    }
    Col <- t(Col_mx)[t(WhichTF)]
    #Col <- as.vector(t(Col_mx))
  }
  #
  if(is.null(Lty)){
    #There exist 5 'integer valued' line styles  besides the "solid" one.
    #Hence, if there are more than 5 off-diagonals (i.e., q > 3), then use other way of specifying line styles.
    Lty_mx <- matrix(NA, ncol = q, nrow = q)
    if(q <= 3){
      diag(Lty_mx) <- 1
      Lty_mx[upper.tri(Lty_mx, diag = FALSE)] <- 2:(1+length(Lty_mx[upper.tri(Lty_mx, diag = FALSE)]))
      Lty_mx[lower.tri(Lty_mx, diag = FALSE)] <- Lty_mx[upper.tri(Lty_mx, diag = FALSE)]
    }else{
      diag(Lty_mx) <- "solid"
      for(i in 1:(q-1)){
        for(j in (i+1):q){
          Lty_mx[i,j] <- paste0(i,j)
        }
      }
      Lty_mx[lower.tri(Lty_mx, diag = FALSE)] <- Lty_mx[upper.tri(Lty_mx, diag = FALSE)]
    }
    Lty <- t(Lty_mx)[t(WhichTF)]
    #Lty <- as.vector(t(Lty_mx))
  }
  #
  LWD_P <- 0.75 #2.5
  LWD_0 <- 0.25 #1.5
  LWD <- rep(LWD_P, length(Lty))


###############################################################################################


  # (No longer closing all graphics devices here: that is not needed for a ggplot and it also closed the device that, e.g., Shiny or R Markdown draws in)


  # There are TWO independent reasons the drift matrix Drift is not the only real matrix that
  # exponentiates to this Phi ("aliasing"): (1) COMPLEX eigenvalues, where each conjugate pair has
  # its own branch/frequency ambiguity, and (2) REPEATED (diagonalizable) eigenvalues -- eigenvalues
  # that coincide EXACTLY (not just eigenvalues that merely share a real part, i.e. a different
  # oscillation frequency, which is safe) -- which allow an additional "mixing" freedom between the
  # repeated eigen-directions. See HelpFile_Check_RepeatedEV.R for both mechanisms.
  EVInfo <- if(q > 1) Check_RepeatedEV(Drift) else list(HasComplexEV = FALSE, HasRepeatedEV = FALSE)
  complex <- EVInfo$HasComplexEV
  repeatedEV <- EVInfo$HasRepeatedEV
  multi <- complex || repeatedEV
  # Which construction(s) illustrate the aliasing family, as a list of (N, use) specs -- one per
  # illustrative alternative-A plot. When only ONE mechanism applies, both illustrative plots use
  # that same mechanism (N = 1 and N = 2, as before). When Drift has BOTH complex eigenvalues and a
  # SEPARATE repeated (diagonalizable) cluster, one plot illustrates each mechanism instead (both
  # at N = 1), so both reasons are actually shown, not just named.
  AliasSpecs <- if(complex && repeatedEV){
    list(list(N = 1, use = "complex"), list(N = 1, use = "repeated"))
  }else if(complex){
    list(list(N = 1, use = "complex"), list(N = 2, use = "complex"))
  }else{ # repeatedEV only
    list(list(N = 1, use = "repeated"), list(N = 2, use = "repeated"))
  }
  if(multi){
    Reasons <- c(if(complex) "complex eigenvalues", if(repeatedEV) "repeated (coinciding) eigenvalues")
    PlotsTxt <- if(complex && repeatedEV) "One alternative drift matrix per reason is" else "Two such alternative drift matrices are"
    cat("Note: Phi has ", paste(Reasons, collapse = " and "), ". Because of this, there are multiple drift matrices belonging to this Phi (though there is just one Phi corresponding to those drift matrices). ", PlotsTxt, " shown below (in addition to the original one), to illustrate this.\n", sep = "")
  }


  DeltaTs<-seq(Min,Max,by=Step)

  PhiDeltaTsDF <- map(DeltaTs, function(x) {
    if(length(Drift) == 1) {exp(Drift * x)}
    else {expm(Drift * x)}
  }) %>%
    map(function(x) data.frame(Values = as.vector(t(x)))) %>%
    bind_rows %>%
    #bind_cols(WhichElements = rep(as.vector(WhichElements), length(DeltaTs))) %>%
    bind_cols(WhichElements = rep(as.vector(t(WhichElements)), length(DeltaTs))) %>%
    filter(WhichElements == 1) %>%
    bind_cols(DeltaTs = rep(DeltaTs, each = sum(WhichElements)),
              Color = rep(as.character(Col), length(DeltaTs)),
              LineType = rep(as.character(Lty), length(DeltaTs)),
              Labels = rep(as.character(legendT), length(DeltaTs)))

  Xlab <- expression(Time-interval~(Delta[t]))
  Ylab <- expression(Phi(Delta[t])~values)
  #
  # Determine limits y based on what to be plotted (and making sure 0 is in it)
  min_y <- min(PhiDeltaTsDF$Values, 0)
  max_y <- max(PhiDeltaTsDF$Values, 0)
  phi_plot <- ggplot(PhiDeltaTsDF, aes(DeltaTs, Values, color = Labels, linetype = Labels)) +
    geom_line(lwd = LWD_P) +
    geom_abline(intercept = 0, slope = 0, alpha = .5) + # alpha = transparency of the line
    scale_linetype_manual(name = " ", values = Lty, labels = legendT) +
    scale_color_manual(name = " ", values = Col, labels = legendT) +
    ylab(Ylab) +
    xlab(Xlab) +
    #labs(title = as.expression(Title_1),
    #     subtitle = as.expression(Title_2)) +
    ggtitle(as.expression(Title_1), subtitle = Title_2) +
    theme_classic() +
    theme(plot.title = element_text(margin = margin(t = 20))) +
    #ylim(min_y,max_y) +
    theme(
      legend.key.width = unit(1.5, "lines"),
      legend.box.margin = margin(0, 20, 0, 0),
      legend.text = element_text(size = 10)
    ) #; phi_plot

  #Add lines for max or min of Phi (if MaxMinPhi == TRUE)
  if(MaxMinPhi == FALSE){
    # Bug fix: this used to be 'phi_plot + ylim(min_y,max_y)' without assigning the result back to
    # phi_plot, so the intended "always include the 0 reference line" y-axis was silently discarded
    # and phi_plot kept ggplot's tight auto-range instead. That made the top-left panel's y-axis
    # inconsistent with the other panels in the multi-plot figure (which DO get ylim(min_y,max_y)),
    # and could visually hide how close/flat a line really is relative to 0.
    phi_plot <- phi_plot + ylim(min_y,max_y)
  } else if(MaxMinPhi == TRUE){
    if(is.null(Phi)){
      Phi <- expm(Drift*DeltaT)
    }
    MaxD <- MaxDeltaT(DeltaT, Phi = Phi)
    #MaxD <- MaxDeltaT(DeltaT, Drift = Drift)
   if(is.null(MaxD$ErrorMessage)){ # TO DO werkt dit?
     # TO DO evt kijken naar alle oplossingen! Nu alleen eerste.
     Max_DeltaT <- t(MaxD$DeltaT_MinOrMaxPhi)[t(WhichTF)]
     Phi_MinMax <- t(MaxD$MinOrMaxPhi)[t(WhichTF)]
     # Select the one in plot range
     # (Elements without a minimum/maximum for DeltaT > 0 are NA in the output of MaxDeltaT() and are skipped.)
     InRange <- !is.na(Max_DeltaT) & Max_DeltaT > Min & Max_DeltaT <= Max
     Max_DeltaT_range <- Max_DeltaT[InRange]
     Phi_MinMax_range <- Phi_MinMax[InRange]
     Lty_range <- Lty[InRange]
     Col_range <- Col[InRange]
     #
     segment_data = data.frame(
       x = Max_DeltaT_range,
       xend = Max_DeltaT_range,
       y = rep(0, length(Phi_MinMax_range)), #rep(max(min_y, 0), length(Phi_MinMax_range)),
       yend = Phi_MinMax_range
     )
     WhichNonZero <- (segment_data$yend-segment_data$y != 0)
     segment_data_NonZero <- segment_data[segment_data$yend-segment_data$y != 0,]
     segment_data_NonZero$yend[(segment_data_NonZero$yend > max_y)] <- max_y
     segment_data_NonZero$yend[(segment_data_NonZero$yend < min_y)] <- min_y
     Lty_segment <- Lty_range[WhichNonZero]
     Col_segment <- Col_range[WhichNonZero]
     #
     phi_plot <- phi_plot +
       geom_segment(data = segment_data_NonZero, aes(x = x, y = y, xend = xend, yend = yend),
                    linetype=Lty_segment, colour=Col_segment, linewidth=LWD_0)
     #
     extra_x <- round(segment_data_NonZero$x, 2)
     extra_y <- round(segment_data_NonZero$yend, 2)
     xbreaks <- ggplot_build(phi_plot)$layout$panel_params[[1]]$x$breaks
     ybreaks <- ggplot_build(phi_plot)$layout$panel_params[[1]]$y$breaks
     xbreaks <- xbreaks[!is.na(xbreaks)]
     ybreaks <- ybreaks[!is.na(ybreaks)]
     breaks_x <- c(xbreaks, extra_x)
     breaks_y <- c(ybreaks, extra_y)
     col_extra_x <- c(rep("black", length(xbreaks)), rep("darkgray", length(extra_x)))
     size_extra_x <- c(rep(10, length(xbreaks)), rep(7, length(extra_x)))
     col_extra_y <- c(rep("black", length(ybreaks)), rep("darkgray", length(extra_y)))
     size_extra_y <- c(rep(10, length(ybreaks)), rep(7, length(extra_y)))
     phi_plot <- phi_plot +
      scale_x_continuous(breaks = breaks_x) +
      scale_y_continuous(breaks = breaks_y) +
      theme(axis.text.x = ggtext::element_markdown(angle = 90, colour = col_extra_x, size = size_extra_x),
           axis.text.y = ggtext::element_markdown(angle = 0, colour = col_extra_y, size = size_extra_y))
    #phi_plot
    } else{
     ErrorMessage <- MaxD$ErrorMessage
     return(ErrorMessage)
     # TO DO is dit nu informatief?
     # TO DO zegt ws iets als
     # Error in DiagDt$ErrorMessage : $ operator is invalid for atomic vectors
   }
  }



  if(multi){

    # Multiple solutions and add 3 plots (2 for 2 different solutions and one scatter plot)
    Title_1_N2 <- expression(Phi(Delta[t])~scatter~plot~'for'~multiples~of~Delta[t])
    Title_2_N2 <- expression(Note~that~'for'~multiples~of~Delta[t]~Phi(Delta[t])~is~unique)
    #Title_2_N2 <- expression(paste("Note that for multiples of ", Delta[t], "\n", Phi(Delta[t]), "is unique"))

    EigenDrift <- eigen(Drift)

    PhiDeltaTsDF_L <- list(NULL)
    Title_2_N_L <- list(NULL)

    for(idx in 1:2){ # Note: last plot is scatter plot. AliasSpecs[[idx]] gives (N, use) for this panel.
      spec <- AliasSpecs[[idx]]
      Title_2_N_L[[idx]] <- if(spec$use == "complex"){
        "using an 'aliasing' matrix \n (i.e., another solution for A)"
      }else{ # spec$use == "repeated"
        "using an 'aliasing' matrix \n (another A; repeated eigenvalue)"
      }
      RepeatedEVInfo_forPlot <- if(spec$use == "repeated") EVInfo else NULL
      # Construct_Aliasing_Drift() builds a genuinely different real drift matrix that still
      # exponentiates to the exact same Phi(DeltaT); see HelpFile_Check_RepeatedEV.R.
      Drift_N <- Construct_Aliasing_Drift(Drift, DeltaT, N = spec$N, use = spec$use, EV = EigenDrift, RepeatedEVInfo = RepeatedEVInfo_forPlot)
      #
      PhiDeltaTsDF_N <- map(DeltaTs, function(x) {
        expm(Drift_N * x)
        }) %>%
        map(function(x) data.frame(Values = as.vector(t(x)))) %>%
        bind_rows %>%
        # Bug fix: Values is built from as.vector(t(x)), i.e. row-major order; WhichElements must be
        # transposed (as.vector(t(WhichElements))) the same way the original phi_plot data does
        # above, otherwise -- for any WhichElements that is not symmetric -- the filter keeps the
        # wrong matrix cells here, and the surviving rows get mislabeled/miscolored (they end up
        # tagged with a *different* Phi_ij's label/color than the values actually plotted).
        bind_cols(WhichElements = rep(as.vector(t(WhichElements)), length(DeltaTs))) %>%
        filter(WhichElements == 1) %>%
        bind_cols(DeltaTs = rep(DeltaTs, each = sum(WhichElements)),
                  Color = rep(as.character(Col), length(DeltaTs)),
                  LineType = rep(as.character(Lty), length(DeltaTs)),
                  Labels = rep(as.character(legendT), length(DeltaTs)))

      PhiDeltaTsDF_L[[idx]] <- PhiDeltaTsDF_N
      #
    }
    # In case last plot is scatter plot
    # In last plot a scatter plot, for multiples of DeltaT, from Min to Max.
    Min_ <- Min + Min%%DeltaT # last part is remainder after integer division
    Max_ <- Max - Max%%DeltaT # last part is remainder after integer division
    DeltaTs <- seq(Min_, Max_, by=DeltaT)
    #
    PhiDeltaTsDF_4 <- map(DeltaTs, function(x) {
      expm(Drift_N * x)
    }) %>%
      map(function(x) data.frame(Values = as.vector(t(x)))) %>%
      bind_rows %>%
      # Bug fix: same row-major/column-major mismatch as above, for the scatter (multiples-of-DeltaT) panel.
      bind_cols(WhichElements = rep(as.vector(t(WhichElements)), length(DeltaTs))) %>%
      filter(WhichElements == 1) %>%
      bind_cols(DeltaTs = rep(DeltaTs, each = sum(WhichElements)),
                Color = rep(as.character(Col), length(DeltaTs)),
                LineType = rep(as.character(Lty), length(DeltaTs)),
                Labels = rep(as.character(legendT), length(DeltaTs)))

    for (i in 1:2) {
      p.plot <- ggplot(PhiDeltaTsDF_L[[i]], aes(DeltaTs, Values, color = Labels, linetype = Labels)) +
        geom_line(lwd = LWD_P) +
        geom_abline(intercept = 0, slope = 0, alpha = .5) +
        scale_linetype_manual(name = " ", values = Lty, labels = legendT) +
        scale_color_manual(name = " ", values = Col, labels = legendT) +
        ylab(Ylab) +
        xlab(Xlab) +
        #labs(title = as.expression(Title_1),
        #     subtitle = Title_2_N_L[[i]]) +
        ggtitle(as.expression(Title_1), subtitle = Title_2_N_L[[i]]) +
        theme_classic() +
        theme(plot.title = element_text(margin = margin(t = 20))) +
        ylim(min_y,max_y) +
        theme(
          legend.key.width = unit(2, "lines"),
          legend.spacing.x = unit(1.5, "lines"),
          #legend.text = element_text(size = 12)
          legend.text = element_text(size = 10)
        )

      PlotName <- paste0("Plot_", i)
      assign(PlotName, p.plot)
      #Plot_1
      #Plot_2
    }

    # Point shapes for the scatter plot: the line types (Lty) are used as shapes when they are integers.
    # Bug fix: for q > 3 the default line types are character strings ("solid", "12", "13", ...), which are
    # valid line types but not valid point shapes; then each distinct line type is mapped to its own
    # integer shape (so that Phi_ij and Phi_ji again get the same shape, as they get the same line type).
    if(is.numeric(Lty)){
      Shape <- Lty
    }else{
      Shape <- ((match(Lty, unique(Lty)) - 1) %% 25) + 1
    }
    Plot_3 <- ggplot(PhiDeltaTsDF_4, aes(DeltaTs, Values, color = Labels, shape = Labels)) +
    geom_point(show.legend = ) +
    geom_abline(intercept = 0, slope = 0, alpha = .5) +
    scale_shape_manual(name = " ", values = Shape, labels = legendT) +
    scale_color_manual(name = " ", values = Col, labels = legendT) +
    ylab(Ylab) +
    xlab(Xlab) +
    #labs(title = as.expression(Title_1_N2),
    #     subtitle = as.expression(Title_2_N2)) +
    ggtitle(as.expression(Title_1_N2), subtitle = Title_2_N2) +
    theme_classic() +
    theme(plot.title = element_text(margin = margin(t = 20))) +
    ylim(min_y,max_y) +
    theme(
      legend.key.width = unit(2, "lines"),
      legend.spacing.x = unit(1.5, "lines"),
      #legend.text = element_text(size = 12)
      legend.text = element_text(size = 10)
    )
    # Plot_3

    Plot <- phi_plot + theme(legend.position = "none")
    Plot_2_ <- Plot_2 + theme(legend.position = "none")
    Plot_complex <- ggarrange(plotlist = list(Plot, Plot_1, Plot_2_, Plot_3), ncol = 2, nrow = 2,
              widths = c(3,4)) # %>% show

    final <- list(PhiPlot = phi_plot,
                  complex = complex,
                  repeatedEV = repeatedEV,
                  AliasReasons = sapply(AliasSpecs, function(s) s$use),
                  PhiPlot_aliasing_1 = Plot_1,
                  PhiPlot_aliasing_2 = Plot_2,
                  PhiPlot_scatter = Plot_3,
                  PhiPlot_all = Plot_complex)
    print(Plot_complex)

  }else{ # if not multi, then only one plot
    final <- list(PhiPlot = phi_plot,
                  complex = complex,
                  repeatedEV = repeatedEV)
    print(phi_plot)
  }


  ############################################################################################################

  #final <- list(.. = ...)
  return(invisible(final))

}


