#' Phi-plot of Phi based on its underlying drift matrix
#' This function makes a Phi-plot of Phi(DeltaT) for a range of time intervals based on its underlying drift matrix. There is also an interactive web application on my website to create a Phi-plot: Phi-and-Psi-Plots and Find DeltaT (\url{https://www.uu.nl/staff/RMKuiper/Websites\%20\%2F\%20Shiny\%20apps}).
#'
#' @param DeltaT Optional. The time interval used. By default, DeltaT = 1.
#' @param Phi Matrix of size q times q of (un)standardized lagged effects. Note that the Phi (or Drift) matrix should be standardized to make a fair comparison between cross-lagged effects.
#' It also takes a fitted object from the classes "ctStanFit" (from the ctFit()/ctStanFit() function in the current ctsem package (version 3 and later); the posterior means (or, with optimize = TRUE, point estimates) of the drift and diffusion matrices are used), "ctsemFit" (from the ctFit() function in older ctsem versions, now in ctsemOMX), "varest" of order 1 (from VAR(..., p = 1) in the vars package), and "Arima" of an AR(1) model (from arima(..., order = c(1, 0, 0)) in the stats package). Since a VAR(p) model with p > 1 and other ARIMA models do not correspond to a first-order continuous-time model, an error is given for those; see example below. From such an object, the (standardized) Drift matrix is calculated/extracted.
#' @param Drift Optional (either Phi or Drift). Underlying continuous-time lagged effects matrix (i.e., Drift matrix) of the discrete-time lagged effects matrix Phi(DeltaT). By default, input for Phi is used; only when Phi = NULL, Drift will be used.
#' @param Stand Optional. Indicator for whether Phi (or Drift) should be standardized (1) or not (0). In case Stand = 1, one of the following matrices should be input as well: SigmaVAR, Sigma, or Gamma  (or it is extracted from a fitted object). By default, Stand = 0.
#' @param SigmaVAR Optional (if Stand = 1, then either SigmaVAR, Sigma, or Gamma needed). Residual covariance matrix of the first-order discrete-time vector autoregressive (DT-VAR(1)) model.
#' @param Sigma Optional (if Stand = 1, then either SigmaVAR, Sigma, or Gamma needed). Residual covariance matrix of the first-order continuous-time (CT-VAR(1)) model, that is, the diffusion matrix.
#' @param Gamma Optional (either SigmaVAR, Sigma, or Gamma). Stationary covariance matrix, that is, the contemporaneous covariance matrix of the data.
#' @param Min Optional. Minimum time interval used in the Phi-plot. By default, Min = 0.
#' @param Max Optional. Maximum time interval used in the Phi-plot. By default, Max = 10.
#' @param Step Optional. The step-size taken in the time intervals. By default, Step = 0.05. Hence, using the defaults, the Phi-plots is based on the values of Phi(DeltaT) for DeltaT = 0, 0.05, 0.10, ..., 10. Note: Especially in case of complex eigenvalues, this step size should be very small (then, the oscillating behavior can be seen best).
#' @param WhichElements Optional. Matrix of same size as Drift denoting which element/line should be plotted (1) or not (0). By default, WhichElements = NULL. Note that even though not all lines have to be plotted, the full Drift matrix is needed to determine the selected lines.
#' @param Labels Optional. Vector with (character) labels of the lines to be plotted. The length of this vector equals the number of 1s in WhichElements (or equals q*q). By default, Labels = NULL, which renders labels with Greek letter of Phi (as a function of the time interval) together with the indices (of outcome and predictor variables).
#' @param Col Optional. Vector with color values (integers) of the lines to be plotted. The length of this vector equals the number of 1s in WhichElements (or equals q*q). By default, Col = NULL, which renders the same color for effects that belong to the same outcome variable (i.e. a row in the Drift matrix). See \url{https://www.statmethods.net/advgraphs/parameters.html} for more information about the values.
#' @param Lty Optional. Vector with line type values (integers) of the lines to be plotted. The length of this vector equals the number of 1s in WhichElements (or equals q*q). By default, Lty = NULL, which renders solid lines for the autoregressive effects and the same type of dashed line for reciprocal effects (i.e., same type for Phi_ij as for Phi_ji). See \url{https://www.statmethods.net/advgraphs/parameters.html} for more information about the values.
#' @param Title Optional. A character or a list consisting of maximum 3 character-strings or 'expression' class objects that together represent the title of the Phi-plot. By default, Title = NULL, then the following code will be used for the title: as.list(expression(Phi(Delta[t])~plot), "How do the lagged parameters vary", "as a function of the time interval?").
#' @param MaxMinPhi Optional. An indicator (TRUE/FALSE) whether vertical lines for the optimum (maximum or minimum) should be added to the plot (TRUE) or not (FALSE). These values are obtained by the function MaxDeltaT(). By default, MaxMinPhi = FALSE; hence, by default, no vertical lines are added.
#'
#' @return This function returns a Phi-plot for a range of time intervals.
#' @author Rebecca M. Kuiper
#' @importFrom expm expm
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
#' PhiPlot(DeltaT, Phi)
#' PhiPlot(DeltaT, Phi, Min = 0, Max = 10, Step = 0.01)           # Specifying range x-axis and precision
#' PhiPlot(DeltaT, Drift = Drift, Min = 0, Max = 10, Step = 0.01) # Using Drift instead of Phi
#'
#'
#' # Example 1.2: standardized Phi #
#' q <- dim(Phi)[1]
#' SigmaVAR <- diag(q) # for ease
#' PhiPlot(DeltaT, Phi, Stand = 1, SigmaVAR = SigmaVAR)
#' #
#' # Including minimum or maximum of Phi
#' PhiPlot(DeltaT, Phi, Stand = 1, SigmaVAR = SigmaVAR, MaxMinPhi = TRUE)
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
#' PhiPlot(DeltaT, out_VAR)
#'
#' # Example 2.2: standardized Phi #
#' PhiPlot(DeltaT, out_VAR, Stand = 1)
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
#' PhiPlot(DeltaT = 1, Phi, Stand = 1, SigmaVAR = SigmaVAR, Min = 0, Max = 10, Step = 0.05, WhichElements = WhichElements, Labels = Labels, Col = Col, Lty = Lty)
#'


PhiPlot <- function(DeltaT = 1, Phi = NULL, Drift = NULL, Stand = 0, SigmaVAR = NULL, Sigma = NULL, Gamma = NULL, Min = 0, Max = 10, Step = 0.05, WhichElements = NULL, Labels = NULL, Col = NULL, Lty = NULL, Title = NULL, MaxMinPhi = FALSE) {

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
  #Min = 0; Max = 10; Step = 0.05; WhichElements = NULL; Labels = NULL; Col = NULL; Lty = NULL; Title = NULL; MaxMinPhi = FALSE
  #DeltaT = 1; Drift = NULL; Stand = 0; SigmaVAR = NULL; Sigma = NULL; Gamma = NULL; Min = 0; Max = 10; Step = 0.05; WhichElements = NULL; Labels = NULL; Col = NULL; Lty = NULL; Title = NULL; MaxMinPhi = FALSE
  #DeltaT = 1; Drift = NULL; Stand = 0; SigmaVAR = NULL; Sigma = NULL; Gamma = NULL; Min = 0; Max = 10; Step = 0.05; Labels = NULL; Col = NULL; Lty = NULL; Title = NULL; MaxMinPhi = FALSE
  #MaxMinPhi = TRUE

  #  #######################################################################################################################
  #
  #  #if (!require("expm")) install.packages("expm")
  #  library(expm)
  #
  #  #######################################################################################################################

  # Checks:
  if(length(DeltaT) != 1){
    #ErrorMessage <- (paste0("The argument DeltaT should be a scalar (i.e., one number or a vector with one element). In the given input, DeltaT = ", DeltaT))
    if(is.matrix(DeltaT)){
      ErrorMessage1 <- (paste0("The argument DeltaT should be a scalar (i.e., one number or a vector/matrix with one element). In the given input, DeltaT is a matrix with dimensions "))
      Value1 <- paste(dim(DeltaT), collapse = " x ")
      ErrorMessage2 <- (paste0(" and contains the values "))
      Value2 <- paste(DeltaT, collapse = "|")
      stop(ErrorMessage1, Value1, ErrorMessage2, Value2)
    }else{
      ErrorMessage <- (paste0("The argument DeltaT should be a scalar (i.e., one number or a vector/matrix with one element). In the given input, DeltaT contains the values "))
      Value <- paste(DeltaT, collapse = "|")
      stop(ErrorMessage, Value)
    }
  }
  if(Stand != 0 & Stand != 1){
    ErrorMessage <- (paste0("The argument Stand should be a 0 or a 1, not ", Stand))
    stop(ErrorMessage)
  }
  if(length(Min) != 1){
    ErrorMessage <- (paste0("The argument Min should be a scalar (i.e., one number or a vector with one element). In the given input, Min = ", Min))
    stop(ErrorMessage)
  }
  if(length(Max) != 1){
    ErrorMessage <- (paste0("The argument Max should be a scalar (i.e., one number or a vector with one element). In the given input, Max = ", Max))
    stop(ErrorMessage)
  }
  if(length(Step) != 1){
    ErrorMessage <- (paste0("The argument Step should be a scalar (i.e., one number or a vector with one element). In the given input, Step = ", Step))
    stop(ErrorMessage)
  }
  if(!is.logical(MaxMinPhi) & MaxMinPhi != FALSE & MaxMinPhi != TRUE){
    ErrorMessage <- (paste0("The argument 'MaxMinPhi' should be T(RUE) or F(ALSE) (or 1 or 0), not ", MaxMinPhi))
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
          stop(ErrorMessage)
        }
      }else{ # is.null(Phi)
        cat("Either the drift matrix Drift or the autoregressive matrix Phi should be input to the function.")
        #("Note that Phi(DeltaT) = expm(Drift*DeltaT).")
        stop(ErrorMessage)
      }
    }
    #
    # Check on B
    if(length(Drift) > 1){
      Check_B_or_Phi(B=-Drift)
      if(all(Re(eigen(Drift)$val) > 0)){
        cat("All (the real parts of) the eigenvalues of the drift matrix Drift are positive. Therefore, it is assumed the input for Drift was B = -A instead of A (or -Phi instead of Phi). Drift = -B = A will be used.")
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
      ErrorMessage <- (paste0("One of the arguments SigmaVAR, Sigma, or Gamma is not found: it should be part of the input (when Stand = 1). In case of the first matrix, specify 'SigmaVAR = SigmaVAR'."))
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
    #Which <- which(t(WhichElements) == 1)
  } else{
    WhichElements <- matrix(1, ncol = q, nrow = q)
    nrLines <- q*q #<- sum(WhichElements)
    #Which <- which(t(WhichElements) == 1) # 1 : q*q
  }
  WhichTF <- matrix(as.logical(WhichElements), q, q)
  #
  if(!is.null(Labels)){
    if(length(Labels) != nrLines){
      ErrorMessage <- (paste0("The argument Labels should contain ", nrLines, " elements, that is, q*q or the number of 1s in WhichElements (or WhichElements is incorrectly specified); not ", length(Labels)))
      stop(ErrorMessage)
    }
    #if(any(!is.character(Labels))){ # Note: This does not suffice, since it could also be an expression
    #  ErrorMessage <- (paste0("The argument Labels should consist of solely characters."))
    #  return(ErrorMessage)
    #  stop(ErrorMessage)
    #}
  }
  if(!is.null(Col)){
    if(length(Col) != nrLines){
      ErrorMessage <- (paste0("The argument Col should contain ", nrLines, " elements, that is, q*q or the number of 1s in WhichElements (or WhichElements is incorrectly specified); not ", length(Col)))
      stop(ErrorMessage)
    }
    if(any(Col %% 1 != 0)){
      ErrorMessage <- (paste0("The argument Col should consist solely of integers."))
      stop(ErrorMessage)
    }
  }
  if(!is.null(Lty)){
    if(length(Lty) != nrLines){
      ErrorMessage <- (paste0("The argument Lty should contain ", nrLines, " elements, that is, q*q or the number of 1s in WhichElements (or WhichElements is incorrectly specified); not ", length(Lty)))
      stop(ErrorMessage)
    }
    if(any(Lty %% 1 != 0)){
      ErrorMessage <- (paste0("The argument Lty should consist solely of integers."))
      stop(ErrorMessage)
    }
  }
  if(!is.null(Title)){
    if(length(Title) != 1 & !is.list(Title)){
      ErrorMessage <- (paste0("The argument Title should be a character or a list (containing maximum 3 items)."))
      stop(ErrorMessage)
    }
    if(length(Title) > 3){
      ErrorMessage <- (paste0("The list Title should contain maximum 3 items. In the given input, it consists of ", length(Title), " items."))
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
    Title_2 <- "How do the lagged parameters vary"
    #Title_2 <- "How do the overall lagged parameters"
    Title_3 <- "as a function of the time interval?"
  }else{
    Title_1 <- NULL
    Title_2 <- NULL
    if(length(Title) == 1){
      if(is.list(Title)){
        Title_3 <- Title[[1]]
      }else{
        Title_3 <- Title
      }
    }else if(length(Title) == 2){
      Title_2 <- Title[[1]]
      Title_3 <- Title[[2]]
    }else if(length(Title) == 3){
      Title_1 <- Title[[1]]
      Title_2 <- Title[[2]]
      Title_3 <- Title[[3]]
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
  LWD_P <- 2.5
  LWD_0 <- 1.5
  LWD <- rep(LWD_P, length(Lty))


  ##########################################################################################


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

  if(multi){
    op_all <- par(no.readonly = TRUE); on.exit(par(op_all), add = TRUE) # restore the user's graphics parameters on exit
    par(mar = c(5.1, 4.1, 4.1, 2.1)) # reset the margins to their defaults (instead of closing all graphics devices, which also closed the device that, e.g., Shiny or R Markdown draws in)
    # Multiple solutions, then 2x2 plots
    op <- par(mfrow=c(2,2))
    nf <- layout(matrix(c(1,2,5,3,4,6),2,3,byrow = TRUE), c(3,3,1), c(2,2,1), TRUE)
    #layout.show(nf)
  } else{
    op <- par(mfrow=c(1,1))
    #
    op_all <- par(no.readonly = TRUE); on.exit(par(op_all), add = TRUE) # restore the user's graphics parameters on exit
    par(mar = c(5.1, 4.1, 4.1, 2.1)) # reset the margins to their defaults (instead of closing all graphics devices, which also closed the device that, e.g., Shiny or R Markdown draws in)
    par(mar=c(par('mar')[1:3], 0)) # optional, removes extraneous right inner margin space
    # calculate right margin width in ndc (legend width determined without creating an extra, blank, page)
    w <- 1.5 * .LegendWidthNDC(legendT, Lty, LWD, Col)
    par(omd=c(0, 1-w, 0, 1))
    #
  }


  DeltaTs<-seq(Min,Max,by=Step)
  #
  PhiDeltaTs<-array(data=NA,dim=c(q,q,length(DeltaTs)))
  if(length(Drift) == 1){
    for(i in 1:length(DeltaTs)){
      PhiDeltaTs[,,i]<-exp(Drift*DeltaTs[i])
    }
  }else{
    for(i in 1:length(DeltaTs)){
      PhiDeltaTs[,,i]<-expm(Drift*DeltaTs[i])
    }
  }

  Xlab <- expression(Time~interval~(Delta[t]))
  Ylab <- expression(Phi(Delta[t])~values)
  #
  # Determine YLIM based on what to be plotted (and making sure 0 is in it)
  #YLIM=c(min(PhiDeltaTs), max(PhiDeltaTs))
  WhichTF_array <- array(WhichTF, dim = dim(PhiDeltaTs))
  EltsInPlot <- PhiDeltaTs[WhichTF_array] # Note: this goes by column, not row; but does not matter for determining min and max.
  YLIM=c(min(EltsInPlot, 0), max(EltsInPlot, 0))
  #
  #wd <- getwd()
  #dev.copy(png, filename = paste0(wd, "/www/PhiPlot.png"))
  teller <- 1
  phi_plot <- plot(y=rep(0, length(DeltaTs)), x=DeltaTs, type="l", ylim=YLIM,
       #ylab = expression(Overall~Phi(Delta[t])~values),
       ylab = Ylab,
       xlab = Xlab,
       col=1000, lwd=LWD_0, lty=1,
       main = mtext(side=3, line=2, adj=0, as.expression(Title_1)),
       sub = mtext(side=3, line=c(1,0), adj=0, c(as.expression(Title_2), as.expression(Title_3)))
  )
  #
  teller <- 0
  for(j in 1:q){
    for(i in 1:q){
      if(WhichElements[j,i] == 1){
        teller <- teller + 1
        #lines(y=PhiDeltaTs[j,i,], x=DeltaTs, col=Col[Which[teller]], lwd=LWD_P, lty=Lty[Which[teller]])
        lines(y=PhiDeltaTs[j,i,], x=DeltaTs, col=Col[teller], lwd=LWD_P, lty=Lty[teller])
      }
    }
  }

  #Add lines for max or min of Phi (if MaxMinPhi == TRUE)
  # TO DO evt kijken naar alle oplossingen! Nu alleen eerste.
  if(MaxMinPhi == TRUE){
    if(is.null(Phi)){
      Phi <- expm(Drift*DeltaT)
    }
    MaxD <- MaxDeltaT(Phi = Phi)
    #MaxD <- MaxDeltaT(DeltaT, Phi = Phi)
    #MaxD <- MaxDeltaT(DeltaT, Drift = Drift)
    if(is.null(MaxD$ErrorMessage)){ # TO DO werkt dit?
      Max_DeltaT <- MaxD$DeltaT_MinOrMaxPhi
      Phi_MinMax <- MaxD$MinOrMaxPhi
      #
      teller <- 0
      axis_x <- character()
      axis_y <- character()
      for(j in 1:q){
        for(i in 1:q){
          if(WhichElements[j,i] == 1){
            teller <- teller + 1
            maxDT <- Max_DeltaT[j,i]
            # (Elements without a minimum/maximum for DeltaT > 0 are NA in the output of MaxDeltaT() and are skipped.)
            if(!is.na(maxDT)){
              segments(x0=maxDT, y0=0, x1=maxDT, y1=Phi_MinMax[j,i],
                       col=Col[teller], lwd=LWD_0, lty=Lty[teller])
            }
            #
            if(!is.na(maxDT) && maxDT >= Min & maxDT <= Max){
              axis_x <- c(axis_x, round(maxDT,2))
              axis_y <- c(axis_y, round(Phi_MinMax[j,i],2))
            }
          }
        }
      }
      # If turned text, then: las = 2
      # TO DO make placing of extra values better, always outside of box also
      #axis(side = 1, pos = (offset = YLIM[1]+0.02), axis_x, cex.axis = .7, col.axis = "darkgray", col = "darkgray", lwd=0) # 3 = Add axis on top
      #axis(side = 2, pos = (offset = Min+0.07), las = 2, axis_y, cex.axis = .7, col.axis = "darkgray", col = "darkgray", lwd=0) # 4 = Add axis on right side
      # outer = TRUE
      # pos = Min*1.1; pos = Min+0.07
      axis(side = 1, pos = YLIM[1]+0.02, outer = TRUE, axis_x, cex.axis = .7, col.axis = "darkgray", col = "darkgray", lwd=0) # 3 = Add axis on top
      axis(side = 2, pos = Min+0.07, las = 2, axis_y, cex.axis = .7, col.axis = "darkgray", col = "darkgray", lwd=0) # 4 = Add axis on right side
      #axis(side = 2, las = 2, axis_y, cex.axis = .7, col.axis = "darkgray", col = "darkgray", lwd=0) # 4 = Add axis on right side
    }else{
      ErrorMessage <- MaxD$ErrorMessage
      return(ErrorMessage)
      # TO DO is dit nu informatief?
      # TO DO zegt ws iets als
      # Error in DiagDt$ErrorMessage : $ operator is invalid for atomic vectors
    }
  }


  if(multi == FALSE){
    if(q<4){CEX = 1}else{CEX = (1.4-q/10)} # Check for optimal values!
    #
    #legend("topright",
    legend(par('usr')[2], par('usr')[4], xpd=NA,
           legend = legendT, cex=CEX,
           bty = "n",
           lty=Lty, # gives the legend appropriate symbols (lines)
           lwd=LWD_P,
           col=Col # gives the legend lines the correct color and width
    )
  }




  if(multi){
    # Multiple solutions and add 3 plots (2 for 2 different solutions and one scatter plot)
    Title_2_N <- "using an 'aliasing' matrix"
    Title_1_N2 <- expression(Phi(Delta[t])~scatter~plot~'for'~multiples~of~Delta[t])
    Title_2_N2 <- expression(Note~that~'for'~multiples~of~Delta[t])
    Title_3_N2 <- expression(Phi(Delta[t])~is~unique)

    EigenDrift <- eigen(Drift)

    for(idx in 1:2){ # Note: last plot is scatter plot. AliasSpecs[[idx]] gives (N, use) for this panel.
      spec <- AliasSpecs[[idx]]
      Title_3_N <- if(spec$use == "complex"){
        "(i.e., another solution for A)"
      }else{ # spec$use == "repeated"
        "(another A; repeated eigenvalue)"
      }
      RepeatedEVInfo_forPlot <- if(spec$use == "repeated") EVInfo else NULL
      # Construct_Aliasing_Drift() builds a genuinely different real drift matrix that still
      # exponentiates to the exact same Phi(DeltaT); see HelpFile_Check_RepeatedEV.R.
      Drift_N <- Construct_Aliasing_Drift(Drift, DeltaT, N = spec$N, use = spec$use, EV = EigenDrift, RepeatedEVInfo = RepeatedEVInfo_forPlot)
      PhiDeltaTs_N<-array(data=NA,dim=c(q,q,length(DeltaTs)))
      for(i in 1:length(DeltaTs)){
        PhiDeltaTs_N[,,i] <- expm(Drift_N*DeltaTs[i])
      }
      #
      # Determine YLIM based on what to be plotted (and making sure 0 is in it)
      WhichTF_array <- array(WhichTF, dim = dim(PhiDeltaTs_N))
      EltsInPlot <- PhiDeltaTs_N[WhichTF_array]
      YLIM_N=c(min(EltsInPlot, 0), max(EltsInPlot, 0))
      PlotN <- plot(y=rep(0, length(DeltaTs)), x=DeltaTs, type="l", ylim=YLIM_N,
           ylab = Ylab, xlab = Xlab,
           col=1000, lwd=LWD_0, lty=1,
           main = mtext(side=3, line=2, adj=0, as.expression(Title_1)),
           sub = mtext(side=3, line=c(1,0), adj=0, c(as.expression(Title_2_N), as.expression(Title_3_N)))
      )
      #
      teller <- 0
      for(j in 1:q){
        for(i in 1:q){
          if(WhichElements[j,i] == 1){
            teller <- teller + 1
            lines(y=PhiDeltaTs_N[j,i,], x=DeltaTs, col=Col[teller], lwd=LWD_P, lty=Lty[teller])
          }
        }
      }
      assign(paste0("Plot_", idx), PlotN)
    }
    # In case last plot is scatter plot
    # In last plot a scatter plot, for multiples of DeltaT, from Min to Max.
    Min_ <- Min + Min%%DeltaT # last part is remainder after integer division
    Max_ <- Max - Max%%DeltaT # last part is remainder after integer division
    DeltaTs <- seq(Min_, Max_, by=DeltaT)
    PhiDeltaTs_N<-array(data=NA,dim=c(q,q,length(DeltaTs)))
    for(i in 1:length(DeltaTs)){
      PhiDeltaTs_N[,,i]<-expm(Drift_N*DeltaTs[i])
    }
    #
    # Determine YLIM based on what to be plotted (and making sure 0 is in it)
    #YLIM_N <- c(min(PhiDeltaTs_N), max(PhiDeltaTs_N))
    WhichTF_array <- array(WhichTF, dim = dim(PhiDeltaTs_N))
    EltsInPlot <- PhiDeltaTs_N[WhichTF_array]
    YLIM_N=c(min(EltsInPlot, 0), max(EltsInPlot, 0))
    Plot_3 <- plot(y=rep(0, length(DeltaTs)), x=DeltaTs, type="l", ylim=YLIM_N,
         ylab = Ylab, xlab = Xlab,
         col=1000, lwd=LWD_0, lty=1,
         main = mtext(side=3, line=2, adj=0, as.expression(Title_1_N2)),
         sub = mtext(side=3, line=c(1,0), adj=0, c(as.expression(Title_2_N2), as.expression(Title_3_N2)))
    )
    #
    # Point symbols: the line types (Lty) are used as symbols when they are integers.
    # Bug fix: for q > 3 the default line types are character strings ("solid", "12", "13", ...), which are
    # valid line types but not valid point symbols; then each distinct line type gets its own integer symbol
    # (so that Phi_ij and Phi_ji again get the same symbol, as they get the same line type).
    if(is.numeric(Lty)){
      Pch <- Lty
    }else{
      Pch <- ((match(Lty, unique(Lty)) - 1) %% 25) + 1
    }
    teller <- 0
    for(j in 1:q){
      for(i in 1:q){
        if(WhichElements[j,i] == 1){
          teller <- teller + 1
          #points(y=PhiDeltaTs_N[j,i,], x=DeltaTs, col=Col[Which[teller]], lwd=LWD_P, pch=Lty[Which[teller]])
          points(y=PhiDeltaTs_N[j,i,], x=DeltaTs, col=Col[teller], lwd=LWD_P, pch=Pch[teller])
        }
      }
    }
  } # end if multi


  if(multi == TRUE){
    if(q<4){CEX = 1}else{CEX = (1.4-q/10)} # Check for optimal values!
    par(mar = c(0,0,0,0))
    plot.new()
    legend("center",
           legend = legendT, cex=CEX,
           bty = "n",
           lty=Lty, # gives the legend appropriate symbols (lines)
           lwd=LWD,
           col=Col # gives the legend lines the correct color and width
    )
    plot.new()
    legend("center",
           legend = legendT, cex=CEX,
           bty = "n",
           pch=Pch, # gives the legend the appropriate point symbols
           #lwd=LWD_P,
           col=Col # gives the legend lines the correct color and width
    )

    final <- list(PhiPlot = phi_plot,
                  complex = complex,
                  repeatedEV = repeatedEV,
                  AliasReasons = sapply(AliasSpecs, function(s) s$use),
                  PhiPlot_aliasing_1 = Plot_1,
                  PhiPlot_aliasing_2 = Plot_2,
                  PhiPlot_scatter = Plot_3)
    # Note: the 2x2 layout (set up via layout(), above) is what actually renders the combined
    # figure in base R graphics -- there is no separate combinable plot object to print here (that
    # concept only applies to the ggplot2 version, Phi-ggplot.R).

  }else{ # if not multi, then only one plot
    final <- list(PhiPlot = phi_plot,
                  complex = complex,
                  repeatedEV = repeatedEV)
    print(phi_plot)
  }

  #dev.off()

  par(op)





  ############################################################################################################

  #final <- list(.. = ...)
  #return(final)

}


# Internal helper (not exported): width of the legend as a fraction (ndc) of the width of the current graphics device.
# It is determined on a temporary null device of the same size, so that no extra (blank) page is created on the user's
# device (e.g., a blank first page in a pdf, as happened before when plot.new() was used for this).
.LegendWidthNDC <- function(legendT, Lty, LWD, Col){
  din <- graphics::par("din")
  mar <- graphics::par("mar")
  cur <- grDevices::dev.cur()
  grDevices::pdf(NULL, width = din[1], height = din[2])
  on.exit({grDevices::dev.off(); if(cur > 1) grDevices::dev.set(cur)}, add = TRUE)
  graphics::par(mar = mar)
  graphics::plot.new()
  l <- graphics::legend(0, 0, legend = legendT, bty = "n", lty = Lty, lwd = LWD, col = Col, plot = FALSE)
  graphics::grconvertX(l$rect$w, to = 'ndc') - graphics::grconvertX(0, to = 'ndc')
}
