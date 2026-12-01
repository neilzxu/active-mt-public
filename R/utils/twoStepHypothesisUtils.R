one_step_sample <- function(proxy_pvalues, c = 0.5) {
  #' Sample which e-values to query given a vector of proxy e-values.
  #' @param proxy.evalues a vector of proxy e-values
  #' @param c a parmater in [1, infinity) that tradesoff sampling probability with the queried e-value power
  #' @return a logical vector indicating which e-values need to be sampled
  bernoulli_p <- 1 - (c * proxy_pvalues)
  numeric_sample_mask <- sapply(bernoulli_p, function(p) rbinom(n = 1, size = 1, prob = p))
  sample_mask <- as.logical(numeric_sample_mask)
  sample_mask
}
one_step_active_pvalue <- function(proxy_pvalues, pvalues, sample_mask, c = 0.5) {
  #' Produce final active p-values
  #' @param proxy_pvalues vector of proxy p-values
  #' @param_pvalues vector of p-values that were queried
  #' @param sample_mask logical vector indicating which p-values were queried
  #' @param c a parameter in [1, infinity) that trades off sampling probability with the queried p-value power
  #' @return a vector of final active p-values
  scaling <- 1 / (1 - c)
  final_pvalues <- proxy_pvalues
  final_pvalues[sample_mask] <- pmin(scaling * (pvalues[sample_mask]), 1)
  final_pvalues
}

sua_sample <- function(proxy_pvalues, alpha) {
  #' Sample which e-values to query given a vector of proxy e-values.
  #' @param proxy.evalues a vector of proxy e-values
  #' @param alpha a parameter in [0, 1] whose reciprocal is the threshold for choosing p-values
  #' @return a logical vector indicating which e-values need to be sampled
  sample_mask <- as.logical(numeric_sample_mask)
  sample_mask
}
sua_active_pvalue <- function(proxy_pvalues, pvalues, sample_mask) {
  #' Produce final active p-values
  #' @param proxy_pvalues vector of proxy p-values
  #' @param_pvalues vector of p-values that were queried
  #' @param sample_mask logical vector indicating which p-values were queried
  #' @return a vector of final active p-values
  final_pvalues <- rep(1, len(proxy_pvalues))
  final_pvalues[sample_mask] <- pvalues
  final_pvalues
}

create_dir <- function(folder_path) {
  #' Create a directory if it doesn't exist
  #'
  #' @param folder_path The path to the directory to create
  #'
  #' @examples
  #' create_dir("path/to/your/folder")
  if (!dir.exists(folder_path)) {
    dir.create(folder_path, recursive = TRUE)
  }
}

#' Set c parameter. Then creates and
#' outputs a function that takes in density qx value
#' and returns the probability of auditing, ax
#' (From eqn, choose c = -L where L is the lower bound for qx)
#' (e.g. qx \in [.05, \infty) --> use c = -.05)
#' @example
#' ax01 = create_ax(-.01) # L = .01
#' qx = seq(from = .001, to = 5, length.out = 200)
#' plot(qx, ax01(qx), type = 'l')
create_ax <- function(c) {
  ax <- function(qx) {
    c / qx + 1
  }
  ax
}


#' Audit with auditprob probability
#' --> return sample from Unif(0, 1)
#' OR
#' --> return other p-value x2 if specified
#'     (hyp Test procedure #2)
#' Else keep original pval x
#' @param x2 (value) p-value from T2 test when audited
#'    if null (default), return a sample from a uniform(0,1)
audit <- function(x, auditprob, x2 = NULL) {
  if (rbinom(n = 1, size = 1, auditprob) > .5) {
    if (is.null(x2)) { # if 2nd step test T2 pval not specified, unif(0,1)
      return(runif(n = 1, min = 0, max = 1))
    } else {
      return(x2)
    }
  } else {
    return(x)
  }
}


audit_mask <- function(auditprob) {

}


#' visualize T1 and T2 Beta densities
visBetaDensities <- function(nullT1Shape1, nullT1Shape2,
                             altT1Shape1, altT1Shape2,
                             altT2Shape1, altT2Shape2,
                             save_folder = NULL) {
  # ------------ First just look at the density
  xs <- seq(from = .001, to = .999, length.out = 100)

  # Null T1 Density
  nullT1_dbeta <- dbeta(xs, shape1 = nullT1Shape1, shape2 = nullT1Shape2)
  # plot(xs, nullT1_dbeta, type = 'l', main = 'Alt T2 Density') # plot of density of beta

  # Alt T1 Density
  altT1_dbeta <- dbeta(xs, shape1 = altT1Shape1, shape2 = altT1Shape2)
  # plot(xs, altT1_dbeta, type = 'l', main = 'Alt T1 Density') # plot of density of beta

  # Alt T2 Density
  altT2_dbeta <- dbeta(xs, shape1 = altT2Shape1, shape2 = altT2Shape2)
  # plot(xs, altT2_dbeta, type = 'l', main = 'Alt T2 Density') # plot of density of beta

  # all together
  plotdf <- rbind(
    data.frame(Type = "Null T1", x = xs, density = nullT1_dbeta),
    data.frame(Type = "Alt T1", x = xs, density = altT1_dbeta),
    data.frame(Type = "Alt T2", x = xs, density = altT2_dbeta)
  ) |>
    dplyr::mutate(Type = factor(Type, levels = c("Null T1", "Alt T1", "Alt T2")))
  p <- ggplot(plotdf, aes(x = x, y = density, color = Type)) +
    geom_line(alpha = .7) +
    labs(title = "Density by Test Type") +
    scale_fill_brewer(palette = myPalette) +
    scale_color_brewer(palette = myPalette) +
    theme(legend.position.inside = c(.8, .8))

  if (!is.null(save_folder)) {
    ggsave(
      plot = p,
      filename = sprintf("%s/pval_densities.pdf", save_folder), height = 5, width = 5
    )
  }
  return(p)
}


#' Simulate T1 and T2 pvalues from the specified beta(shape1, shape2) marginal
#' distributions. Rank correlation may be enforced with the Iman-Conover method
#'
#' @param
#' @param T1T2cor (numeric) [0,1] rank correlation target between T1 and T2 pvals
#'                                using Iman-Conover method
#'            OR  (vector) of numerics [0,1] of correlation targets
#'                            e.g. c(0, .2, .4, .8)
simBeta <- function(N, T1Shape1, T1Shape2,
                    T2Shape1, T2Shape2,
                    T1T2cor = 0, makeplots = FALSE) {
  # N = 10
  # T1Shape1 = .1; T1Shape2 = 1
  # T2Shape1 = .2; T2Shape2 = 1
  # T1T2cor = c(.1, .2)
  # T1T2cor = .5
  # makeplots = TRUE


  # sim marginal distns
  x1 <- rbeta(N, shape1 = T1Shape1, shape2 = T1Shape2) # T1 pvals
  x2 <- rbeta(N, shape1 = T2Shape1, shape2 = T2Shape2) # T2 pvals
  xIndep <- cbind(x1, x2)

  # Iman-Conover method for rank cor
  xICList <- list(Indep = xIndep)
  xICList$ImanConover <- list()
  for (i in 1:length(T1T2cor)) {
    xICList$ImanConover[[sprintf("cor=%.2f", T1T2cor[i])]] <-
      mc2d::cornode(xIndep,
        target = matrix(
          c(
            1, T1T2cor[i],
            T1T2cor[i], 1
          ),
          nrow = 2, byrow = TRUE
        ),
        outrank = FALSE, result = FALSE, seed = 1234 + i
      )
  }

  # plot if specified
  if (makeplots) {
    # Independent pvals
    plotXIndep <- ggplot(xIndep, aes(x = x1, y = x2)) +
      geom_point(color = "dark orange1", alpha = .7, size = .8) +
      labs(
        title = "Independent p vals",
        subtitle = "(cor=0)",
        x = "Proxy p-value", y = "True p-value"
      )
    plotXIndep <- ggExtra::ggMarginal(plotXIndep,
      type = "histogram",
      xparams = list(binwidth = .025, fill = "darkorange"),
      yparams = list(binwidth = .025, fill = "darkorange")
    )
    # add to list of plots
    plotList <- list(Indep = plotXIndep)

    # rank cor pvals
    for (i in 1:length(T1T2cor)) {
      plotXImanConover <- ggplot(
        xICList$ImanConover[[sprintf("cor=%.2f", T1T2cor[i])]],
        aes(x = x1, y = x2)
      ) +
        geom_point(color = "darkorchid1", alpha = .7, size = .8) +
        labs(
          title = "Iman-Conover p vals",
          subtitle = sprintf("(cor=%.2f)", T1T2cor[i]),
          x = "Proxy p-value", y = "True p-value"
        )
      plotXImanConover <- ggExtra::ggMarginal(plotXImanConover,
        type = "histogram",
        xparams = list(binwidth = .025, fill = "darkorchid2"),
        yparams = list(binwidth = .025, fill = "darkorchid2")
      )
      # add to list of plots
      plotList[[sprintf("ImanConover (cor=%.2f)", T1T2cor[i])]] <- plotXImanConover
    }
  } else {
    plotList <- NULL
  }

  # # if only one cor, simplify list
  # if(length(T1T2cor) == 1) {
  #   xICList$ImanConover = xICList$ImanConover[[sprintf('cor=%.2f', T1T2cor[1])]]
  # }


  # Return results
  # if(makeplots) {
  #   return(list(    x=xICList,
  #               plots=plotList))
  # } else {
  #   return(xICList)
  # }

  return(list(
    x = xICList,
    plots = plotList
  ))
}


#' ?? this function is wrong, use simBeta fn
construct_correlated_data <- function(N_null, N_alt, null_T1Shape1, null_T1Shape2, alt_T1Shape1, alt_T1Shape2, alt_T2Shape1, alt_T2Shape2, T1T2cor) {
  # Simulate independent p-values
  x1 <- rbeta(N, shape1 = T1Shape1, shape2 = T1Shape2)
  x2 <- rbeta(N, shape1 = T2Shape1, shape2 = T2Shape2)
  xIndep <- cbind(x1, x2)

  # Apply Iman-Conover method for rank correlation
  xIC <- mc2d::cornode(xIndep,
    target = matrix(
      c(
        1, T1T2cor,
        T1T2cor, 1
      ),
      nrow = 2, byrow = TRUE
    ),
    outrank = FALSE, result = FALSE, seed = 1234
  )

  return(xIC)
}


# Rewrite the above function so that it takes in L  and the parameters of the beta dist used to generate the data for the audited pvalue, and also checks if that L is valid (i.e., the sampling probability is valid at all points along the beta density)
audit_pvalues <- function(correlated_data, L, T1Shape1, T1Shape2) {
  # Extract T1 p-values
  #------ OUTPUT CODE THAT WOULD GO HERE
  # Write code that calculate the density under the input beta parameters for the chea p-value of each cheap  p-value in the first column of the correlated data

  #------ END OF SECTION FOR OUTPUT CODE
  # Audit p-values
  audited_pvalues <- sapply(x, function(x) {
    if (rbinom(1, 1, ax(x)) == 1) {
      return(runif(1, 0, 1)) # Perform audit: return uniform p-value
    } else {
      return(x) # No audit: return original p-value
    }
  })

  return(audited_pvalues)
}





#' Returns df of sim values
#'
#' @param scale (numeric) (0,1] scaling factor. c = -sL where L is lower bound (standard s=1).
#'        smaller s --> more audit probability (s=0--> audit everything)
sim2StepHypTestBeta <- function(N_null, N_alt,
                                nullT1Shape1, nullT1Shape2,
                                altT1Shape1, altT1Shape2,
                                altT2Shape1, altT2Shape2,
                                scale = 1, nullT1T2cor = 0, altT1T2cor = 0) {
  # generate Beta(., .) with correlations
  NullX <- simBeta(
    N = N_null,
    T1Shape1 = nullT1Shape1, T1Shape2 = nullT1Shape2,
    # null T2 is Unif(0,1)=Beta(1,1)
    T2Shape1 = 1, T2Shape2 = 1,
    T1T2cor = nullT1T2cor,
    makeplots = FALSE
  )$x$ImanConover[[1]] # the first given cor


  AltX <- simBeta(
    N = N_alt,
    T1Shape1 = altT1Shape1, T1Shape2 = altT1Shape2,
    T2Shape1 = altT2Shape1, T2Shape2 = altT2Shape2, # null T2 is Unif(0,1)=Beta(1,1)
    T1T2cor = altT1T2cor,
    makeplots = FALSE
  )$x$ImanConover[[1]] # the first given cor

  nullqx1 <- dbeta(NullX[, "x1"], shape1 = nullT1Shape1, shape2 = nullT1Shape2) # bad pvals' densities
  altqx1 <- dbeta(AltX[, "x1"], shape1 = altT1Shape1, shape2 = altT1Shape2) # bad pvals' densities
  # Alt's bad pvals' densities under Null's T1 density (for calc audit prob, which uses null T1 density)
  #    this is q(altx1) where q is null T1's density
  altx1_nullT1q <- dbeta(AltX[, "x1"], shape1 = nullT1Shape1, shape2 = nullT1Shape2)


  L <- min(nullqx1) - .01 # find the lower bound using ONLY null
  axL <- create_ax(-scale * L) # auditing probs


  # audit probability
  nullax <- axL(nullqx1) # null
  altax <- axL(altx1_nullT1q) # alt   (use the estimated/known Null's T1 density)
  # !! Sometimes very small altx1 q dens bc based on null, for now trim at 0.01...
  # our way of choosing L isn't really proper... bc its based on the OBSERVED pvals
  altax <- pmax(0.01, altax) # hist(altax); min(altax)

  # audit
  # nullx2= runif(N_null, min = 0, max = 1)                              # sample T2 pvalues for the null tests (proper test)
  nullp <- mapply(FUN = audit, x = NullX[, "x1"], auditprob = nullax, x2 = NullX[, "x2"]) # audit null
  # altx2 = rbeta(N_alt, shape1 = altT2Shape1, shape2 = altT2Shape2)      # sample T2 pvalues for the alt tests (proper test)
  altp <- mapply(FUN = audit, x = AltX[, "x1"], auditprob = altax, x2 = AltX[, "x2"]) # audit alt

  # combine to df
  #     qx: T1's density
  # nullqx: x's density under NULL T1's density
  #     ax: chance of audit
  # finalp: final p-value
  #     x2: p-value under proper T1 test

  # nulldf  = data.frame(test = 'null', x = nullx1, qx = nullqx1, nullqx = nullqx1,       ax = nullax, finalp = nullp, x2 = nullx2)
  # altdf   = data.frame(test =  'alt', x =  altx1, qx =  altqx1, nullqx = altx1_nullT1q, ax =  altax, finalp =  altp, x2 = altx2)

  nulldf <- data.frame(test = "null", x = NullX[, "x1"], qx = nullqx1, nullqx = nullqx1, ax = nullax, finalp = nullp, x2 = NullX[, "x2"])
  altdf <- data.frame(test = "alt", x = AltX[, "x1"], qx = altqx1, nullqx = altx1_nullT1q, ax = altax, finalp = altp, x2 = AltX[, "x2"])


  df <- rbind(nulldf, altdf) |> dplyr::mutate(test = factor(test, levels = c("null", "alt")))



  return(df)
}


#' Using vector of pvals, calc proportion significant at each alpha=pval cutoff
calc_propsignificant <- function(pvals) {
  if (length(pvals) == 0) {
    c()
  } else {
    pvals <- sort(pvals)
    (1 / length(pvals)) * 1:length(pvals)
  }
}



plot2StepHypTestBeta <- function(df, save_folder = NULL, showPlots = FALSE) {
  # ------------ Plots

  # hist of biased T1 pvalues
  pT1hist <- ggplot(df, aes(x = x, fill = test)) +
    geom_histogram(breaks = seq(0, 1, length.out = 25)) +
    facet_grid(vars(test), scale = "free_y") +
    labs(
      title = "Histogram of Biased T1 p-values",
      x = "p-value"
    ) +
    scale_fill_brewer(palette = myPalette) +
    scale_color_brewer(palette = myPalette) +
    scale_y_continuous(expand = c(0, 0, .05, .05)) +
    scale_x_continuous(expand = c(0, 0, 0, 0)) +
    theme(legend.position = "none")
  if (!is.null(save_folder)) {
    ggsave(
      plot = p1,
      filename = sprintf("%s/badpval_histogram.pdf", save_folder), height = 5, width = 5
    )
  }

  # hist of unbiased T2 pvalues
  pT2hist <- ggplot(df, aes(x = x2, fill = test)) +
    geom_histogram(breaks = seq(0, 1, length.out = 25)) +
    facet_grid(vars(test), scale = "free_y") +
    labs(
      title = "Histogram of Unbiased T2 p-values",
      x = "p-value"
    ) +
    scale_fill_brewer(palette = myPalette) +
    scale_color_brewer(palette = myPalette) +
    scale_y_continuous(expand = c(0, 0, .05, .05)) +
    scale_x_continuous(expand = c(0, 0, 0, 0)) +
    theme(legend.position = "none")
  if (!is.null(save_folder)) {
    ggsave(
      plot = p6,
      filename = sprintf("%s/goodT2pval_histograms.pdf", save_folder), height = 5, width = 5
    )
  }

  # original bad x density
  pT1dens <- ggplot(df, aes(x = x, y = qx, fill = test, color = test)) +
    geom_line() +
    facet_grid(vars(test), scale = "free_y") +
    labs(
      title = "True Density of Biased T1 p-values",
      x = "p-value"
    ) +
    scale_fill_brewer(palette = myPalette) +
    scale_color_brewer(palette = myPalette) +
    theme(legend.position = "none")
  if (!is.null(save_folder)) {
    ggsave(
      plot = p2,
      filename = sprintf("%s/badpval_density.pdf", save_folder), height = 5, width = 5
    )
  }


  # audit prob by bad qx density
  paxqx <- ggplot(df, aes(x = qx, y = ax, fill = test, color = test)) +
    geom_line(orientation = "y") +
    facet_grid(cols = vars(test), scales = "free") +
    labs(title = "Audit Prob by Biased T1 qx Density") +
    scale_fill_brewer(palette = myPalette) +
    scale_color_brewer(palette = myPalette) +
    theme(legend.position = "none")
  if (!is.null(save_folder)) {
    ggsave(
      plot = p3,
      filename = sprintf("%s/auditprob_by_density.pdf", save_folder), height = 5, width = 5
    )
  }


  # audit prob by bad pval x
  paxx <- ggplot(df, aes(x = x, y = ax, fill = test, color = test)) +
    geom_line() +
    facet_grid(vars(test)) +
    labs(
      title = "Audit Prob by Biased p-values",
      x = "p-value"
    ) +
    scale_fill_brewer(palette = myPalette) +
    scale_color_brewer(palette = myPalette) +
    theme(legend.position = "none")
  if (!is.null(save_folder)) {
    p5 <- ggsave(
      plot = p4,
      filename = sprintf("%s/auditprob_by_badpval.pdf", save_folder), height = 5, width = 5
    )
  }



  # hist of final pvals
  pfinalp <- ggplot(df, aes(x = finalp, fill = test)) +
    geom_histogram(breaks = seq(0, 1, length.out = 25)) +
    facet_grid(vars(test), scale = "free_y") +
    labs(
      title = "Histogram of Final p-values",
      x = "p-value"
    ) +
    scale_fill_brewer(palette = myPalette) +
    scale_color_brewer(palette = myPalette) +
    scale_y_continuous(expand = c(0, 0, .05, .05)) +
    scale_x_continuous(expand = c(0, 0, 0, 0)) +
    theme(legend.position = "none")
  if (!is.null(save_folder)) {
    ggsave(
      plot = p5,
      filename = sprintf("%s/finalpval_histograms.pdf", save_folder), height = 5, width = 5
    )
  }







  # power/false positive plots

  pvals_nullT1 <- df |>
    dplyr::filter(test == "null") |>
    dplyr::pull(x) |>
    sort()
  pvals_nullT2 <- df |>
    dplyr::filter(test == "null") |>
    dplyr::pull(x2) |>
    sort()
  pvals_nullFinal <- df |>
    dplyr::filter(test == "null") |>
    dplyr::pull(finalp) |>
    sort()

  pvals_altT1 <- df |>
    dplyr::filter(test == "alt") |>
    dplyr::pull(x) |>
    sort()
  pvals_altT2 <- df |>
    dplyr::filter(test == "alt") |>
    dplyr::pull(x2) |>
    sort()
  pvals_altFinal <- df |>
    dplyr::filter(test == "alt") |>
    dplyr::pull(finalp) |>
    sort()

  power_df <- data.frame(
    test = c(
      rep("null", times = 3 * length(pvals_nullT1)),
      rep("alt", times = 3 * length(pvals_altT1))
    ),
    type = c(
      rep("T1", times = length(pvals_nullT1)),
      rep("T2", times = length(pvals_nullT1)),
      rep("Final", times = length(pvals_nullT1)),
      rep("T1", times = length(pvals_altT1)),
      rep("T2", times = length(pvals_altT1)),
      rep("Final", times = length(pvals_altT1))
    ),
    alpha = c(
      pvals_nullT1, pvals_nullT2, pvals_nullFinal,
      pvals_altT1, pvals_altT2, pvals_altFinal
    ),
    propSignificant = c(
      calc_propsignificant(pvals_nullT1),
      calc_propsignificant(pvals_nullT2),
      calc_propsignificant(pvals_nullFinal),
      calc_propsignificant(pvals_altT1),
      calc_propsignificant(pvals_altT2),
      calc_propsignificant(pvals_altFinal)
    )
  ) |>
    dplyr::mutate(
      test = factor(test, levels = c("null", "alt")),
      type = factor(type, levels = c("T1", "T2", "Final"))
    )


  type_colors <- c("brown2", "springgreen3", "darkorchid2")
  ppropsig <- ggplot(power_df, aes(x = alpha, y = propSignificant, color = type, linetype = test)) +
    geom_line(alpha = .8) +
    scale_color_manual(values = type_colors) +
    scale_linetype(guide = "none") +
    facet_grid(vars(test)) +
    labs(
      title = "Proportion Significant Tests by alpha Cutoff",
      color = "p-value type",
      y = "Proportion Significant"
    ) +
    theme(legend.position = "top")
  if (!is.null(save_folder)) {
    ggsave(
      plot = p7,
      filename = sprintf("%s/propSignificant_power_fpr.pdf", save_folder), height = 5, width = 5
    )
  }
  # ----- Assemble Plots Together

  # pall = gridExtra::arrangeGrob(p1, p2, p3, p4, p5, p6,
  #                               layout_matrix = matrix(c(1, 3, 5, 6,
  #                                                        2, 4, 5, 6), nrow=2, byrow = TRUE),
  #                               widths = c(1, 1, 1.1, 1.1),
  #                               heights = c(1, 1))


  pall <- gridExtra::arrangeGrob(pT1hist, pT1dens, paxqx, paxx, pfinalp, pT2hist, ppropsig,
    layout_matrix = matrix(c(
      1, 3, 5, 7,
      2, 4, 6, 7
    ), nrow = 2, byrow = TRUE),
    widths = c(1, 1, 1, 1),
    heights = c(1, 1)
  )
  if (showPlots) {
    gridExtra::grid.arrange(pall)
  }


  if (!is.null(save_folder)) {
    ggsave(
      plot = pall,
      filename = sprintf("%s/auditplots.pdf", save_folder),
      height = 5, width = 10, scale = 1.3
    )
  }

  res <- list(
    pT1hist = pT1hist, pT1dens = pT1dens, paxqx = paxqx, paxx = paxx,
    pfinalp = pfinalp, pT2hist = pT2hist, ppropsig = ppropsig
  )
  return(res)
}



#' calc proportion significant at level alpha
calc_propsignificant_alpha <- function(pvals, alpha) {
  sum(pvals < alpha) / length(pvals)
}



#' @param lpdensEstimate (matrix) result from lpdens call with (result)$Estimate
#' @examples 
#' est1 = lpdensity::lpdensity(data = dfsim_null0$x, bwselect = "imse-dpi", grid = seq(from = 0, to = 1, length.out = 1000))
#' myDensEstimate <- makeGetDensityEstimate(est1$Estimate)
makeGetDensityEstimate <- function(lpdensEstimate) {
  #' to get estimates, we just take the closest grid point (close enough hopefully)
  #' @param x (numeric) between 0,1 to get the estimated density at f(x)
  getDensityEstimate <- function(x) {
    lpdensEstimate[base::findInterval(x, lpdensEstimate[,'grid']), 'f_p']
  }
  
  return(getDensityEstimate)
}




#' @param null_proxy_pvalues (vector) known null proxy pvalues
#' @param null_true_pvalues (vector) known null true pvalues
#' @param proxy_pvalues (vector) proxy pvalues of hyp tests to test on
#'              get the active p-values for these tests 
#' @param estimate_conditionaldensity_method (character) from 'naive', 'localpolynomial'
joint_active_pvalue <- function(null_proxy_pvalues, null_true_pvalues,
                                proxy_pvalues, 
                                estimate_conditionaldensity_method='naive') {
    if(estimate_conditionaldensity_method == 'naive') {
      # estimate joint density
      jointdens = MASS::kde2d(null_true_pvalues, # x = true
                              null_proxy_pvalues, # y = proxy
                              n = 1000,
                              lims = c(0, 1, 0, 1))

      # function to get estimated \tilde{P} := F^{-1}(U|q) at the new points
      inner <- function(new_proxy_pvalue) {
        # F(x|y) = F(x,y)/ \integral F(x,y) dy
        
        # P(Q=q): Prob of the proxy (y) (multiplicative factor 1/n^2, but cancels out, so ignore)
        Pq = jointdens$z[, base::findInterval(new_proxy_pvalue, jointdens$y)] |> sum()
        
        # given a U ~ Unif(0,1)
        U = runif(n=1, min=0, max=1)

        # F(p'|q) for p'=...
        cumSumPq = (jointdens$z[, base::findInterval(new_proxy_pvalue, jointdens$y)] |> cumsum())/Pq
        
        # F^{-1} closest to U
        active_pval = jointdens$x[base::findInterval(U, cumSumPq)]


        # # visual representation
        # plot(cumSumPq, main = 'CDF F(p|Q=q)');
        # abline(h = U);
        # abline(v = active_pval)
        if(!is.numeric(active_pval) | length(active_pval) == 0) {
          print(sprintf('U=%.4f --- Pq=%.4f', U,  Pq))
          return(NA) # something went wrong?
        }
        # print(new_proxy_pvalue)
        return(active_pval)

      }
    } else if(estimate_conditionaldensity_method == 'localpolynomial') {
      conddensfit = hdrcde::cde(x = null_proxy_pvalues,
                                y = null_true_pvalues,
                                x.margin = seq(0,1,length.out = 1000),
                                y.margin = seq(0,1,length.out = 1000),
                                deg = 2,
                                link = "identity") 

      inner <- function(new_proxy_pvalue) {

        # new_proxy_pvalue = .8
        # conddensfit$z |> image()
        U = runif(1, min = 0, max = 1)
        # # not right, this is F(U|Q=q)... need F^{-1}(U|Q=q)
        # conddensfit$z[base::findInterval(new_proxy_pvalue, conddensfit$x),
        #               base::findInterval(U, conddensfit$y)]
        
        
        # get the cdf F(.|Q=q)
        condcdf = conddensfit$z[base::findInterval(new_proxy_pvalue, conddensfit$x), ] |> cumsum()
        condcdf = condcdf / max(condcdf)
        
        # get the closest F^{-1}(U|Q=q)... F(answer|Q=q) \approx U
        active_pval = conddensfit$y[base::findInterval(U, condcdf)]

        if(!is.numeric(active_pval) | length(active_pval) == 0) {
          print(sprintf('U=%.4f', U))
          return(NA) # something went wrong?
        }
        # print(new_proxy_pvalue)
        return(active_pval)

      }
    } else if(estimate_conditionaldensity_method == 'localpolynomiallog') {
      conddensfit = hdrcde::cde(x = null_proxy_pvalues,
                                y = null_true_pvalues,
                                x.margin = seq(0,1,length.out = 1000),
                                y.margin = seq(0,1,length.out = 1000),
                                deg = 0,
                                link = "identity") 

      inner <- function(new_proxy_pvalue) {

        # new_proxy_pvalue = .8
        # conddensfit$z |> image()
        U = runif(1, min = 0, max = 1)
        # # not right, this is F(U|Q=q)... need F^{-1}(U|Q=q)
        # conddensfit$z[base::findInterval(new_proxy_pvalue, conddensfit$x),
        #               base::findInterval(U, conddensfit$y)]
        
        
        # get the cdf F(.|Q=q)
        condcdf = conddensfit$z[base::findInterval(new_proxy_pvalue, conddensfit$x), ] |> cumsum()
        condcdf = condcdf / max(condcdf)
        
        # get the closest F^{-1}(U|Q=q)... F(answer|Q=q) \approx U
        active_pval = conddensfit$y[base::findInterval(U, condcdf)]

        if(!is.numeric(active_pval) | length(active_pval) == 0) {
          print(sprintf('U=%.4f', U))
          return(NA) # something went wrong?
        }
        # print(new_proxy_pvalue)
        return(active_pval)

      }
    }
    
    

    

    # correct for proxy p-values 
    # p_active = lapply(proxy_pvalues, inner) |> unlist() # sometimes gives length < input somehow...
    p_active = rep(NA, times=length(proxy_pvalues))
    for(i in 1:length(proxy_pvalues)) {
      p_active[i] = inner(proxy_pvalues[i])
    }

    
    return(p_active)
}



