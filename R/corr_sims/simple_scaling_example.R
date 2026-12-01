##############################################
# Simulation with Alt
# v2: put as function in utils and just call
##############################################


library(dplyr)
library(ggplot2)
ggplot2::theme_set(theme_bw() +
  theme(
    plot.title = element_text(hjust = .5),
    strip.background = element_rect(fill = "white"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  ))
myPalette <- "Dark2"
set.seed(58240)


# set working dir to current file location
source("../utils/twoStepHypothesisUtils.R")


# write the following table using concise code (that's more efficient than explicitly declaring it)
# parameters for distribution of t1, t2 for null, alt
# n_null, n_alt, nullt1shape1, nullt1shape2, altt1shape1, altt1shape2, altt2shape1, altt2shape2
paramsdf <- matrix(
  c( # inflated null, different alts
    5000, 1000, .5, 1, 5, 2, .2, 1, # null inflated, alt very deflated, ?? t2 power
    5000, 1000, .5, 1, 5, 5, .2, 1, # null inflated, alt medium deflated, ?? t2 power
    5000, 1000, .5, 1, 2, 5, .2, 1, # null inflated, alt slightly deflated, ?? alt t2 power
    5000, 1000, .5, 1, .5, 1, .2, 1, # null inflated,=alt inflated, ?? t2 power
    5000, 1000, .5, 1, .2, 1, .2, 1, # null inflated, alt inflated= ?? t2 power
    5000, 1000, .5, 1, .1, 1, .2, 1, # null inflated,=alt very inflated, ?? t2 power
    # very inflated null, diff alts
    5000, 1000, .2, 1, 2, 5, .2, 1, # null very inflated, alt slightly deflated, ?? alt t2 power (some very small q)
    5000, 1000, .2, 1, .2, 1, .2, 1, # null very inflated,=alt inflated=, ?? alt t2 power (some very small q)
    # slightly deflated null, diff alts
    5000, 1000, 2, 5, 2, 5, .2, 1, # null slightly deflated,=alt slightly deflated, ?? alt t2 power (some very small q)
    5000, 1000, 2, 5, .2, 1, .2, 1, # null slightly deflated, alt inflated=, ?? alt t2 power (some very small q)
    # perfect unif null, diff alts
    5000, 1000, 1, 1, 2, 5, .2, 1, # null unif, alt slightly deflated, ?? alt t2 power
    5000, 1000, 1, 1, .2, 1, .2, 1 # null unif, alt good =t2, ?? alt t2 power
  ),
  byrow = TRUE, ncol = 8
) |> as.data.frame()

# params <- data.frame(
#   n_null = 5000,
#   n_alt = 1000,
#   null_t1_shape1 = rep(c(.5, .2, 2, 1), times = c(6, 2, 2, 2)),
#   null_t1_shape2 = 1,
#   alt_t1_shape1 = c(5, 5, 2, .5, .2, .1, 2, .2, 2, .2, 2, .2),
#   alt_t1_shape2 = c(2, 5, 5, 1, 1, 1, 5, 1, 5, 1, 5, 1),
#   alt_t2_shape1 = .2,
#   alt_t2_shape2 = 1
# )

colnames(paramsdf) <- c(
  "n_null", "n_alt", "nullt1shape1", "nullt1shape2",
  "altt1shape1", "altt1shape2",
  "altt2shape1", "altt2shape2"
)
scalings <- seq(.25, 1, length.out = 4)
# sim and plot
#
# rewrite this using more modern formatting syntax (where the variable names are directly in the quotes
# and also first check if the folder exists before creating it
# dir.create(sprintf("%s/arrangedplots/", save_folder))
# dir.create(sprintf("%s/scalingplots/", save_folder))
# dir.create(sprintf("%s/scalingplotsfewer/", save_folder))


# create folders

save_folder <- "../plots/simbeta_scaling"
create_dir(save_folder)
folders <- c("arrangedplots", "scalingplots", "scalingplotsfewer")
for (folder in folders) {
  create_dir(file.path(save_folder, folder))
}
for (i in seq_len(nrow(paramsdf))) {
  tryCatch(
    {
      dir.create(sprintf("%s/%02d", save_folder, i))

      params <- as.list(paramsdf[i, ])

      dfsim <- sim2StepHypTestBeta(
        N_null = params$n_null, N_alt = params$n_alt,
        nullT1Shape1 = params$nullt1shape1, nullT1Shape2 = params$nullt1shape2,
        altT1Shape1 = params$altt1shape1, altT1Shape2 = params$altt1shape2,
        altT2Shape1 = params$altt2shape1, altT2Shape2 = params$altt2shape2,
        scale = 1
      )

      l <- dfsim |>
        dplyr::filter(test == "null") |>
        pull(nullqx) |>
        min() - .01 # find the lower bound using only null

      # prop significant at diff cutoff vals (fpr for null, power for alt)
      pvals_nullt1 <- dfsim |>
        dplyr::filter(test == "null") |>
        dplyr::pull(x) |>
        sort()
      pvals_nullt2 <- dfsim |>
        dplyr::filter(test == "null") |>
        dplyr::pull(x2) |>
        sort()
      pvals_altt1 <- dfsim |>
        dplyr::filter(test == "alt") |>
        dplyr::pull(x) |>
        sort()
      pvals_altt2 <- dfsim |>
        dplyr::filter(test == "alt") |>
        dplyr::pull(x2) |>
        sort()

      scalingsimpower <- data.frame(
        test = c(
          rep("null", times = 2 * length(pvals_nullt1)),
          rep("alt", times = 2 * length(pvals_altt1))
        ),
        type = c(
          rep("t1", times = length(pvals_nullt1)),
          rep("t2", times = length(pvals_nullt1)),
          rep("t1", times = length(pvals_altt1)),
          rep("t2", times = length(pvals_altt1))
        ),
        alpha = c(
          pvals_nullt1, pvals_nullt2,
          pvals_altt1, pvals_altt2
        ),
        propsignificant = c(
          calc_propsignificant(pvals_nullt1),
          calc_propsignificant(pvals_nullt2),
          calc_propsignificant(pvals_altt1),
          calc_propsignificant(pvals_altt2)
        )
      )
      scalingsim <- NULL
      propaudit_null <- c()
      propaudit_alt <- c()
      nullidx <- which(dfsim$test == "null")
      altidx <- which(dfsim$test == "alt")
      # auditprobs = matrix(na, nrow=nrow(dfsim), ncol=length(scalings))
      # finalpvals = matrix(na, nrow=nrow(dfsim), ncol=length(scalings))
      # audit at different a(x) based on different scaling s
      # scalingsimfixx = null; x = seq(from = 0, to = 1, length.out = 100)
      for (j in 1:length(scalings)) {
        axls <- create_ax(-scalings[j] * l) # create a(x) fn
        ax <- axls(dfsim$nullqx) # audit probabilities
        ax <- pmax(.001, ax) # force small lower bound on audit prob
        finalp <- mapply(FUN = audit, x = dfsim$x, auditprob = ax, x2 = dfsim$x2) # audit

        # auditprobs[, j] = ax
        # finalpvals[ ,j] = finalp
        scalingsim <- rbind(
          scalingsim,
          data.frame(
            test = dfsim$test,
            scaling = scalings[j],
            type = sprintf("s=%0.2f", scalings[j]),
            x = dfsim$x,
            ax = ax,
            finalp = finalp
          )
        )
        # scalingsim = rbind(scalingsimfixx,
        #                    data.frame(# test    = dfsim$test,
        #                               scaling = scalings[j],
        #                               type    = sprintf('s=%0.2f', scalings[j]),
        #                               x       = x,
        #                               ax      = ...))

        pvals_nullfinal <- finalp[nullidx] |> sort()
        pvals_altfinal <- finalp[altidx] |> sort()

        scalingsimpower <- rbind(
          scalingsimpower,
          data.frame(
            test = c(
              rep("null", times = length(pvals_nullfinal)),
              rep("alt", times = length(pvals_altfinal))
            ),
            type = sprintf("s=%0.2f", scalings[j]),
            alpha = c(
              pvals_nullfinal,
              pvals_altfinal
            ),
            propsignificant = c(
              calc_propsignificant(pvals_nullfinal),
              calc_propsignificant(pvals_altfinal)
            )
          )
        )

        # prop audited
        propaudit_null <- c(propaudit_null, ax[nullidx] |> mean())
        propaudit_alt <- c(propaudit_alt, ax[altidx] |> mean())

        # p-value results from using the same prop and final p-values, but now uses
      }

      scalingsim <- scalingsim |>
        dplyr::mutate(
          test = factor(test, levels = c("null", "alt")),
          type = factor(type, levels = sprintf("s=%0.2f", scalings))
        )
      scalingsimpower <- scalingsimpower |>
        dplyr::mutate(
          test = factor(test, levels = c("null", "alt")),
          type = factor(type, levels = c("t2", sprintf("s=%0.2f", scalings), "t1"))
        )


      # plots
      scalings_colors <- RColorBrewer::brewer.pal(n = length(scalings) + 2, name = "BuPu")[-(1:2)]
      type_colors <- c("springgreen3", scalings_colors, "brown2")

      # prop significant plots (fpr and power)
      p_scaling_psig <- ggplot(scalingsimpower, aes(x = alpha, y = propsignificant, color = type, linetype = test)) +
        geom_line(alpha = .8) +
        scale_color_manual(values = type_colors) +
        scale_linetype(guide = "none") +
        facet_grid(vars(test)) +
        labs(
          title = "proportion significant tests by alpha cutoff",
          color = "method"
        ) +
        theme(
          legend.position = c(.9, .15),
          legend.background = element_blank()
        )

      # auditing probability
      p_scaling_ax <- ggplot(scalingsim, aes(x = x, y = ax, color = type, group = type)) +
        geom_line() +
        facet_grid(vars(test), scale = "free_y") +
        labs(
          title = "query probability",
          color = "method",
          x = "p-value", y = "probability"
        ) +
        scale_color_manual(values = scalings_colors) +
        theme(
          legend.position = c(.9, .15),
          legend.background = element_blank()
        )

      # auditing probability (should be same for both nulls/alts)
      p_scaling_ax_one <- ggplot(
        scalingsim,
        aes(x = x, y = ax, color = type, group = type)
      ) +
        geom_line() +
        # facet_grid(vars(test), scale = 'free_y') +
        labs(
          title = "query probability",
          color = "method",
          x = "p-value", y = "probability"
        ) +
        scale_color_manual(values = scalings_colors) +
        theme(
          legend.position = c(.1, .2),
          legend.background = element_blank()
        )



      # assemble nicely formatted and wanted plots
      p_dens <- visBetaDensities(
        nullT1Shape1 = params$nullt1shape1, nullT1Shape2 = params$nullt1shape2,
        altT1Shape1 = params$altt1shape1, altT1Shape2 = params$altt1shape2,
        altT2Shape1 = params$altt2shape1, altT2Shape2 = params$altt2shape2,
        save_folder = NULL
      )

      res <- plot2StepHypTestBeta(dfsim, save_folder = NULL)

      # power and fpr at alpha = .05
      alpha <- .05
      pvals_nullt1 <- dfsim |>
        dplyr::filter(test == "null") |>
        dplyr::pull(x) |>
        sort()
      pvals_nullt2 <- dfsim |>
        dplyr::filter(test == "null") |>
        dplyr::pull(x2) |>
        sort()
      pvals_nullfinal <- dfsim |>
        dplyr::filter(test == "null") |>
        dplyr::pull(finalp) |>
        sort()

      pvals_altt1 <- dfsim |>
        dplyr::filter(test == "alt") |>
        dplyr::pull(x) |>
        sort()
      pvals_altt2 <- dfsim |>
        dplyr::filter(test == "alt") |>
        dplyr::pull(x2) |>
        sort()
      pvals_altfinal <- dfsim |>
        dplyr::filter(test == "alt") |>
        dplyr::pull(finalp) |>
        sort()


      fpr_t1 <- calc_propsignificant_alpha(pvals_nullt1, alpha)
      fpr_t2 <- calc_propsignificant_alpha(pvals_nullt2, alpha)
      fpr_final <- calc_propsignificant_alpha(pvals_nullfinal, alpha)
      power_t1 <- calc_propsignificant_alpha(pvals_altt1, alpha)
      power_t2 <- calc_propsignificant_alpha(pvals_altt2, alpha)
      power_final <- calc_propsignificant_alpha(pvals_altfinal, alpha)

      # prop audited
      propaudit_null <- dfsim |>
        filter(test == "null") |>
        pull(ax) |>
        mean()
      propaudit_alt <- dfsim |>
        filter(test == "alt") |>
        pull(ax) |>
        mean()


      # plot for displaying params and other info
      p_summvalues <- ggplot() +
        # geom_text(aes(x = .25,
        #               y = (length(params):1)/length(params),
        #               label = paste0(names(params), ': ', params)), hjust = 0) +
        geom_text(aes(
          x = .25,
          y = .85,
          label = paste0(paste0(names(params), ": ", params), collapse = "\n")
        ), hjust = 0) +
        geom_text(aes(
          x = .5, y = .55,
          label = sprintf(
            " null fpr: \n        t1: %.2f\n        t2: %.2f\n    final: %.2f\n",
            fpr_t1, fpr_t2, fpr_final
          )
        )) +
        geom_text(aes(
          x = .5, y = .4,
          label = sprintf(
            "alt power: \n        t1: %.2f\n        t2: %.2f\n    final: %.2f\n",
            power_t1, power_t2, power_final
          )
        )) +
        geom_text(aes(
          x = .5, y = .25,
          label = sprintf(
            "prop test audited:\n    null: %.2f\n     alt: %.2f",
            propaudit_null, propaudit_alt
          )
        )) +
        scale_y_continuous(limits = c(0, 1)) +
        scale_x_continuous(limits = c(0, 1)) +
        theme_void()



      pall <- gridExtra::arrangeGrob(p_dens + facet_grid(vars(Type), scales = "free") + theme(legend.position = "none"),
        res$paxx,
        res$ppropsig + theme(
          legend.position = c(.8, .2),
          legend.background = element_blank(),
          legend.key.size = unit(.4, "cm")
        ),
        # res$ppropsig + theme(#legend.key.height = unit(.1, 'cm'),
        #                      #legend.spacing.x = unit(.1, 'cm'),
        #                      legend.box.spacing = unit(0, "pt"),# the spacing between the plotting area and the legend box (unit)
        #                      legend.margin = margin(0,0,0,0), # the margin around each legend
        #                      legend.box.margin = margin(0, 0, 0, 0)),
        res$pT1hist, res$pT2hist,
        res$pfinalp,
        p_summvalues,
        layout_matrix = matrix(c(
          1, 2, 3, 7,
          4, 5, 6, 7
        ), nrow = 2, byrow = TRUE),
        heights = c(1, 1),
        widths = c(1, 1, 1, .5)
      )
      gridExtra::grid.arrange(pall)
      ggsave(
        plot = pall,
        filename = sprintf("%s/arrangedplots/arrangedplot_%02d.pdf", save_folder, i),
        height = 5, width = 10, scale = 1.3
      )
      ggsave(
        plot = pall,
        filename = sprintf("%s/arrangedplots/arrangedplot_%02d.png", save_folder, i),
        height = 5, width = 10, scale = 1.3
      )




      pscaling <- gridExtra::arrangeGrob(p_dens + facet_grid(vars(Type), scales = "free") + theme(legend.position = "none"),
        p_scaling_ax + theme(
          legend.position = c(.9, .2),
          legend.key.size = unit(.4, "cm")
        ),
        p_scaling_psig + theme(
          legend.position = c(.9, .2),
          legend.background = element_blank(),
          legend.key.size = unit(.4, "cm")
        ),
        # res$ppropsig + theme(#legend.key.height = unit(.1, 'cm'),
        #                      #legend.spacing.x = unit(.1, 'cm'),
        #                      legend.box.spacing = unit(0, "pt"),# the spacing between the plotting area and the legend box (unit)
        #                      legend.margin = margin(0,0,0,0), # the margin around each legend
        #                      legend.box.margin = margin(0, 0, 0, 0)),
        # res$pt1hist, res$pt2hist, res$pfinalp,
        p_summvalues,
        layout_matrix = matrix(c(
          1, 3, 4,
          2, 3, 4
        ), nrow = 2, byrow = TRUE),
        heights = c(1, 1),
        widths = c(1, 1, .5)
      )
      gridExtra::grid.arrange(pscaling)

      ggsave(
        plot = pscaling,
        filename = sprintf("%s/scalingplots/scalingplot_%02d.pdf", save_folder, i),
        height = 5, width = 10, scale = 1.3
      )
      ggsave(
        plot = pscaling,
        filename = sprintf("%s/scalingplots/scalingplot_%02d.png", save_folder, i),
        height = 5, width = 10, scale = 1.3
      )

      
      
              
      pscalingfewer <- gridExtra::arrangeGrob(
        p_scaling_ax_one + 
          labs(title = 'Query Probability', 
               color = 'scaling factor') +
          theme_bw() +
          theme(legend.position = c(.225, .17),
                legend.background = element_rect(color = 'black'),
                legend.key.size = unit(.4, "cm"),
                legend.title = element_text(size = 15, hjust = .5),
                legend.text = element_text(size = 12),
                plot.title = element_text(size = 20, hjust = .5),
                axis.title = element_text(size = 15),
                axis.text  = element_text(size = 12),
                plot.margin = unit(c(0, 1, 0, 0), "cm")),
        p_scaling_psig +
          labs(title = 'Rejection Rate by Alpha Cutoff',
               color = 'p-value type',
               x = 'alpha cutoff',
               y = 'rejection rate') +
          # redo labels for facets
          facet_grid(vars(test), 
                     label = as_labeller(c('null' = 'Null',
                                           'alt'  = 'Alt'))) +
          # redo the labels for the p-value type
          scale_color_manual(values = type_colors,
                             label = as_labeller(c('t2' = 'true', 
                                                   's=0.25' = 's=0.25',
                                                   's=0.50' = 's=0.50',
                                                   's=0.75' = 's=0.75',
                                                   's=1.00' = 's=1 (active)',
                                                   't1' = 'proxy'))) +
          theme_bw() +
          theme(# legend.position = c(.8, .65),
                legend.position = 'right',
                # legend.background = element_rect(color = 'black'),
                legend.key.size = unit(.4, "cm"),
                legend.title = element_text(size = 15, hjust = .5),
                legend.text = element_text(size = 12),
                plot.title = element_text(size = 20, hjust = .5),
                axis.title = element_text(size = 15),
                axis.text  = element_text(size = 12),
                strip.text = element_text(size = 15),
                plot.margin = unit(c(0, 0, 0, 1), "cm")),
        layout_matrix = matrix(c(1, 2), nrow = 1, byrow = TRUE),
        heights = c(1),
        widths = c(1, 1.1),
        padding = unit(1, "line")
      )
      gridExtra::grid.arrange(pscalingfewer)
      ggsave(
        plot = pscalingfewer,
        filename = sprintf("%s/scalingplotsfewer/scalingplot_%02d.pdf", save_folder, i),
        height = 5, width = 10, scale = 1
      )
      ggsave(
        plot = pscalingfewer,
        filename = sprintf("%s/scalingplotsfewer/scalingplot_%02d.png", save_folder, i),
        height = 3, width = 4, scale = 2
      )
    },
    error = function(e) {
      message(sprintf("errored at i=%d with error %s", i, e))
    }
  )
}
