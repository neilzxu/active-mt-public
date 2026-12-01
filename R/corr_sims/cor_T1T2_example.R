##############################################
# Simulation with Rank Correlation between T1, T2
# same T1T2 cor for null and alt for now
# v2:
##############################################
library(dplyr)
library(ggplot2)
library(latex2exp)
library(glue)
library(tidyverse)
ggplot2::theme_set(theme_bw() +
  theme(
    plot.title = element_text(hjust = .5),
    plot.subtitle = element_text(hjust = .5),
    strip.background = element_rect(fill = "white"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  ))
myPalette <- "Dark2"
set.seed(58240)

# set working dir to current file location
source("../utils/twoStepHypothesisUtils.R")


save_folder <- "../plots/simBeta_T1T2cor"
create_dir(save_folder)


# parameters for distribution of T1, T2 for null, alt
# N_null, N_alt, nullT1Shape1, nullT1Shape2, altT1Shape1, altT1Shape2, altT2Shape1, altT2Shape2
paramsdf = matrix(c(# Inflated Null, different Alts
  5000, 1000, .5,  1,  5,  2, .2,  1, # null inflated, alt very deflated, ?? T2 power
  5000, 1000, .5,  1,  5,  5, .2,  1, # null inflated, alt medium deflated, ?? T2 power
  5000, 1000, .5,  1,  2,  5, .2,  1, # null inflated, alt slightly deflated, ?? alt T2 power
  5000, 1000, .5,  1, .5,  1, .2,  1, # null inflated,=alt inflated, ?? T2 power
  5000, 1000, .5,  1, .2,  1, .2,  1, # null inflated, alt inflated= ?? T2 power
  5000, 1000, .5,  1, .1,  1, .2,  1, # null inflated,=alt very inflated, ?? T2 power
  # Very Inflated Null, diff alts
  5000, 1000, .2,  1,  2,  5, .2,  1, # null very inflated, alt slightly deflated, ?? alt T2 power (some very small q)
  5000, 1000, .2,  1, .2,  1, .2,  1, # null very inflated,=alt inflated=, ?? alt T2 power (some very small q)
  # Slightly Deflated Null, diff alts
  5000, 1000,  2,  5,  2,  5, .2,  1, # null slightly deflated,=alt slightly deflated, ?? alt T2 power (some very small q)
  5000, 1000,  2,  5, .2,  1, .2,  1, # null slightly deflated, alt inflated=, ?? alt T2 power (some very small q)
  # Perfect Unif Null, diff alts
  5000, 1000, 1,  1,  2,  5, .2,  1, # null unif, alt slightly deflated, ?? alt T2 power
  5000, 1000, 1,  1, .2,  1, .2,  1 # null unif, alt good =T2, ?? alt T2 power
), 
byrow = TRUE, ncol = 8) |> as.data.frame()
colnames(paramsdf) = c('N_null', 'N_alt', 'nullT1Shape1', 'nullT1Shape2', 
                       'altT1Shape1',  'altT1Shape2', 
                       'altT2Shape1',  'altT2Shape2')
# sim and plot
create_dir(sprintf("%s/ImanConover/", save_folder))
create_dir(sprintf("%s/T1T2corplots/", save_folder))
create_dir(sprintf("%s/T1T2corplotsFewer/", save_folder))
create_dir(sprintf("%s/propSignificant/", save_folder))

T1T2cors <- c(seq(from = 0, to = .75, length.out = 4), .95)
# T1T2cors <- c(0, .35, .65, .99)

i = 3
for (i in 1:nrow(paramsdf)) {
  tryCatch(
    {
      params <- as.list(paramsdf[i, ])


      # compare across different rank cors
      # Nulls
      xsimNull <- simBeta(
        N = 1000, # params$N_null, # 1000
        T1Shape1 = params$nullT1Shape1,
        T1Shape2 = params$nullT1Shape2,
        T2Shape1 = 1,
        T2Shape2 = 1,
        T1T2cor = T1T2cors,
        makeplots = TRUE
      )

      # Alts
      xsimAlt <- simBeta(
        N = params$N_alt, # 1000
        T1Shape1 = params$altT1Shape1,
        T1Shape2 = params$altT1Shape2,
        T2Shape1 = params$altT2Shape1,
        T2Shape2 = params$altT2Shape2,
        T1T2cor = T1T2cors,
        makeplots = TRUE
      )

      # Plots of IC trans of varying cors, on nulls and alts 
      pcor <- gridExtra::grid.arrange(
        grobs = c(xsimNull$plots[-2], xsimAlt$plots[-2]),
        nrow = 2
      )

      ggsave(
        plot = pcor,
        filename = sprintf("%s/ImanConover/ImanConover_%02d.pdf", save_folder, i),
        height = 8, width = 18, scale = 1
      )
      
      # Plots of IC trans of varying cors, on nulls 
      pcor_nulls <- gridExtra::grid.arrange(
        grobs = c(xsimNull$plots[-2]),
        nrow = 1
      )
      ggsave(
        plot = pcor_nulls,
        filename = sprintf("%s/ImanConover/ImanConover_nulls_%02d.pdf", save_folder, i),
        height = 4.15, width = 15, scale = .7
      )
      
      # power for T1 and T which is not changed by cor (bc only marginal)
      dfsim <- sim2StepHypTestBeta(
        N_null = params$N_null, N_alt = params$N_alt,
        nullT1Shape1 = params$nullT1Shape1, nullT1Shape2 = params$nullT1Shape2,
        altT1Shape1 = params$altT1Shape1, altT1Shape2 = params$altT1Shape2,
        altT2Shape1 = params$altT2Shape1, altT2Shape2 = params$altT2Shape2,
        scale = 1
      )
      T1T2corSimPower <- dfsim %>%
        select(test, x, x2) %>%
        mutate(test = as.character(test)) %>%
        rename(Proxy = x, True = x2) %>%
        pivot_longer(
          cols = c(Proxy, True),
          names_to = "type",
          values_to = "pvalues"
        ) %>%
        group_by(test, type) %>%
        group_modify(~ {
          unique_vals <- sort(unique(.x$pvalues))
          tibble(
            propSignificant = c(0, ecdf(.x$pvalues)(unique_vals), 1),
            alpha = c(0, unique_vals, 1)
          )
        })
      
      for (T1T2cor in T1T2cors) {
        cor_dfsim <- sim2StepHypTestBeta(
          N_null = params$N_null, N_alt = params$N_alt,
          nullT1Shape1 = params$nullT1Shape1, nullT1Shape2 = params$nullT1Shape2,
          altT1Shape1 = params$altT1Shape1, altT1Shape2 = params$altT1Shape2,
          altT2Shape1 = params$altT2Shape1, altT2Shape2 = params$altT2Shape2,
          scale = 1,
          nullT1T2cor = T1T2cor, altT1T2cor = T1T2cor
        )
        app_df <- cor_dfsim %>%
          select(test, finalp) %>%
          mutate(test = as.character(test)) %>%
          rename(pvalues = finalp) %>%
          group_by(test) %>%
          group_modify(~ {
            unique_vals <- sort(unique(.x$pvalues))
            tibble(
              propSignificant = c(0, ecdf(.x$pvalues)(unique_vals), 1),
              alpha = c(0, unique_vals, 1)
            )
          })
        app_df["type"] <- glue("Active ($\\rho$={round(T1T2cor, digits=3)})")
        # at this T1T2cor and cutoff alpha .05, the type I error is:
        # app_df |> filter(test == 'null' & alpha >= .05) |> arrange(alpha) |> head(3) # for cor=.95 and alpha=.05, typeI error is .072
        # app_df |> filter(test == 'null' & alpha >= .1) |> arrange(alpha) |> head(3) # for cor=.95 and alpha=.10, typeI error is 0.146
        T1T2corSimPower <- rbind(
          T1T2corSimPower, app_df
        )
      }
      T1T2corSimPower <- T1T2corSimPower %>%
        mutate(
          test = factor(test, levels = c("null", "alt")),
          type = factor(type, levels = c("Proxy", lapply(T1T2cors, function(cor) {
            glue("Active ($\\rho$={round(cor, digits=3)})")
          }), "True"))
        )

      print(lapply(levels(T1T2corSimPower$type), latex2exp::TeX))

      # plots
      cor_colors <- RColorBrewer::brewer.pal(n = length(T1T2cors) + 2, name = "BuPu")[-(1:2)]
      type_colors <- c("brown2", cor_colors, "springgreen3")

      # prop significant plots (FPR and Power)
      p_cor_psig <- ggplot(T1T2corSimPower, aes(x = alpha, y = propSignificant, group = type, color = type)) +
        geom_abline(intercept = 0,
                    slope = 1,
                    # linetype = "dashed",
                    color = "black") +
        geom_line(alpha = .8) +
        scale_color_manual(values = type_colors,
                           labels = lapply(levels(T1T2corSimPower$type), latex2exp::TeX)) +
        facet_grid(rows = vars(test),
                   label = as_labeller(c('null' = 'Null',
                                         'alt'  = 'Alternative'))) +
        labs(title = 'Rejection Rate by Alpha Cutoff',
             color = "p-value type",
             y = "rejection rate",
             x = "p-value threshold") +
        theme_bw() +
        theme(legend.key.size = unit(.4, "cm"),
              legend.title = element_text(size = 15, hjust = 0),
              legend.text = element_text(size = 12),
              panel.grid = element_blank(),
              plot.title = element_text(size = 20, hjust = .5),
              axis.title = element_text(size = 15),
              axis.text  = element_text(size = 12),
              strip.text = element_text(size = 15),
              strip.background = element_rect(fill = 'white'),
              plot.margin = unit(c(0, 0, 0, 1), "cm"))
      p_cor_psig
      
      ggsave(
        plot = p_cor_psig,
        filename = sprintf("%s/propSignificant/corT1T2PropSignificant_%02d.pdf", save_folder, i),
        height = 5, width = 5.4, scale = 1
      )
      
      # plot for displaying params and other info
      p_summvalues <- ggplot() +
        geom_text(aes(
          x = .25,
          y = .85,
          label = paste0(paste0(names(params), ": ", params), collapse = "\n")
        ), hjust = 0) +
        geom_text(aes(x = .25, y = .475, label = "Null"), angle = 270) +
        geom_text(aes(x = .25, y = .1, label = "Alt"), angle = 270) +
        scale_y_continuous(limits = c(0, 1)) +
        scale_x_continuous(limits = c(0, 1)) +
        theme_void()

      pfewer <- gridExtra::arrangeGrob(
        xsimNull$plots[[1]], xsimNull$plots[[3]], xsimNull$plots[[4]], xsimNull$plots[[5]], xsimNull$plots[[6]],
        xsimAlt$plots[[1]], xsimAlt$plots[[3]], xsimAlt$plots[[4]], xsimAlt$plots[[5]], xsimAlt$plots[[6]],
        p_cor_psig + theme(
          legend.position = c(.8, .2),
          legend.background = element_blank(),
          legend.key.size = unit(.4, "cm")
        ),
        layout_matrix = matrix(c(
          1, 2, 3, 4, 5, 11,
          6, 7, 8, 9, 10, 11
        ), nrow = 2, byrow = TRUE),
        heights = c(1, 1),
        widths = c(1, 1, 1, 1, 1, 1.5)
      )
      gridExtra::grid.arrange(pfewer)
      ggsave(
        plot = pfewer,
        filename = sprintf("%s/T1T2corplotsFewer/T1T2corplotsFewer_%02d.pdf", save_folder, i),
        height = 3, width = 10, scale = 1.7
      )
    },
    error = function(e) {
      # Print error in addition to printing traceback in R
      message(sprintf("errored at i=%d with error %s", i, e))
    }
  )
}
