################################################################################
# Simulation study evaluating the joint active p-value
# (using the estimated joint distribution between proxy and true on nulls)
# in setting with Rank Correlation between T1, T2
# same T1T2 cor for null and alt for now
################################################################################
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


save_folder <- "../plots/simBeta_T1T2cor_jointactive"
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

T1T2cors <- c(seq(from = 0, to = .75, length.out = 4), .95, .99)
# T1T2cors <- c(0, .35, .65, .99)

# i = 6
for (i in 1:nrow(paramsdf)) {
# for (i in c(6, 5, 7)) { # settings used in paper
  tryCatch(
    {
      params <- as.list(paramsdf[i, ])
      
      
      # compare across different rank cors
      # Nulls to estimate joint density with
      xsimNullTrain <- simBeta(
        N = 1000, # params$N_null, # 1000
        T1Shape1 = params$nullT1Shape1,
        T1Shape2 = params$nullT1Shape2,
        T2Shape1 = 1,
        T2Shape2 = 1,
        T1T2cor = T1T2cors,
        makeplots = FALSE
      )
      
      # Nulls for testing
      xsimNull <- simBeta(
        N = 1000, # params$N_null, # 1000
        T1Shape1 = params$nullT1Shape1,
        T1Shape2 = params$nullT1Shape2,
        T2Shape1 = 1,
        T2Shape2 = 1,
        T1T2cor = T1T2cors,
        makeplots = FALSE
      )
      
      # Alts for testing
      xsimAlt <- simBeta(
        N = params$N_alt, # 1000
        T1Shape1 = params$altT1Shape1,
        T1Shape2 = params$altT1Shape2,
        T2Shape1 = params$altT2Shape1,
        T2Shape2 = params$altT2Shape2,
        T1T2cor = T1T2cors,
        makeplots = FALSE
      )
      
      
      
      # pvals_active_naive = joint_active_pvalue(null_proxy_pvalues = xsimNullTrain$x$Indep[, 1], 
      #                                    null_true_pvalues  = xsimNullTrain$x$Indep[, 2],
      #                                    proxy_pvalues = c(xsimNull$x$Indep[, 1], 
      #                                                       xsimAlt$x$Indep[, 1]),
      #                                    estimate_conditionaldensity_method = 'naive')
      # 
      # pvals_active_localpoly = joint_active_pvalue(
      #                                    null_proxy_pvalues = xsimNullTrain$x$Indep[, 1], 
      #                                    null_true_pvalues  = xsimNullTrain$x$Indep[, 2],
      #                                    proxy_pvalues = c(xsimNull$x$Indep[, 1], 
      #                                                      xsimAlt$x$Indep[, 1]),
      #                                    estimate_conditionaldensity_method = 'localpolynomial')
      # pvals_active = pvals_active_localpoly
      # ======== Other Conditional Estimation techniques
      # 
      # conddensfit = hdrcde::cde(x = xsimNullTrain$x$Indep[, 1],
      #                           y = xsimNullTrain$x$Indep[, 2],
      #                           x.margin = seq(0,1,length.out = 100),
      #                           y.margin = seq(0,1,length.out = 100),
      #                           deg = 1,
      #                           link = "log")
      # conddensfit$z |> image()
      # # new_proxy_pvalue = .8
      # U = runif(1, min = 0, max = 1)
      # # not right, this is F(U|Q=q)... need F^{-1}(U|Q=q)
      # conddensfit$z[base::findInterval(new_proxy_pvalue, conddensfit$x),
      #               base::findInterval(U, conddensfit$y)]
      # 
      # 
      # # get the cdf F(.|Q=q)
      # condcdf = conddensfit$z[base::findInterval(new_proxy_pvalue, conddensfit$x), ] |> cumsum()
      # condcdf = condcdf / max(condcdf)
      # 
      # # get the closest F^{-1}(U|Q=q)... F(answer|Q=q) \approx U
      # conddensfit$y[base::findInterval(U, condcdf)]
      # 
      # 
      # 
      # ============================================
      
      
      # dfNull = data.frame(xsimNull$x$Indep) |> mutate(type = 'null')
      # dfAlt  = data.frame( xsimAlt$x$Indep) |> mutate(type = 'alt')    
      # dfsim  = rbind(dfNull, dfAlt) |> mutate(pvals_active = pvals_active)
      # 
      # colnames(dfsim) = c('proxy', 'true', 'type', 'active')
      # 
      
      dfsim = NULL
      for(method in c('naive', 'localpolynomial', 'localpolynomiallog')) {
        pvals_active = joint_active_pvalue(
                            null_proxy_pvalues = xsimNullTrain$x$Indep[, 1], 
                            null_true_pvalues  = xsimNullTrain$x$Indep[, 2],
                            proxy_pvalues = c(xsimNull$x$Indep[, 1], 
                                              xsimAlt$x$Indep[, 1]),
                            estimate_conditionaldensity_method = method)
        dfsim0 = rbind(data.frame(test = 'Null', 
                                 type = c(rep('Proxy', times = nrow(xsimNull$x$Indep)), 
                                          rep('True' , times = nrow(xsimNull$x$Indep))),
                                 pvalue = c(xsimNull$x$Indep[,1], xsimNull$x$Indep[,2])),
                      data.frame(test = 'Alternative', 
                                 type = c(rep('Proxy', times = nrow(xsimAlt$x$Indep)), 
                                          rep('True' , times = nrow(xsimAlt$x$Indep))),
                                 pvalue = c(xsimAlt$x$Indep[,1], xsimAlt$x$Indep[,2])))
        dfsim0 = rbind(dfsim0,
                      data.frame(test = c(rep('Null', nrow(xsimNull$x$Indep)), 
                                          rep('Alternative',  nrow(xsimAlt$x$Indep))),
                                 pvalue = pvals_active,
                                 type = 'Active (Independent)') )
        
        for (T1T2cor in T1T2cors) {
          
          
          
          pvals_active = joint_active_pvalue(null_proxy_pvalues = xsimNullTrain$x$ImanConover[[sprintf('cor=%.2f', T1T2cor)]][, 1], 
                                             null_true_pvalues  = xsimNullTrain$x$ImanConover[[sprintf('cor=%.2f', T1T2cor)]][, 2],
                                             proxy_pvalues = c(xsimNull$x$ImanConover[[sprintf('cor=%.2f', T1T2cor)]][, 1],
                                                               xsimAlt$x$ImanConover[[sprintf('cor=%.2f', T1T2cor)]][, 1]),
                                             estimate_conditionaldensity_method = method)
          dfsim0 = rbind(dfsim0,
                        data.frame(test = c(rep('Null', nrow(xsimNull$x$ImanConover[[sprintf('cor=%.2f', T1T2cor)]])), 
                                            rep('Alternative',  nrow(xsimAlt$x$ImanConover[[sprintf('cor=%.2f', T1T2cor)]]))),
                                   pvalue = pvals_active) |>
                          mutate(type =  glue("Active ($\\rho$={round(T1T2cor, digits=3)})")))
        }
        dfsim0 <- dfsim0 |>
          mutate(
            test = factor(test, levels = c("Null", "Alternative")),
            type = factor(type, levels = c("Proxy", "True", "Active (Independent)",
                                           lapply(T1T2cors, function(cor) {glue("Active ($\\rho$={round(cor, digits=3)})")})))
          )
        dfsim0$method = method
        
        dfsim = rbind(dfsim, dfsim0)
      }
      
      
      # plots
      cor_colors <- RColorBrewer::brewer.pal(n = length(T1T2cors) + 3, name = "BuPu")[-(1:2)]
      type_colors <- c("brown2","springgreen3", cor_colors)
      
      ggplot(dfsim |> filter(method %in% c('localpolynomial', 'naive')),
             aes(x = pvalue, fill = type)) +
        geom_histogram() +
        scale_fill_manual(values = type_colors,
                           labels = lapply(levels(dfsim$type), latex2exp::TeX)) +
        facet_grid(method + test ~ type)
      
      ggsave(sprintf("%s/T1T2corplots/jointactive_%d.pdf", save_folder, i), width=14, height=8)
      ggsave(sprintf("%s/T1T2corplots/jointactive_%d.png", save_folder, i), width=14, height=8)
      
      # print(lapply(levels(T1T2corSimPower$type), latex2exp::TeX))
      
      # Appendix Figure 12 fig:jointdens
      
     
      
      
      # type_labels_latex = lapply(levels(dfsim$type), latex2exp::TeX)
      # type_label_for_parse =
      #               c("Proxy"=TeX("Proxy"),
      #                 "True"=TeX("True"),
      #                 "Active (Independent)" ="Active (Independent)",
      #                 "Active ($\\rho$=0)"   =TeX("Active ($\\rho$=0)"),
      #                 "Active ($\\rho$=0.25)"=TeX("Active ($\\rho$=0.25)"),
      #                 "Active ($\\rho$=0.5)" =TeX("Active ($\\rho$=0.5)"),
      #                 "Active ($\\rho$=0.75)"=TeX("Active ($\\rho$=0.75)"),
      #                 "Active ($\\rho$=0.95)"=TeX("Active ($\\rho$=0.95)"),
      #                 "Active ($\\rho$=0.99)"=TeX("Active ($\\rho$=0.99)"))
      dfsim$type_forlabel = dfsim$type
      levels(dfsim$type_forlabel) =
                           c("Proxy"=TeX("Proxy"),
                             "True"=TeX("True"),
                             "Active (Independent)" =TeX("Active (Independent)"),
                             "Active ($\\rho$=0)"   =TeX("Active ($\\rho$=0)"),
                             "Active ($\\rho$=0.25)"=TeX("Active ($\\rho$=0.25)"),
                             "Active ($\\rho$=0.5)" =TeX("Active ($\\rho$=0.5)"),
                             "Active ($\\rho$=0.75)"=TeX("Active ($\\rho$=0.75)"),
                             "Active ($\\rho$=0.95)"=TeX("Active ($\\rho$=0.95)"),
                             "Active ($\\rho$=0.99)"=TeX("Active ($\\rho$=0.99)"))
      
      # histograms using localpolynomial dens 
      ggplot(dfsim |> filter(method %in% c('localpolynomial')),
             aes(x = pvalue, fill = type)) +
        geom_histogram(aes(y = after_stat(..density..)), breaks = seq(from = 0, to = 1, by = .05)) +
        scale_fill_manual(values = type_colors,  labels =  lapply(levels(dfsim$type), latex2exp::TeX)) +
        scale_x_continuous(breaks = c(0, .25, .5, .75, 1), labels = c('0', '.25', '.5', '.75', '1')) +
        labs(fill = 'p-value type', x = 'p-value', title = 'histogram of p-values') +
        facet_grid(test ~ type_forlabel, labeller=label_parsed) +
        theme(panel.spacing = unit(.1, "lines"))
      
      
      ggsave(sprintf("%s/T1T2corplots/jointactive_hist_%d.pdf", save_folder, i), width=14, height=4.5)
      ggsave(sprintf("%s/T1T2corplots/jointactive_hist_%d.png", save_folder, i), width=14, height=4.5)
       
      # rejection rate by pval thresh (qqplot basically) using localpolynomial dens 
      ggplot(dfsim |> filter(method %in% c('localpolynomial')) |> group_by(test, type, method) |> arrange(pvalue) |> mutate(rej_rate = 1:n() / n()),
             aes(x = pvalue, y = rej_rate, color = type)) +
        geom_abline(aes(intercept = 0, slope = 1)) +
        geom_line(alpha = .8, linewidth = .8) +
        scale_color_manual(values = type_colors, labels =  lapply(levels(dfsim$type), latex2exp::TeX)) +
        labs(title = "rejection rate by p-value threshold",
             color = "p-value type",
             x = 'p-value threshold', y ='rejection rate') +
        facet_grid(rows = vars(test),
                   # cols = vars(pvaltype), 
                   # scales = 'free_y', independent = 'y',
                   # labeller = as_labeller(c('Null'='Null',
                   #                          'Alt'='Alternative'))
                   ) 
      
      ggsave(sprintf("%s/T1T2corplots/jointactive_qqplot_%d.pdf", save_folder, i), width=4.5, height=4.5)
      ggsave(sprintf("%s/T1T2corplots/jointactive_qqplot_%d.png", save_folder, i), width=4.5, height=4.5)
      
      
      
      
      # # prop significant plots (FPR and Power)
      # p_cor_psig <- ggplot(T1T2corSimPower, aes(x = alpha, y = propSignificant, color = type)) +
      #   geom_line(alpha = .8) +
      #   scale_color_manual(values = type_colors,
      #                      labels = lapply(levels(T1T2corSimPower$type), latex2exp::TeX)) +
      #   facet_grid(rows = vars(test),
      #              label = as_labeller(c('null' = 'Null',
      #                                    'alt'  = 'Alt'))) +
      #   labs(title = 'Rejection Rate by Alpha Cutoff',
      #        color = "p-value type",
      #        y = "rejection rate",
      #        x = "alpha cutoff") +
      #   geom_abline(data = T1T2corSimPower %>% filter(test == "null"),
      #               intercept = 0,
      #               slope = 1,
      #               linetype = "dashed",
      #               color = "black") +
      #   theme_bw() +
      #   theme(legend.key.size = unit(.4, "cm"),
      #         legend.title = element_text(size = 15, hjust = 0),
      #         legend.text = element_text(size = 12),
      #         plot.title = element_text(size = 20, hjust = .5),
      #         axis.title = element_text(size = 15),
      #         axis.text  = element_text(size = 12),
      #         strip.text = element_text(size = 15),
      #         plot.margin = unit(c(0, 0, 0, 1), "cm"))
      # p_cor_psig
      # 
      # ggsave(
      #   plot = p_cor_psig,
      #   filename = sprintf("%s/propSignificant/corT1T2PropSignificant_%02d.pdf", save_folder, i),
      #   height = 5, width = 5.4, scale = 1
      # )
      # 
      # # plot for displaying params and other info
      # p_summvalues <- ggplot() +
      #   geom_text(aes(
      #     x = .25,
      #     y = .85,
      #     label = paste0(paste0(names(params), ": ", params), collapse = "\n")
      #   ), hjust = 0) +
      #   geom_text(aes(x = .25, y = .475, label = "Null"), angle = 270) +
      #   geom_text(aes(x = .25, y = .1, label = "Alt"), angle = 270) +
      #   scale_y_continuous(limits = c(0, 1)) +
      #   scale_x_continuous(limits = c(0, 1)) +
      #   theme_void()
      # 
      # pfewer <- gridExtra::arrangeGrob(
      #   xsimNull$plots[[1]], xsimNull$plots[[3]], xsimNull$plots[[4]], xsimNull$plots[[5]], xsimNull$plots[[6]],
      #   xsimAlt$plots[[1]], xsimAlt$plots[[3]], xsimAlt$plots[[4]], xsimAlt$plots[[5]], xsimAlt$plots[[6]],
      #   p_cor_psig + theme(
      #     legend.position = c(.8, .2),
      #     legend.background = element_blank(),
      #     legend.key.size = unit(.4, "cm")
      #   ),
      #   layout_matrix = matrix(c(
      #     1, 2, 3, 4, 5, 11,
      #     6, 7, 8, 9, 10, 11
      #   ), nrow = 2, byrow = TRUE),
      #   heights = c(1, 1),
      #   widths = c(1, 1, 1, 1, 1, 1.5)
      # )
      # gridExtra::grid.arrange(pfewer)
      # ggsave(
      #   plot = pfewer,
      #   filename = sprintf("%s/T1T2corplotsFewer/T1T2corplotsFewer_%02d.pdf", save_folder, i),
      #   height = 3, width = 10, scale = 1.7
      # )
    },
    error = function(e) {
      # Print error in addition to printing traceback in R
      message(sprintf("errored at i=%d with error %s", i, e))
    }
  )
}

